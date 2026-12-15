"""PansomaNetV2 = TensorEncoder (encode.py) -> 1x1 front -> ConvNeXt-CBAM backbone -> 3 classes.

The 1x1 front (two 1x1 convolutions with GELU by default) combines the 36 planes of each cell before the 4 x 4,
stride 4 stem mixes cells. The backbone is a ConvNeXt V2 with a CBAM (channel, then spatial attention) at the end of
every block's branch: a block returns shortcut + branch (an identity path through every stage), GRN takes each
channel's L2 norm over the spatial positions and divides by its mean over the channels, with per-channel gamma /
beta, and the stem and the downsampling layers have no activation. With site features (site_features.py) a
Linear + GELU maps them to 64 values that join the pooled features before the head.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F
from timm.layers import DropPath, trunc_normal_

from .data import SCALARS
from .encode import DATASET_NORM, TensorEncoder

# Keys every checkpoint's config carries with one value: this code has no other. They are written so that checkpoints
# stay readable by, and comparable with, other copies of pansoma_net_v2.
FIXED_CONFIG = {"scalars": 0, "block": "v2", "norm": "dataset", "dataset_norm": list(DATASET_NORM)}


class LayerNorm(nn.Module):
    """LayerNorm for channels_last (B, H, W, C) or channels_first (B, C, H, W) inputs."""

    def __init__(self, normalized_shape, eps=1e-6, data_format="channels_last"):
        super().__init__()
        self.weight = nn.Parameter(torch.ones(normalized_shape))
        self.bias = nn.Parameter(torch.zeros(normalized_shape))
        self.eps = eps
        self.data_format = data_format
        if self.data_format not in ["channels_last", "channels_first"]:
            raise NotImplementedError
        self.normalized_shape = (normalized_shape,)

    def forward(self, x):
        if self.data_format == "channels_last":
            return F.layer_norm(x, self.normalized_shape, self.weight, self.bias, self.eps)
        u = x.mean(1, keepdim=True)
        s = (x - u).pow(2).mean(1, keepdim=True)
        x = (x - u) / torch.sqrt(s + self.eps)
        return self.weight[:, None, None] * x + self.bias[:, None, None]


class GRN(nn.Module):
    """Global Response Normalization of ConvNeXt V2 (channels_last (B, H, W, C)): per channel the L2 norm over
    the positions, divided by its mean over the channels; per-channel gamma / beta, zero at the start (identity)."""

    def __init__(self, dim):
        super().__init__()
        self.gamma = nn.Parameter(torch.zeros(1, 1, 1, dim))
        self.beta = nn.Parameter(torch.zeros(1, 1, 1, dim))

    def forward(self, x):
        gx = torch.norm(x, p=2, dim=(1, 2), keepdim=True)
        nx = gx / (gx.mean(dim=-1, keepdim=True) + 1e-6)
        return self.gamma * (x * nx) + self.beta + x


class ChannelAttention(nn.Module):
    def __init__(self, in_planes, ratio=16):
        super().__init__()
        self.avg_pool = nn.AdaptiveAvgPool2d(1)
        self.max_pool = nn.AdaptiveMaxPool2d(1)
        self.fc = nn.Sequential(nn.Conv2d(in_planes, in_planes // ratio, 1), nn.ReLU(),
                                nn.Conv2d(in_planes // ratio, in_planes, 1))
        self.sigmoid = nn.Sigmoid()

    def forward(self, x):
        return x * self.sigmoid(self.fc(self.avg_pool(x)) + self.fc(self.max_pool(x)))


class SpatialAttention(nn.Module):
    def __init__(self):
        super().__init__()
        self.conv = nn.Conv2d(2, 1, kernel_size=7, padding=3)
        self.sigmoid = nn.Sigmoid()

    def forward(self, x):
        attn = torch.cat([torch.mean(x, dim=1, keepdim=True), torch.max(x, dim=1, keepdim=True)[0]], dim=1)
        return x * self.sigmoid(self.conv(attn))


class CBAM(nn.Module):
    def __init__(self, channels):
        super().__init__()
        self.ca = ChannelAttention(channels)
        self.sa = SpatialAttention()

    def forward(self, x):
        return self.sa(self.ca(x))


class ConvNeXtBlock(nn.Module):
    def __init__(self, dim, drop_path):
        super().__init__()
        self.dwconv = nn.Conv2d(dim, dim, kernel_size=7, padding=3, groups=dim)
        self.norm = LayerNorm(dim, eps=1e-6)
        self.pwconv1 = nn.Linear(dim, 4 * dim)
        self.act = nn.GELU()
        self.grn = GRN(4 * dim)
        self.pwconv2 = nn.Linear(4 * dim, dim)
        self.cbam = CBAM(dim)
        self.drop_path = DropPath(drop_path) if drop_path > 0. else nn.Identity()

    def forward(self, x):
        shortcut = x
        x = self.dwconv(x).permute(0, 2, 3, 1)
        x = self.pwconv2(self.grn(self.act(self.pwconv1(self.norm(x))))).permute(0, 3, 1, 2)
        return shortcut + self.drop_path(self.cbam(x))


class DownsampleLayer(nn.Module):
    def __init__(self, in_channels, out_channels):
        super().__init__()
        self.downsample = nn.Sequential(LayerNorm(in_channels, eps=1e-6, data_format="channels_first"),
                                        nn.Conv2d(in_channels, out_channels, kernel_size=2, stride=2))

    def forward(self, x):
        return self.downsample(x)


class ConvNeXtCBAM(nn.Module):
    """4 x 4 stride 4 stem, four stages of ConvNeXt-CBAM blocks, three 2 x 2 downsamplings, pooled head."""

    def __init__(self, in_channels, class_num, depths=(3, 3, 27, 3), dims=(192, 384, 768, 1536), drop_path_rate=0.1):
        super().__init__()
        self.stem = nn.Sequential(nn.Conv2d(in_channels, dims[0], kernel_size=4, stride=4),
                                  LayerNorm(dims[0], eps=1e-6, data_format="channels_first"))
        rates = [x.item() for x in torch.linspace(0, drop_path_rate, sum(depths))]
        self.stages, self.downsample_layers, k = nn.ModuleList(), nn.ModuleList(), 0
        for i in range(4):
            self.stages.append(nn.Sequential(*[ConvNeXtBlock(dims[i], rates[k + j]) for j in range(depths[i])]))
            k += depths[i]
        for i in range(3):
            self.downsample_layers.append(DownsampleLayer(dims[i], dims[i + 1]))
        self.pool = nn.AdaptiveAvgPool2d((1, 1))
        self.head = nn.Linear(dims[-1], class_num)
        self.apply(self._init_weights)

    def _init_weights(self, m):
        if isinstance(m, (nn.Conv2d, nn.Linear)):
            trunc_normal_(m.weight, std=.02)
            if m.bias is not None:
                nn.init.constant_(m.bias, 0)

    def forward_features(self, x):
        x = self.stem(x)
        for i in range(4):
            x = self.stages[i](x)
            if i < 3:
                x = self.downsample_layers[i](x)
        return torch.flatten(self.pool(x), 1)

    def forward(self, x):
        return self.head(self.forward_features(x))


def full_config(config):
    """A checkpoint's config with `drop_planes` when it has none, after checking that its FIXED_CONFIG keys have the
    values this code implements (a checkpoint of an earlier pansoma_net_v2 with other blocks, scalars or
    normalization is refused)."""
    other = {k: config.get(k) for k, v in FIXED_CONFIG.items() if config.get(k) != v}
    if other:
        raise ValueError(f"checkpoint config {other}: this code reads only {FIXED_CONFIG}")
    return {"drop_planes": [], **config}


def no_decay(name, param):
    """Parameters AdamW should not decay: biases, norm weights (1-D) and the GRN gamma / beta."""
    return param.ndim <= 1 or ".grn." in name


class PansomaNetV2(nn.Module):
    """site_features > 0: that many per-tensor site features (site_features.SITE_FEATURES, already mapped to [0, 1],
    not z-scored) are the last columns of the scalars input, which then has len(data.SCALARS) + site_features columns;
    they go through a Linear(site_features, 64) + GELU and join the pooled features before the head.

    Base quality is z-scored with the statistics of each sample's own dataset (the encoder's per-dataset table, set by
    train / predict), MAPQ and path count with the training statistics (encode.py)."""

    def __init__(self, num_classes=3, depths=(3, 3, 27, 3), dims=(192, 384, 768, 1536), front=(64, 64),
                 drop_path_rate=0.1, stats=None, drop_planes=(), site_features=0):
        super().__init__()
        self.encoder = TensorEncoder(stats, drop_planes)
        self.config = dict(num_classes=num_classes, depths=list(depths), dims=list(dims), front=list(front),
                           drop_path_rate=drop_path_rate, scalars=FIXED_CONFIG["scalars"], block=FIXED_CONFIG["block"],
                           drop_planes=list(drop_planes), norm=FIXED_CONFIG["norm"],
                           dataset_norm=list(FIXED_CONFIG["dataset_norm"]))
        if site_features:  # only then, so a config without site features stays as before
            self.config["site_features"] = int(site_features)
        layers, c = [], self.encoder.n_planes
        for width in front:
            layers += [nn.Conv2d(c, width, kernel_size=1), nn.GELU()]
            c = width
        self.front = nn.Sequential(*layers)
        self.backbone = ConvNeXtCBAM(c, num_classes, depths, dims, drop_path_rate)
        if site_features:
            self.scalar_mlp = nn.Sequential(nn.Linear(site_features, 64), nn.GELU())
            self.backbone.head = nn.Linear(dims[-1] + 64, num_classes)
        for m in (list(self.front.modules()) + list(self.scalar_mlp.modules() if site_features else [])
                  + [self.backbone.head]):
            if isinstance(m, (nn.Conv2d, nn.Linear)):
                trunc_normal_(m.weight, std=.02)
                nn.init.constant_(m.bias, 0)

    def forward(self, x, blocks, scalars=None, part=None):
        """x: (B, 8, rows, 101) int8 tensors; blocks: (B, 4) row-block ends; scalars: (B, S), read only with site
        features (its last columns); part: (B,) dataset of each sample (the encoder's per-dataset table) -> logits
        (B, classes)."""
        features = self.backbone.forward_features(self.front(self.encoder(x, blocks, part=part)))
        site = self.config.get("site_features", 0)
        if site:
            scalars = scalars.to(features.device, torch.float32)
            if scalars.shape[1] != len(SCALARS) + site:
                raise ValueError(f"scalars have {scalars.shape[1]} columns, the model needs {len(SCALARS)} + {site} "
                                 f"site features")
            features = torch.cat([features, self.scalar_mlp(scalars[:, -site:]).to(features.dtype)], 1)
        return self.backbone.head(features)

    @classmethod
    def from_checkpoint(cls, checkpoint, map_location="cpu"):
        if not isinstance(checkpoint, dict):
            checkpoint = torch.load(checkpoint, map_location=map_location, weights_only=False)
        if checkpoint.get("format") != "pansoma_net_v2":
            raise ValueError("not a pansoma_net_v2 checkpoint")
        config = {k: v for k, v in full_config(checkpoint["config"]).items() if k not in FIXED_CONFIG}
        model = cls(**config)
        model.load_state_dict(checkpoint["model_state_dict"])
        return model
