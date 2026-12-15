#!/usr/bin/env python3
"""Render indexed-gam-candidate tensors (eight int8 channels) as eight-panel PNG figures."""

import argparse
import json
import math
from pathlib import Path
import os
import re
import sys
from typing import Optional, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np


PROJECT_DIR = str(Path(__file__).resolve().parents[1])
DEFAULT_OUTPUT_ROOT = os.path.join(PROJECT_DIR, "tensor_figures")
# manifest / summary keys tensor_format and tensor_storage; channel 6 stores path counts relative to the graph's
# haplotype count H (parameters.haplotypes)
TENSOR_FORMAT = "indexed-gam-candidate"
TENSOR_STORAGE = "int8-count-haplotypes100"
CHANNELS = 8
QUALITY_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "quality_blue",
    ["#e8f1f8", "#c3d9ea", "#82b0d0", "#3c78a8", "#083d67"],
)
BASE_LABELS = {0: "Padding", 1: "A", 2: "C", 3: "G", 4: "T", 5: "N", 6: "Gap"}
BASE_COLORS = {0: "#ffffff", 1: "#4daf4a", 2: "#377eb8", 3: "#ffb000",
               4: "#e41a1c", 5: "#bdbdbd", 6: "#484858"}
OP_LABELS = {0: "Padding", 1: "M", 2: "X", 3: "I", 4: "D", 5: "Complex", 6: "No insertion"}
OP_COLORS = {0: "#ffffff", 1: "#5ba66c", 2: "#d62828", 3: "#9655c7",
             4: "#d9534f", 5: "#efb04c", 6: "#484858"}
STRAND_LABELS = {0: "Padding", 1: "Forward", 2: "Reverse"}
STRAND_COLORS = {0: "#ffffff", 1: "#1b9e77", 2: "#d95f02"}
# by channel; panels are numbered by position
PANEL_TITLES = [
    "Read bases",
    "Base qualities",
    "Site allele carried by each read (A1, A2, ... or REF; blank = OTHER)",
    "Mapping qualities",
    "Alignment operations",
    "Per-read graph-reference bases",
    "Node distinct path count",
    "Read strand (vs. candidate node forward)",
]


def configure_style() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": "#ffffff",
            "axes.facecolor": "#fbfcfd",
            "axes.edgecolor": "#c8d0d9",
            "axes.linewidth": 0.8,
            "axes.labelcolor": "#344054",
            "axes.titlecolor": "#101828",
            "axes.titleweight": "semibold",
            "font.family": "DejaVu Sans",
            "font.size": 16,
            "xtick.color": "#475467",
            "ytick.color": "#475467",
            "xtick.labelsize": 15,
            "ytick.labelsize": 15,
            "xtick.major.size": 4,
            "ytick.major.size": 4,
        }
    )


def discrete_cmap(
    labels: dict[int, str], colors: dict[int, str]
) -> Tuple[mcolors.ListedColormap, mcolors.BoundaryNorm, Sequence[int]]:
    values = sorted(labels)
    boundaries = [values[0] - 0.5]
    for left, right in zip(values, values[1:]):
        boundaries.append((left + right) / 2.0)
    boundaries.append(values[-1] + 0.5)
    cmap = mcolors.ListedColormap([colors[value] for value in values])
    norm = mcolors.BoundaryNorm(boundaries, cmap.N)
    return cmap, norm, values


def legend_handles(
    present_values: np.ndarray, labels: dict[int, str], colors: dict[int, str]
) -> list[Line2D]:
    handles = []
    for value in sorted(set(int(x) for x in present_values) & set(labels)):
        handles.append(
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                label=labels[value],
                markerfacecolor=colors[value],
                markeredgecolor="#555555",
                markersize=7,
            )
        )
    return handles


def load_npy(npy_path: str) -> np.ndarray:
    array = np.load(npy_path, mmap_mode="r")
    if array.ndim not in (3, 4):
        raise ValueError(
            f"expected (N, C, H, W) or (C, H, W) NPY data, got shape {array.shape}"
        )
    return array


def load_single_tensor(array: np.ndarray, sample_index: int) -> Tuple[np.ndarray, Optional[int]]:
    if array.ndim == 4:
        if not 0 <= sample_index < array.shape[0]:
            raise IndexError(
                f"sample index {sample_index} is outside shard range 0..{array.shape[0] - 1}"
            )
        return np.asarray(array[sample_index]), sample_index
    else:
        if sample_index != 0:
            raise IndexError("--sample-index can only be 0 when the input is already one tensor")
        return np.asarray(array), None


def infer_shard_index(npy_path: str) -> int:
    match = re.search(r"_(\d+)_data\.npy$", os.path.basename(npy_path))
    if not match:
        raise ValueError(
            "could not infer shard index from input name; expected a name such as *_00000_data.npy"
        )
    return int(match.group(1))


def plot_legend(
    ax: plt.Axes, values: np.ndarray, labels: dict[int, str], colors: dict[int, str]
) -> None:
    handles = legend_handles(np.unique(values), labels, colors)
    ax.axis("off")
    if handles:
        ax.legend(
            handles=handles,
            loc="center left",
            borderaxespad=0,
            fontsize=15,
            frameon=False,
            handletextpad=0.6,
            labelspacing=0.45,
        )


def plot_discrete_track(
    ax: plt.Axes, side_ax: plt.Axes, values: np.ndarray, labels: dict[int, str],
    colors: dict[int, str]
) -> None:
    cmap, norm, _ = discrete_cmap(labels, colors)
    ax.imshow(values, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    plot_legend(side_ax, values, labels, colors)


def check_format(tensor, metadata):
    """Raise ValueError unless the metadata names the indexed-gam-candidate format and the tensor has its layout."""
    found = (metadata.get("tensor_format"), metadata.get("tensor_storage"))
    if found != (TENSOR_FORMAT, TENSOR_STORAGE):
        raise ValueError(
            f"unsupported tensor: the manifest/summary gives tensor_format {found[0]!r} and tensor_storage "
            f"{found[1]!r}; only {TENSOR_FORMAT!r} with {TENSOR_STORAGE!r} is rendered"
        )
    if tensor.ndim != 3 or tensor.shape[0] != CHANNELS or tensor.dtype != np.int8:
        raise ValueError(
            f"unsupported tensor: {TENSOR_FORMAT} is ({CHANNELS}, rows, width) int8; got {tensor.shape} {tensor.dtype}"
        )


def prepare_view(tensor, metadata, show_all_rows=False):
    """Return the displayed rows and the candidate column range.

    Occupied rows are found over all channels: a deletion-only row zero is a read.
    The candidate range comes from the non-zero site-allele cells of channel 2.
    Cells without evidence are zero, so the tensor-derived range may end before
    the nominal one in candidate_columns.
    """
    active = np.flatnonzero(np.any(tensor != 0, axis=(0, 2)))
    count = int(active[-1]+1) if active.size else 0
    if "selected_alignments" in metadata and metadata["selected_alignments"] != count:
        raise ValueError("selected_alignments disagrees with occupied tensor rows")
    view = tensor if show_all_rows else tensor[:, :max(1, count), :]
    marked = np.flatnonzero(np.any(tensor[2] != 0, axis=0))
    region = [int(marked[0]), int(marked[-1]+1)] if marked.size else None
    if "candidate_columns" in metadata:
        supplied = list(metadata["candidate_columns"])
        if region and not (supplied[0] == region[0] and region[1] <= supplied[1]):
            raise ValueError("candidate_columns disagrees with tensor site-allele cells")
        region = supplied
    return view, region


def haplotype_count_code(count, haplotypes):
    """indexed_gam_pipeline_v4 candidates.encode_count: H -> 100, H-1..H-49 -> 99..51, 1..H-50 -> 1..50
    (the count if H <= 100, else by the square root), above H 100 + ceil(log2(count - H + 1)), max 127."""
    count, haplotypes = int(count), int(haplotypes)
    if count == 0:
        return 0
    if count > haplotypes:
        return min(127, 100 + (count - haplotypes).bit_length())
    if haplotypes - count <= 49:
        return 100 - (haplotypes - count)
    low = haplotypes - 50
    # half-up rounding in integers, as encode_count: round(49 * sqrt(r)) = (isqrt(floor(98 ** 2 * r)) + 1) // 2
    return count if low <= 50 else 1 + (math.isqrt(9604 * (count - 1) // (low - 1)) + 1) // 2


def plot_path_count_track(fig, ax, side_ax, values, haplotypes=None):
    """Channel 6: distinct path counts stored as codes relative to H (haplotype_count_code); the colorbar ticks
    show counts when H is known."""
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#ffffff")
    top = max(1, int(values.max()))
    image = ax.imshow(values, cmap=cmap, vmin=0, vmax=top, interpolation="nearest", aspect="auto")
    side_ax.axis("off")
    bar = side_ax.inset_axes((.03, .12, .12, .75))
    colorbar = fig.colorbar(image, cax=bar)
    if haplotypes:
        counts = sorted({c for c in (1, haplotypes - 50, haplotypes - 25, haplotypes - 10, haplotypes) if c >= 1})
        ticks = [(haplotype_count_code(c, haplotypes), str(c)) for c in counts]
        ticks = [(code, label) for code, label in ticks if code <= top]
        if top > 100:  # value k above 100: at most H + 2 ** (k - 100) - 1 paths
            ticks.append((top, f"≤{haplotypes + 2 ** (top - 100) - 1}"))
        colorbar.set_ticks([t for t, _ in ticks])
        colorbar.set_ticklabels([label for _, label in ticks])
        colorbar.ax.tick_params(labelsize=10)
    count_label = "Distinct GBWT\npaths"
    count_label += f"\nH = {haplotypes}: 100 = all,\n51-99 = 1-49 missing" if haplotypes else "\nrelative to H"
    side_ax.text(.27, .25, count_label, fontsize=11)


def visualize_tensor(
    tensor: np.ndarray,
    out_path: str,
    title: str,
    show_all_rows: bool,
    marker_column: Optional[int],
    metadata,
    hide_marker=False,
    panel_order=None,
) -> int:
    """Write one figure from a tensor and its metadata (manifest merged with the summary record); return the
    number of displayed rows."""
    check_format(tensor, metadata)
    configure_style()
    view, region = prepare_view(tensor, metadata, show_all_rows)
    # panel_order: channels top to bottom (default 0, 1, ..., 7); axes stay indexed by channel
    order = list(range(CHANNELS)) if panel_order is None else list(panel_order)
    if sorted(order) != list(range(CHANNELS)):
        raise ValueError(f"panel order {order} is not a permutation of channels 0..{CHANNELS - 1}")
    position = {channel: i for i, channel in enumerate(order)}
    fig = plt.figure(figsize=(17, 19), layout="constrained")
    grid = GridSpec(CHANNELS, 2, figure=fig, width_ratios=(1, .21), hspace=.12)
    axes = [fig.add_subplot(grid[position[i], 0]) for i in range(CHANNELS)]
    legends = [fig.add_subplot(grid[position[i], 1]) for i in range(CHANNELS)]
    plot_discrete_track(axes[0], legends[0], view[0], BASE_LABELS, BASE_COLORS)
    plot_discrete_track(axes[5], legends[5], view[5], BASE_LABELS, BASE_COLORS)
    # The site allele uses the base palette; outside the site and in OTHER rows it is 0 like padding.
    plot_discrete_track(axes[2], legends[2], view[2], BASE_LABELS, BASE_COLORS)
    plot_discrete_track(axes[4], legends[4], view[4], OP_LABELS, OP_COLORS)
    for channel, minimum_max in ((1, 40), (3, 60)):
        # White is missing coverage. Gray BQ cells have no read base/quality;
        # actual BQ=0 remains a valid colored observation, including row zero.
        mask = view[0] == 0 if channel == 1 else view[4] == 0
        values = np.ma.masked_where(mask, view[channel])
        cmap = QUALITY_CMAP.copy()
        cmap.set_bad("#ffffff")
        cmap.set_under("#777777")
        maximum = max(minimum_max, int(view[channel].max()))
        image = axes[channel].imshow(values, cmap=cmap, vmin=0, vmax=maximum,
                                     interpolation="nearest", aspect="auto")
        legends[channel].axis("off")
        bar = legends[channel].inset_axes((.03, .12, .12, .75))
        fig.colorbar(image, cax=bar)
        if channel == 1:
            legends[channel].text(.27, .25, "Gray: no read\nbase / quality", fontsize=11)
    haplotypes = (metadata.get("parameters") or {}).get("haplotypes")
    plot_path_count_track(fig, axes[6], legends[6], np.ma.masked_where(view[4] == 0, view[6]), haplotypes)
    plot_discrete_track(axes[7], legends[7], view[7], STRAND_LABELS, STRAND_COLORS)
    for channel, ax in enumerate(axes):
        ax.set_title(f"{position[channel] + 1}  {PANEL_TITLES[channel]}", loc="left", fontsize=16)
        ax.set_ylabel("Alignment row", fontsize=13)
        ax.set_xlim(-.5, view.shape[2]-.5)
        if region and not hide_marker:
            ax.axvspan(region[0]-.5, region[1]-.5, facecolor="none", edgecolor="#111111", linewidth=1.2)
        if marker_column is not None:
            ax.axvline(marker_column, color="#111111", linestyle="--", linewidth=.8)
        for group in metadata.get("row_groups", []):  # row blocks: A1, A2, ..., REF, OTHER
            if group["start_row"]:
                ax.axhline(group["start_row"] - .5, color="#111111", linewidth=1.1)
            if channel in (0, 2):
                ax.text(-1.2, (group["start_row"] + group["end_row"] - 1) / 2, group["allele"], ha="right",
                        va="center", fontsize=11, fontweight="bold", clip_on=False)
        if position[channel] < CHANNELS-1:
            ax.tick_params(labelbottom=False)
    axes[order[-1]].set_xlabel("Tensor column (candidate-relative context; branches may differ)", fontsize=13)
    caption = TENSOR_FORMAT.removeprefix("indexed-gam-") + " | no dedicated reference row"
    if region:
        caption += f" | candidate columns [{region[0]}, {region[1]})"
    caption += "\n" + " | ".join(
        f"{a['label']} {a['event_type']} {a['ref'] or '-'}>{a['alt'] or '-'} "
        f"AF {a['af']:.3f} ({a['alt_count']}/{a['coverage']})"
        for a in metadata["alleles"])
    caption += (f"\nSite coverage {metadata['site_coverage']} ("
                + ", ".join(f"{k} {v}" for k, v in metadata["site_counts"].items())
                + f") | selected {metadata['selected_alignments']}")
    fig.suptitle(title+"\n"+caption, fontsize=16)
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    fig.savefig(out_path, dpi=150, facecolor="white")
    plt.close(fig)
    return view.shape[1]


def default_summary(npy_path):
    """variant_summary.ndjson beside a task shard (shard_NNNNN_data.npy); <chrom>_variant_summary.ndjson beside a
    merged shard (<chrom>_shard_NNNNN_data.npy of tensor_postprocessing), whose records carry the chromosome's
    shard_index / index_within_shard and shard_file."""
    path = Path(npy_path)
    merged = re.match(r"(.+)_shard_\d+_data\.npy$", path.name)
    if merged and (path.parent / f"{merged.group(1)}_variant_summary.ndjson").exists():
        return path.parent / f"{merged.group(1)}_variant_summary.ndjson"
    return path.parent / "variant_summary.ndjson"


def load_metadata(npy_path, manifest_path=None, summary_path=None, shard_index=None):
    parent = Path(npy_path).parent
    manifest_file = Path(manifest_path) if manifest_path else parent / "manifest.json"
    manifest = json.loads(manifest_file.read_text()) if manifest_file.exists() else {}
    if manifest_path and not manifest_file.exists():
        raise ValueError(f"Manifest does not exist: {manifest_path}")
    summary_file = Path(summary_path) if summary_path else default_summary(npy_path)
    records = {}
    if summary_file.exists():
        if shard_index is None:
            shard_index = infer_shard_index(npy_path)
        with summary_file.open() as stream:
            for line in stream:
                if line.strip():
                    record = json.loads(line)
                    if record.get("shard_index") == shard_index:
                        index = record["index_within_shard"]
                        if index in records:
                            raise ValueError(f"Duplicate summary index {index} in shard {shard_index}")
                        records[index] = record
    elif summary_path:
        raise ValueError(f"Summary does not exist: {summary_path}")
    return manifest, records


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Visualize indexed-gam-candidate NPY tensors (eight int8 channels) as eight-panel PNG figures."
    )
    parser.add_argument("npy_path", help="Input .npy path: (N,C,H,W) shard or (C,H,W) tensor.")
    parser.add_argument(
        "-i", "--sample-index", type=int, default=0, help="Sample index within a shard (default: 0)."
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Output PNG for single-sample mode. Default: output-dir/<basename>_sample_<index>.png.",
    )
    parser.add_argument(
        "--output-dir",
        help="Figure directory. Default: <project>/tensor_figures/<input_basename>/.",
    )
    parser.add_argument(
        "--all-samples",
        action="store_true",
        help="Render every sample in a shard to output-dir. For large shards this can take substantial time and disk.",
    )
    parser.add_argument(
        "--summary-path",
        help="Candidate NDJSON metadata; default: beside input NPY (variant_summary.ndjson; "
             "<chrom>_variant_summary.ndjson for a merged <chrom>_shard_NNNNN_data.npy).",
    )
    parser.add_argument(
        "--max-samples",
        type=int,
        help="Limit rendered figures for --all-samples.",
    )
    parser.add_argument(
        "--show-all-rows",
        action="store_true",
        help="Show all padded read rows instead of cropping below the final populated row.",
    )
    parser.add_argument(
        "--marker-column",
        type=int,
        help="Extra column marker; -1 hides markers. Default: the candidate column range only.",
    )
    parser.add_argument("--manifest-path", help="Format manifest; default: manifest.json beside input")
    parser.add_argument("--shard-index", type=int, help="Metadata shard index for nonstandard filenames")
    parser.add_argument("--title", help="Optional figure title.")
    parser.add_argument("--panel-order", help="Channels top to bottom, comma-separated 0-based "
                        "(e.g. 0,5,6,1,2,3,4,7 puts the graph base second and the path count third); panels are "
                        "numbered by position. Default: channel order.")
    args = parser.parse_args()

    path = os.path.expanduser(args.npy_path)
    if not os.path.isfile(path):
        sys.exit(f"Error: input NPY does not exist: {path}")

    try:
        array = load_npy(path)
    except (ValueError, OSError) as exc:
        sys.exit(f"Error: {exc}")

    basename = os.path.splitext(os.path.basename(path))[0]
    output_dir = os.path.expanduser(
        args.output_dir or os.path.join(DEFAULT_OUTPUT_ROOT, basename)
    )
    if args.all_samples and args.output:
        parser.error("--output cannot be combined with --all-samples; use --output-dir")
    if args.max_samples is not None and not args.all_samples:
        parser.error("--max-samples requires --all-samples")
    if args.max_samples is not None and args.max_samples <= 0:
        parser.error("--max-samples must be greater than zero")

    if args.all_samples:
        if array.ndim != 4:
            parser.error("--all-samples requires a shard with shape (N, C, H, W)")
        if not 0 <= args.sample_index < array.shape[0]:
            parser.error(
                f"--sample-index must be within 0..{array.shape[0] - 1}"
            )
        stop_index = array.shape[0]
        if args.max_samples is not None:
            stop_index = min(stop_index, args.sample_index + args.max_samples)
        sample_indices = list(range(args.sample_index, stop_index))
    else:
        sample_indices = [args.sample_index]

    panel_order = None
    if args.panel_order:
        try:
            panel_order = [int(x) for x in args.panel_order.split(",")]
        except ValueError:
            parser.error("--panel-order must be comma-separated integers")
    try:
        manifest, records = load_metadata(path, args.manifest_path, args.summary_path, args.shard_index)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    total_to_render = len(sample_indices)
    if args.all_samples:
        print(f"Rendering {total_to_render} figures to: {os.path.abspath(output_dir)}")
    rendered = 0
    last_output = ""
    for sample_index in sample_indices:
        try:
            tensor, index = load_single_tensor(array, sample_index)
        except IndexError as exc:
            sys.exit(f"Error: {exc}")
        sample_suffix = f"_sample_{sample_index:05d}" if index is not None else ""
        output = os.path.expanduser(
            args.output or os.path.join(output_dir, f"{basename}{sample_suffix}.png")
        )
        metadata = dict(manifest, **records.get(sample_index, {}))
        try:
            check_format(tensor, metadata)
        except ValueError as exc:
            sys.exit(f"Error: {exc}")
        if sample_index not in records:
            sys.exit(f"Error: no summary record for sample {sample_index} of this shard; see --summary-path")
        figure_title = args.title or metadata.get("candidate_id") or f"{basename} / sample {sample_index:05d}"
        marker_column = args.marker_column
        marker_column = None if marker_column is not None and marker_column < 0 else marker_column
        if marker_column is not None and marker_column >= tensor.shape[2]:
            sys.exit(
                f"Error: marker column {marker_column} is outside width 0..{tensor.shape[2] - 1}"
            )

        try:
            displayed_rows = visualize_tensor(
                tensor, output, figure_title, args.show_all_rows, marker_column,
                metadata=metadata, hide_marker=args.marker_column == -1, panel_order=panel_order,
            )
        except ValueError as exc:
            sys.exit(f"Error: {exc}")
        rendered += 1
        last_output = os.path.abspath(output)
        if not args.all_samples:
            print(f"Displayed rows: {displayed_rows}/{tensor.shape[1]}")
        elif rendered == 1 or rendered % 100 == 0 or rendered == total_to_render:
            print(f"Rendered {rendered}/{total_to_render}")

    print(f"Input shape: {array.shape}; dtype: {array.dtype}")
    print("Quality color scales use observed maxima (at least BQ 40 / MAPQ 60).")
    print(f"Rendered figures: {rendered}")
    if args.all_samples:
        print(f"Saved in: {os.path.abspath(output_dir)}")
    else:
        print(f"Saved: {last_output}")


if __name__ == "__main__":
    main()
