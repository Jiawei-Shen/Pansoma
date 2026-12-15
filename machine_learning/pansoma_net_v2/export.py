"""A training checkpoint -> a checkpoint for release: the model, its statistics, thresholds and records, without the
optimizer and scheduler state (about a third of the size).

    cd machine_learning
    python -m pansoma_net_v2.export --checkpoint <run>/best.pth --output model.pth \
        [--call-rule postpon-recall --call-recall 0.8 | --call-rule postpon | --call-rule recall]

predict, graph_vcf and summary read the result like the checkpoint itself; train --resume needs the full checkpoint.
--call-rule records the PASS rule graph_vcf applies by default (train records it at training time: call_rule,
call_recall); it is refused when the checkpoint's validation report lacks the threshold of that rule. The result
keeps a `release` record: the source file's name and sha256, the keys left out and the rule set here.
"""
import argparse
import hashlib
from pathlib import Path

import torch

from .graph_vcf import call_rule_of
from .metrics import RECALLS

DROPPED = ("optimizer_state_dict", "scheduler_state_dict")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def export(source, output, call_rule=None, call_recall=None):
    checkpoint = torch.load(source, map_location="cpu", weights_only=False)
    if checkpoint.get("format") != "pansoma_net_v2":
        raise SystemExit(f"{source} is not a pansoma_net_v2 checkpoint")
    dropped = [k for k in DROPPED if k in checkpoint]
    for k in dropped:
        del checkpoint[k]
    val = checkpoint.get("val") or {}
    if call_rule is not None:
        if call_rule == "postpon-recall":
            if call_recall is None:
                raise SystemExit("--call-rule postpon-recall needs --call-recall")
            at = (val.get("somatic_at_recall_postpon_callable") or {}).get(f"{call_recall:g}") or {}
            if at.get("threshold") is None:
                raise SystemExit(f"{source}: no post-PoN validation threshold at recall {call_recall:g} of the callable "
                                 f"positives (train --site-features records it)")
        elif call_rule == "postpon":
            if val.get("somatic_threshold_postpon") is None:
                raise SystemExit(f"{source}: no post-PoN validation threshold (train --site-features records it)")
            call_recall = None
        else:
            call_recall = None
        checkpoint["call_rule"], checkpoint["call_recall"] = call_rule, call_recall
    checkpoint["release"] = dict(source=f"{Path(source).resolve().parent.name}/{Path(source).name}",
                                 source_sha256=sha256(source), dropped=dropped,
                                 call_rule_set=call_rule is not None)
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    torch.save(checkpoint, output)
    rule, recall = call_rule_of(checkpoint)
    print(f"{output}: {output.stat().st_size / 1e6:.1f} MB (epoch {checkpoint['epoch']}; left out {dropped}); "
          f"call rule {rule}" + (f" at recall {recall:g}" if recall is not None else ""), flush=True)
    return checkpoint


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--checkpoint", required=True, help="a training checkpoint (best.pth)")
    p.add_argument("--output", required=True)
    p.add_argument("--call-rule", choices=["postpon-recall", "postpon", "recall"],
                   help="record this PASS rule (default: keep the checkpoint's)")
    p.add_argument("--call-recall", type=float, choices=RECALLS, help="the recall of --call-rule postpon-recall")
    args = p.parse_args(argv)
    export(args.checkpoint, args.output, args.call_rule, args.call_recall)


if __name__ == "__main__":
    main()
