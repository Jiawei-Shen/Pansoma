"""Cut the data of the Pansoma minimal example from genome-wide inputs (how example/data was made).

The example is one window of one sample (by default HG008-T Illumina, GRCh38 chr1:242,500,000-243,000,000 on the HPRC
v2.1 d46 graph). Steps:
  gam       every record of the genome sorted GAM that visits a graph node of the window's node-ID range (+2 kb
            flanks), written as an unsorted GAM; `vg gamsort -i` then makes the example's sorted GAM + GAI
  graph     graph-index SQLite of the nodes those records visit plus the whole node-ID range (same schema and metadata)
  refpath   GRCh38 reference-path directory cut to those node IDs (node-ID arrays end at the largest one; values
            outside the kept IDs are 'no such node'); the reference-walk arrays cut to the window
  chrindex  the graph's chromosome block table (copied whole)
  fasta     the window's chromosome of the GRCh38 FASTA with every base outside the window (+-100 kb) set to N,
            bgzipped + faidx
  vcfs      the four PoN VCFs and the somatic truth VCF / BED cut to the window (+-100 kb), bgzip + tabix
  ckpt      the SNV and INDEL checkpoints for release (pansoma_net_v2.export: no optimizer / scheduler state;
            NAME=PATH,RULE[,RECALL] also records the PASS rule, e.g. INDEL=best.pth,postpon-recall,0.8)

    python example/make_example.py OUT STEP [STEP ...] --gam SAMPLE.sorted.gam --graph-index GRAPH.graph_index.sqlite \\
        --reference-path GRAPH.grch38_path --chr-index GRAPH.chr_node_ranges.tsv --fasta GRCh38.fasta \\
        --pon GNOMAD DBSNP 1000G COLORSDB --truth-vcf SOMATIC.vcf.gz --truth-bed SOMATIC.bed \\
        --checkpoint SNV=snv/best.pth INDEL=indel/best.pth [--vg vg]

Steps read only the options they need; `graph` and `refpath` need the output of `gam` in OUT/work. The data go to
OUT/data. Run from the repository root.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys

import numpy as np
import pysam

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from indexed_gam_pipeline_v4.gam_reader import IndexedGam, decode  # noqa: E402
from indexed_gam_pipeline_v4.tensor_postprocessing.reference_path import ARRAYS, PATH_ARRAYS, ReferencePath  # noqa: E402

FLANK_READS = 2_000     # reads of every node starting within the window +- this
FLANK_KEEP = 100_000    # FASTA bases and PoN / truth records kept around the window


def mb(value):
    return f"{value / 1e6:g}"


class Cut:
    def __init__(self, args):
        self.a, self.out = args, Path(args.out)
        self.chrom, self.window = args.chrom, (args.start, args.end)
        self.reads = (args.start - FLANK_READS, args.end + FLANK_READS)
        self.keep = (args.start - FLANK_KEEP, args.end + FLANK_KEEP)
        self.region = f"{self.chrom}_{mb(self.window[0])}-{mb(self.window[1])}Mb"   # chr1_242.5-243Mb
        self.kept = f"{self.chrom}_{mb(self.keep[0])}-{mb(self.keep[1])}Mb"        # chr1_242.4-243.1Mb
        self.name = f"{args.sample}.{self.region}"

    def need(self, *names):
        missing = [f"--{n.replace('_', '-')}" for n in names if getattr(self.a, n) in (None, [])]
        if missing:
            raise SystemExit(f"this step needs {' '.join(missing)}")

    def graph_name(self):
        """<graph> of <graph>.graph_index.sqlite."""
        return Path(self.a.graph_index).name.removesuffix(".graph_index.sqlite")

    def node_range(self):
        path = ReferencePath(self.a.reference_path)
        part = path.contig_slice(self.chrom)
        nodes, starts = np.asarray(path.path_nodes[part]), np.asarray(path.path_starts[part])
        keep = (starts >= self.reads[0]) & (starts < self.reads[1])
        return int(nodes[keep].min()), int(nodes[keep].max())

    def kept_nodes(self):
        lo, hi = json.loads((self.out / "work" / "gam_slice.json").read_text())["node_range"]
        visited = {int(x) for x in (self.out / "work" / "visited_nodes.txt").read_text().split()}
        return sorted(visited | set(range(lo, hi + 1)))

    def step_gam(self):
        self.need("gam", "reference_path")
        lo, hi = self.node_range()
        reader = IndexedGam(self.a.gam, cache_bytes=1 << 30)
        raws, groups, counts, metrics = [], [], defaultdict(int), {}
        reader._collect(range(lo, hi + 1), metrics, raws, groups, counts)
        visited = set()
        for raw in raws:
            visited.update(m.position.node_id for m in decode(raw).path.mapping)
        unsorted = self.out / "work" / f"{self.name}.unsorted.gam"
        unsorted.parent.mkdir(parents=True, exist_ok=True)
        with pysam.BGZFile(str(unsorted), "wb") as stream:  # vg's framing: groups of <= 1000 records, tag "GAM"
            for i in range(0, len(raws), 1000):
                chunk = raws[i:i + 1000]
                stream.write(varint(len(chunk) + 1) + varint(3) + b"GAM" + b"".join(varint(len(r)) + r for r in chunk))
                stream.flush()
        (self.out / "work" / "visited_nodes.txt").write_text("\n".join(map(str, sorted(visited))) + "\n")
        gam_dir = self.out / "data" / "gam"
        gam_dir.mkdir(parents=True, exist_ok=True)
        sorted_gam = gam_dir / f"{self.name}.sorted.gam"
        with open(sorted_gam, "wb") as stream:
            subprocess.run([self.a.vg, "gamsort", "-t", "4", "-i", str(sorted_gam) + ".gai", str(unsorted)],
                           stdout=stream, check=True)
        stats = {label: subprocess.run([self.a.vg, "stats", "-a", str(path)], capture_output=True, text=True,
                                       check=True).stdout for label, path in (("unsorted", unsorted), ("sorted", sorted_gam))}
        info = dict(source_gam=str(self.a.gam), node_range=[lo, hi], window=dict(chrom=self.chrom, reads=self.reads),
                    records=len(raws), visited_nodes=len(visited), min_visited=min(visited), max_visited=max(visited),
                    vg=subprocess.run([self.a.vg, "version"], capture_output=True, text=True).stdout.splitlines()[0],
                    vg_stats=stats, fetch_metrics=metrics)
        (self.out / "work" / "gam_slice.json").write_text(json.dumps(info, indent=2) + "\n")
        print(json.dumps({k: v for k, v in info.items() if k != "vg_stats"}, indent=2))
        print(stats["sorted"])

    def step_graph(self):
        self.need("graph_index")
        nodes = self.kept_nodes()
        target = self.out / "data" / "graph" / f"{self.graph_name()}.{self.region}.graph_index.sqlite"
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            target.unlink()
        src = sqlite3.connect(Path(self.a.graph_index).resolve().as_uri() + "?mode=ro", uri=True)
        (meta,), = src.execute("SELECT value FROM graph_metadata").fetchall()
        meta = json.loads(meta)
        rows = []
        for i in range(0, len(nodes), 900):
            chunk = nodes[i:i + 900]
            rows += src.execute("SELECT node_id, seq, distinct_path_count FROM nodes WHERE node_id IN (" +
                                ",".join("?" * len(chunk)) + ")", chunk).fetchall()
        src.close()
        meta["example_slice"] = dict(source=Path(self.a.graph_index).name, nodes_in_source=meta.get("nodes"),
                                     nodes=len(rows), min_node=nodes[0], max_node=nodes[-1],
                                     note="nodes visited by the example GAM's records plus its node-ID range")
        with sqlite3.connect(target) as db:
            db.execute("CREATE TABLE graph_metadata(value TEXT)")
            db.execute("INSERT INTO graph_metadata VALUES(?)", (json.dumps(meta),))
            db.execute("CREATE TABLE nodes(node_id INTEGER PRIMARY KEY, seq TEXT, distinct_path_count INTEGER)")
            db.executemany("INSERT INTO nodes VALUES(?,?,?)", rows)
        print(f"graph index slice: {len(rows)} of {len(nodes)} wanted nodes, {target.stat().st_size} bytes")
        if len(rows) != len(nodes):  # IDs absent from the (frequency-filtered) graph
            print(f"  {len(nodes) - len(rows)} node IDs of the range are not in the graph")

    def step_refpath(self):
        self.need("reference_path", "graph_index")
        nodes = np.asarray(self.kept_nodes(), dtype=np.int64)
        source_dir = Path(self.a.reference_path)
        path = ReferencePath(source_dir)
        target = self.out / "data" / "graph" / f"{self.graph_name()}.{self.region}.grch38_path"
        target.mkdir(parents=True, exist_ok=True)
        size = int(nodes.max()) + 1
        fill = dict(lengths=0, chrom=-1, start0=0, reverse=False, visits=0)
        for name in ARRAYS:
            source = getattr(path, name)
            values = np.full(size, fill[name], dtype=source.dtype)
            values[nodes] = np.asarray(source[nodes])
            np.save(target / f"{name}.npy", values)
        part = path.contig_slice(self.chrom)
        starts = np.asarray(path.path_starts[part])
        keep = np.flatnonzero((starts >= self.reads[0]) & (starts < self.reads[1]))
        first, last = int(keep[0]), int(keep[-1]) + 1
        for name in PATH_ARRAYS:
            np.save(target / f"{name}.npy", np.asarray(getattr(path, name)[part][first:last]))
        meta = json.loads((source_dir / "meta.json").read_text())
        index = next(k for k, c in enumerate(meta["contigs"]) if c["name"] == self.chrom)
        sub = np.asarray(path.path_nodes[part][first:last])
        contig = dict(meta["contigs"][index], offset=0, nodes=int(last - first), min_node=int(sub.min()),
                      max_node=int(sub.max()))
        # chrom.npy indexes meta["contigs"]: the kept contig must stay at its index, here 0
        if index != 0:
            raise SystemExit(f"{self.chrom} is contig {index} of the reference path: only its first contig can be cut")
        meta.update(contigs=[contig], max_node=size - 1,
                    example_slice=dict(source=source_dir.name, node_ids=[int(nodes.min()), int(nodes.max())],
                                       kept_node_ids=int(len(nodes)),
                                       walk=dict(contig=self.chrom, start=self.reads[0], end=self.reads[1]),
                                       note="node-ID arrays end at max_node; IDs not kept read as 'no such node'; "
                                            "path arrays hold the GRCh38 walk inside the window only"))
        (target / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        with open(source_dir / "walks.ndjson") as src, open(target / "walks.ndjson", "w") as dst:
            wanted = json.dumps(self.chrom)
            for line in src:
                if wanted not in line:  # a graph has hundreds of millions of walk records
                    continue
                w = json.loads(line)
                if w["sample"] == meta["reference_sample"] and w["contig"] == self.chrom:
                    dst.write(line)
        print(f"reference path slice: {size} node-ID entries, {last - first} walk entries")

    def step_chrindex(self):
        self.need("chr_index")
        target = self.out / "data" / "graph"
        target.mkdir(parents=True, exist_ok=True)
        source = Path(self.a.chr_index)
        for src in (source, source.with_suffix(".json")):  # .tsv and its metadata (tsv_sha256)
            shutil.copy2(src, target / src.name)
        print("chr index copied")

    def step_fasta(self):
        self.need("fasta")
        target = self.out / "data" / "reference" / f"GRCh38_no_alt.{self.chrom}_masked_outside_{self.kept[len(self.chrom) + 1:]}.fa"
        target.parent.mkdir(parents=True, exist_ok=True)
        with pysam.FastaFile(str(self.a.fasta)) as fa:
            seq = fa.fetch(self.chrom)
        masked = "N" * self.keep[0] + seq[self.keep[0]:self.keep[1]] + "N" * (len(seq) - self.keep[1])
        assert len(masked) == len(seq)
        with open(target, "w") as stream:
            stream.write(f">{self.chrom}\n")
            for i in range(0, len(masked), 60):
                stream.write(masked[i:i + 60] + "\n")
        pysam.tabix_compress(str(target), str(target) + ".gz", force=True)
        target.unlink()
        pysam.faidx(str(target) + ".gz")
        print(f"FASTA: {target}.gz {Path(str(target) + '.gz').stat().st_size} bytes")

    def cut_vcf(self, source, target):
        with pysam.TabixFile(str(source)) as tbx, open(target, "w") as stream:
            for line in tbx.header:
                stream.write(line + "\n")
            n = 0
            contig = self.chrom if self.chrom in tbx.contigs else self.chrom.removeprefix("chr")
            for line in tbx.fetch(contig, *self.keep):
                stream.write(line + "\n")
                n += 1
        pysam.tabix_index(str(target), preset="vcf", force=True)
        return n

    def step_vcfs(self):
        self.need("pon", "truth_vcf", "truth_bed")
        pon = self.out / "data" / "pon"
        pon.mkdir(parents=True, exist_ok=True)
        for source in map(Path, self.a.pon):
            n = self.cut_vcf(source, pon / f"{source.name.removesuffix('.vcf.gz')}.{self.kept}.vcf")
            print(f"PoN {source.name}: {n} records")
        truth = self.out / "data" / "truth"
        truth.mkdir(parents=True, exist_ok=True)
        source = Path(self.a.truth_vcf)
        n = self.cut_vcf(source, truth / f"{source.name.removesuffix('.vcf.gz')}.{self.kept}.vcf")
        print(f"truth: {n} records")
        bed = truth / f"{Path(self.a.truth_bed).name.removesuffix('.bed')}.{self.region}.bed"
        rows = []
        for line in Path(self.a.truth_bed).read_text().splitlines():
            c, s, e = line.split("\t")[:3]
            s, e = int(s), int(e)
            if c == self.chrom and e > self.window[0] and s < self.window[1]:
                rows.append(f"{c}\t{max(s, self.window[0])}\t{min(e, self.window[1])}")
        bed.write_text("\n".join(rows) + "\n")
        print(f"benchmark BED: {len(rows)} intervals, {sum(int(r.split()[2]) - int(r.split()[1]) for r in rows)} bp")

    def step_ckpt(self):
        self.need("checkpoint")
        for item in self.a.checkpoint:
            name, _, src = item.partition("=")
            src, *rule = src.split(",")
            command = [sys.executable, "-m", "pansoma_net_v2.export", "--checkpoint", str(Path(src).resolve()),
                       "--output", str((self.out / "data" / "models" / f"{name}.pth").resolve())]
            if rule:
                command += ["--call-rule", rule[0]] + (["--call-recall", rule[1]] if len(rule) > 1 else [])
            subprocess.run(command, check=True, cwd=REPO / "machine_learning")


def varint(value):
    out = bytearray()
    while value > 127:
        out.append((value & 127) | 128)
        value >>= 7
    out.append(value)
    return bytes(out)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


STEPS = ("gam", "graph", "refpath", "chrindex", "fasta", "vcfs", "ckpt")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out", help="output directory (data/ and work/ inside)")
    p.add_argument("steps", nargs="+", choices=STEPS)
    p.add_argument("--sample", default="HG008T_Illumina", help="name of the example's files")
    p.add_argument("--chrom", default="chr1")
    p.add_argument("--start", type=int, default=242_500_000, help="window start (0-based)")
    p.add_argument("--end", type=int, default=243_000_000, help="window end")
    p.add_argument("--gam", help="the genome sorted GAM (with .gai)")
    p.add_argument("--graph-index", help="<graph>.graph_index.sqlite")
    p.add_argument("--reference-path", help="<graph>.grch38_path directory")
    p.add_argument("--chr-index", help="<graph>.chr_node_ranges.tsv (its .json beside it)")
    p.add_argument("--fasta", help="GRCh38 FASTA with .fai")
    p.add_argument("--pon", nargs=4, metavar=("GNOMAD", "DBSNP", "1000G", "COLORSDB"), help="the four PoN VCFs")
    p.add_argument("--truth-vcf", help="somatic truth VCF (bgzip + tabix)")
    p.add_argument("--truth-bed", help="somatic benchmark BED")
    p.add_argument("--checkpoint", nargs="+", metavar="NAME=PATH[,RULE[,RECALL]]", default=[],
                   help="checkpoints to export as data/models/NAME.pth")
    p.add_argument("--vg", default="vg")
    args = p.parse_args()
    cut = Cut(args)
    for step in args.steps:
        print(f"== {step}", flush=True)
        getattr(cut, f"step_{step}")()


if __name__ == "__main__":
    main()
