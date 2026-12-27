#!/usr/bin/env python3
"""
profiler_calls.py <sample> <hits of diamond blastx -k 1 -e 1e-4, in the pipeline's 11 columns> <id2gene.map> <aliases.tsv> <out.tsv.gz>

The counting rule of SCycDB_FunctionProfiler.PL: each read is one count of the label of its one hit, nothing if that entry has no label. Written in the columns of
ghg_reads_calls.tsv.gz, so that the same scoring runs on it. The random subsampling to equal depth is left out: it adds noise only.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "bin"), str(ROOT / "validation" / "scripts")]
from benchmark_read_level import best_hit_calls        # noqa: E402
from ghg_read_counts import COLS, load_id2gene, load_table        # noqa: E402

sample, hits, id2gene, aliases, out = sys.argv[1:]
with open(hits) as fh:
    if len(fh.readline().split("\t")) != len(COLS):
        sys.exit(f"{hits}: expected the columns {' '.join(COLS)}")
calls = best_hit_calls([hits], load_id2gene(id2gene), load_table(aliases, "from", "to"), lambda _: sample)
calls.columns = ["sample", "read_id", "gene"]
calls.assign(qstart="", qend="", sseqid="", pident="", bitscore="", counted="1", note="").to_csv(out, sep="\t", index=False)
print(f"{len(calls)} calls")
