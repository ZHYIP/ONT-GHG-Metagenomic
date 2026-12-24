"""scripts/build_curated_db.sh on a made-up database (docs/database_release.md)."""
import gzip
import hashlib
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
pytestmark = pytest.mark.skipif(not shutil.which("zip"), reason="needs zip to make the split archive")

NMAP = "a1\tnirK\na2\tnirS\na3\tnirK\na4\tnosZ\nboth\tamoA_A\n"
MMAP = "both\tpmoA\nm1\tmcrA\n"
RELABEL = ("# comment\nid\taction\treason\na1\tnon_target\tx\na2\tdrop\tx\na3\tmin_aa:776\tx\n"
           "decoy\tnirS\tx\nm1\tmcrA\tx\nfused\tnirK;min_aa:578\tx\n")


def build(tmp_path, **change):
    """Lay out made-up downloads with their checksums, run the script, return (process, out folder)."""
    src, out = tmp_path / "src", tmp_path / "out"
    src.mkdir()
    rng = random.Random(1)
    nfaa = b">a1\nMKV\n>decoy\nMAA\n"
    mfaa = "".join(f">m{i}\n{''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY', k=400))}\n" for i in range(700)).encode()
    (src / "NCyc_100.faa.gz").write_bytes(gzip.compress(nfaa))
    (src / "NCyc_id2gene.map").write_text(NMAP)
    (src / "MCycDB_id2gene.map").write_text(MMAP)
    (tmp_path / "MCycDB_2021.faa").write_bytes(mfaa)
    subprocess.run(["zip", "-q", "-s", "64k", src / "MCycDB_2021.zip", "MCycDB_2021.faa"], cwd=tmp_path, check=True)
    assert (src / "MCycDB_2021.z02").exists()              # really a split archive, like the original
    sums = {f.name: f.read_bytes() for f in src.iterdir()}
    sums |= {"NCyc_MCyc_combined.faa": nfaa + mfaa, "NCyc_MCyc_id2gene.map": (NMAP + MMAP).encode()}
    (tmp_path / "sums").write_text("".join(f"{hashlib.md5(b).hexdigest()}  {n}\n" for n, b in sums.items()))
    (tmp_path / "relabel.tsv").write_text(RELABEL)
    for name, text in change.items():
        (src / name.replace("__", ".")).write_text(text)
    env = os.environ | {"SUMS": str(tmp_path / "sums"), "RELABEL": str(tmp_path / "relabel.tsv")}
    r = subprocess.run([ROOT / "scripts" / "build_curated_db.sh", out, src], env=env, capture_output=True, text=True)
    return r, out, nfaa + mfaa


def test_joined_fasta_and_corrected_labels(tmp_path):
    r, out, faa = build(tmp_path)
    assert r.returncode == 0, r.stderr
    assert (out / "NCyc_MCyc_combined.faa").read_bytes() == faa
    assert (out / "NCyc_MCyc_id2gene.map").read_text() == NMAP + MMAP
    # a1 is no target any more, a2 is marked, a3 needs 776 aa, 'both' keeps the second map's label, the decoy is now nirS,
    # 'fused' had no label and gets nirK and its rule
    assert (out / "NCyc_MCyc_id2gene.curated.map").read_text() == (
        "a2\tnirS\tdrop\na3\tnirK\tmin_aa:776\na4\tnosZ\t\nboth\tpmoA\t\nm1\tmcrA\t\ndecoy\tnirS\t\n"
        "fused\tnirK\tmin_aa:578\n")
    assert sorted(f.name for f in out.iterdir()) == [
        "NCyc_MCyc_combined.faa", "NCyc_MCyc_id2gene.curated.map", "NCyc_MCyc_id2gene.map"]


def test_same_labels_as_the_pipeline(tmp_path):
    from ghg_read_counts import curate, load_id2gene, load_table
    r, out, _ = build(tmp_path)
    assert r.returncode == 0, r.stderr
    labels, dropped, min_aa = curate(load_id2gene(out / "NCyc_MCyc_id2gene.map"),
                                     load_table(tmp_path / "relabel.tsv", "id", "action"))
    rows = [x.split("\t") for x in (out / "NCyc_MCyc_id2gene.curated.map").read_text().splitlines()]
    assert {i: g for i, g, _ in rows} == labels
    assert {i for i, _, rule in rows if rule == "drop"} == dropped
    assert {i: int(rule.split(":")[1]) for i, _, rule in rows if rule.startswith("min_aa")} == min_aa


def test_a_changed_download_stops_the_build(tmp_path):
    r, out, _ = build(tmp_path, NCyc_id2gene__map=NMAP + "x\tnirK\n")
    assert r.returncode == 1 and "NCyc_id2gene.map: md5" in r.stderr and not list(out.iterdir())


def test_checksum_list_covers_the_files_the_script_fetches():
    names = [x.split()[1] for x in (ROOT / "assets" / "ghg_db_sources.md5").read_text().splitlines()]
    assert names == ["NCyc_100.faa.gz", "NCyc_id2gene.map", "MCycDB_id2gene.map", "MCycDB_2021.z01", "MCycDB_2021.z02",
                     "MCycDB_2021.z03", "MCycDB_2021.z04", "MCycDB_2021.zip", "NCyc_MCyc_combined.faa",
                     "NCyc_MCyc_id2gene.map"]


def test_release_page_lists_files_that_exist_and_versions_agree():
    page = (ROOT / "docs" / "database_release.md").read_text()
    listed = page.split("git archive")[1].split("```")[0].replace("\\\n", " ").split(" HEAD ")[1].split()
    assert len(listed) == 7 and all((ROOT / f).is_file() for f in listed)
    import re
    import yaml
    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text())
    manifest = re.search(r"^\s+version\s+= '([^']+)'", (ROOT / "nextflow.config").read_text(), re.M).group(1)
    assert str(cff["version"]) == manifest and cff["abstract"].startswith("A Nextflow")
