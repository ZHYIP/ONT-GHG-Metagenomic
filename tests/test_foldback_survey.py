"""Tests of validation/foldback_survey/: the definition, the statistics, the streaming and the choice of runs.

Every read is made up here, so its structure is known. Run: pytest -q tests/test_foldback_survey.py
"""
import gzip
import random
import subprocess
import sys
import zlib
from pathlib import Path

import pandas as pd
import pytest

pytest.importorskip("mappy")
SURVEY = Path(__file__).resolve().parents[1] / "validation" / "foldback_survey"
sys.path.insert(0, str(SURVEY))
import check_turns as ct  # noqa: E402
import select_runs as sel  # noqa: E402
import survey_foldback as sf  # noqa: E402


def dna(n, seed):
    return "".join(random.Random(seed).choices("ACGT", k=n))


def factory(ref):
    import mappy
    return mappy.Aligner(seq=ref, preset="map-ont", extra_flags=sf.FOR_ONLY)


def record(name, seq, q="5"):                     # "5" is Q20
    return f"@{name}\n{seq}\n+\n{q * len(seq)}\n".encode()


ARM = dna(3000, 1)
FOLD = ARM + sf.rc(ARM[-1000:])                   # there 3000, back 1000: stretch 2001-4000, turn at 3000
PLAIN = dna(4000, 2)


# ---------------------------------------------------------------- definition

def test_a_read_there_and_back_is_a_foldback():
    assert sf.classify(FOLD, factory) == ("foldback", 2001, 4000, "end")
    # The other strand of the same molecule, and a complete return
    assert sf.classify(sf.rc(FOLD), factory) == ("foldback", 1, 2000, "start")
    assert sf.classify(ARM + sf.rc(ARM), factory) == ("foldback", 1, 6000, "both")


def test_reads_that_are_not_foldbacks():
    assert sf.classify(PLAIN, factory) is None
    # Two inverted copies of 800 bp with 600 bp of other sequence between them: two places in the genome
    copy = dna(800, 3)
    assert sf.classify(dna(1500, 4) + copy + dna(600, 5) + sf.rc(copy) + dna(1500, 6), factory) is None
    # A natural palindrome inside the read: arms of 1000 bp are "internal", arms of 250 bp are "short"
    big, small = dna(1000, 7), dna(250, 8)
    assert sf.classify(dna(2000, 9) + big + sf.rc(big) + dna(2000, 10), factory) == ("internal", 2001, 4000, "none")
    cls, a, b, _ = sf.classify(dna(2000, 9) + small + sf.rc(small) + dna(2000, 10), factory)
    assert (cls, a, b) == ("short", 2001, 2500)
    # The unit is its own reverse complement, so the repeat mirrors itself everywhere
    rng = random.Random(15)
    noisy = "".join(rng.choice("ACGT") if rng.random() < 0.05 else x for x in "ACGT" * 1000)
    assert sf.classify(noisy, factory)[0] == "repeat"
    # Returned half of 400 bp on a read of 12 kb: 800 / 12000 < 10%
    long = dna(11600, 11)
    assert sf.classify(long + sf.rc(long[-400:]), factory)[0] == "small"


def test_natural_palindromes_cut_by_the_read_end():
    # L 10000, arms 1000. Internal: 10000 - 2 x 1000 - 2 x 200 = 7600 places. Cut, with >= 1000 bp (10%) of mirrored
    # stretch left: 2 x (1000 + 200 - 500) = 1400 places.
    assert sf.anchored_per_internal(10_000, 2000) == pytest.approx(1400 / 7600)
    assert sf.anchored_per_internal(10_000, 900) == 0         # never reaches 10% of the read
    assert sf.anchored_per_internal(3000, 2200) == 0          # 400 of 3000 places are internal: says too little


def test_same_turn_in_several_reads():
    g = dna(400, 12)
    # reads 1 and 2 turn 20 bp apart (read 2 on the other strand), read 3 elsewhere
    assert sf.same_turn([g[0:200], sf.rc(g[20:220]), dna(200, 13)]) == [1, 1, 0]


# ---------------------------------------------------------------- statistics

def test_intervals_and_overcount():
    assert sf.wilson(10, 100) == pytest.approx((0.05523, 0.17437), abs=1e-5)
    assert sf.wilson(0, 100) == pytest.approx((0, 3.841459 / 103.841459), abs=1e-7)       # z2 / (n + z2)
    # one read of 4000 with 1000 returned among 10 kb
    share, lo, hi = sf.base_share([1000, 0, 0, 0], [4000, 2000, 2000, 2000])
    assert share == 0.1 and 0 <= lo < 0.1 < hi
    assert sf.base_share([0] * 100, [1000] * 100) == pytest.approx((0, 0, 0.0369935 / 2), abs=1e-6)
    # A gene of 100 bp is counted where >= 50 bp of it are read: l + 1 start positions on a stretch of l bases.
    # Molecule of 7000 bases, 3000 of them read again: 7001 positions once, 3001 of them twice.
    def places(length, gene=100):
        return sum(min(s + gene, length) - max(s, 0) >= gene / 2 for s in range(-gene, length))
    assert (places(7000), places(3000)) == (7001, 3001)
    assert sf.overcount(3000 / 10_000) == pytest.approx(3 / 7) == pytest.approx(places(3000) / places(7000), abs=2e-4)


# ---------------------------------------------------------------- streaming

def test_truncated_gzip_ends_at_the_last_complete_record():
    recs = [record(f"r{i}", dna(500, 20 + i)) for i in range(4)]
    z, parts = zlib.compressobj(6, zlib.DEFLATED, 31), []
    for r in recs:                                # flushed after each record, so the cut is at a known place
        parts.append(z.compress(r) + z.flush(zlib.Z_SYNC_FLUSH))
    cut = b"".join(parts[:3])[:-40]               # the third record loses its last bytes
    stats = {}
    got = list(sf.fastq_records([cut[i:i + 97] for i in range(0, len(cut), 97)], stats))
    assert [g[0] for g in got] == ["r0", "r1"] and got[1][1] == dna(500, 21)
    assert stats == {"compressed": len(cut), "end": "cut"}
    # Two gzip members in one file, as from `cat a.gz b.gz`
    stats = {}
    both = gzip.compress(recs[0] + recs[1]) + gzip.compress(recs[2])
    assert [g[0] for g in sf.fastq_records([both], stats)] == ["r0", "r1", "r2"] and stats["end"] == "complete"
    with pytest.raises(ValueError):
        list(sf.fastq_records([gzip.compress(b">r0\nACGT\n>r1\nACGT\n")], {}))


def test_download_goes_on_from_the_last_byte(monkeypatch):
    data, asked = bytes(range(200)), []

    class Answer:
        status = 206

        def __init__(self, first, last):
            self.headers = {"Content-Range": f"bytes {first}-{last}/200"}
            self.parts = [data[first:last + 1][:60], b""]          # the connection drops after 60 bytes

        def read(self, _):
            return self.parts.pop(0)

        def __enter__(self):
            return self

        def __exit__(self, *_):
            return False

    def urlopen(req, timeout):
        first, last = map(int, req.get_header("Range")[6:].split("-"))
        asked.append(first)
        return Answer(first, last)
    monkeypatch.setattr(sf.urllib.request, "urlopen", urlopen)
    assert b"".join(sf.blocks("https://x/y.fastq.gz", 150, wait=0)) == data[:150]
    assert asked == [0, 60, 120]


def test_survey_of_one_file(tmp_path):
    adapter, arm = sf.ADAPTER, dna(3000, 14)
    recs = [record("a", FOLD), record("b", PLAIN), record("c", dna(999, 30)), record("d", adapter + dna(1976, 31)),
            record("e", arm + adapter + sf.rc(arm), "+")]            # "+" is Q10; an adapter lies at the turn
    f = tmp_path / "x.fastq.gz"
    f.write_bytes(gzip.compress(b"".join(recs)))
    row, found = sf.survey("X", str(f))
    # tested: a 4000, b 4000, d 2000, e 6024. Returned: a 1000, e 3012
    want = {"reads_seen": 5, "reads_tested": 4, "bases_tested": 16_024, "foldback_reads": 2, "foldback_share": 0.5,
            "min_len_seen": 999, "median_len": 4000, "median_q": 20, "adapter_share": 0.25, "turn_adapter_reads": 1,
            "turn_middle": 1, "same_turn_reads": 0, "natural_expected": 0, "stopped": "end of file", "header": "a"}
    assert {k: row[k] for k in want} == pytest.approx(want)
    assert row["returned_share"] == pytest.approx(4012 / 16_024)
    assert row["overcount"] == pytest.approx(4012 / 12_012)
    assert [(x[1], x[4], x[7], x[9], x[11]) for x in found] == [("a", "foldback", 1000, 0.75, 0),
                                                              ("e", "foldback", 3012, 0.5, 1)]
    row, _ = sf.survey("X", str(f), reads=2)
    assert (row["reads_tested"], row["foldback_reads"], row["stopped"]) == (2, 1, "reads")


def test_command_resumes_and_keeps_no_reads(tmp_path):
    f = tmp_path / "x.fastq.gz"
    f.write_bytes(gzip.compress(record("a", FOLD) + record("b", PLAIN)))
    cols = {"group": "main", "env_class": "human", "period": "to_2022", "library_selection": "RANDOM",
            "instrument_model": "MinION", "chemistry": "R9.4.1", "kit": "not stated", "basecaller": "not stated",
            "model": "not stated"}
    pd.DataFrame([{"run": "X", "url": str(f), **cols}]).to_csv(tmp_path / "runs.tsv", sep="\t", index=False)

    def call(cmd):
        args = [sys.executable, SURVEY / "survey_foldback.py", cmd, "--runs", "runs.tsv", "--outdir", "o"]
        return subprocess.run(args, cwd=tmp_path, capture_output=True, text=True, check=True).stdout
    assert "X\t2 reads" in call("run")
    f.unlink()                                    # a second call must not need the file
    assert call("run") == "0 runs failed, 0 left for the next call\n"
    assert "no verdict: fewer than 30 main runs" in call("summary")
    out = pd.read_csv(tmp_path / "o" / "survey_reads.tsv.gz", sep="\t")
    assert out.loc[0, ["run", "read_id", "class", "returned_bp"]].tolist() == ["X", "a", "foldback", 1000]
    assert not any(FOLD[:50].encode() in p.read_bytes() for p in (tmp_path / "o").iterdir())


# ---------------------------------------------------------------- groups and verdict

def test_stated_types():
    assert sf.stated_type("pore", "R9.4.1 SQK-LSK109 not stated") == "R9"
    assert sf.stated_type("pore", "not stated SQK-NBD114.24") == "R10"
    assert sf.stated_type("pore", "R9.4.1; R10.4.1") == sf.NOT_STATED
    assert sf.stated_type("pore", "EXP-NBD114; SQK-LSK109") == sf.NOT_STATED      # barcode set 114, not kit 14
    assert sf.stated_type("kit_type", "SQK-RBK110.96") == "rapid"
    assert sf.stated_type("caller", "not stated") == sf.NOT_STATED


@pytest.mark.parametrize("low,high,n_high,want", [
    (0.001, 0.02, 0, "rare"), (0.001, 0.02, 2, "rare"), (0.001, 0.02, 3, "between"), (0.004, 0.02, 0, "between"),
    (0.001, 0.02, 4, "common")])
def test_verdict(low, high, n_high, want):
    d = pd.DataFrame({"group": "main", "env_class": "human", "period": "p", "library_selection": "RANDOM",
                      "instrument_model": "MinION", "chemistry": "not stated", "kit": "", "basecaller": "", "model": "",
                      "reads_tested": 20_000, "foldback_share": 0.0,
                      "returned_share": [high] * n_high + [low] * (40 - n_high)})
    assert sf.verdict(sf.groups(d)).startswith(want)


# ---------------------------------------------------------------- choice of runs

def test_rules_for_choosing_runs():
    base = {**dict.fromkeys(sel.FIELDS.split(","), ""), "base_count": "200000000", "read_count": "50000",
            "library_selection": "RANDOM", "scientific_name": "soil metagenome", "first_public": "2023-05-01",
            "fastq_ftp": "ftp.sra.ebi.ac.uk/x.fastq.gz"}
    change = [{"study_accession": "P1"}, {"study_accession": "P1"}, {"study_accession": "P2"},
              {"study_accession": "P3", "study_title": "adaptive sampling of soil"},
              {"study_accession": "P4", "base_count": "99999999"},
              {"study_accession": "P5", "library_selection": "MDA"},
              {"study_accession": "P6", "scientific_name": "gut metagenome", "host": "Homo sapiens"},
              {"study_accession": "P7", "scientific_name": "metagenome"}]
    d = sel.eligibility(pd.DataFrame([{**base, "run_accession": f"R{i}", **c} for i, c in enumerate(change)]))
    assert d["excluded"].tolist() == ["", "", "", "adaptive sampling", "< 100000000 bases", "", "",
                                      "taxon names no environment"]
    assert d.loc[[0, 5, 6], "cell"].tolist() == ["soil_plant|2023_2024", "amplified", "human|2023_2024"]
    t = sel.draw(d)
    assert sorted(t["study_accession"]) == ["P1", "P2", "P5", "P6"] and t["run_accession"].isin(["R0", "R1"]).sum() == 1
    assert t.equals(sel.draw(d.sample(frac=1, random_state=1)))              # the order of the table does not matter
    got = sel.stated({"run": "SQK-LSK109, FLO-MIN106", "header": "model dna_r9.4.1_e8_hac@v3.3"})
    assert got["kit"] == ("SQK-LSK109", "run") and got["chemistry"] == ("FLO-MIN106", "run")
    assert got["model"] == ("dna_r9.4.1_e8_hac@v3.3", "header") and got["basecaller"] == ("not stated", "")


# ---------------------------------------------------------------- checks after the result
def test_exact_13_mers_find_the_same_reads():
    rng = random.Random(9)
    noisy = "".join(rng.choice("ACGT") if rng.random() < 0.08 else c for c in FOLD)
    assert ct.kmer_mirror(FOLD) and ct.kmer_mirror(noisy)
    assert not ct.kmer_mirror(PLAIN)
    assert not ct.kmer_mirror(ARM + sf.rc(ARM[-200:]))          # the arm is 200 bp, below 325
    assert not ct.kmer_mirror(ARM[:60] + PLAIN + sf.rc(ARM[:60]))       # an adapter at both ends is no fold-back


def test_other_molecules_tell_artefact_from_palindrome(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    genome = dna(12000, 11)
    tiles = [(f"t{a}", genome[a:a + 4000]) for a in range(0, 8001, 1000)]
    # turns at 5000 and 7500, where the genome runs on. Tiles that hold the 500 bp before the turn and 300 bp after it:
    # turn 5000: starts 2000, 3000, 4000; turn 7500: starts 4000, 5000, 6000, 7000
    folds = [("f1", genome[3000:5000] + sf.rc(genome[4000:5000])), ("f2", genome[5500:7500] + sf.rc(genome[6000:7500]))]
    row = dict(zip(ct.COLS, ct.check("x", tiles + folds)))
    assert (row["reads"], row["foldback"], row["kmer_mirrored"], row["both"]) == (11, 2, 2, 2)
    assert (row["turns_covered"], row["goes_on"], row["turns_too"]) == (2, 2, 0)
    assert (row["covering_reads_going_on"], row["covering_reads_turning"]) == (7, 0)
    # a real palindrome of 2 x 1500 bp: a read that starts 700 bp into it looks like a fold-back, but the others turn as well
    arm = dna(1500, 12)
    pal = dna(2000, 13) + arm + sf.rc(arm) + dna(2000, 14)
    row = dict(zip(ct.COLS, ct.check("y", [("whole", pal), ("cut", pal[2700:6500])])))
    assert (row["foldback"], row["turns_covered"], row["goes_on"], row["turns_too"]) == (1, 1, 0, 1)
    assert not list(tmp_path.iterdir())                          # no read is left on disk
