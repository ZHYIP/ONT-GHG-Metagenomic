"""Negative tests for input validation, static resource-propagation checks, and audit integrity."""
import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
VALIDATOR = ROOT / "bin" / "validate_samplesheet.py"


def make_case(tmp_path, rows, header="sample,group,fastq,host", hosts="host,fasta\ncow,host.fa\n"):
    for f in ("a.fastq.gz", "b.fastq.gz", "host.fa"):
        (tmp_path / f).write_text("x")
    (tmp_path / "hosts.csv").write_text(hosts)
    (tmp_path / "ss.csv").write_text(header + "\n" + "\n".join(rows) + "\n")
    return subprocess.run(
        [sys.executable, VALIDATOR, "--input", "ss.csv", "--hosts", "hosts.csv",
         "--base-dir", str(tmp_path), "--default-host", "cow",
         "--out", "out.csv", "--hosts-out", "hosts_used.csv"],
        cwd=tmp_path, capture_output=True, text=True)


def test_valid_sheet_resolves_paths_and_default_host(tmp_path):
    r = make_case(tmp_path, ["A,0,a.fastq.gz,", "B,1,b.fastq.gz,none"])
    assert r.returncode == 0, r.stderr
    rows = list(csv.DictReader(open(tmp_path / "out.csv")))
    assert [x["host"] for x in rows] == ["cow", "none"]
    assert all(Path(x["fastq"]).is_absolute() for x in rows)
    used = list(csv.DictReader(open(tmp_path / "hosts_used.csv")))
    assert [u["host"] for u in used] == ["cow"] and Path(used[0]["fasta"]).is_absolute()


@pytest.mark.parametrize("rows,needle", [
    (["A,0,a.fastq.gz,", "A,1,b.fastq.gz,"], "duplicate sample id"),
    (["A b,0,a.fastq.gz,"], "invalid sample id"),
    (["A,x,a.fastq.gz,"], "group must be an integer"),
    (["A,0,missing.fastq.gz,"], "fastq not found"),
    (["A,0,a.txt,"], "fastq must end with"),
    (["A,0,a.fastq.gz,", "B,0,a.fastq.gz,"], "fastq already used"),
    (["A,0,a.fastq.gz,goat"], "host 'goat' not in hosts table"),
])
def test_invalid_rows_fail_with_clear_message(tmp_path, rows, needle):
    r = make_case(tmp_path, rows)
    assert r.returncode != 0
    assert needle in r.stderr


def test_missing_column_and_missing_host_genome(tmp_path):
    r = make_case(tmp_path, ["A,0"], header="sample,group")
    assert r.returncode != 0 and "missing required column(s): fastq" in r.stderr
    r = make_case(tmp_path, ["A,0,a.fastq.gz,cow"], hosts="host,fasta\ncow,nope.fa\n")
    assert r.returncode != 0 and "genome for host 'cow' not found" in r.stderr


def test_all_errors_reported_together(tmp_path):
    r = make_case(tmp_path, ["A,x,a.fastq.gz,goat", "A,0,missing.fastq.gz,"])
    assert r.returncode != 0
    assert "4 problem(s)" in r.stderr


# ---------------------------------------------------------------- resource propagation (static)

THREADED = {
    "minimap2": r"-t \$\{task\.cpus\}",
    "chopper": r"-t \$\{task\.cpus\}",
    "diamond blastx": r"--threads \$\{task\.cpus\}",
    "diamond makedb": r"-p \$\{task\.cpus\}",
    "galah cluster": r"--threads \$\{task\.cpus\}",
    "coverm genome": r"-t \$\{task\.cpus\}",
    "exec_annotation": r"--cpu \$\{task\.cpus\}",
    "seqkit stats": r"-j \$\{task\.cpus\}",
    "samtools fastq": r"-@ \$\{task\.cpus\}",
    "pigz": r"pigz -p \$\{task\.cpus\}",
    "ghg_foldback.py": r"--threads \$\{task\.cpus\}",
}


def process_scripts():
    text = (ROOT / "main.nf").read_text()
    for m in re.finditer(r"process (\w+) \{(.*?)\n\}", text, re.S):
        name, body = m.group(1), m.group(2)
        script = body.split("script:", 1)[-1].split("stub:", 1)[0]
        yield name, script.replace("\\\\\n", " ")


def test_every_threaded_tool_receives_task_cpus():
    checked = 0
    for name, script in process_scripts():
        for tool, pat in THREADED.items():
            for line in script.splitlines():
                if tool in line and not line.strip().startswith("//"):
                    checked += 1
                    assert re.search(pat, line), f"{name}: '{tool}' does not get task.cpus: {line.strip()}"
    assert checked >= 14


# ---------------------------------------------------------------- audit integrity

def test_audit_rows_point_at_existing_tests():
    rows = list(csv.DictReader(open(ROOT / "docs" / "audit.tsv"), delimiter="\t"))
    assert rows
    for r in rows:
        assert r["status"] in {"tested", "partly tested", "untested"}, r
        if r["status"] == "untested":
            assert r["test"] == "-", r
        else:   # one or more tests, "; "-separated, each path[::function] with an optional "(note)"
            for t in r["test"].split(";"):
                path, _, func = t.split("(")[0].strip().partition("::")
                f = ROOT / path
                assert f.exists(), f"audit test file missing: {path} ({r['id']})"
                if func:
                    assert f"def {func}(" in f.read_text(), f"audit test missing: {t.strip()} ({r['id']})"


# ---------------------------------------------------------------- tests/check_contracts.py

def _check_contracts(tmp_path, files):
    sys.path.insert(0, str(ROOT / "tests"))
    import check_contracts
    for rel, text in files.items():
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        if rel.endswith(".gz"):
            import gzip
            with gzip.open(tmp_path / rel, "wt") as fh:
                fh.write(text)
        else:
            (tmp_path / rel).write_text(text)
    contracts = yaml.safe_load(open(ROOT / "assets" / "contracts.yaml"))
    return check_contracts.check(tmp_path, contracts, only=list(files), samples=["S1", "B"])


def test_check_contracts_values_and_inf(tmp_path):
    calls = "sample\tread_id\tqstart\tqend\tgene\tsseqid\tpident\tbitscore\tcounted\tnote\n"
    good = {
        "ghg/ghg_reads_per_Gb.tsv": "gene\tS1\tB\nmcrA\t0.5\t\n",
        "ghg/ghg_reads_calls.tsv.gz": calls + "S1\tr1\t1\t900\tmcrA\tp\t80\t500\t1\t\n"
                                         "S1\tr2\t1\t300\tnirK\tp\t80\t200\t0\tpartial\n",
        "ghg/env_associations.tsv": "environment\tfeature\tvariable\tkind\texpected_sign\tn\tn_sites\trho\t"
                                    "ci_low\tci_high\tp_perm\tq_bh\tverdict\n"
                                    "all\tmcrA\tqpcr_mcrA\tqpcr\t+\t0\t0\t\t\t\t\t\tnot_measured\n",
        "ghg/mag_mapping_summary.tsv": "sample\tbinned_pct\tunmapped_pct\tn_mags_detected\nS1\t40.0\t60.0\t2\n",
        "ghg/report.html": "<!DOCTYPE html><html><body>ont-ghg-meta Read retention Read-level GHG genes</body></html>",
    }
    assert _check_contracts(tmp_path / "good", good) == []
    bad = {
        "ghg/ghg_reads_per_Gb.tsv": "gene\tS1\tB\nmcrA\t0.5\tinf\n",
        "ghg/ghg_reads_calls.tsv.gz": calls + "S1\tr1\t1\t900\tmcrA\tp\t80\t500\t2\tmaybe\n",
        "ghg/env_associations.tsv": good["ghg/env_associations.tsv"].replace("not_measured", "dunno"),
        "ghg/mag_mapping_summary.tsv": "sample\tbinned_pct\tunmapped_pct\tn_mags_detected\nS1\tinf\t60.0\t2\n",
        "ghg/report.html": "<html><body>incomplete</body></html>",
    }
    problems = "\n".join(_check_contracts(tmp_path / "bad", bad))
    assert "ghg_reads_per_Gb.tsv: infinite" in problems
    assert "counted" in problems and "'2'" in problems
    assert "note" in problems and "'maybe'" in problems
    assert "verdict" in problems and "'dunno'" in problems
    assert "mag_mapping_summary.tsv: missing or infinite values in column binned_pct" in problems
    assert "report.html: missing expected section/marker 'ont-ghg-meta'" in problems


# ---------------------------------------------------------------- run_pipeline.sh

def clean_env():
    """The environment without the settings run_pipeline.sh reads (a machine set up with setup_machine.sh exports some)."""
    import os
    import re
    mine = set(re.findall(r'^(\w+)="\$\{\1:-', (ROOT / "run_pipeline.sh").read_text(), re.M))
    assert {"DB", "OUT", "GHG_DMND", "KOFAM_KO_LIST"} <= mine
    return {k: v for k, v in os.environ.items() if k not in mine}


def _run_pipeline(tmp_path, stage, **env):
    """run_pipeline.sh with a stand-in nextflow that records its arguments, one per line."""
    import os
    fake = tmp_path / "fakebin"
    fake.mkdir(exist_ok=True)
    (fake / "nextflow").write_text('#!/usr/bin/env bash\nprintf "%s\\n" "$@" > "$FAKE_NF_LOG"\n')
    (fake / "nextflow").chmod(0o755)
    log = tmp_path / f"nf_{stage}.args"
    e = {**clean_env(), "PATH": f"{fake}:{os.environ['PATH']}", "FAKE_NF_LOG": str(log),
         "OUT": str(tmp_path / "results"), "RUN_DIR": str(tmp_path / "runs"), "DB": str(tmp_path / "db"), **env}
    res = subprocess.run(["bash", str(ROOT / "run_pipeline.sh"), stage], env=e, capture_output=True, text=True)
    args = log.read_text().splitlines() if log.exists() else []
    return res, args


def _arg(args, flag):
    return args[args.index(flag) + 1] if flag in args else None


def _fake_mag_output(tmp_path):
    mag = tmp_path / "results" / "mag"
    bins = mag / "GenomeBinning" / "DASTool" / "bins"
    bins.mkdir(parents=True)
    (bins / "b1.fa.gz").write_text("x")
    qc = mag / "GenomeBinning" / "QC"
    qc.mkdir(parents=True)
    (qc / "checkm2_summary.tsv").write_text("Name\tCompleteness\tContamination\n")
    gt = mag / "Taxonomy" / "GTDB-Tk"
    gt.mkdir(parents=True)
    for f in ("gtdbtk.ar53.summary.tsv", "gtdbtk.bac120.summary.tsv"):   # GTDB-Tk run per domain
        (gt / f).write_text("user_genome\tclassification\n")
    return mag


def test_run_pipeline_env_overrides_and_split_gtdbtk(tmp_path):
    mag = _fake_mag_output(tmp_path)
    res, args = _run_pipeline(tmp_path, "ghg", GHG_DMND=str(tmp_path / "db/ghg.dmnd"),
                              ENV_METADATA=str(tmp_path / "env.csv"), GHG_DIAMOND_BLOCK="0.5")
    assert res.returncode == 0, res.stdout + res.stderr
    assert _arg(args, "--stage") == "ghg"
    assert _arg(args, "--outdir") == str(tmp_path / "results")
    assert _arg(args, "--ghg_dmnd") == str(tmp_path / "db/ghg.dmnd") and "--ghg_fasta" not in args
    assert _arg(args, "--ghg_diamond_block") == "0.5"
    assert _arg(args, "--env_metadata") == str(tmp_path / "env.csv")
    assert _arg(args, "--bins") == str(tmp_path / "results/mag/GenomeBinning/DASTool/bins/*.fa*")
    assert _arg(args, "--checkm2_report") == str(mag / "GenomeBinning/QC/checkm2_summary.tsv")
    gt = mag / "Taxonomy/GTDB-Tk"
    assert _arg(args, "--gtdbtk_summary") == f"{gt}/gtdbtk.bac120.summary.tsv,{gt}/gtdbtk.ar53.summary.tsv"
    assert _arg(args, "--kofam_ko_list") == str(tmp_path / "db/kofam/ko_list")
    assert (tmp_path / "runs" / "ghg").is_dir()          # launch dirs follow RUN_DIR, not the repo


def test_run_pipeline_gives_taxprofiler_its_switches_as_true_or_false(tmp_path):
    # nf-core/taxprofiler refuses "--run_kraken2": Nextflow hands a switch over as the text "true"
    res, args = _run_pipeline(tmp_path, "taxprofiler")
    assert res.returncode == 0, res.stdout + res.stderr
    params = _arg(args, "-params-file")
    assert params == str(ROOT / "config/taxprofiler_params.yaml")
    assert yaml.safe_load(Path(params).read_text()) == {
        "run_kraken2": True, "run_krona": True, "run_profile_standardisation": True}
    assert not [a for a in args if a.startswith("--run_")]
    assert _arg(args, "--databases") == str(ROOT / "config/taxprofiler_databases.csv")


def test_run_pipeline_defaults_and_read_only_ghg(tmp_path):
    # no overrides: DIAMOND db built from the FASTA under DB; no --env_metadata; ghg-reads skips the MAG level
    res, args = _run_pipeline(tmp_path, "ghg-reads")
    assert res.returncode == 0, res.stdout + res.stderr
    assert _arg(args, "--ghg_fasta") == str(tmp_path / "db/ghg/NCyc_MCyc_combined.faa")
    assert "--ghg_dmnd" not in args and "--env_metadata" not in args and "--ghg_diamond_block" not in args
    assert not {"--bins", "--checkm2_report", "--kofam_profiles", "--gtdbtk_summary"} & set(args)
    # ghg without any MAG output stops and points at ghg-reads
    res, args = _run_pipeline(tmp_path, "ghg")
    assert res.returncode != 0 and args == []
    assert "ghg-reads" in res.stdout + res.stderr
    # an unknown preset stops before anything runs
    res, args = _run_pipeline(tmp_path, "validate", PRESET="no_such_preset")
    assert res.returncode != 0 and "Unknown PRESET" in res.stdout + res.stderr and args == []


def test_benchmarks_search_with_the_pipelines_command():
    """Three validation scripts repeat DIAMOND_READS by hand; an option changed in one place only would go unseen."""
    main = (ROOT / "main.nf").read_text()
    block = re.search(r"process DIAMOND_READS \{.*?\n    (for strand in plus minus; do.*?)\n    \"\"\"", main, re.S).group(1).replace("\\\\", "").replace("\\$", "$")
    config = (ROOT / "nextflow.config").read_text()
    for name in ("ghg_evalue", "ghg_min_id", "ghg_min_scov"):
        block = block.replace("${params.%s}" % name, re.search(rf"\b{name}\s*=\s*(\S+)", config).group(1))
    pipeline = " ".join(block.split())
    wanted = re.search(r"(--long-reads .*?) -b ", pipeline).group(1)
    assert wanted == "--long-reads --max-hsps 0 --evalue 1e-10 --id 50 --subject-cover 50"
    assert pipeline.startswith("for strand in plus minus; do diamond blastx ") and " -o strand.tsv --strand $strand --long-reads " in pipeline
    assert pipeline.endswith(" cat strand.tsv >> ${sample}.ghg_hits.tsv done rm strand.tsv")
    columns = re.search(r"--outfmt (6 [a-z ]+?) --threads", pipeline).group(1)
    by_hand = lambda name: " ".join((ROOT / "validation" / "scripts" / name).read_text().replace("\\\n", " ").split())
    guild_panel = by_hand("run_guild_panel.sh")
    assert f"--outfmt {columns} " in guild_panel
    validated = "-F 15 --very-sensitive -k0 -e 1e-5 --max-hsps 1 --outfmt 6 qseqid sseqid pident length bitscore"
    assert validated in guild_panel                                                # and the guild search, in any order of its options
    block = re.search(r"process DIAMOND_GUILDS \{.*?\n        diamond blastx (.*?)\n    else", main, re.S).group(1)
    assert not [o for o in re.findall(r"--?[A-Za-z][\w-]*(?: [\w.-]+(?= |$))?", validated.replace("-e 1e-5", "--evalue 1e-5").split(" --outfmt")[0]) if o not in block]
    assert "--outfmt 6 qseqid sseqid pident length bitscore" in block
    for script in ("run_benchmark_panel.sh", "run_benchmark_d6331.sh", "run_guild_panel.sh"):
        text = by_hand(script)
        search = re.search(r": > hits/a\.tmp .*?for strand in plus minus; do diamond blastx -q \S+ -d db/both\.dmnd -o hits/s\.tmp --strand \$strand (.*?) -b "
                           r".*? --quiet cat hits/s\.tmp >> hits/a\.tmp done rm hits/s\.tmp; mv hits/a\.tmp ", text).group(1)
        assert search == wanted, script
        assert script == "run_guild_panel.sh" or f"F=({columns})" in text, script


def test_a_share_of_a_remote_fastq_is_random_complete_and_checked(tmp_path, monkeypatch, capsys):
    # sample_remote_fastq.py: a gzip file of two members, served in small ranges; the reads kept are those whose id hashes below the share
    import gzip
    import hashlib
    import zlib
    monkeypatch.syspath_prepend(str(ROOT / "validation" / "scripts"))
    import sample_remote_fastq as srf
    reads = [f"@r{i} x\n{'ACGT' * (i % 7 + 1)}\n+\n{'IIII' * (i % 7 + 1)}\n" for i in range(400)]
    data = gzip.compress("".join(reads[:150]).encode()) + gzip.compress("".join(reads[150:]).encode())
    monkeypatch.setattr(srf, "RANGE", 97)
    monkeypatch.setattr(srf, "fetch", lambda url, a, b: data[a:b + 1])
    out, md5 = tmp_path / "o.fastq.gz", hashlib.md5(data).hexdigest()
    for share in (1, 0.25):
        monkeypatch.setattr("sys.argv", ["x", "u", str(len(data)), md5, str(share), str(out)])
        srf.main()
        want = [r for r in reads if zlib.crc32(r[1:].split()[0].encode()) < share * 2 ** 32]
        assert gzip.open(out, "rt").read() == "".join(want) and f"400 reads in the file, {len(want)} kept" in capsys.readouterr().out
    assert 60 < len(want) < 140
    out.unlink()
    monkeypatch.setattr("sys.argv", ["x", "u", str(len(data)), "0" * 32, "1", str(out)])
    with pytest.raises(SystemExit, match="expected 0000"):
        srf.main()
    assert list(tmp_path.iterdir()) == []


def test_a_cut_download_goes_on_where_it_broke(monkeypatch):
    import threading
    from http.server import BaseHTTPRequestHandler, HTTPServer
    monkeypatch.syspath_prepend(str(ROOT / "validation" / "scripts"))
    monkeypatch.setenv("no_proxy", "127.0.0.1")
    import sample_remote_fastq as srf
    data, asked = bytes(range(256)) * 4, []

    class Flaky(BaseHTTPRequestHandler):
        def do_GET(self):            # promises the range, sends at most 300 bytes of it and hangs up; every third request fails
            a, b = map(int, self.headers["Range"][6:].split("-"))
            asked.append(a)
            if self.path == "/gone" or len(asked) % 3 == 0:
                return self.send_error(503)
            self.send_response(206)
            self.send_header("Content-Length", str(b - a + 1))
            self.end_headers()
            self.wfile.write(data[a:min(b + 1, a + 300)])

        def log_message(self, *_):
            pass
    server = HTTPServer(("127.0.0.1", 0), Flaky)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{server.server_port}"
    assert srf.fetch(url + "/x", 100, 999, wait=0) == data[100:1000] and asked == [100, 400, 700, 700]
    with pytest.raises(SystemExit, match="bytes 0-9 failed"):
        srf.fetch(url + "/gone", 0, 9, wait=0)
    server.shutdown()
