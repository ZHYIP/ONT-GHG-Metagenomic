"""validation/external_evidence: sample-size simulation and loaders of published tables."""
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "bin"), str(ROOT / "validation" / "scripts")]

import external_metadata  # noqa: E402
import ghg_env_link  # noqa: E402
import spearman_sample_size as sss  # noqa: E402


def test_sample_size_uses_the_pipelines_spearman():
    # by hand: ranks 1 2 3 4 vs 1 2 4 3, sum of d^2 = 2, rho = 1 - 6 * 2 / (4 * 15) = 0.8
    x, y = np.array([[10.0, 20.0, 30.0, 40.0]]), np.array([[1.0, 2.0, 9.0, 5.0]])
    assert sss.spearman_rows(x, y).round(12).tolist() == [0.8]
    # a resample holds tied copies of a sample: same value as bin/ghg_env_link.py on the same draws
    rng = np.random.default_rng(3)
    x, y = rng.standard_normal(9), rng.standard_normal(9)
    draws = rng.integers(0, 9, (25, 9))
    counts = np.array([np.bincount(d, minlength=9) for d in draws])
    fast = sss.resampled_spearman(x, y, counts)
    one_group = pd.Series(["a"] * 9)
    slow = [ghg_env_link.spearman(pd.Series(x[d]), pd.Series(y[d]), one_group) for d in draws]
    assert np.allclose(fast, slow, atol=1e-12)


def ena_runs(rows):
    names = "run_accession sample_alias sample_title library_strategy base_count fastq_ftp"
    return pd.DataFrame(rows, columns=names.split())


def write_xlsx(path, sheet, rows):
    """Minimal workbook: text as shared strings, numbers as values, empty cells left out (as Excel does)."""
    texts = sorted({c for r in rows for c in r if isinstance(c, str) and c})
    cells = "".join(f'<row r="{i}">' + "".join(
        f'<c r="{chr(65 + j)}{i}" t="s"><v>{texts.index(c)}</v></c>' if isinstance(c, str) else
        f'<c r="{chr(65 + j)}{i}"><v>{c}</v></c>' for j, c in enumerate(r) if c != "") + "</row>"
        for i, r in enumerate(rows, 1))
    ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("xl/workbook.xml", f'<workbook {ns} xmlns:r="{rel}"><sheets>'
                                      f'<sheet name="{sheet}" sheetId="1" r:id="rId1"/></sheets></workbook>')
        z.writestr("xl/_rels/workbook.xml.rels",
                   '<Relationships><Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>')
        z.writestr("xl/sharedStrings.xml", f"<sst {ns}>" + "".join(f"<si><t>{t}</t></si>" for t in texts) + "</sst>")
        z.writestr("xl/worksheets/sheet1.xml", f"<worksheet {ns}><sheetData>{cells}</sheetData></worksheet>")


def test_wetland_loader_one_row_per_site_and_exact_names(tmp_path):
    # made-up values in the layout of the published sheet
    rows = [["", "Site", "Latitude", "N2O", "Archaeal_amoA", "nir"],
            ["Y001", "fen_1", 64.3, -2, 10, 100], ["Y002", "fen_1", 64.3, 5, 0, 200],
            ["Y146", "swamp", 16.4, 8, 30, 300], ["Y146B", "bog", 48.4, 0.5, 40, 400],
            ["Y163", "bog", 48.4, 99, 50, 500]]
    write_xlsx(tmp_path / "t.xlsx", "Fig1b-d", rows)
    runs = ena_runs([(f"ERR{i}", f"Y{i}", f"Sample_SE-2178-{s}", "WGS", "1001", f"h/ERR{i}_1.fastq.gz;h/ERR{i}_2.fastq.gz")
                     for i, s in enumerate(["Y001", "Y002", "Y146", "Y146B"], 1)])
    runs.to_csv(tmp_path / "runs.tsv", sep="\t", index=False)
    subprocess.run([sys.executable, ROOT / "validation/scripts/external_metadata.py", "wetland",
                    "--table", tmp_path / "t.xlsx", "--runs", tmp_path / "runs.tsv",
                    "--out", tmp_path / "m.csv", "--run-list", tmp_path / "r.tsv"], check=True)
    # fen_1 = (-2 + 5) / 2; Y163 has no reads, so its 99 must not enter bog
    assert (tmp_path / "m.csv").read_text().splitlines() == [
        "sample,environment,site,N2O_flux", "bog,wetland,bog,0.5", "fen_1,wetland,fen_1,1.5", "swamp,wetland,swamp,8.0"]
    got = pd.read_csv(tmp_path / "r.tsv", sep="\t")
    assert got.values.tolist() == [["ERR4", "bog", "https://h/ERR4_1.fastq.gz", 500],
                                   ["ERR1", "fen_1", "https://h/ERR1_1.fastq.gz", 500],
                                   ["ERR2", "fen_1", "https://h/ERR2_1.fastq.gz", 500],
                                   ["ERR3", "swamp", "https://h/ERR3_1.fastq.gz", 500]]


def test_antarctic_loader_units_two_blocks_and_impossible_values():
    head = ["Functional gene", "Sample", "copies.g-1", "std", "ng.uL-1 DNA", "copies.ng-1 DNA", "", "", ""]
    rows = [["Quantitative PCR"], head + head,
            ["Denitrification-nirK", "LS1", "1", "", "", "926", "", "", "",
             "Denitrification-nirK", "SVL1", "1", "", "", "9260"],
            ["", "LS2", "1", "", "", "463", "", "", "", "Denitrification-nosZ", "SVL1", "1", "", "", "9500000"],
            ["Nitrification-hao", "LS1", "1", "", "", "5"]]
    runs = ena_runs([("SRR1", "LS1", "a", "WGS", "20", "h/1_1.gz;h/1_2.gz"),
                     ("SRR2", "SVL1", "b", "WGS", "20", "h/2_1.gz;h/2_2.gz"),
                     ("SRR3", "LS1", "a", "AMPLICON", "2", "h/3.gz")])
    meta, run_table = external_metadata.antarctic(rows, runs)
    # 926 copies per ng = 1 copy per Gb; 9.5 million per ng would be 20 copies in every genome of 2 Mb: left empty
    # LS2 has no reads: no row
    assert meta["sample"].tolist() == ["LS1", "SVL1"] and set(meta["environment"]) == {"antarctic"}
    assert np.allclose(meta["qpcr_nirK"], [1.0, 10.0]) and meta["qpcr_nosZ"].isna().all()
    assert run_table["run"].tolist() == ["SRR1", "SRR2"]


def test_short_reads_to_copies():
    # 21 reads of 150 bp per Gb = 3,150 bp on a gene of 350 aa (1,050 bp) = 3 copies per Gb
    got = external_metadata.copies(pd.DataFrame({"s1": [21.0, 4.0]}, index=["nirX", "no_length"]),
                                   pd.Series({"nirX": 350}), 150)
    assert got.to_dict() == {"s1": {"nirX": 3.0}}


def test_copies_use_only_whole_gene_lengths(tmp_path):
    # rows of assets/ghg_gene_lengths.tsv that do not come from hand are lower bounds for counting long reads, not lengths of the whole gene
    shipped = external_metadata.whole_gene_lengths(ROOT / "assets" / "ghg_gene_lengths.tsv")
    assert shipped["nirS"] == 560 and sorted(shipped.index) == ["amoA", "amoA_A", "amoA_B", "mcrA", "nirK", "nirS", "nirS_unresolved", "norB", "nosZ", "pmoA"]
    (tmp_path / "own.tsv").write_text("gene\taa_length\nabc\t100\n")                 # a table of one's own without the column
    assert external_metadata.whole_gene_lengths(tmp_path / "own.tsv").to_dict() == {"abc": 100}
