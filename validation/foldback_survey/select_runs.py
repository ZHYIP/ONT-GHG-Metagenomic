#!/usr/bin/env python3
"""
Choose the runs of the fold-back survey by a fixed rule (README.md, section 2).

  query   ask the ENA portal for every run that fits QUERY; save the table, the date, the count and its sha256
  draw    apply the eligibility rules, sort the runs into cells and draw with SEED -> candidates.tsv (no network)
  check   walk down the draw order, test each file (HEAD, range request, first bytes) and read what the metadata
          and the read headers state about chemistry, kit, basecaller and model -> runs.tsv

The draw needs only the table of `query`. ENA changes every day, so a later query gives another table; candidates.tsv
is the record of the draw that was used.
"""
import argparse
import datetime
import hashlib
import html
import http.client
import random
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib

import pandas as pd

API = "https://www.ebi.ac.uk/ena/portal/api/search"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id="   # one record per run
QUERY = 'instrument_platform="OXFORD_NANOPORE" AND library_source="METAGENOMIC" AND library_strategy="WGS"'
FIELDS = ("run_accession,study_accession,sample_accession,experiment_accession,instrument_model,library_name,"
          "library_selection,library_construction_protocol,sequencing_method,base_count,read_count,first_public,"
          "collection_date,scientific_name,isolation_source,host,host_scientific_name,study_title,experiment_title,"
          "sample_title,sample_description,run_alias,experiment_alias,fastq_ftp,fastq_bytes,fastq_md5,submitted_ftp,"
          "submitted_format")
SEED = 20261223
PER_CELL = 3                      # runs per environment class x period
MIN_BASES, MIN_READS = 100_000_000, 20_000
MEAN_LEN = (1000, 50_000)         # below: amplicons and cfDNA; above: contigs filed as reads
PERIODS = (("to_2022", "2022-12-31"), ("2023_2024", "2024-12-31"), ("2025_2026", "9999"))
SELECTION = {"RANDOM", "RANDOM PCR", "size fractionation", "unspecified", "other"}
PEEK = 65_536                     # bytes read from the start of each chosen file

# Text rules, on the run, sample and study titles, aliases, library name and protocol (case ignored).
AMPLIFIED = (r"\bMDA\b|multiple displacement|phi ?29|repli-?g|genomiphi|whole[- ]genome[- ]amplif|\bS?WGA\b"
             r"|single[- ]cell")
EXCLUDE = {
    "amplicon": r"16S|18S|23S|\bITS\d?\b|amplicon|metabarcod|\btiled\b",
    "adaptive sampling": r"adaptive (?:nanopore )?(?:sampl|sequenc)|readfish|read[- ]?until|selective sequencing",
    "capture": r"hybrid capture|target(?:ed)? capture|\bbaits?\b|target enrich|\bCRISPR|\bCas9",
    "RNA or cDNA": r"\bc?RNA\b(?! ?later| ?shield)|cDNA|transcriptom|RNA[- ]?seq|SISPA",
    "mock or simulated": r"\bmock\b|synthetic|simulat|community standard|microbial standard",
}
NOT_RAW = r"assembl(?:y|ed)|contigs?\b|consensus|corrected reads|\bbinned\b"      # not searched in study titles

# Environment class from the ENA taxon name only. Names that say nothing about the environment stay out.
CLASSES = {
    "soil_plant": "soil rhizosphere root permafrost compost plant leaf bog peat phyllosphere",
    "water_sediment": "freshwater|lake water|lake|riverine|pond|groundwater|aquatic|drinking water|water|seawater|"
                      "marine|marine plankton|sediment|marine sediment|freshwater sediment|estuary|salt lake|brine|"
                      "hot springs|"
                      "wetland|salt marsh|salt pan|lagoon|glacier|ice|subsurface|microbial mat",
    "engineered": "wastewater|activated sludge|sludge|bioreactor|bioreactor sludge|anaerobic digester|biogas fermenter|"
                  "manure|biosolids|landfill|biofilter|food fermentation|mine drainage|wine",
    "human": "human|human gut|human feces|human skin|human lung|human blood|human oral|human saliva|human sputum|"
             "human nasopharyngeal|human tracheal|human urinary tract|human vaginal|human bile",
    "animal": "bovine|bovine gut|rumen|pig gut|chicken gut|mouse|mouse gut|rat gut|canine gut|feline|bat|bird|primate|"
              "mammal|insect|mosquito|tick|bee|beetle|sponge|mollusc|coral|nematode|invertebrate|invertebrate gut",
}
CLASSES["soil_plant"] = CLASSES["soil_plant"].replace(" ", "|")
BY_HOST = {"gut", "feces", "lung", "blood", "respiratory tract", "upper respiratory tract", "vaginal", "skin", "urine",
           "ear", "milk", "reproductive system"}

# What a text states. Each pattern gives the literal words; nothing is inferred from the date or the instrument.
STATED = {
    "chemistry": r"\bR9(?:\.\d){0,2}\b|\bR10(?:\.\d){0,2}\b|\bFLO-[A-Z]{3}\d{3}\w*",
    "kit": r"\b(?:SQK|EXP|VSK)[-_ ]?[A-Z]{2,4}[-_ ]?\d{3}(?:[.\-]\d+)?|\b(?:LSK|RBK|RPB)[- ]?\d{3}\b",
    "basecaller": r"\b(?:guppy|dorado|bonito|albacore|dogfish)\b(?:[ _v]*\d+(?:\.\d+)+)?",
    "model": r"dna_r[\w.]+(?:@v[\d.]+)?|\b(?:super[- ]accura\w+|high[- ]accuracy|fast) (?:model|mode|basecalling)",
    "processing": r"porechop\w*|duplex[- _]tools|split_on_adapter|dorado duplex|fastplong|chopper|nanofilt|filtlong"
                  r"|\b(?:trimmed|host[- ]?(?:removed|depleted|filtered)|non[- ]?host|dehost\w*)\b",
}


def fetch(url, first=None, last=None, method="GET", timeout=90, tries=4):
    """(status, headers, body) with retries; 404 is returned, not retried."""
    req = urllib.request.Request(url, method=method)
    if first is not None:
        req.add_header("Range", f"bytes={first}-{last}")
    for k in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.status, r.headers, r.read() if method == "GET" else b""
        except urllib.error.HTTPError as e:
            if e.code in (404, 416):              # ENA's file server sometimes answers 403 to a good request
                return e.code, e.headers, b""
        except (OSError, http.client.HTTPException):
            pass
        time.sleep(30 if k else 5)
    return 0, {}, b""


def cmd_query(a):
    q = urllib.parse.urlencode({"result": "read_run", "query": QUERY, "fields": FIELDS, "format": "tsv", "limit": 0,
                                "dataPortal": "ena"})
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
    status, _, body = fetch(f"{API}?{q}", timeout=300)
    if status != 200:
        sys.exit(f"ENA answered {status}")
    with open(a.table, "wb") as fh:
        fh.write(body)
    print(f"{now}\t{body.count(chr(10).encode()) - 1} runs\tsha256 {hashlib.sha256(body).hexdigest()}\n{API}?{q}")


def env_class(name, host):
    if not name.endswith(" metagenome"):
        return ""
    word = name[: -len(" metagenome")]
    for cls, words in CLASSES.items():
        if word in words.split("|"):
            return cls
    if word in BY_HOST and host:
        return "human" if re.search(r"homo sapiens|human", host, re.I) else "animal"
    return ""


def eligibility(d):
    """Add cell (class|period), group (main, amplified or '') and the first rule that keeps a run out."""
    d = d.copy()
    for c in ("base_count", "read_count"):
        d[c] = pd.to_numeric(d[c], errors="coerce").fillna(0).astype("int64")
    run_text = d[["library_name", "library_construction_protocol", "sequencing_method", "experiment_title",
                  "sample_title", "sample_description", "run_alias", "experiment_alias"]].agg(" | ".join, axis=1)
    run_text = run_text.str.replace("_", " ")
    text = run_text + " | " + d["study_title"]
    mean = d["base_count"] / d["read_count"].where(d["read_count"] > 0)
    amplified = (d["library_selection"] == "MDA") | text.str.contains(AMPLIFIED, flags=re.I)
    d["env_class"] = [env_class(n, f"{h} {s}".strip())
                      for n, h, s in zip(d["scientific_name"], d["host"], d["host_scientific_name"])]
    d["period"] = [next(p for p, end in PERIODS if x <= end) for x in d["first_public"]]
    out = pd.Series("", index=d.index)

    def rule(mask, why):
        out[mask & (out == "")] = why
    rule(d["fastq_ftp"] == "", "no FASTQ at ENA")
    rule(d["fastq_ftp"].str.contains(";"), "more than one FASTQ")
    rule(d["base_count"] < MIN_BASES, f"< {MIN_BASES} bases")
    rule(d["read_count"] < MIN_READS, f"< {MIN_READS} reads")
    rule(~mean.between(*MEAN_LEN), "mean read length outside 1-50 kb")
    for why, pat in EXCLUDE.items():
        rule(text.str.contains(pat, flags=re.I), why)
    rule(run_text.str.contains(NOT_RAW, flags=re.I), "not raw reads")
    d["group"] = "main"
    d.loc[amplified, "group"] = "amplified"
    rule(~amplified & ~d["library_selection"].isin(SELECTION), "library selection")
    rule(~amplified & (d["env_class"] == ""), "taxon names no environment")
    d["excluded"] = out
    d["cell"] = d["env_class"] + "|" + d["period"]
    d.loc[amplified, "cell"] = "amplified"
    return d


def draw(d, seed=SEED):
    """Per cell, all eligible studies in random order with one random run each. `check` walks down this list."""
    ok = d[d["excluded"] == ""].sort_values("run_accession")
    rng, rows = random.Random(seed), []
    for c in sorted(ok["cell"].unique()):
        g = ok[ok["cell"] == c]
        studies = sorted(g["study_accession"].unique())
        rng.shuffle(studies)
        for rank, s in enumerate(studies, 1):
            rows.append((c, rank, s, rng.choice(g.loc[g["study_accession"] == s, "run_accession"].tolist())))
    return pd.DataFrame(rows, columns=["cell", "draw_rank", "study_accession", "run_accession"])


def cmd_draw(a):
    d = eligibility(pd.read_csv(a.table, sep="\t", dtype=str, keep_default_na=False))
    print(f"{len(d)} runs of {d['study_accession'].nunique()} studies")
    for why, g in d.groupby("excluded", sort=False):
        print(f"{len(g)}\t{g['study_accession'].nunique()}\t{why or 'ELIGIBLE'}")
    ok = d[d["excluded"] == ""]
    print(ok.groupby("cell").agg(runs=("run_accession", "size"), studies=("study_accession", "nunique")).to_string())
    draw(d).to_csv(a.candidates, sep="\t", index=False)


def record(run):
    """(run text, study text, submitted file names) of NCBI's copy of the run record, or None.

    The XML itself is never kept: it can hold names and addresses of submitters."""
    time.sleep(2)
    status, _, body = fetch(NCBI + run)
    x = body.decode("utf-8", "replace")
    if status != 200 or run not in x:
        return None

    def texts(*tags):
        return " | ".join(re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", m))).strip()
                          for t in tags for m in re.findall(rf"<{t}(?: [^>]*)?>(.*?)</{t}>", x, re.S))
    files = " | ".join(f for f in re.findall(r'<SRAFile [^>]*?filename="([^"]+)"', x) if f != run)
    return (texts("DESIGN_DESCRIPTION", "LIBRARY_CONSTRUCTION_PROTOCOL", "EXPERIMENT_ATTRIBUTES", "RUN_ATTRIBUTES"),
            texts("STUDY_TITLE", "STUDY_ABSTRACT", "STUDY_DESCRIPTION"), files)


def stated(sources):
    """{field: (values, where)} for the literal words of STATED found in {where: text}."""
    res = {}
    for field, pat in STATED.items():
        found, where = {}, []
        for name, text in sources.items():
            hits = {re.sub(r"\s+", " ", m.group(0)).strip() for m in re.finditer(pat, text, re.I)}
            if hits:
                where.append(name)
            for h in hits:
                found.setdefault(h.lower(), h)
        res[field] = ("; ".join(found[k] for k in sorted(found)) or "not stated", ",".join(where))
    return res


def first_record(body):
    """First FASTQ record in the first bytes of a gzip file, or None."""
    try:
        lines = zlib.decompressobj(31).decompress(body).decode("ascii", "replace").split("\n")
    except zlib.error:
        return None
    return lines[:4] if len(lines) > 4 and lines[0][:1] == "@" and lines[2][:1] == "+" else None


def check_one(x):
    """(reason it fails or '', fields for runs.tsv). Network: one run record, one HEAD, one range request."""
    url, rec = "https://" + x["fastq_ftp"], record(x.name)
    if rec is None:
        return "no run record at NCBI", {}
    design, study, files = rec
    run_text = " | ".join([x["library_name"], x["library_construction_protocol"], x["sequencing_method"],
                           x["experiment_title"], x["sample_title"], x["sample_description"], design])
    if x["group"] == "main":
        for why, pat in list(EXCLUDE.items()) + [("not raw reads", NOT_RAW), ("amplified", AMPLIFIED)]:
            if re.search(pat, design, re.I):
                return f"library record: {why}", {}
    status, head, _ = fetch(url, method="HEAD")
    if status != 200 or head.get("Content-Length") != x["fastq_bytes"]:
        return f"HEAD {status}, {head.get('Content-Length')} bytes, ENA says {x['fastq_bytes']}", {}
    status, head, body = fetch(url, 0, PEEK - 1)
    if status != 206:
        return f"no range request ({status})", {}
    first = first_record(body)
    if first is None:
        return "first bytes are not FASTQ", {}
    sources = {"run": run_text, "study": study, "file name": files.replace("_", " "), "header": first[0]}
    fields = {"header_form": re.sub(r"[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}", "<read uuid>", first[0])[:160]}
    for k, (v, where) in stated(sources).items():
        fields[k], fields[k + "_in"] = v, where
    hit = re.search(AMPLIFIED, (run_text + " | " + study).replace("_", " "), re.I)
    word = hit.group(0) if hit else "not stated"
    fields["amplification"] = "MDA (library_selection)" if x["library_selection"] == "MDA" else word
    return "", fields


COPY = ["study_accession", "sample_accession", "experiment_accession", "scientific_name", "first_public",
        "instrument_model", "library_selection", "base_count", "read_count", "fastq_bytes", "fastq_md5"]


def cmd_check(a):
    d = eligibility(pd.read_csv(a.table, sep="\t", dtype=str, keep_default_na=False)).set_index("run_accession")
    cand = pd.read_csv(a.candidates, sep="\t", dtype={"draw_rank": int}, keep_default_na=False)
    cand["result"], rows, used = "", [], set()
    for cell, g in cand.groupby("cell", sort=False):
        want = len(g) if cell == "amplified" else PER_CELL
        for i, c in g.iterrows():
            if want == 0:
                break
            if c["study_accession"] in used:
                cand.loc[i, "result"] = "study already drawn in another cell"
                continue
            x = d.loc[c["run_accession"]]
            why, fields = check_one(x)
            cand.loc[i, "result"] = why or "taken"
            print(f"{cell}\t{c['draw_rank']}\t{c['run_accession']}\t{why or 'taken'}", flush=True)
            if not why:
                want -= 1
                used.add(c["study_accession"])
                rows.append({"run": c["run_accession"], "group": x["group"], "env_class": x["env_class"] or "-",
                             "period": x["period"], "draw_rank": c["draw_rank"], **{k: x[k] for k in COPY},
                             "url": "https://" + x["fastq_ftp"], **fields})
        if want:
            print(f"{cell}: {want} runs short", file=sys.stderr)
    pd.DataFrame(rows).to_csv(a.runs, sep="\t", index=False)
    cand.to_csv(a.candidates, sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["query", "draw", "check"])
    ap.add_argument("--table", default="ena_runs.tsv", help="ENA table (not kept in the repository)")
    ap.add_argument("--candidates", default="candidates.tsv")
    ap.add_argument("--runs", default="runs.tsv")
    a = ap.parse_args()
    {"query": cmd_query, "draw": cmd_draw, "check": cmd_check}[a.command](a)


if __name__ == "__main__":
    main()
