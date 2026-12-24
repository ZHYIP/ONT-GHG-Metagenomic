#!/usr/bin/env python3
"""
Find, order and draw the published studies of the label re-analysis. The rules are in README.md, section 1.

  pool    both searches -> pool.tsv, one row per paper, in draw order (ascending md5 of "SEED|doi")
  screen  tests 1 to 4 on every paper: article type, database name, gene name, usable runs in ENA.
          Writes screen.tsv, and <pmcid>.txt for each paper that passes: its title, the methods and data
          paragraphs that name the database or an accession, and the ENA titles. Tests 5 to 7 are read from that
          file, so no number a paper reports is seen while choosing.
  draw    adds the readings (reading.tsv: pmcid, database, used_on, environment, accession, verdict, note) and
          takes the studies -> considered.tsv
  runs    six runs per drawn study -> studies.tsv

Downloads are kept in --cache, one request at a time. No name, e-mail or project detail is sent.
"""
import argparse
import csv
import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

SEED = "20261223"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
ENTREZ = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport"
Q_EPMC = ('("NCycDB" OR "MCycDB" OR "NCyc database" OR "MCyc database" OR "NCycProfiler") '
          'AND OPEN_ACCESS:y AND IN_EPMC:y')
Q_PMC = '("NCycDB"[All Fields] OR "MCycDB"[All Fields]) AND "open access"[filter]'

MIN_SAMPLES, MIN_READS, MIN_LEN = 6, 5_000_000, 100     # samples; read pairs per run; mean read length (bp)
N_STUDIES, PER_ENV, N_RUNS = 10, 3, 6
ENVIRONMENTS = ["soil", "paddy_soil", "sediment", "water", "manure", "wastewater"]
ARTICLE_TYPES = {"research-article", "brief-report", "rapid-communication"}
PLATFORMS = {"ILLUMINA", "BGISEQ", "DNBSEQ"}
DATABASE = re.compile(r"\b[NM]-?C(?:yc|YC)(?:-?[Dd][Bb]|Profiler)?(?:_\w+)?\b")      # not mcyC, a microcystin gene
GENE = re.compile(r"\b(?:nirS|nirK|nosZ|mcr[BCDG]*A|pmo[BC]*A|amo[BC]*A)", re.I)
STUDY_ID = re.compile(r"\b(?:PRJ(?:NA|EB|DB)\d+|[SED]RP\d{6,})\b")
OTHER_ID = re.compile(r"\b(?:[SED]R[RXS]\d{6,}|SAM(?:N|EA|D)\d{6,})\b")
OTHER_ARCHIVE = re.compile(r"\b(?:PRJCA\d+|CRA\d{6}|OE[PXRZ]\d+|CNP\d{7}|mgp\d+|mgm\d+(?:\.\d)?)\b")
METHODS = re.compile(r"method|material|procedure|experiment|metagenom|sequenc|bioinformatic|annotation|"
                     r"availab|accession|data|deposit|statement|declaration", re.I)
NOT_READ = re.compile(r"abstract|introduction|result|discussion|conclusion", re.I)
FIELDS = ["run_accession", "sample_accession", "study_accession", "secondary_study_accession", "study_title",
          "sample_title", "sample_alias", "scientific_name", "library_strategy", "library_source",
          "library_layout", "instrument_platform", "instrument_model", "read_count", "base_count", "fastq_ftp",
          "fastq_bytes", "fastq_md5", "first_public"]


# ------------------------------------------------------------------------------------------- network

def get(url, params=None, tries=6):
    """GET with retries: EBI answers 500 now and then. A 404 is an answer, not an error."""
    if params:
        url += "?" + urllib.parse.urlencode(params)
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                body = r.read()
            time.sleep(2.1 if "ncbi" in url else 0.5)
            return body
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return b""
            wait = 30 if e.code == 429 else 5 * (i + 1)
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            wait = 5 * (i + 1)
        time.sleep(wait)
    sys.exit(f"no answer after {tries} tries: {url}")


def cached(path, url, params=None, ok=lambda b: True):
    if path.exists():
        return path.read_bytes()
    body = get(url, params)
    if body and ok(body):
        path.write_bytes(body)
        return body
    return b""


def is_article(body):
    return b"<article" in body[:3000]


def full_text(pmcid, cache):
    """JATS XML from Europe PMC, or from PMC when Europe PMC does not have it."""
    p = cache / f"{pmcid}.xml"
    return (cached(p, f"{EPMC}/{pmcid}/fullTextXML", ok=is_article)
            or cached(p, f"{ENTREZ}/efetch.fcgi", {"db": "pmc", "id": pmcid[3:], "rettype": "xml"}, ok=is_article))


def ena_runs(accession, cache):
    body = cached(cache / f"{accession}.ena.tsv", ENA,
                  {"accession": accession, "result": "read_run", "fields": ",".join(FIELDS), "format": "tsv",
                   "limit": 0})
    return list(csv.DictReader(body.decode().splitlines(), delimiter="\t"))


# ------------------------------------------------------------------------------------------- pure steps (tested)

def draw_key(doi, pmcid=""):
    return hashlib.md5(f"{SEED}|{(doi or pmcid).lower()}".encode()).hexdigest()


def text_of(e):
    return re.sub(r"\s+", " ", "".join(e.itertext())).strip()


def paragraphs(root):
    """[(section path, text)] of an article, reference list left out."""
    out = []

    def walk(e, path):
        tag = e.tag.split("}")[-1] if isinstance(e.tag, str) else ""
        if tag in ("ref-list", ""):
            return
        if tag in ("p", "title", "td", "th", "caption", "article-title", "meta-value"):
            s = text_of(e)
            if s:
                out.append((" > ".join(path), s))
            return
        if tag == "abstract":
            path = path + ["Abstract"]
        elif tag in ("sec", "notes", "ack", "app", "fn", "custom-meta", "supplementary-material"):
            t = e.find("title") if tag != "custom-meta" else e.find("meta-name")
            path = path + [text_of(t) if t is not None and text_of(t) else e.get("sec-type") or e.get("notes-type") or tag]
        for c in e:
            walk(c, path)

    walk(root, [])
    return out


def readable(section, par):
    """What may be read while choosing: methods and data paragraphs that name the database or an accession.
    One that names the database elsewhere (results, discussion) is shown with every digit masked."""
    if METHODS.search(section) and not NOT_READ.search(section):
        return par if DATABASE.search(par) or STUDY_ID.search(par) or OTHER_ID.search(par) else ""
    return re.sub(r"\d", "#", par) if DATABASE.search(par) else ""


def usable(run):
    """A shotgun metagenome run with two short-read FASTQ files and enough reads."""
    files = [f.rsplit("/", 1)[-1] for f in run["fastq_ftp"].split(";") if f]
    acc, n = run["run_accession"], int(run["read_count"] or 0)
    return (run["library_strategy"] == "WGS" and run["library_source"] == "METAGENOMIC"
            and run["library_layout"] == "PAIRED" and run["instrument_platform"] in PLATFORMS
            and f"{acc}_1.fastq.gz" in files and f"{acc}_2.fastq.gz" in files
            and n >= MIN_READS and int(run["base_count"] or 0) / (2 * n) >= MIN_LEN)


def one_per_sample(runs):
    """The lowest run accession of each sample, in run accession order. Two runs with the same number of reads and of
    bases are the same reads deposited twice: only the first one counts."""
    key = lambda r: (len(r["run_accession"]), r["run_accession"])      # noqa: E731  (SRR9... before SRR10...)
    samples, reads, out = set(), set(), []
    for r in sorted(runs, key=key):
        size = (r["read_count"], r["base_count"])
        if r["sample_accession"] not in samples and size not in reads:
            out.append(r)
        samples.add(r["sample_accession"])
        reads.add(size)
    return out


def evenly(items, k=N_RUNS):
    """k items at evenly spaced places of an ordered list: middle of each of k equal parts."""
    n = len(items)
    return list(items) if n <= k else [items[int((i + 0.5) * n / k)] for i in range(k)]


def draw(papers):
    """First N_STUDIES papers that pass, in order, at most PER_ENV of one environment; then, if the list ends
    before N_STUDIES, the ones left out for their environment, in the same order. Reads are used once: a paper
    on an ENA study that is already in is left out. Returns the papers taken and those that had to be read."""
    taken, env, used, must_read = [], {}, set(), papers
    for limit in (PER_ENV, len(papers)):
        for i, p in enumerate(papers):
            if len(taken) == N_STUDIES:
                break
            acc = set(p["accession"].split(","))
            if p["verdict"] == "pass" and p not in taken and not acc & used and env.get(p["environment"], 0) < limit:
                taken.append(p)
                used |= acc
                env[p["environment"]] = env.get(p["environment"], 0) + 1
                if len(taken) == N_STUDIES and limit == PER_ENV:
                    must_read = papers[:i + 1]
    return sorted(taken, key=lambda p: int(p["order"])), must_read


# ------------------------------------------------------------------------------------------- commands

def write(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def cmd_pool(a):
    def search(query):
        body = json.loads(get(f"{EPMC}/search", {"query": query, "format": "json", "pageSize": 1000,
                                                 "resultType": "lite"}))
        if body["hitCount"] > 1000:
            sys.exit("more than 1000 hits: page the search")
        return body["hitCount"], body["resultList"]["result"]

    n_epmc, hits = search(Q_EPMC)
    ids = json.loads(get(f"{ENTREZ}/esearch.fcgi", {"db": "pmc", "term": Q_PMC, "retmode": "json",
                                                    "retmax": 1000}))["esearchresult"]["idlist"]
    pmc = {f"PMC{i}" for i in ids}
    rows = {r["pmcid"]: dict(r, found_in="epmc") for r in hits if r.get("pmcid")}
    print(f"Europe PMC {n_epmc} hits ({len(rows)} with a PMCID), PMC {len(ids)} hits", file=sys.stderr)
    rest = sorted(pmc - set(rows))
    for i in range(0, len(rest), 40):
        for r in search(" OR ".join(f"PMCID:{x}" for x in rest[i:i + 40]))[1]:
            if r.get("pmcid") in pmc:
                rows[r["pmcid"]] = dict(r, found_in="pmc")
    for x in pmc:
        if x not in rows:       # known to PMC only
            rows[x] = {"pmcid": x, "found_in": "pmc", "title": "(no Europe PMC record)"}
        elif rows[x]["found_in"] == "epmc":
            rows[x]["found_in"] = "both"
    out = sorted(rows.values(), key=lambda r: draw_key(r.get("doi"), r["pmcid"]))
    for i, r in enumerate(out, 1):
        r.update(order=i, doi=(r.get("doi") or "").lower(), year=r.get("pubYear", ""),
                 journal=r.get("journalTitle", ""), type=r.get("pubType", ""))
    write(a.out, out, ["order", "doi", "pmcid", "year", "journal", "title", "type", "found_in"])
    print(f"{len(out)} papers -> {a.out}", file=sys.stderr)


def cmd_screen(a):
    a.cache.mkdir(parents=True, exist_ok=True)
    out = []
    for r in read(a.pool):
        r.update(status="", accessions="", samples="")
        xml = full_text(r["pmcid"], a.cache)
        if not xml:
            r["status"] = "1 no open full text"
        else:
            root = ET.fromstring(xml)
            art = root if root.tag == "article" else root.find(".//article")
            pars = paragraphs(art)
            body = [(s, t) for s, t in pars if not s.startswith("Abstract")]
            whole = "\n".join(t for _, t in pars)
            studies = sorted(set(STUDY_ID.findall(whole)))
            others = sorted(set(OTHER_ID.findall(whole)))
            preprint = "preprint" in r["type"].lower() or art.get("article-type") == "preprint"
            if "retracted" in r["type"].lower():
                r["status"] = "1 retracted"
            elif art.get("article-type") not in ARTICLE_TYPES or preprint:
                r["status"] = f"1 not a journal research article ({art.get('article-type')})"
            elif not any(DATABASE.search(t) for _, t in body):
                r["status"] = "2 database named only in the abstract or the references"
            elif not GENE.search(whole):
                r["status"] = "3 none of the six genes named"
            elif not studies and not others:
                gsa = sorted(set(OTHER_ARCHIVE.findall(whole)))
                r["status"] = "4 no INSDC accession in the text" + (f" ({', '.join(gsa[:3])})" if gsa else "")
            else:
                found, titles = {}, {}
                for acc in studies + others[:1] + others[-1:]:
                    runs = ena_runs(acc, a.cache)
                    if runs and acc not in studies:      # a run or sample: look at its whole study
                        acc = runs[0]["study_accession"]
                        runs = ena_runs(acc, a.cache)
                    if runs:
                        key = runs[0]["study_accession"]
                        found[key] = len(one_per_sample([x for x in runs if usable(x)]))
                        titles[key] = (runs[0]["study_title"], len(runs),
                                       [x["sample_title"] or x["sample_alias"] for x in runs][:12])
                good = {k: n for k, n in found.items() if n >= MIN_SAMPLES}
                r["accessions"] = ",".join(sorted(good)) or ",".join(studies + others)[:200]
                r["samples"] = ",".join(str(good[k]) for k in sorted(good))
                if not good:
                    r["status"] = (f"4 fewer than {MIN_SAMPLES} usable samples in ENA "
                                   f"({', '.join(f'{k}: {n}' for k, n in sorted(found.items())) or 'no public run'})")
                else:
                    r["status"] = "read"
                    with open(a.cache / f"{r['pmcid']}.txt", "w") as fh:
                        fh.write(f"{r['order']}  {r['doi']}  {r['pmcid']}  {r['year']}  {r['journal']}\n{r['title']}\n")
                        for k in sorted(good):
                            fh.write(f"\nENA {k}: {titles[k][0]} | {titles[k][1]} runs, {good[k]} usable samples | "
                                     f"{'; '.join(titles[k][2])}\n")
                        for s, t in body:
                            t = readable(s, t)
                            if t:
                                fh.write(f"\n[{s}]\n{t}\n")
        out.append(r)
        print(r["order"], r["pmcid"], r["status"], sep="\t", file=sys.stderr)
    write(a.out, out, ["order", "doi", "pmcid", "year", "journal", "title", "found_in", "accessions", "samples",
                       "status"])


def cmd_draw(a):
    reading = {r["pmcid"]: r for r in read(a.reading)}
    papers = read(a.screen)
    for p in papers:
        rd = reading.get(p["pmcid"], {})
        for c in ("database", "used_on", "environment", "accession", "note"):
            p[c] = rd.get(c, "")
        if p["status"] != "read":
            p["verdict"], p["note"] = "out", p["status"]
        elif not rd:
            p["verdict"] = "not read"
        else:
            p["verdict"] = rd["verdict"]
            if p["verdict"] == "pass" and p["environment"] not in ENVIRONMENTS:
                sys.exit(f"{p['pmcid']}: environment {p['environment']!r} is not one of {ENVIRONMENTS}")
    taken, must_read = draw(papers)
    missing = [p["pmcid"] for p in must_read if p["verdict"] == "not read"]
    if missing:
        sys.exit(f"read these first: {', '.join(missing)}")
    n = 0
    for p in papers:
        p["study"] = ""
        if p in taken:
            n += 1
            p["study"], p["decision"], p["reason"] = f"S{n:02d}", "in", p["note"]
        elif p["verdict"] == "pass":
            p["decision"], p["reason"] = "passes, not drawn", p["note"]
        elif p["verdict"] == "not read":
            p["decision"], p["reason"] = "not read", f"{N_STUDIES} studies were complete before it"
        else:
            p["decision"], p["reason"] = "out", p["note"]
    write(a.out, papers, ["order", "study", "decision", "reason", "doi", "pmcid", "year", "journal", "title",
                          "database", "used_on", "environment", "accession", "found_in"])
    print(f"{n} studies drawn", file=sys.stderr)


def cmd_runs(a):
    a.cache.mkdir(parents=True, exist_ok=True)
    out = []
    for p in read(a.considered):
        if p["decision"] != "in":
            continue
        runs = one_per_sample([x for acc in p["accession"].split(",") for x in ena_runs(acc, a.cache) if usable(x)])
        for r in evenly(runs):
            i = [f.rsplit("/", 1)[-1] for f in r["fastq_ftp"].split(";")].index(f"{r['run_accession']}_1.fastq.gz")
            out.append({"study": p["study"], "doi": p["doi"], "accession": r["study_accession"],
                        "environment": p["environment"], "database": p["database"], "used_on": p["used_on"],
                        "run": r["run_accession"], "sample": r["sample_accession"],
                        "sample_title": r["sample_title"] or r["sample_alias"], "samples_in_study": len(runs),
                        "instrument": r["instrument_model"], "read_pairs": r["read_count"],
                        "read_len": round(int(r["base_count"]) / (2 * int(r["read_count"]))),
                        "url": "https://" + r["fastq_ftp"].split(";")[i], "bytes": r["fastq_bytes"].split(";")[i],
                        "md5": r["fastq_md5"].split(";")[i], "ena_title": r["study_title"]})
    write(a.out, out, list(out[0]))
    print(f"{len(out)} runs of {len({r['study'] for r in out})} studies -> {a.out}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn, opts in (("pool", cmd_pool, ["out"]), ("screen", cmd_screen, ["pool", "cache", "out"]),
                           ("draw", cmd_draw, ["screen", "reading", "out"]),
                           ("runs", cmd_runs, ["considered", "cache", "out"])):
        p = sub.add_parser(name)
        for o in opts:
            p.add_argument(f"--{o}", type=Path, required=True)
        p.set_defaults(fn=fn)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
