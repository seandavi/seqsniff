"""Gather Methods evidence for a study: ENA run summary, linked papers, and the
sentences in the papers' full text that describe library preparation and sequencing.

Output is a Markdown dossier per study (benchmark/evidence/<study>.md) that a person
reads to decide labels; nothing here decides a label.
"""

from __future__ import annotations

import html
import json
import os
import re
import urllib.parse
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

from .reads import ena_filereport, http_get

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
KEYWORDS = re.compile(
    r"16S|18S|ITS[12]?\b|internal transcribed|amplicon|primer|515F|806R|341F|785R|27F|338R|"
    r"V[1-9]\s*[-–]\s*V?[1-9]|V[1-9] region|hypervariable|shotgun|metagenom|metatranscriptom|"
    r"Nextera|TruSeq|KAPA|NEBNext|library|libraries|MiSeq|HiSeq|NovaSeq|NextSeq|Ion Torrent|"
    r"Ion Proton|\bS5\b|454|pyrosequenc|PacBio|Nanopore|MinION|DNBSEQ|BGISEQ|MGISEQ|"
    r"blank|negative control|mock|spike|ZymoBIOMICS|PhiX|rRNA depletion|Ribo-Zero|"
    r"deposited|accession|BioProject|\bSRA\b|\bENA\b|PRJ[EN][AB]?\d+",
    re.I,
)


def _epmc_search(query: str) -> list[dict[str, str]]:
    q = urllib.parse.urlencode(
        {"query": query, "format": "json", "resultType": "lite", "pageSize": 50}
    )
    d = json.loads(http_get(f"{EPMC}/search?{q}"))
    return [
        {k: str(r.get(k, "")) for k in ("pmid", "pmcid", "doi", "title", "pubYear", "journalTitle")}
        for r in d["resultList"]["result"]
    ]


def _ncbi_pubmed_links(accession: str) -> list[str]:
    """PubMed IDs the submitter linked to a BioProject in NCBI."""
    eu = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
    ids = json.loads(http_get(f"{eu}/esearch.fcgi?db=bioproject&term={accession}&retmode=json"))
    uids = ids["esearchresult"]["idlist"]
    if not uids:
        return []
    d = json.loads(
        http_get(f"{eu}/elink.fcgi?dbfrom=bioproject&db=pubmed&id={uids[0]}&retmode=json")
    )
    return [
        x for ls in d.get("linksets", []) for db in ls.get("linksetdbs", []) for x in db["links"]
    ]


def papers_citing(accession: str) -> list[dict[str, str]]:
    """Papers that mention `accession`: Europe PMC's text-mined accessions, a quoted
    full-text search, and PubMed links the submitter attached to the BioProject."""
    found = _epmc_search(f"ACCESSION_ID:{accession}") + _epmc_search(f'"{accession}"')
    try:
        for pmid in _ncbi_pubmed_links(accession):
            found += _epmc_search(f"EXT_ID:{pmid} AND SRC:MED")
    except Exception:  # noqa: BLE001 - NCBI is a bonus source
        pass
    seen: dict[str, dict[str, str]] = {}
    for p in found:
        seen.setdefault(p["doi"] or p["pmid"] or p["title"], p)
    return list(seen.values())


def fulltext_paragraphs(pmcid: str) -> list[tuple[str, str]]:
    """(section title, paragraph text) pairs from open-access JATS full text.

    Tries Europe PMC, then NCBI PMC (efetch), which serves the same JATS XML.
    """
    sources = [
        f"{EPMC}/{pmcid}/fullTextXML",
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid.removeprefix('PMC')}",
    ]
    root = None
    for url in sources:
        try:
            root = ET.fromstring(http_get(url, tries=1, timeout=3))
            if root.find(".//body") is not None:
                break
        except Exception:  # noqa: BLE001 - not open access here, or service down
            continue
    if root is None or root.find(".//body") is None:
        return _pmc_html_paragraphs(pmcid)
    out: list[tuple[str, str]] = []

    def walk(el: ET.Element, title: str) -> None:
        t = el.find("title")
        if el.tag == "sec" and t is not None:
            title = " ".join("".join(t.itertext()).split())
        for ch in el:
            if ch.tag == "p":
                out.append((title, " ".join("".join(ch.itertext()).split())))
            elif ch.tag not in ("title", "ref-list", "table-wrap", "fig"):
                walk(ch, title)

    for part in ("body", "back"):
        el = root.find(f".//{part}")
        if el is not None:
            walk(el, part)
    return out


METHODS_SECTION = re.compile(
    r"method|material|sequenc|librar|amplif|PCR|extract|availab|accession", re.I
)


def _pmc_html_paragraphs(pmcid: str) -> list[tuple[str, str]]:
    """Fallback for publishers that block JATS XML: headings and paragraphs from PMC's HTML."""
    try:
        page = http_get(
            f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/", tries=1, timeout=3
        ).decode(errors="ignore")
    except Exception:  # noqa: BLE001
        return []
    out: list[tuple[str, str]] = []
    title = "body"
    for m in re.finditer(r"<(h[2-4]|p)\b[^>]*>(.*?)</\1>", page, re.S):
        text = " ".join(html.unescape(re.sub(r"<[^>]+>", "", m.group(2))).split())
        if m.group(1) == "p":
            out.append((title, text))
        else:
            title = text
    return out


def key_sentences(paras: list[tuple[str, str]], limit: int = 60) -> list[tuple[str, str]]:
    """Keyword sentences, Methods-like sections first, in document order within each group."""
    sents: list[tuple[str, str]] = []
    for title, p in paras:
        for s in re.split(r"(?<=[.;])\s+(?=[A-Z(])", p):
            if KEYWORDS.search(s) and len(s) < 1200:
                sents.append((title, s))
    sents.sort(key=lambda ts: not METHODS_SECTION.search(ts[0]))  # stable sort
    return sents[:limit]


def run_summary(runs: list[dict[str, str]]) -> list[tuple[tuple[str, ...], int]]:
    keys = (
        "library_strategy",
        "library_selection",
        "library_source",
        "instrument_model",
        "library_layout",
        "scientific_name",
    )
    return Counter(tuple(r.get(k, "") for k in keys) for r in runs).most_common()


DEPOSIT = re.compile(r"deposit|submit|availab|accession|upload|archived", re.I)


def is_primary(study: str, paras: list[tuple[str, str]]) -> bool:
    """A paper is treated as primary if a sentence names the accession as where data went."""
    return any(
        study in p and DEPOSIT.search(p) and re.search(r"\b(we|were|was|have been|has been)\b", p)
        for _, p in paras
    )


PMC_LAKE = Path(os.environ.get("SEQSNIFF_PMC", "/data/davsean/seqsniff-ref/pmc"))


def lake_section(study: str, pmc_dir: Path = PMC_LAKE) -> list[str]:
    """Evidence from a PMC OA export (scripts/lake_pmc_evidence.py): the sentences naming
    the accession, then keyword sentences from the Methods of each paper that does."""
    import polars as pl

    mpath = pmc_dir / "mentions.parquet"
    if not mpath.exists():
        return []
    m = pl.read_parquet(mpath).filter(pl.col("accession") == study)
    if m.is_empty():
        return ["## PMC OA (cdsci-lake export)", "", "No PMC OA paper mentions this accession."]
    ps = pl.read_parquet(pmc_dir / "passages.parquet")
    out = ["## PMC OA (cdsci-lake export)", ""]
    # Papers with a deposit-style sentence first: those are likely the data's own paper.
    m = m.with_columns(
        deposit=pl.col("sentence").str.contains(
            r"(?i)deposit|submitted|generated|have been|has been|are available|is available"
        )
    )
    order = (
        m.group_by("pmcid").agg(pl.col("deposit").any()).sort("deposit", "pmcid", descending=True)
    )
    for pmcid, dep in order.iter_rows():
        mm = m.filter(pl.col("pmcid") == pmcid)
        doi, title = mm["doi"][0], mm["title"][0]
        out += [f"### {pmcid} doi:{doi}{' (deposit sentence)' if dep else ''}", f"{title}", ""]
        out += [
            f"- mention [{r['section_type']}]: {r['sentence']}"
            for r in mm.unique("sentence").iter_rows(named=True)
        ]
        paras = [
            (r["section_type"], r["text"])
            for r in ps.filter((pl.col("pmcid") == pmcid) & (pl.col("section_type") == "METHODS"))
            .sort("passage_index")
            .iter_rows(named=True)
        ]
        if dep:
            out += [f"- *{t}*: {x}" for t, x in key_sentences(paras, limit=40)]
        out.append("")
    return out


def dossier(study: str, dois: list[str] | None = None, max_fetch: int = 6) -> str:
    runs = ena_filereport(study)
    lines = [
        f"# {study}",
        "",
        f"{len(runs)} runs in ENA.",
        "",
        "| strategy | selection | source | instrument | layout | organism | runs |",
        "|---|---|---|---|---|---|---|",
    ]
    lines += [f"| {' | '.join(k)} | {n} |" for k, n in run_summary(runs)]
    aliases = sorted({r.get("sample_alias", "") for r in runs})
    lines += [
        "",
        f"Sample aliases ({len(aliases)}), first 15: `" + "`, `".join(aliases[:15]) + "`",
        "",
    ]
    lake = lake_section(study)
    lines += lake + [""]
    papers = sorted(papers_citing(study), key=lambda p: p["pubYear"])
    given = [x for d in dois or [] for x in _epmc_search(f'DOI:"{d}"')[:1]]
    lines += ["## Papers mentioning the accession (oldest first)", ""]
    lines += [
        f"- {p['pubYear']} {p['title']} ({p['journalTitle']}) doi:{p['doi']} {p['pmcid']}"
        for p in papers
    ]
    lines += [f"- given: {p['pubYear']} {p['title']} doi:{p['doi']} {p['pmcid']}" for p in given]
    # Curator-given DOIs first, then papers oldest-first; keep those that look primary.
    fetched = 0
    seen: set[str] = set()
    for p in given + [p for p in papers if p["pmcid"]]:
        if not p["pmcid"] or p["pmcid"] in seen or fetched >= max_fetch:
            continue
        seen.add(p["pmcid"])
        fetched += 1
        paras = fulltext_paragraphs(p["pmcid"])
        primary = is_primary(study, paras)
        if not (primary or p in given):
            continue
        tag = "primary" if primary else "given"
        lines += ["", f"## {p['pmcid']} ({tag}): {p['title']}", f"doi:{p['doi']}", ""]
        lines += [f"- *{t}*: {s}" for t, s in key_sentences(paras)] or [
            "(no open-access full text)"
        ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> None:
    import argparse

    import polars as pl

    ap = argparse.ArgumentParser(prog="seqsniff-cal-evidence")
    ap.add_argument("studies", nargs="*", help="default: every study in --candidates")
    ap.add_argument("--candidates", default="../benchmark/candidates.tsv")
    ap.add_argument("-o", "--outdir", default="../benchmark/evidence")
    a = ap.parse_args(argv)
    cand = pl.read_csv(a.candidates, separator="\t")
    dois: dict[str, list[str]] = {
        r["study"]: str(r.get("primary_doi") or "").split() for r in cand.iter_rows(named=True)
    }
    Path(a.outdir).mkdir(parents=True, exist_ok=True)
    for s in a.studies or list(dois):
        path = Path(a.outdir) / f"{s}.md"
        try:
            path.write_text(dossier(s, dois.get(s)))
        except Exception as e:  # noqa: BLE001 - keep going; rerun the study later
            print(f"{s}: {type(e).__name__}: {e}")
            continue
        print(path)


if __name__ == "__main__":
    main()
