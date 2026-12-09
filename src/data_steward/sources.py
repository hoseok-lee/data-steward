"""Where datasets come from: GEO, SRA/ENA, CELLxGENE, ArrayExpress/BioStudies,
figshare, Zenodo, the Human Cell Atlas, Synapse, and plain URLs.

`parse` turns what someone typed into a canonical key without touching the
network, so the "already downloaded?" check can run first. (The one exception
is a DOI from a repository stew doesn't recognise by its prefix: parse asks
doi.org where it points, which is a single small request.) `resolve` then asks
the remote side what files there are."""

from __future__ import annotations

import html
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field

from . import util, vocab

USER_AGENT = "data-steward (stew; lab dataset catalogue)"
TIMEOUT = 60
UUID = r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}"
RAW_KINDS = ("geo", "hca")  # sources that have both processed files and raw reads

KINDS_HELP = ("a GEO accession (GSE…/GSM…), an SRA/ENA accession (SRP…, SRR…, PRJNA…, ERP…), "
              "an ArrayExpress/BioStudies accession (E-MTAB-…), cellxgene:<collection id>, "
              "hca:<project id>, figshare:<id>, zenodo:<id>, a Synapse ID (syn…), a dataset DOI (10.…), "
              "or an http(s)/ftp URL")


class SourceError(ValueError):
    pass


@dataclass
class Source:
    kind: str                 # geo, sra, cellxgene, biostudies, figshare, zenodo, hca, synapse or url
    key: str                  # canonical identity, e.g. geo:GSE123, zenodo:456, url:https://...
    display: str              # what is stored and shown: GSE123, zenodo:456, the URL
    accession: str | None = None
    url: str | None = None
    raw: bool = False         # the raw reads of a GEO series / HCA project rather than its processed files
    related: list[str] = field(default_factory=list)  # keys of collections that contain this one

    @property
    def folder(self) -> str:
        """Folder name under downloads/<kind>/."""
        base = self.accession or util.slug(self.url.rsplit("/", 1)[-1]) or "download"
        return f"{base}-raw" if self.raw else base

    def mention_words(self) -> list[str]:
        """Words that, in a dataset's study, name or path, suggest it is this data."""
        a = self.accession
        if not a:
            return []
        if self.kind in ("zenodo", "figshare"):
            return [f"{self.kind}{sep}{a}" for sep in ("", ".", "-", "_", ":")]
        if self.kind == "synapse":
            return [a.split(".")[0]]  # syn123.4 is a version of syn123
        return [a]


def _make(kind: str, acc: str, raw: bool = False) -> Source:
    if raw and kind not in RAW_KINDS + ("sra",):
        raise SourceError(f"--raw only applies to GEO and HCA (and SRA is always raw reads), not {kind}")
    raw = raw and kind in RAW_KINDS
    display = acc if kind in ("geo", "sra", "biostudies", "synapse") else f"{kind}:{acc}"
    if raw:
        display += ":raw"
    return Source(kind, f"{kind}:{acc}" + (":raw" if raw else ""), display, accession=acc, raw=raw)


_PATTERNS = (
    ("geo", re.compile(r"^((?:GSE|GSM)\d+)$", re.I), str.upper),
    ("sra", re.compile(r"^((?:[SED]R[PXRS]|PRJ(?:NA|EB|DB))\d+)$", re.I), str.upper),
    ("biostudies", re.compile(r"^(E-[A-Z]{4}-\d+|S-[A-Z]+\d+)$", re.I), str.upper),
    ("zenodo", re.compile(r"^(?:zenodo[:.]?|(?:https?://(?:dx\.)?doi\.org/)?10\.5281/zenodo\.)(\d+)$", re.I), str),
    ("figshare", re.compile(r"^(?:figshare[:.]?|(?:https?://(?:dx\.)?doi\.org/)?10\.6084/m9\.figshare\.)(\d+)(?:\.v\d+)?$",
                            re.I), str),
    ("figshare", re.compile(r"^figshare[:.]?(c\.?\d+)$", re.I), lambda a: "c" + a.lower().lstrip("c.")),
    ("cellxgene", re.compile(rf"^cellxgene:({UUID})$", re.I), str.lower),
    ("hca", re.compile(rf"^hca:({UUID})$", re.I), str.lower),
    ("synapse", re.compile(r"^(?:synapse:)?(syn\d+(?:\.\d+)?)$", re.I), str.lower),
)
# synapse.org pages put the ID in the fragment (#!Synapse:syn123), which normalize_url drops.
_SYNAPSE_URL = re.compile(r"^https?://(?:www\.)?synapse\.org/.*?\bSynapse:(syn\d+(?:\.\d+)?)\b", re.I)


_DOI = re.compile(r"^(?:doi:\s*|https?://(?:dx\.)?doi\.org/)?(10\.\d{4,9}/\S+)$", re.I)
# DOIs whose repository is known from the DOI itself (no network needed)
_DOI_KNOWN = (
    ("zenodo", re.compile(r"^10\.5281/zenodo\.(\d+)$", re.I), str),
    # figshare and figshare+ (10.25452), articles and collections; .vN versions map to the item
    ("figshare", re.compile(r"^10\.(?:6084/m9\.|25452/)figshare(?:\.plus)?\.(c\.\d+|\d+)(?:\.v\d+)?$", re.I),
     lambda a: "c" + a[2:] if a.lower().startswith("c.") else a),
)


def doi_target(doi: str) -> str | None:
    """Where a DOI points, from the doi.org handle API (no landing page is fetched)."""
    try:
        d = get_json(f"https://doi.org/api/handles/{urllib.parse.quote(doi, safe='/')}?type=URL")
    except SourceError:
        return None
    for v in (d or {}).get("values") or []:
        if v.get("type") == "URL":
            return (v.get("data") or {}).get("value")
    return None


def _from_doi(doi: str, raw: bool) -> Source:
    doi = urllib.parse.unquote(doi).rstrip(".")
    for kind, pat, norm in _DOI_KNOWN:
        m = pat.match(doi)
        if m:
            return _make(kind, norm(m.group(1)), raw)
    target = doi_target(doi)
    if not target:
        raise SourceError(f"doi.org doesn't know DOI {doi} (or couldn't be reached)")
    src = _from_url(normalize_url(target), raw)
    if src.kind == "url":
        raise SourceError(f"DOI {doi} points to {target}, a web page rather than a repository stew knows. "
                          f"Give stew the repository accession or the file URLs instead.")
    return src


def normalize_url(url: str) -> str:
    u = urllib.parse.urlsplit(url.strip())
    scheme, host = u.scheme.lower(), (u.hostname or "").lower()
    if host in ("ftp.ncbi.nlm.nih.gov", "ftp.sra.ebi.ac.uk", "ftp.ebi.ac.uk") and scheme == "ftp":
        scheme = "https"  # the same files are served over https
    port = f":{u.port}" if u.port and (scheme, u.port) not in (("http", 80), ("https", 443), ("ftp", 21)) else ""
    path = u.path if u.path in ("", "/") else u.path.rstrip("/")
    return urllib.parse.urlunsplit((scheme, host + port, path, u.query, ""))


def _from_url(url: str, raw: bool) -> Source:
    u = urllib.parse.urlsplit(url)
    host, path = u.hostname or "", u.path
    q = urllib.parse.parse_qs(u.query)
    segs = [s for s in path.split("/") if s]

    def file_in(kind, acc):
        src = Source("url", f"url:{url}", url, url=url)
        src.related.append(f"{kind}:{acc}")
        return src

    if host.endswith("ncbi.nlm.nih.gov"):
        if path.endswith("acc.cgi") and q.get("acc") and re.match(r"^(GSE|GSM)\d+$", q["acc"][0], re.I):
            return _make("geo", q["acc"][0].upper(), raw)
        m = re.match(r"^/geo/(?:series|samples)/[^/]+/((?:GSE|GSM)\d+)(/.*)?$", path, re.I)
        if m:
            rest = (m.group(2) or "").strip("/")
            return _make("geo", m.group(1).upper(), raw) if rest in ("", "suppl") else file_in("geo", m.group(1).upper())
        if len(segs) >= 2 and segs[0] in ("bioproject", "sra") and re.match(r"^(PRJ|[SED]R)", segs[1], re.I):
            return _make("sra", segs[1].upper())
        if segs[:1] == ["sra"] and q.get("term"):
            return _make("sra", q["term"][0].upper())
    if host == "www.ebi.ac.uk":
        if "ena" in segs and segs[-1:] and re.match(r"^(PRJ|[SED]R[PXRS])\w+$", segs[-1], re.I):
            return _make("sra", segs[-1].upper())
        if ("biostudies" in segs or "arrayexpress" in segs) and segs and re.match(r"^(E-[A-Z]{4}-\d+|S-[A-Z]+\d+)$",
                                                                                     segs[-1], re.I):
            return _make("biostudies", segs[-1].upper())
    if host in ("zenodo.org", "www.zenodo.org"):
        m = re.match(r"^/(?:api/)?records?/(\d+)(/.*)?$", path)
        if m:
            return _make("zenodo", m.group(1)) if not (m.group(2) or "").strip("/") else file_in("zenodo", m.group(1))
    if host.endswith("figshare.com") and "articles" in segs:
        nums = [s for s in segs[segs.index("articles") + 1:] if s.isdigit()]
        if nums:
            return _make("figshare", nums[0])
    if host.endswith("figshare.com") and "collections" in segs:
        nums = [s for s in segs[segs.index("collections") + 1:] if s.isdigit()]
        if nums:
            return _make("figshare", "c" + nums[0])
    if host == "cellxgene.cziscience.com" and len(segs) >= 2 and segs[0] == "collections":
        return _make("cellxgene", segs[1].lower())
    if host.endswith("humancellatlas.org") and "projects" in segs:
        i = segs.index("projects")
        if i + 1 < len(segs) and re.match(UUID, segs[i + 1], re.I):
            return _make("hca", segs[i + 1].lower(), raw)
    if host in ("doi.org", "dx.doi.org") and path.lstrip("/").startswith("10."):
        return _from_doi(path.lstrip("/"), raw)
    if raw:
        raise SourceError("--raw only applies to GEO and HCA sources")
    return Source("url", f"url:{url}", url, url=url)


def parse(text: str, raw: bool = False) -> Source:
    s = text.strip()
    if s.lower().endswith(":raw"):
        s, raw = s[:-4], True
    for kind, pat, norm in _PATTERNS:
        m = pat.match(s)
        if m:
            return _make(kind, norm(m.group(1)), raw)
    m = _DOI.match(s)
    if m:
        return _from_doi(m.group(1), raw)
    m = _SYNAPSE_URL.match(s)
    if m:
        return _make("synapse", m.group(1).lower(), raw)
    if not re.match(r"^(https?|ftp)://", s, re.I):
        raise SourceError(f"'{text}' is not {KINDS_HELP}")
    return _from_url(normalize_url(s), raw)


# --- remote side ----------------------------------------------------------------------

@dataclass
class RemoteFile:
    name: str
    url: str
    size: int | None = None
    md5: str | None = None
    sha256: str | None = None
    resolve: object = None   # callable giving a fresh download URL (signed URLs), if needed


@dataclass
class Remote:
    title: str | None = None
    species: str | None = None
    organ: str | None = None
    platform: str | None = None
    modalities: set[str] = field(default_factory=set)
    study: str | None = None
    files: list[RemoteFile] = field(default_factory=list)
    parents: list[str] = field(default_factory=list)   # keys of collections containing (or equal to) this
    note: str | None = None


def request(url: str, method: str = "GET", headers: dict | None = None):
    req = urllib.request.Request(url, method=method, headers={"User-Agent": USER_AGENT, **(headers or {})})
    return urllib.request.urlopen(req, timeout=TIMEOUT)


def get_text(url: str) -> str:
    try:
        with request(url) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        raise SourceError(f"{url} answered {e.code} {e.reason}")
    except (urllib.error.URLError, TimeoutError, OSError) as e:
        raise SourceError(f"cannot reach {url}: {getattr(e, 'reason', e)}")


def get_json(url: str):
    text = get_text(url)
    try:
        return json.loads(text) if text.strip() else None
    except ValueError:
        raise SourceError(f"{url} returned something that isn't JSON")


def head(url: str) -> tuple[int | None, str | None]:
    """Size and file name a URL would download, where the server says."""
    try:
        with request(url, "HEAD") as r:
            size = r.headers.get("Content-Length")
            cd = r.headers.get("Content-Disposition") or ""
    except (urllib.error.URLError, TimeoutError, OSError, ValueError):
        return None, None
    m = re.search(r"filename\*?=(?:UTF-8'')?\"?([^\";]+)\"?", cd)
    return (int(size) if size and size.isdigit() else None), (urllib.parse.unquote(m.group(1)) if m else None)


def sizes(files: list[RemoteFile]) -> None:
    """Fills in unknown sizes, asking the server about several files at once."""
    todo = [f for f in files if f.size is None]
    if not todo:
        return
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(8) as pool:
        for f, (size, _) in zip(todo, pool.map(lambda f: head(f.url), todo)):
            f.size = size


# --- folder listings (Apache/nginx "Index of" pages, python -m http.server) -------------------------

_INDEX_TITLE = re.compile(r"<(?:title|h1)>\s*(?:Index of|Directory listing for)\b", re.I)
_HREF = re.compile(r"<a\s[^>]*?href\s*=\s*[\"']([^\"']+)[\"']", re.I)
MAX_DEPTH = 20


def folder_listing(url: str) -> tuple[str, str] | None:
    """(final URL, page) when `url` is a web server's folder listing, else None.
    Only an HTML answer is read, so asking about a big file costs nothing."""
    if not url.lower().startswith(("http://", "https://")):
        return None
    try:
        with request(url) as r:
            if r.headers.get_content_type() != "text/html":
                return None
            final = r.geturl()
            text = r.read(4 << 20).decode("utf-8", "replace")
    except (urllib.error.URLError, TimeoutError, OSError, ValueError):
        return None
    if not _INDEX_TITLE.search(text):
        return None
    return (final if final.endswith("/") else final + "/"), text


def crawl_listing(url: str, text: str | None = None, prefix: str = "", max_depth: int = MAX_DEPTH) -> list[RemoteFile]:
    """Every file below the folder listing at `url` (down to `max_depth` subfolders),
    named by its path relative to it (plus `prefix`). Follows only links that lead
    further down: never the parent folder, sort-order links or other sites."""
    files: list[RemoteFile] = []
    seen: set[str] = set()

    def walk(page: str, text: str, rel: str, depth: int):
        here = urllib.parse.urlsplit(page)
        for href in _HREF.findall(text):
            href = html.unescape(href)
            if href.startswith(("?", "#")) or href.lower().startswith(("mailto:", "javascript:")):
                continue
            link = urllib.parse.urlsplit(urllib.parse.urljoin(page, href))
            if (link.scheme, link.netloc) != (here.scheme, here.netloc) or link.query:
                continue
            if not link.path.startswith(here.path) or link.path == here.path:
                continue  # the parent folder, the site root, or this page itself
            sub = urllib.parse.unquote(link.path[len(here.path):])
            full = urllib.parse.urlunsplit((link.scheme, link.netloc, link.path, "", ""))
            if full in seen:
                continue
            seen.add(full)
            if sub.endswith("/"):
                if depth < max_depth:
                    walk(full, get_text(full), rel + sub, depth + 1)
            else:
                files.append(RemoteFile(rel + sub, full))

    if not url.endswith("/"):
        url += "/"
    walk(url, get_text(url) if text is None else text, prefix, 0)
    sizes(files)
    return files


def _one(values) -> str | None:
    s = {v for v in values if v}
    return s.pop() if len(s) == 1 else None


def _organ(labels) -> str | None:
    return _one(vocab.infer_organ(vocab.tokens(t)) for t in labels)


_STRATEGY = {"rna-seq": "rna", "scrna-seq": "rna", "snrna-seq": "rna", "atac-seq": "atac", "bisulfite-seq": "methylation",
             "wgs": "dna", "wxs": "dna", "targeted-capture": "dna", "expression profiling": "rna",
             "methylation profiling": "methylation"}


def _strategy_modalities(values) -> set[str]:
    return {m for v in values for k, m in _STRATEGY.items() if v.lower().startswith(k)}


# --- GEO -------------------------------------------------------------------------------------

def _geo_fields(acc: str) -> dict[str, list[str]]:
    text = get_text(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=brief")
    fields: dict[str, list[str]] = {}
    for line in text.splitlines():
        m = re.match(r"^!(\w+) = (.*)$", line)
        if m:
            fields.setdefault(m.group(1), []).append(m.group(2).strip())
    return fields


def resolve_geo(src: Source) -> Remote:
    acc = src.accession
    fields = _geo_fields(acc)
    pre = "Series" if acc.startswith("GSE") else "Sample"
    if f"{pre}_title" not in fields:
        raise SourceError(f"GEO has no public record {acc} (it may be private or mistyped)")
    r = Remote(title=fields[f"{pre}_title"][0], study=acc)
    if pre == "Series":
        taxa = {vocab.TAXIDS.get(t) for t in fields.get("Series_sample_taxid", [])}
        r.modalities = _strategy_modalities(fields.get("Series_type", []))
    else:
        taxa = {vocab.species(o) for o in fields.get("Sample_organism_ch1", []) + fields.get("Sample_organism_ch2", [])}
        r.modalities = _strategy_modalities(fields.get("Sample_library_strategy", []))
        series = [s.upper() for s in fields.get("Sample_series_id", [])]
        r.parents = [f"geo:{s}" + (":raw" if src.raw else "") for s in series]
        if len(series) == 1:
            r.study = series[0]
    r.species = _one(taxa)
    if not src.raw:
        for url in fields.get(f"{pre}_supplementary_file", []):
            if url.upper() != "NONE":
                url = normalize_url(url)
                r.files.append(RemoteFile(url.rsplit("/", 1)[1], url))
        for f in r.files:
            f.size, _ = head(f.url)
        if not r.files:
            r.note = (f"{acc} has no supplementary (processed) files on GEO. "
                      f"For its raw reads, run `stew download {acc} --raw`.")
        return r
    # Raw reads: GEO points to SRA (or a BioProject), whose runs ENA mirrors.
    sra = []
    for rel in fields.get(f"{pre}_relation", []):
        m = re.search(r"\b((?:SR[PX]|PRJNA)\d+)\b", rel)
        if m and (rel.startswith("SRA") or rel.startswith("BioProject")):
            sra.append(m.group(1))
    if not sra:
        raise SourceError(f"GEO lists no SRA runs for {acc}, so there are no raw reads to fetch")
    acc_sra = next((a for a in sra if a.startswith(("SRP", "SRX"))), sra[0])
    reads = resolve_sra(_make("sra", acc_sra))
    r.files, r.note = reads.files, reads.note
    r.modalities |= reads.modalities
    r.species = r.species or reads.species
    r.parents += [f"sra:{a}" for a in sra]
    return r


# --- SRA via ENA -------------------------------------------------------------------------------

ENA_FIELDS = ("run_accession,fastq_ftp,fastq_bytes,fastq_md5,submitted_ftp,submitted_bytes,submitted_md5,"
              "scientific_name,library_strategy,study_title,study_accession")


def resolve_sra(src: Source) -> Remote:
    acc = src.accession
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?" +
           urllib.parse.urlencode({"accession": acc, "result": "read_run", "fields": ENA_FIELDS,
                                   "format": "json", "limit": 0}))
    try:
        rows = get_json(url) or []
    except SourceError:
        rows = []
    if not rows:
        return resolve_sra_ncbi(acc)
    r = Remote(title=rows[0].get("study_title"), study=rows[0].get("study_accession") or acc)
    r.species = _one(vocab.species(x["scientific_name"]) for x in rows if x.get("scientific_name"))
    r.modalities = _strategy_modalities(x.get("library_strategy", "") for x in rows)
    for x in rows:
        kind = "fastq" if x.get("fastq_ftp") else "submitted"
        urls = [u for u in (x.get(f"{kind}_ftp") or "").split(";") if u]
        sizes = (x.get(f"{kind}_bytes") or "").split(";")
        md5s = (x.get(f"{kind}_md5") or "").split(";")
        for i, u in enumerate(urls):
            size = sizes[i] if i < len(sizes) else ""
            r.files.append(RemoteFile(u.rsplit("/", 1)[1], "https://" + u if "://" not in u else u,
                                      int(size) if size.isdigit() else None,
                                      md5s[i] if i < len(md5s) and md5s[i] else None))
    if not r.files:
        r.note = f"ENA lists runs for {acc} but no downloadable files."
    return r


# NCBI's run list, and the full .sra files in the SRA's AWS open-data bucket (plain
# HTTPS with resume, no SRA toolkit needed to download).
NCBI_RUNINFO = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc={}"
SRA_ODP = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}"


def resolve_sra_ncbi(acc: str) -> Remote:
    """Runs that ENA doesn't mirror, as .sra files from NCBI's open-data copy."""
    import csv
    import io
    text = get_text(NCBI_RUNINFO.format(urllib.parse.quote(acc)))
    rows = [r for r in csv.DictReader(io.StringIO(text)) if r.get("Run")]
    if not rows:
        raise SourceError(f"neither ENA nor NCBI SRA lists public runs for {acc} (not released, or no reads "
                          "were deposited, e.g. for imaging-based spatial data)")
    r = Remote(title=f"SRA {rows[0].get('SRAStudy') or acc}", study=rows[0].get("SRAStudy") or acc)
    r.species = _one(vocab.species(x["ScientificName"]) for x in rows if x.get("ScientificName"))
    r.modalities = _strategy_modalities(x.get("LibraryStrategy", "") for x in rows)
    for x in rows:
        url = SRA_ODP.format(x["Run"])
        size, _ = head(url)
        r.files.append(RemoteFile(f"{x['Run']}.sra", url, size))
    r.note = (f"ENA doesn't mirror {acc}, so these are NCBI .sra files (reads with qualities, compact). "
              "Convert them with `fasterq-dump --split-3 <file>.sra` from the SRA toolkit when you need FASTQ.")
    return r


# --- CELLxGENE ----------------------------------------------------------------------------------

def resolve_cellxgene(src: Source) -> Remote:
    d = get_json(f"https://api.cellxgene.cziscience.com/curation/v1/collections/{src.accession}")
    if not d or "datasets" not in d:
        raise SourceError(f"CELLxGENE has no public collection {src.accession}")
    from .contents import _platform_from_assay
    r = Remote(title=d.get("name"), study=d.get("doi") or f"cellxgene:{src.accession}")
    organisms, tissues, assays = set(), set(), set()
    for ds in d["datasets"]:
        organisms |= {o["label"] for o in ds.get("organism") or []}
        tissues |= {t["label"] for t in ds.get("tissue") or []}
        assays |= {a["label"] for a in ds.get("assay") or []}
        if ds.get("spatial"):
            r.modalities.add("spatial")
        for a in ds.get("assets") or []:
            if a.get("filetype") == "H5AD":
                name = f"{util.slug(ds.get('title') or 'dataset')[:60]}-{ds['dataset_id'][:8]}.h5ad"
                r.files.append(RemoteFile(name, a["url"], a.get("filesize")))
    r.modalities.add("rna")
    if any("visium" in a.lower() or "slide-seq" in a.lower() for a in assays):
        r.modalities.add("spatial")
    r.species = _one(vocab.species(o) for o in organisms)
    r.organ = _organ(tissues)
    r.platform = _platform_from_assay(sorted(assays))
    if not r.files:
        r.note = f"CELLxGENE collection {src.accession} has no downloadable H5AD files."
    return r


# --- ArrayExpress / BioStudies -----------------------------------------------------------------

def _attrs(node) -> dict[str, str]:
    return {a.get("name", ""): a.get("value", "") for a in node.get("attributes") or []}


BIOSTUDIES = "https://www.ebi.ac.uk/biostudies/api/v1"
BIOSTUDIES_PAGE = 1000


def _biostudies_files(acc: str, base: str) -> list[RemoteFile]:
    """The study's full file list (BioImage Archive studies keep it here, with
    paths into subfolders), page by page. Folders in it are read from the listing."""
    files: list[RemoteFile] = []
    seen: set[str] = set()  # each file is listed once per section that uses it
    start = 0
    while True:
        page = get_json(f"{BIOSTUDIES}/files/{acc}?" + urllib.parse.urlencode(
            {"start": start, "length": BIOSTUDIES_PAGE})) or {}
        rows = page.get("data") or []
        for x in rows:
            p = (x.get("path") or x.get("Name") or "").strip("/")
            if not p or p in seen:
                continue
            seen.add(p)
            url = base + urllib.parse.quote(p)
            if str(x.get("isDirectory")).lower() == "true" or x.get("type") == "directory":
                files += crawl_listing(url + "/", prefix=p + "/")
            else:
                size = str(x.get("Size") or x.get("size") or "")
                files.append(RemoteFile(p, url, int(size) if size.isdigit() else None))
        start += len(rows)
        if not rows or start >= int(page.get("recordsTotal") or 0):
            return files


def resolve_biostudies(src: Source) -> Remote:
    acc = src.accession
    info = get_json(f"{BIOSTUDIES}/studies/{acc}/info")
    study = get_json(f"{BIOSTUDIES}/studies/{acc}")
    if not info or not study:
        raise SourceError(f"BioStudies/ArrayExpress has no public study {acc}")
    base = info["httpLink"].rstrip("/") + "/Files/"
    section = study.get("section") or {}
    sattrs = _attrs(section)
    r = Remote(title=_attrs(study).get("Title") or sattrs.get("Title"), study=acc)  # BioImage Archive: in the section
    r.species = vocab.species(sattrs["Organism"]) if sattrs.get("Organism") else None
    r.modalities = _strategy_modalities([sattrs.get("Study type", "")])
    if "single" in sattrs.get("Study type", "").lower() and "rna" in sattrs.get("Study type", "").lower():
        r.modalities.add("rna")

    found: dict[str, RemoteFile] = {}

    def add(p: str, size=None):
        p = p.strip("/")
        if p and p not in found:
            found[p] = RemoteFile(p, base + urllib.parse.quote(p), size)

    def walk(node):
        for f in node.get("files") or []:
            for x in (f if isinstance(f, list) else [f]):
                p = x.get("path") or x.get("filePath")
                if p and x.get("type") != "directory":
                    add(p, x.get("size"))
        for s in node.get("subsections") or []:
            for x in (s if isinstance(s, list) else [s]):
                walk(x)

    walk(section)
    # Studies with file lists (BioImage Archive, big ArrayExpress ones) list each file,
    # also those in subfolders, once per section; the API gives them all with sizes.
    try:
        listed = _biostudies_files(acc, base)
        if listed:  # the file lists themselves (metadata tables) sit at the top, outside the list
            listed += crawl_listing(base, max_depth=0)
    except SourceError:
        listed = []
    for f in listed:
        found.setdefault(f.name, f)
    r.files = list(found.values())
    if not r.files:  # no usable list: read the folders themselves
        r.files = crawl_listing(base)
    sizes(r.files)
    if not r.files:
        r.note = f"{acc} has no downloadable files. Its raw reads may be at ENA (try its ERP/PRJEB accession)."
    return r


# --- figshare and Zenodo ------------------------------------------------------------------------

def _figshare_files(article: dict) -> list[RemoteFile]:
    return [RemoteFile(f["name"], f["download_url"], f.get("size"), f.get("computed_md5") or None)
            for f in article.get("files") or [] if not f.get("is_link_only")]


def resolve_figshare_collection(src: Source) -> Remote:
    cid = src.accession[1:]
    c = get_json(f"https://api.figshare.com/v2/collections/{cid}")
    if not c:
        raise SourceError(f"figshare has no public collection {cid}")
    r = Remote(title=c.get("title"), study=c.get("doi") or f"figshare:{src.accession}")
    page, articles = 1, []
    while True:
        batch = get_json(f"https://api.figshare.com/v2/collections/{cid}/articles?page_size=1000&page={page}") or []
        articles += batch
        if len(batch) < 1000:
            break
        page += 1
    for a in articles:  # each article in its own folder: <id>-<title>/
        d = get_json(f"https://api.figshare.com/v2/articles/{a['id']}") or {}
        folder = f"{a['id']}-{util.slug(a.get('title') or '')[:40].strip('-')}".rstrip("-")
        for f in _figshare_files(d):
            f.name = f"{folder}/{f.name}"
            r.files.append(f)
    if not r.files:
        r.note = f"figshare collection {cid} has no downloadable files."
    return r


def resolve_figshare(src: Source) -> Remote:
    if src.accession.startswith("c"):
        return resolve_figshare_collection(src)
    d = get_json(f"https://api.figshare.com/v2/articles/{src.accession}")
    if not d:
        raise SourceError(f"figshare has no public article {src.accession}")
    r = Remote(title=d.get("title"), study=d.get("doi") or f"figshare:{src.accession}")
    r.files += _figshare_files(d)
    if not r.files:
        r.note = f"figshare article {src.accession} has no downloadable files."
    return r


def resolve_zenodo(src: Source) -> Remote:
    d = get_json(f"https://zenodo.org/api/records/{src.accession}")
    if not d:
        raise SourceError(f"Zenodo has no public record {src.accession}")
    meta = d.get("metadata", {})
    r = Remote(title=meta.get("title"), study=f"zenodo:{src.accession}")
    for f in d.get("files") or []:
        md5 = f.get("checksum") or ""
        r.files.append(RemoteFile(f["key"], f["links"]["self"], f.get("size"),
                                  md5[4:] if md5.startswith("md5:") else None))
    if not r.files:
        r.note = f"Zenodo record {src.accession} has no downloadable files (access: {meta.get('access_right')})."
    return r


# --- Human Cell Atlas (Azul) ---------------------------------------------------------------------

AZUL = "https://service.azul.data.humancellatlas.org"
RAW_FORMATS = ("fastq", "fastq.gz", "fq.gz", "bam", "cram")


def _azul_url(uuid: str, version: str, catalog: str):
    """HCA files are served from signed URLs that expire, so ask for one just
    before downloading. Azul may ask us to wait while it prepares the file."""
    def resolve():
        url = f"{AZUL}/fetch/repository/files/{uuid}?" + urllib.parse.urlencode({"catalog": catalog,
                                                                                  "version": version})
        for _ in range(30):
            d = get_json(url)
            if d.get("Status") == 302:
                return d["Location"]
            time.sleep(int(d.get("Retry-After", 5)))
            url = d.get("Location", url)
        raise SourceError(f"HCA did not prepare file {uuid} in time")
    return resolve


def resolve_hca(src: Source) -> Remote:
    catalog = (get_json(f"{AZUL}/index/catalogs") or {}).get("default_catalog", "dcp")
    p = get_json(f"{AZUL}/index/projects/{src.accession}?catalog={catalog}")
    if not p or not p.get("projects"):
        raise SourceError(f"HCA has no project {src.accession}")
    proj = p["projects"][0]
    r = Remote(title=proj.get("projectTitle"), study=f"hca:{src.accession}")
    r.species = _one(vocab.species(g) for d in p.get("donorOrganisms") or [] for g in d.get("genusSpecies") or [])
    r.organ = _organ(o for s in p.get("specimens") or [] for o in s.get("organ") or [] if o)
    r.modalities = {"rna"} if any("rna" in str(x).lower() for x in p.get("protocols") or []) else set()
    # Projects can hold tens of thousands of FASTQs; ask only for the file formats wanted.
    base = {"projectId": {"is": [src.accession]}}
    probe = get_json(f"{AZUL}/index/files?" + urllib.parse.urlencode(
        {"catalog": catalog, "filters": json.dumps(base), "size": 1}))
    formats = [t["term"] for t in (probe.get("termFacets", {}).get("fileFormat", {}).get("terms") or [])
               if t.get("term") and (t["term"].lower() in RAW_FORMATS) == src.raw]
    if not formats:
        what = "raw read" if src.raw else "processed (non-FASTQ)"
        raise SourceError(f"HCA project {src.accession} has no {what} files" + ("" if src.raw else "; try --raw"))
    url = f"{AZUL}/index/files?" + urllib.parse.urlencode(
        {"catalog": catalog, "filters": json.dumps({**base, "fileFormat": {"is": formats}}), "size": 1000})
    while url:
        page = get_json(url)
        for hit in page.get("hits") or []:
            f = hit["files"][0]
            is_raw = (f.get("format") or "").lower() in RAW_FORMATS
            if is_raw == src.raw:
                r.files.append(RemoteFile(f["name"], f"{AZUL}/repository/files/{f['uuid']}", f.get("size"),
                                          sha256=f.get("sha256"),
                                          resolve=_azul_url(f["uuid"], f["version"], catalog)))
        url = (page.get("pagination") or {}).get("next")
    if not r.files:
        what = "raw read" if src.raw else "processed (non-FASTQ)"
        r.note = f"HCA project {src.accession} has no {what} files" + ("" if src.raw else "; try --raw")
    return r


# --- Synapse (Sage Bionetworks) ------------------------------------------------------------------

SYNAPSE = "https://repo-prod.prod.sagebase.org/repo/v1"
SYNAPSE_CONFIG = "~/.synapseConfig"
SYNAPSE_JOBS = 8
SYNAPSE_TOKEN_HELP = ("Make a personal access token with View and Download permissions on synapse.org "
                      "(Account Settings > Personal Access Tokens) and put it in ~/.synapseConfig (chmod 600):\n"
                      "  [authentication]\n  authtoken = <token>\n"
                      "or in $SYNAPSE_AUTH_TOKEN; these are the places the synapse client looks.")


class SynapseError(SourceError):
    def __init__(self, code: int, reason: str):
        super().__init__(f"Synapse answered {code}: {reason}")
        self.code, self.reason = code, reason


def synapse_token() -> tuple[str | None, str | None]:
    """The Synapse access token and where it was found, or (None, None)."""
    if os.environ.get("SYNAPSE_AUTH_TOKEN", "").strip():
        return os.environ["SYNAPSE_AUTH_TOKEN"].strip(), "$SYNAPSE_AUTH_TOKEN"
    import configparser
    cp = configparser.ConfigParser(interpolation=None)
    try:
        cp.read(os.path.expanduser(SYNAPSE_CONFIG))
    except configparser.Error:
        return None, None
    token = cp.get("authentication", "authtoken", fallback="").strip()
    return (token, SYNAPSE_CONFIG) if token else (None, None)


def _syn(path: str, body: dict | None = None, token: str | None = None) -> str:
    """One Synapse REST call (a POST when there is a body), waiting while it says it is busy."""
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    data = None
    if body is not None:
        data, headers["Content-Type"] = json.dumps(body).encode(), "application/json"
    url = SYNAPSE + path
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, data=data, headers=headers, method="POST" if data else "GET")
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                return r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            if e.code in (429, 503) and attempt < 5:
                wait = e.headers.get("Retry-After", "")
                time.sleep(int(wait) if wait.isdigit() else 2 ** attempt)
                continue
            try:
                reason = json.loads(e.read() or b"{}").get("reason") or e.reason
            except ValueError:
                reason = e.reason
            raise SynapseError(e.code, reason)
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            raise SourceError(f"cannot reach Synapse: {getattr(e, 'reason', e)}")
    raise SynapseError(429, "still busy after several tries")


def _syn_json(path: str, body: dict | None = None, token: str | None = None):
    text = _syn(path, body, token)  # outside the try: SourceError is a ValueError too
    try:
        return json.loads(text)
    except ValueError:
        raise SourceError(f"Synapse returned something that isn't JSON for {path}")


def _syn_path(syn_id: str, version) -> str:
    return f"/entity/{syn_id}" + (f"/version/{version}" if version else "")


def _syn_children(parent: str, token: str | None) -> list[dict]:
    out, page = [], None
    while True:
        body = {"parentId": parent, "includeTypes": ["file", "folder"]}
        if page:
            body["nextPageToken"] = page
        d = _syn_json("/entity/children", body, token)
        out += d.get("page") or []
        page = d.get("nextPageToken")
        if not page:
            return out


def _syn_type(entity: dict) -> str:
    return (entity.get("concreteType") or entity.get("type") or "").rsplit(".", 1)[-1]


def _syn_url(syn_id: str, version, token: str | None):
    """Synapse hands out pre-signed URLs that expire, so ask for one just before downloading."""
    def resolve():
        return _syn(_syn_path(syn_id, version) + "/file?redirect=false", token=token).strip()
    return resolve


class _Progress:
    """A line on stderr now and then while a big Synapse project is read."""
    def __init__(self, every: float = 10):
        self.every, self.last = every, time.monotonic()

    def say(self, msg: str) -> None:
        if time.monotonic() - self.last >= self.every:
            self.last = time.monotonic()
            print(f"  Synapse: {msg}", file=sys.stderr, flush=True)


def _syn_files(ent: dict, token: str | None, progress: _Progress | None = None) -> list[tuple[str, str, int | None]]:
    """(folder inside the download, Synapse ID, version) of every file under an entity."""
    kind = _syn_type(ent)
    if kind == "FileEntity":
        return [("", ent["id"], ent.get("versionNumber"))]
    if kind == "Dataset":  # a fixed list of file versions, from anywhere in Synapse
        return [("", x["entityId"], x.get("versionNumber")) for x in ent.get("items") or []]
    if kind == "DatasetCollection":  # datasets, each in its own folder
        out = []
        for x in ent.get("items") or []:
            sub = _syn_json(_syn_path(x["entityId"], x.get("versionNumber")), token=token)
            out += [((sub.get("name") or sub["id"]) + "/" + rel, i, v) for rel, i, v in _syn_files(sub, token)]
        return out
    if kind in ("Project", "Folder"):  # read a level of folders at a time, several at once
        from concurrent.futures import ThreadPoolExecutor
        out, level, folders = [], [("", ent["id"])], 0
        with ThreadPoolExecutor(SYNAPSE_JOBS) as pool:
            while level:
                below = []
                for (rel, _), kids in zip(level, pool.map(lambda x: _syn_children(x[1], token), level)):
                    for c in kids:
                        if _syn_type(c) == "Folder":
                            below.append((rel + c["name"] + "/", c["id"]))
                        else:
                            out.append((rel, c["id"], c.get("versionNumber")))
                folders += len(level)
                if progress:
                    progress.say(f"{len(out):,} files in {folders:,} folders so far")
                level = below
        return out
    raise SourceError(f"{ent.get('id')} is a Synapse {kind or 'entity'}, which has no files to download "
                      "(stew downloads projects, folders, files and datasets; tables and views are not files)")


def _syn_annotations(bundle: dict) -> dict[str, list[str]]:
    ann = ((bundle.get("annotations") or {}).get("annotations")) or {}
    return {k.lower(): [str(v) for v in (a.get("value") or [])] for k, a in ann.items()}


def resolve_synapse(src: Source) -> Remote:
    syn_id, _, version = src.accession.partition(".")
    token, _ = synapse_token()
    try:
        ent = _syn_json(_syn_path(syn_id, version), token=token)
    except SynapseError as e:
        if e.code in (403, 404):
            raise SourceError(f"Synapse has no entity {src.accession} that you can see"
                              + ("" if token else " (private data needs a Synapse token)"))
        if e.code == 401:
            raise SourceError(f"Synapse refused the access token ({e.reason}). {SYNAPSE_TOKEN_HELP}")
        raise
    if _syn_type(ent) == "Link":
        target = (ent.get("linksTo") or {})
        ent = _syn_json(_syn_path(target["targetId"], target.get("targetVersionNumber")), token=token)
    r = Remote(title=ent.get("name"), study=src.accession)
    progress = _Progress()
    entries = _syn_files(ent, token, progress)

    # One call per file gives its name, size and md5, its annotations, and whether we may download it.
    want = {"includeEntity": True, "includeFileHandles": True, "includeAnnotations": True,
            "includeRestrictionInformation": True}

    def bundle(entry):
        rel, i, v = entry
        b = _syn_json(_syn_path(i, v) + "/bundle2", want, token)
        progress.say(f"read {next(done):,} of {len(entries):,} files")
        return rel, i, v, b

    def handle(b):  # none when we may not download it (also not listing preview images)
        e = b.get("entity") or {}
        return next((h for h in b.get("fileHandles") or [] if h.get("id") == e.get("dataFileHandleId")), None)

    page = f"https://www.synapse.org/Synapse:{syn_id}"
    no_token = ("Synapse lets only signed-in users download data that isn't marked open. " + SYNAPSE_TOKEN_HELP)
    import itertools
    from concurrent.futures import ThreadPoolExecutor
    done = itertools.count(1)
    bundles = [bundle(entries[0])] if entries else []
    if bundles and not token and handle(bundles[0][3]) is None:  # don't read thousands of files to say so
        raise SourceError(f"{src.accession} needs a Synapse login to download. {no_token}")
    with ThreadPoolExecutor(SYNAPSE_JOBS) as pool:
        bundles += pool.map(bundle, entries[1:])
    annotations: dict[str, list[str]] = {}
    blocked, names = [], set()
    for rel, i, v, b in bundles:
        for k, vals in _syn_annotations(b).items():
            annotations.setdefault(k, []).extend(vals)
        e = b.get("entity") or {}
        handle_ = handle(b)
        if handle_ is None:
            blocked.append(i)
            continue
        name = rel + (handle_.get("fileName") or e.get("name") or i)
        if name in names:  # two entities with the same file name in one folder
            stem, dot, ext = name.rpartition(".")
            name = f"{stem}-{i}.{ext}" if dot and "/" not in ext else f"{name}-{i}"
        names.add(name)
        v = v or e.get("versionNumber")
        size = handle_.get("contentSize")
        r.files.append(RemoteFile(name, f"{SYNAPSE}{_syn_path(i, v)}/file", int(size) if size is not None else None,
                                  handle_.get("contentMd5") or None, resolve=_syn_url(i, v, token)))
    r.species = _one(vocab.species(x) for k in ("species", "organism") for x in annotations.get(k, []))
    r.organ = _organ(annotations.get("organ", []) + annotations.get("tissue", []))
    assays = annotations.get("assay", [])
    r.modalities = _strategy_modalities(assays) | {m for a in assays for m in vocab.infer_modalities(vocab.tokens(a))}
    if blocked:
        why = (f"Accept the data's terms of use on {page} with your Synapse account (some data needs an approved "
               "request), then run this again." if token else no_token)
        if not r.files:
            raise SourceError(f"you may not download any of the {len(blocked)} file(s) of {src.accession} yet. {why}")
        r.note = f"{len(blocked)} of {len(entries)} files can't be downloaded yet and are left out. {why}"
    elif not r.files:
        r.note = f"{src.accession} has no files."
    return r


# --- plain URLs -------------------------------------------------------------------------------------

def resolve_url(src: Source) -> Remote:
    listing = folder_listing(src.url)
    if listing:  # a web server's folder page: fetch the folder, not the page
        files = crawl_listing(*listing)
        note = None if files else f"{listing[0]} is an empty folder."
        return Remote(files=files, note=note)
    size, name = head(src.url)
    if not name:
        name = urllib.parse.unquote(urllib.parse.urlsplit(src.url).path.rsplit("/", 1)[-1]) or "download"
    return Remote(files=[RemoteFile(name, src.url, size)])


RESOLVERS = {"geo": resolve_geo, "sra": resolve_sra, "cellxgene": resolve_cellxgene, "biostudies": resolve_biostudies,
             "figshare": resolve_figshare, "zenodo": resolve_zenodo, "hca": resolve_hca, "synapse": resolve_synapse,
             "url": resolve_url}


def resolve(src: Source) -> Remote:
    return RESOLVERS[src.kind](src)


def strip_html(s: str | None) -> str | None:
    return html.unescape(re.sub(r"<[^>]+>", " ", s)).strip() if s else s
