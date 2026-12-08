"""Cache official source records, with an explicit offline replay mode."""

from datetime import datetime, timezone
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode, urljoin, urlsplit, urlunsplit
from urllib.request import Request, urlopen


CODE = Path(__file__).resolve().parents[2]
DATA = CODE / "data" / "real_world" / "mcsa_pfam"
MCSA = "https://www.ebi.ac.uk/thornton-srv/m-csa/api"
INTERPRO = "https://www.ebi.ac.uk/interpro/api"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
PDBE = "https://www.ebi.ac.uk/pdbe/api/pdb/entry"
SIFTS = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml"
PDB = "https://files.rcsb.org/download"
EXPERIMENTAL = {"direct_experiment", "structure", "mutagenesis"}


def digest(path):
    with path.open("rb") as handle:
        fingerprint = sha256()
        for block in iter(lambda: handle.read(1 << 20), b""):
            fingerprint.update(block)
    return fingerprint.hexdigest()


def json_text(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, sort_keys=True, indent=2) + "\n",
                    encoding="utf-8", newline="\n")


class MissingSource(Exception):
    """A source returned an authoritative absence (204, 404 or 410)."""


class Snapshot:
    def __init__(self, root, offline=False):
        self.root = root
        self.offline = offline
        self.used = {}

    def get(self, relative, url, *, limit=32 << 20):
        path = self.root / relative
        metadata = path.with_name(path.name + ".source.json")
        if metadata.exists():
            record = json.loads(metadata.read_text(encoding="utf-8"))
            if record["url"] != url:
                raise ValueError(f"source URL differs for cached {relative}")
            if record["status"] == "missing":
                self.used[relative] = record
                raise MissingSource(f"missing: {url}")
            if record["status"] == "size_limit":
                self.used[relative] = record
                raise MissingSource(f"size_limit: {url}")
            data = path.read_bytes()
            if sha256(data).hexdigest() != record["sha256"]:
                raise ValueError(f"checksum mismatch for cached {relative}")
        else:
            if self.offline:
                raise FileNotFoundError(f"missing source receipt for {relative}")
            if path.exists():
                raise ValueError(f"source has no receipt: {path}")
            data, record = fetch(url, limit)
            record = {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat(), **record}
            if record["status"] == "ok":
                path.parent.mkdir(parents=True, exist_ok=True)
                with NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
                    temporary.write(data)
                    pending = Path(temporary.name)
                pending.replace(path)
                record.update(sha256=sha256(data).hexdigest(), size=len(data))
            write_json(metadata, record)
        self.used[relative] = record
        if record["status"] != "ok":
            raise MissingSource(f"{record['status']}: {url}")
        return data

    def json(self, relative, url):
        return json.loads(self.get(relative, url))


def fetch(url, limit):
    for attempt in range(3):
        try:
            request = Request(url, headers={"User-Agent": "BMI3-conservation-benchmark/1.0"})
            with urlopen(request, timeout=50) as response:
                headers = {k.lower(): v for k, v in response.headers.items()
                           if k.lower() in {"x-uniprot-release", "x-uniprot-release-date",
                                            "interpro-version", "interpro-version-minor", "last-modified", "etag", "content-type"}}
                data = response.read(limit + 1)
                status = "missing" if response.status == 204 else "ok"
                if len(data) > limit:
                    status = "size_limit"
                if response.status != 200 and response.status != 204:
                    raise OSError(f"unexpected HTTP {response.status} for {url}")
                return data, {"status": status, "http_status": response.status, "headers": headers}
        except HTTPError as error:
            if error.code in {404, 410}:
                return b"", {"status": "missing", "http_status": error.code, "headers": {}}
            if error.code not in {408, 429, 500, 502, 503, 504} or attempt == 2:
                raise
            retry_after = error.headers.get("Retry-After", "")
            delay = min(120, int(retry_after)) if retry_after.isdecimal() else 2 ** attempt
        except (URLError, TimeoutError):
            if attempt == 2:
                raise
            delay = 2 ** attempt
        time.sleep(delay)


def pages(cache, prefix, url, *, bare_list=False):
    """Follow API next links, verifying the source count and avoiding loops."""
    seen = set()
    total = 0
    expected = None
    page_number = 0
    while url:
        if url in seen:
            raise ValueError(f"pagination loop at {url}")
        seen.add(url)
        page_number += 1
        payload = cache.json(f"{prefix}.{page_number:04d}.json", url)
        if bare_list and page_number == 1 and isinstance(payload, list):
            yield from payload
            return
        count, records = payload["count"], payload["results"]
        if not isinstance(records, list) or not isinstance(count, int) or count < 0:
            raise ValueError(f"invalid paginated response from {url}")
        if expected is None:
            expected = count
        if count != expected:
            raise ValueError(f"source changed during pagination: {url}")
        yield from records
        total += len(records)
        target = payload["next"]
        if target:
            source, following = urlsplit(url), urlsplit(urljoin(url, target))
            if following.netloc != source.netloc or following.path != source.path:
                raise ValueError(f"pagination left the source endpoint: {target}")
            url = urlunsplit((source.scheme, following.netloc, following.path, following.query, ""))
        else:
            url = None
    if total != expected:
        raise ValueError(f"incomplete pagination for {prefix}: received {total}, expected {expected}")


def mcsa_records(cache, ids=()):
    query = {"format": "json"}
    key = "all"
    if ids:
        key = ",".join(map(str, sorted(set(ids))))
        query["entries.mcsa_ids"] = key
    entries = {}
    for row in pages(cache, f"mcsa/entries.{key}", f"{MCSA}/entries/?{urlencode(query)}"):
        entry = int(row["mcsa_id"])
        if entry in entries and entries[entry] != row:
            raise ValueError(f"conflicting M-CSA entry {entry}")
        entries[entry] = row
    residues = dict.fromkeys(entries)
    for row in pages(cache, f"mcsa/residues.{key}", f"{MCSA}/residues/?{urlencode(query)}", bare_list=True):
        entry = int(row["mcsa_id"])
        if entry not in entries:
            raise ValueError(f"M-CSA residue has no matching entry: {entry}")
        residues[entry] = residues[entry] or {}
        residues[entry][json_text(row)] = row
    if ids and set(entries) != set(ids):
        raise ValueError(f"M-CSA returned IDs {sorted(entries)} for requested {sorted(set(ids))}")
    for entry, row in sorted(entries.items()):
        if row.get("residues") and not residues[entry]:
            raise ValueError(f"M-CSA entry {entry} has residues absent from the residue endpoint")
        yield row, list((residues[entry] or {}).values())


def evidence_references(entry, residue, policy):
    sources = [("residue", None, residue.get("references", [])),
               ("entry", None, entry.get("references", []))]
    reaction = entry.get("reaction") or {}
    sources.append(("reaction", None, reaction.get("references", [])))
    for mechanism in reaction.get("mechanisms", []):
        sources.append(("mechanism", mechanism.get("mechanism_id"), mechanism.get("references", [])))
    categories = {label.casefold(): category for category, labels in policy.items() for label in labels}
    results = []
    for scope, mechanism_id, references in sources:
        for reference in references or []:
            classes = sorted({categories.get(label.strip().casefold(), "other_or_uncertain")
                              for label in reference.get("evidence_types") or []})
            results.append({**reference, "scope": scope, "mechanism_id": mechanism_id, "classes": classes})
    return results


def experimental(references):
    return any((ref.get("pubmed_id") or ref.get("doi")) and EXPERIMENTAL.intersection(ref["classes"])
               for ref in references)


def uniprot_record(cache, accession):
    record = cache.json(f"uniprot/{accession}.json", f"{UNIPROT}/{accession}.json")
    if record["primaryAccession"] != accession:
        raise ValueError(f"UniProt redirected {accession} to {record['primaryAccession']}")
    if not record["sequence"]["value"]:
        raise ValueError(f"empty source sequence for {accession}")
    return record


def swissprot_features(record):
    if not record["entryType"].startswith("UniProtKB reviewed"):
        return
    references = {str(ref.get("citation", {}).get("id")): ref for ref in record.get("references", [])}
    for feature in record.get("features", []):
        if feature["type"] not in {"Active site", "Binding site", "Site", "Mutagenesis"}:
            continue
        evidence = [item for item in feature.get("evidences", []) if item["evidenceCode"] == "ECO:0000269"]
        start, end = (feature["location"][key] for key in ("start", "end"))
        if not evidence or any(value.get("modifier") != "EXACT" or not isinstance(value.get("value"), int)
                               for value in (start, end)):
            continue
        yield dict(accession=record["primaryAccession"], feature_type=feature["type"], start=start["value"],
                   end=end["value"], description=feature.get("description", ""),
                   evidence=json_text(evidence), references=json_text([references[str(item["id"])]
                   for item in evidence if str(item.get("id")) in references]),
                   organism=record.get("organism", {}).get("scientificName", ""),
                   sequence=record["sequence"]["value"], protein=json_text(record.get("proteinDescription", {})))


def pfam_hits(cache, accession):
    url = f"{INTERPRO}/entry/pfam/protein/uniprot/{accession}/?format=json"
    try:
        return list(pages(cache, f"pfam/memberships/{accession}", url))
    except MissingSource:
        first = cache.used.get(f"pfam/memberships/{accession}.0001.json", {})
        if first.get("status") == "missing":
            return []
        raise


def text_body(data):
    if data.startswith(b"\x1f\x8b"):
        data = gzip.decompress(data)
    return data.decode("utf-8-sig")


def pfam_stockholm(cache, family, kind):
    url = f"{INTERPRO.replace('/api', '/wwwapi')}//entry/pfam/{family}/?annotation=alignment:{kind}&download"
    body = text_body(cache.get(f"pfam/alignments/{family}.{kind}.sto.gz", url))
    if not body.lstrip().startswith("# STOCKHOLM"):
        raise ValueError(f"{family} {kind}: expected a Stockholm alignment")
    return body


def structure_records(cache, pdb):
    metadata = cache.json(f"pdb_sifts/{pdb}.summary.json", f"{PDBE}/summary/{pdb}")[pdb]
    if not any(row.get("experimental_method") for row in metadata):
        raise ValueError(f"no experimental method reported for PDB {pdb}")
    cif = cache.get(f"pdb_sifts/{pdb}.cif.gz", f"{PDB}/{pdb.upper()}.cif.gz")
    if not text_body(cif).lstrip().lower().startswith(f"data_{pdb}"):
        raise ValueError(f"mmCIF does not identify {pdb}")
    listing = cache.json(f"pdb_sifts/{pdb}.residues.json", f"{PDBE}/residue_listing/{pdb}")[pdb]
    xml = cache.get(f"pdb_sifts/{pdb}.xml.gz", f"{SIFTS}/{pdb}.xml.gz")
    return listing, text_body(xml)
