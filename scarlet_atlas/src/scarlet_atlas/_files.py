"""Where the data files are, how they are checked, and how they are downloaded.

Two kinds of file:

* Deposit files, too large for the package: Table D1 (the 627,812 atlas elements) and Table SM3
  (the consolidated differential accessibility table). Both are in the Zenodo record
  doi:10.5281/zenodo.24333975.
* Bundled files, small enough to ship inside the package: the peak-to-gene links, the per-state
  open flags and the 12 risk-carrying regions. See data/MANIFEST.json.

Every file is looked for in this order, and the first hit is used:

1. a path passed to ``Atlas(paths={...})``
2. the file's own environment variable (for example ``SCARLET_TABLE_D1``)
3. the folder named by ``SCARLET_DATA_DIR``
4. the cache folder, ``SCARLET_CACHE_DIR`` or ``~/.cache/scarlet-atlas``
5. the copy bundled in the package (bundled files only)
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import urllib.error
import urllib.request
from dataclasses import dataclass
from importlib import resources
from pathlib import Path

ZENODO_RECORD = "24333975"
ZENODO_DOI = "10.5281/zenodo.24333975"
ZENODO_API = "https://zenodo.org/api/records/{record}"
ZENODO_FILE = "https://zenodo.org/records/{record}/files/{name}?download=1"


class DataNotFound(FileNotFoundError):
    """A data file could not be found in any of the places searched."""


class DownloadError(RuntimeError):
    """A download from Zenodo failed or returned a file that does not match the paper's."""


@dataclass(frozen=True)
class DataFile:
    key: str
    names: tuple[str, ...]          # accepted file names; the first is the canonical one
    env: str                        # environment variable that overrides the location
    rows: int                       # data rows expected (header excluded)
    content_md5: str | None = None  # md5 of the uncompressed content of the released version
    on_zenodo: bool = False
    bundled: str | None = None      # file name inside scarlet_atlas/data, if bundled


TABLE_D1 = DataFile(
    key="table_d1",
    names=("atlas_627812_peaks_CRE_map.csv.gz", "atlas_627812_peaks_CRE_map.csv", "TableD1_breast_CRE_map.csv"),
    env="SCARLET_TABLE_D1",
    rows=627_812,
    content_md5="3ea7475497e501755b89c56d189c4a4c",
    on_zenodo=True,
)
SM03 = DataFile(
    key="sm03",
    names=("SM03_differential_accessibility_with_cCRE_annotation.csv.gz",
           "SM03_differential_accessibility_with_cCRE_annotation.csv"),
    env="SCARLET_SM03",
    rows=448_679,
    content_md5="bd836058d97480eb5ef6edaab441cc74",  # corrected 24 Nov 2026: per-cell-type 'lost in tumour' rows now negative (was a4e3ab23c5982d2dbc519696fdfe28df)
    on_zenodo=True,
)
LINKS = DataFile(
    key="links",
    names=("links.tsv.gz", "SM33_SM34_peak_to_gene_links_with_confidence_tiers.csv", "Layer3_peak2gene_links.csv"),
    env="SCARLET_LINKS",
    rows=67_301,
    bundled="links.tsv.gz",
)
OPEN_STATES = DataFile(
    key="open_states",
    names=("open_states.tsv.gz",),
    env="SCARLET_OPEN_STATES",
    rows=627_812,
    bundled="open_states.tsv.gz",
)
RISK_REGIONS = DataFile(
    key="risk_regions",
    names=("risk_regions_12.tsv",),
    env="SCARLET_RISK_REGIONS",
    rows=12,
    bundled="risk_regions_12.tsv",
)
ALL_FILES = (TABLE_D1, SM03, LINKS, OPEN_STATES, RISK_REGIONS)


def cache_dir() -> Path:
    return Path(os.environ.get("SCARLET_CACHE_DIR") or Path.home() / ".cache" / "scarlet-atlas")


def bundled_path(name: str) -> Path | None:
    p = resources.files("scarlet_atlas").joinpath("data", name)
    return Path(str(p)) if p.is_file() else None


def manifest() -> dict:
    p = bundled_path("MANIFEST.json")
    return json.loads(p.read_text()) if p else {}


def locate(df: DataFile, explicit: str | os.PathLike | None = None) -> tuple[Path, str]:
    """Return (path, where) for a data file, or raise DataNotFound saying where it looked."""
    looked = []
    if explicit:
        p = Path(explicit).expanduser()
        if p.is_file():
            return p, "path given to Atlas()"
        raise DataNotFound(f"{df.key}: the path given does not exist: {p}")
    env = os.environ.get(df.env)
    if env:
        p = Path(env).expanduser()
        if p.is_file():
            return p, f"${df.env}"
        raise DataNotFound(f"{df.key}: ${df.env} points to a file that does not exist: {p}")
    folders = []
    if os.environ.get("SCARLET_DATA_DIR"):
        folders.append((Path(os.environ["SCARLET_DATA_DIR"]).expanduser(), "$SCARLET_DATA_DIR"))
    folders.append((cache_dir(), "cache"))
    for folder, label in folders:
        for name in df.names:
            p = folder / name
            if p.is_file():
                return p, label
            looked.append(str(p))
    if df.bundled:
        p = bundled_path(df.bundled)
        if p:
            return p, "bundled with the package"
        looked.append(f"package data {df.bundled}")
    hint = (f" Run `scarlet-mcp --download` to fetch it from Zenodo (doi:{ZENODO_DOI}), or set "
            f"SCARLET_DATA_DIR to a folder holding {df.names[0]}." if df.on_zenodo else "")
    raise DataNotFound(f"{df.key} not found. Looked in: {'; '.join(looked)}.{hint}")


def content_md5(path: Path, gz: bool | None = None) -> str:
    """md5 of the uncompressed content, so a .csv and its .csv.gz give the same answer.

    ``gz`` says whether the file is gzip; by default it is read from the file name, which a
    download's temporary ``.part`` file does not show.
    """
    h = hashlib.md5()
    if gz is None:
        gz = str(path).endswith(".gz")
    opener = gzip.open if gz else open
    with opener(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------------------------
# Zenodo download. Tested against the published record on 4 December 2026. Nothing here reports
# success unless the file arrived and its uncompressed content matches the checksum of the released table.
# ---------------------------------------------------------------------------------------------

def _zenodo_files(record: str, timeout: float) -> dict[str, dict]:
    url = ZENODO_API.format(record=record)
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "scarlet-atlas"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            meta = json.load(r)
    except urllib.error.HTTPError as e:
        raise DownloadError(
            f"Zenodo record {record} could not be read (HTTP {e.code}). Try again later, or set "
            f"SCARLET_DATA_DIR to a local copy instead.") from e
    except urllib.error.URLError as e:
        raise DownloadError(f"Could not reach Zenodo ({e.reason}).") from e
    files = meta.get("files", [])
    if isinstance(files, dict):            # InvenioRDM native shape: {"entries": {...}}
        files = list(files.get("entries", {}).values())
    out = {}
    for f in files:
        name = f.get("key") or f.get("filename")
        if name:
            out[name] = f
    return out


def download(dest: str | os.PathLike | None = None, record: str = ZENODO_RECORD, force: bool = False,
             timeout: float = 120.0) -> dict[str, str]:
    """Download Table D1 and Table SM3 from Zenodo into the cache folder (or ``dest``).

    Each file is written to ``<name>.part`` and only renamed into place once its uncompressed
    content matches the checksum of the table used in the paper. Returns {file key: path}.
    """
    dest = Path(dest).expanduser() if dest else cache_dir()
    dest.mkdir(parents=True, exist_ok=True)
    listing = _zenodo_files(record, timeout)
    done = {}
    for df in (TABLE_D1, SM03):
        name = df.names[0]
        target = dest / name
        if target.is_file() and not force and content_md5(target) == df.content_md5:
            done[df.key] = str(target)
            continue
        if listing and name not in listing:
            raise DownloadError(f"{name} is not in Zenodo record {record}. Files there: {sorted(listing)}")
        entry = listing.get(name, {})
        url = (entry.get("links", {}) or {}).get("self") or ZENODO_FILE.format(record=record, name=name)
        part = dest / (name + ".part")
        h = hashlib.md5()
        req = urllib.request.Request(url, headers={"User-Agent": "scarlet-atlas"})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r, open(part, "wb") as out:
                for chunk in iter(lambda: r.read(1 << 20), b""):
                    h.update(chunk)
                    out.write(chunk)
        except (urllib.error.URLError, OSError) as e:
            part.unlink(missing_ok=True)
            raise DownloadError(f"Download of {name} failed: {e}") from e
        want = str(entry.get("checksum", "")).removeprefix("md5:")
        if want and h.hexdigest() != want:
            part.unlink(missing_ok=True)
            raise DownloadError(f"{name}: transfer checksum {h.hexdigest()} does not match Zenodo's {want}.")
        try:
            got = content_md5(part, gz=name.endswith(".gz"))
        except (OSError, EOFError, gzip.BadGzipFile) as e:
            part.unlink(missing_ok=True)
            raise DownloadError(f"{name} arrived but could not be read as gzip: {e}") from e
        if got != df.content_md5:
            part.unlink(missing_ok=True)
            raise DownloadError(
                f"{name} downloaded, but its content (md5 {got}) is not the table used in the paper "
                f"(md5 {df.content_md5}). The deposit may have been updated; this package version "
                f"does not match it.")
        shutil.move(str(part), str(target))
        done[df.key] = str(target)
    return done
