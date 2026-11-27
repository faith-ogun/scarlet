"""Query the SCARLET breast chromatin atlas.

Every method returns a small dict of plain Python values (str, int, float, bool, None, list,
dict), so results can be printed, saved as JSON or passed to a language model. Lists are capped,
and each capped result says how many items it left out.

Coordinates are hg38. An element is 501 bp, and its id is written ``chr:start-end`` exactly as
in Table D1, where start and end are both 1-based and inclusive (for example
``chr11:69515134-69515634``). A region given by the user is read the same way, so it matches
what a genome browser shows for that position text.
"""

from __future__ import annotations

import math
import re
import threading
from typing import Any

import numpy as np
import pandas as pd

from . import _files as F

D1_COLUMNS = [
    "chr", "start", "end", "CRE_type",
    "TAD_ID_MCF7", "boundary_distance_kb_MCF7", "TAD_ID_MDAMB231", "boundary_distance_kb_MDAMB231",
    "TAD_ID_SKBR3", "boundary_distance_kb_SKBR3",
    "H3K27ac_MCF7", "H3K27ac_MB231", "H3K27ac_SKBR3", "H3K4me1_MCF7", "H3K4me1_MB231", "H3K4me1_SKBR3",
    "ATAC_signal", "CNV_category", "nearest_gene", "dist_to_TSS_bp", "genomic_context", "phastCons_score",
    "accessibility_breadth", "cCRE_class", "ctcf_motif",
    "yost_loop_count_median", "yost_loop_count_max", "yost_n_tumours_called",
]

D1_TEXT_COLUMNS = ["chr", "CRE_type", "TAD_ID_MCF7", "TAD_ID_MDAMB231", "TAD_ID_SKBR3", "CNV_category",
                   "nearest_gene", "genomic_context", "cCRE_class"]

D1_GLOSSARY = {
    "chr, start, end": "hg38 position; start and end are 1-based and inclusive, so every element is 501 bp.",
    "CRE_type": "'enhancer' (differential in at least one contrast and overlapping an ENCODE distal "
                "enhancer-like element), 'insulator' (CTCF-family motif and within 20 kb of a consensus TAD "
                "boundary in a breast cancer cell line), or null when neither rule holds.",
    "TAD_ID_* and boundary_distance_kb_*": "TAD domain and distance to the nearest consensus TAD boundary in "
                                           "the MCF-7, MDA-MB-231 and SK-BR-3 cell lines (cell-line Hi-C, not tissue).",
    "H3K27ac_* and H3K4me1_*": "ChIP-seq signal over the element in the three cell lines (raw mean signal).",
    "ATAC_signal": "mean accessibility across the 23 cell states, each state scaled to its own total.",
    "CNV_category": "whether the element's 1 Mb window is recurrently gained or lost in malignant nuclei "
                    "pooled across the atlas; misses focal amplicons such as ERBB2 and CCND1.",
    "nearest_gene, dist_to_TSS_bp, genomic_context": "nearest transcription start site and genomic context "
                                                     "(ChIPseeker). Position only, not a regulatory link.",
    "phastCons_score": "mean vertebrate conservation (phastCons 100-way) over the element.",
    "accessibility_breadth": "in how many of the 23 cell states the element is open (0 to 23).",
    "cCRE_class": "ENCODE SCREEN v4 cCRE classes the element overlaps, or 'novel' when it overlaps none.",
    "ctcf_motif": "1 when the element carries a CTCF or CTCFL motif.",
    "yost_*": "H3K27ac HiChIP loops at the element's 10 kb bin in 13 primary breast tumours (Yost et al. 2025).",
}

BREADTH_RULE = ("An element is open in a cell state when its accessibility, with each state scaled to its own "
                "total, is above that state's median element. Breadth is the number of the 23 states where "
                "this holds.")

TIER_RULE = ("Confidence tier from Table SM34, counting independent supports among three: the gene is a GTEx "
             "v8 breast eGene, the pair is validated by CRISPRi, the gene is also the nearest gene. T1: CRISPRi "
             "support and two or more supports. T2: CRISPRi support, or two or more supports. T3: exactly one "
             "support, not CRISPRi. T4: no independent support.")

SUBTYPE_CONTRAST = "subtype vs other subtypes (epithelial, five-level)"
TVN_CONTRAST = "tumour vs normal (per cell type)"
TVN_ALL_CONTRAST = "tumour vs normal (all epithelium)"
SET_RULE = "Each set holds regions at FDR below 0.05 and an absolute log2 fold change of at least 1."

MAX_LIMIT = 500


class ElementNotFound(KeyError):
    """The id is not an atlas element."""

    def __str__(self) -> str:  # KeyError quotes its message; show it plainly
        return str(self.args[0]) if self.args else "element not found"


class DataIntegrityError(RuntimeError):
    """A data file does not match the released tables (wrong rows, columns or order)."""


# --------------------------------------------------------------------------------- helpers

def _py(v: Any) -> Any:
    """Turn a pandas or numpy value into a JSON-safe Python value (NaN becomes None)."""
    if v is None or v is pd.NA or v is pd.NaT:
        return None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        f = float(v)
        return None if math.isnan(f) or math.isinf(f) else f
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, (np.str_,)):
        return str(v)
    return v


_REGION = re.compile(r"^\s*(?:chr)?([0-9]{1,2}|X|Y|M|MT)\s*:\s*([\d,]+)\s*(?:[-–]\s*([\d,]+))?\s*$", re.I)


def parse_region(text: str) -> tuple[str, int, int]:
    """Read 'chr11:69,515,000-69,520,000' or 'chr11:69515300' into (chrom, start, end), 1-based inclusive."""
    m = _REGION.match(str(text))
    if not m:
        raise ValueError(f"Could not read the region {text!r}. Write it as chr:start-end, for example "
                         f"chr11:69515134-69515634, or chr:position for a single base.")
    name = m.group(1).upper()
    chrom = "chr" + ("M" if name == "MT" else name)
    start = int(m.group(2).replace(",", ""))
    end = int((m.group(3) or m.group(2)).replace(",", ""))
    if start < 1 or end < start:
        raise ValueError(f"In {text!r} the start must be at least 1 and not after the end.")
    return chrom, start, end


def _read_csv_chunked(path, **kw) -> pd.DataFrame:
    """Read a large CSV in chunks: same result as one read, about half the peak memory."""
    return pd.concat(pd.read_csv(path, chunksize=100_000, **kw), ignore_index=True)


def _limit(n: int | None, default: int) -> int:
    if n is None:
        return default
    return max(1, min(int(n), MAX_LIMIT))


def _norm_direction(direction: str, allowed: dict[str, str]) -> str:
    key = str(direction).strip().lower().replace("_", " ")
    if key not in allowed:
        raise ValueError(f"direction must be one of {sorted(set(allowed.values()))}, not {direction!r}.")
    return allowed[key]


def _more_open_in(contrast: str, group: str, direction: str) -> str:
    """Plain statement of which side is more accessible, because SM3's log2FC sign is not uniform."""
    if contrast == "cell-type markers (one-vs-rest)":
        return group if direction == "opened" else "all other cell states"
    if contrast == SUBTYPE_CONTRAST:
        return group if direction == "opened" else "the other epithelial subtypes"
    if contrast in (TVN_CONTRAST, TVN_ALL_CONTRAST):
        return "tumour" if direction == "gained in tumour" else "normal"
    if contrast.endswith(" vs"):           # pairwise rows: group is '<other>_<side that is more open>'
        other, _, side = group.partition("_")
        return side or group
    return group


def _pairwise_label(contrast: str, group: str) -> str:
    if contrast.endswith(" vs"):
        other = group.partition("_")[0]
        return f"pairwise: {contrast} {other}"
    return contrast


# --------------------------------------------------------------------------------- the atlas

class Atlas:
    """The SCARLET atlas: Table D1 elements, Table SM3 differential sets, peak-to-gene links,
    per-state openness and the risk-carrying regions. Tables load on first use.

    ``paths`` may name any file directly, by key: table_d1, sm03, links, open_states, risk_regions.
    """

    def __init__(self, paths: dict[str, str] | None = None):
        self._paths = dict(paths or {})
        self._lock = threading.RLock()
        self._where: dict[str, str] = {}
        self._d1: pd.DataFrame | None = None
        self._sm03: pd.DataFrame | None = None
        self._links: pd.DataFrame | None = None
        self._open: np.ndarray | None = None
        self._states: list[str] | None = None
        self._risk: pd.DataFrame | None = None
        self._risk_missing: str | None = None

    # ------------------------------------------------------------------ loading

    def _locate(self, df: F.DataFile):
        path, where = F.locate(df, self._paths.get(df.key))
        self._where[df.key] = f"{path} ({where})"
        return path

    @property
    def d1(self) -> pd.DataFrame:
        with self._lock:
            if self._d1 is None:
                self._d1 = self._load_d1()
            return self._d1

    def _load_d1(self) -> pd.DataFrame:
        path = self._locate(F.TABLE_D1)
        d = _read_csv_chunked(path, dtype={c: str for c in D1_TEXT_COLUMNS})
        if list(d.columns) != D1_COLUMNS:
            raise DataIntegrityError(f"Table D1 at {path} does not have the 28 released columns.")
        if len(d) != F.TABLE_D1.rows:
            raise DataIntegrityError(f"Table D1 at {path} has {len(d):,} rows, not {F.TABLE_D1.rows:,}.")
        d.index = pd.Index(d["chr"].astype(str) + ":" + d["start"].astype(str) + "-" + d["end"].astype(str),
                           name="element_id")
        if d.index.has_duplicates:
            raise DataIntegrityError("Table D1 has duplicate element ids.")
        self._max_width = int((d["end"] - d["start"]).max())
        self._chrom: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        for chrom, pos in d.groupby("chr", sort=False).indices.items():
            starts = d["start"].to_numpy()[pos]
            order = np.argsort(starts, kind="stable")
            pos = pos[order]
            self._chrom[str(chrom)] = (d["start"].to_numpy()[pos], d["end"].to_numpy()[pos], pos)
        upper = d["nearest_gene"].astype("string").str.upper()
        self._near = {str(k): v for k, v in upper.groupby(upper).indices.items()}
        self._row = pd.Series(np.arange(len(d)), index=d.index)
        return d

    @property
    def links(self) -> pd.DataFrame:
        with self._lock:
            if self._links is None:
                path = self._locate(F.LINKS)
                sep = "\t" if ".tsv" in path.name else ","
                lk = pd.read_csv(path, sep=sep)
                lk = lk.rename(columns={"peak": "element_id", "linked_gene": "gene", "Correlation": "correlation"})
                need = {"element_id", "gene", "correlation", "FDR"}
                if not need <= set(lk.columns):
                    raise DataIntegrityError(f"The links file at {path} lacks columns {sorted(need - set(lk.columns))}.")
                if len(lk) != F.LINKS.rows:
                    raise DataIntegrityError(f"The links file at {path} has {len(lk):,} rows, not {F.LINKS.rows:,}.")
                if "confidence_tier" not in lk.columns:
                    lk["confidence_tier"] = None
                lk = lk[["element_id", "gene", "correlation", "FDR", "confidence_tier"]].reset_index(drop=True)
                gu = lk["gene"].astype(str).str.upper()
                self._link_by_gene = {str(k): v for k, v in gu.groupby(gu).indices.items()}
                self._link_by_elem = {str(k): v for k, v in lk.groupby("element_id").indices.items()}
                self._links = lk
            return self._links

    @property
    def sm03(self) -> pd.DataFrame:
        with self._lock:
            if self._sm03 is None:
                path = self._locate(F.SM03)
                text = ["layer", "contrast", "group", "direction", "seqnames"]
                s = _read_csv_chunked(path, usecols=text + ["start", "end", "Log2FC", "FDR"],
                                      dtype={c: str for c in text})
                if len(s) != F.SM03.rows:
                    raise DataIntegrityError(f"Table SM3 at {path} has {len(s):,} rows, not {F.SM03.rows:,}.")
                s["element_id"] = s["seqnames"].astype(str) + ":" + s["start"].astype(str) + "-" + s["end"].astype(str)
                s["more_open_in"] = [_more_open_in(c, g, d) for c, g, d in zip(s.contrast, s.group, s.direction)]
                self._sm03_by_elem = {str(k): v for k, v in s.groupby("element_id").indices.items()}
                self._sm03_by_set = {k: v for k, v in s.groupby(["contrast", "group", "direction"]).indices.items()}
                self._sm03 = s
            return self._sm03

    def _open_states(self) -> tuple[np.ndarray, list[str]]:
        with self._lock:
            if self._open is None:
                d1 = self.d1
                path = self._locate(F.OPEN_STATES)
                o = pd.read_csv(path, sep="\t", dtype=np.uint8)
                if o.shape != (F.OPEN_STATES.rows, 23):
                    raise DataIntegrityError(f"The open-state file at {path} is {o.shape}, not (627812, 23).")
                info = F.manifest().get("files", {}).get("open_states.tsv.gz", {})
                want = info.get("table_d1_order_md5")
                if want:
                    import hashlib
                    got = hashlib.md5("\n".join(d1.index).encode()).hexdigest()
                    if got != want:
                        raise DataIntegrityError("Table D1 rows are not in the released order, so the per-state "
                                                 "open flags cannot be matched to them.")
                M = o.to_numpy()
                if not (M.sum(1) == d1["accessibility_breadth"].to_numpy()).all():
                    raise DataIntegrityError("The per-state open flags do not add up to Table D1's breadth.")
                self._open, self._states = M, list(o.columns)
            return self._open, self._states

    @property
    def states(self) -> list[str]:
        return list(self._open_states()[1])

    # ------------------------------------------------------------------ internals

    def _overlap(self, chrom: str, start: int, end: int) -> np.ndarray:
        """Row positions of elements overlapping [start, end] (1-based inclusive), in genomic order."""
        self.d1
        if chrom not in self._chrom:
            raise ValueError(f"{chrom} has no atlas elements. The atlas covers chr1 to chr22 and chrX.")
        starts, ends, pos = self._chrom[chrom]
        lo = np.searchsorted(starts, start - self._max_width, side="left")
        hi = np.searchsorted(starts, end, side="right")
        hit = ends[lo:hi] >= start
        return pos[lo:hi][hit]

    def _pos(self, element_id: str) -> int:
        d1 = self.d1
        msg = (f"{element_id!r} is not an atlas element id. Ids are written chr:start-end as in Table D1, "
               f"for example chr11:69515134-69515634.")
        try:
            chrom, s, e = parse_region(element_id)
        except ValueError:
            raise ElementNotFound(msg) from None
        p = self._row.get(f"{chrom}:{s}-{e}")
        if p is not None:
            return int(p)
        near = [d1.index[q] for q in self._overlap(chrom, s, e)[:5]] if chrom in self._chrom else []
        hint = f" Elements overlapping that span: {', '.join(near)}." if near else ""
        raise ElementNotFound(msg + hint)

    def _summary(self, p: int) -> dict:
        r = self.d1.iloc[p]
        return {
            "element_id": self.d1.index[p],
            "nearest_gene": _py(r["nearest_gene"]),
            "dist_to_TSS_bp": _py(r["dist_to_TSS_bp"]),
            "genomic_context": _py(r["genomic_context"]),
            "cCRE_class": _py(r["cCRE_class"]),
            "CRE_type": _py(r["CRE_type"]),
            "accessibility_breadth": _py(r["accessibility_breadth"]),
        }

    def _gene_symbol(self, gene: str) -> str:
        g = str(gene).strip()
        if not g:
            raise ValueError("Give a gene symbol, for example CCND1.")
        return g.upper()

    # ------------------------------------------------------------------ public queries

    def find_elements(self, gene: str | None = None, region: str | None = None, limit: int = 50) -> dict:
        """Elements near a gene, overlapping a region, or both (both means elements that satisfy both).

        By gene: elements whose nearest gene is that gene, and elements linked to it by a peak-to-gene
        link. Linked elements come first, strongest correlation first, then nearest-gene-only elements,
        closest to the transcription start site first. By region: genomic order.
        """
        if not gene and not region:
            raise ValueError("Give a gene symbol, a region (chr:start-end), or both.")
        lim = _limit(limit, 50)
        d1 = self.d1
        query: dict[str, Any] = {}
        in_region = None
        if region:
            chrom, s, e = parse_region(region)
            in_region = self._overlap(chrom, s, e)
            query["region"] = f"{chrom}:{s}-{e}"
        corr: dict[int, float] = {}
        near = np.array([], dtype=int)
        if gene:
            g = self._gene_symbol(gene)
            near = self._near.get(g, np.array([], dtype=int))
            lk = self.links
            for i in self._link_by_gene.get(g, []):
                p = int(self._row[lk.at[i, "element_id"]])
                corr[p] = max(corr.get(p, -1.0), float(lk.at[i, "correlation"]))
            query["gene"] = g
        if gene:
            linked = sorted(corr, key=lambda p: -corr[p])
            near_set = set(int(p) for p in near)
            near_only = sorted(near_set - set(corr),
                               key=lambda p: (abs(d1["dist_to_TSS_bp"].iat[p]), p))
            order = linked + near_only
            if in_region is not None:
                keep = set(int(p) for p in in_region)
                order = [p for p in order if p in keep]
        else:
            near_set = set()
            order = [int(p) for p in in_region]
        out = []
        for p in order[:lim]:
            item = self._summary(p)
            if gene:
                item["matched_by"] = [m for m, ok in (("nearest gene", p in near_set), ("peak-to-gene link", p in corr)) if ok]
                if p in corr:
                    item["link_correlation"] = corr[p]
            out.append(item)
        res: dict[str, Any] = {"query": query, "n_found": len(order), "n_returned": len(out),
                               "n_omitted": len(order) - len(out), "elements": out}
        if gene:
            res["n_by_nearest_gene"] = sum(1 for p in order if p in near_set)
            res["n_by_link"] = sum(1 for p in order if p in corr)
            if not order and in_region is None:
                res["note"] = (f"No element has {query['gene']} as its nearest gene or as a linked gene. Check the "
                               f"symbol (HGNC symbols, as in Table D1 and the link table).")
        return res

    def element(self, element_id: str) -> dict:
        """Every Table D1 field for one element, its breadth, and the cell states it is open in."""
        p = self._pos(element_id)
        d1 = self.d1
        row = {c: _py(d1[c].iat[p]) for c in D1_COLUMNS}
        M, states = self._open_states()
        open_in = [s for s, x in zip(states, M[p]) if x]
        self.links
        return {
            "element_id": d1.index[p],
            "length_bp": int(row["end"] - row["start"] + 1),
            "fields": row,
            "accessibility_breadth": row["accessibility_breadth"],
            "open_in_states": open_in,
            "not_open_in_states": [s for s in states if s not in open_in],
            "n_linked_genes": int(len(self._link_by_elem.get(d1.index[p], []))),
            "breadth_rule": BREADTH_RULE,
        }

    def linked_genes(self, element_id: str) -> dict:
        """Genes linked to one element by peak-to-gene correlation, strongest first."""
        p = self._pos(element_id)
        eid = self.d1.index[p]
        lk = self.links
        rows = lk.iloc[self._link_by_elem.get(eid, [])].sort_values("correlation", ascending=False)
        res = {
            "element_id": eid,
            "nearest_gene": _py(self.d1["nearest_gene"].iat[p]),
            "n_links": len(rows),
            "links": [{"gene": r.gene, "correlation": _py(r.correlation), "FDR": _py(r.FDR),
                       "confidence_tier": _py(r.confidence_tier)} for r in rows.itertuples()],
            "about": "Correlation between element accessibility and imputed gene expression across 500 "
                     "aggregates of nuclei (ArchR addPeak2GeneLinks). " + TIER_RULE,
        }
        if not len(rows):
            res["note"] = "This element has no peak-to-gene link. Most atlas elements have none (45,556 of 627,812 do)."
        return res

    def linked_elements(self, gene: str, limit: int = 50) -> dict:
        """Elements linked to a gene by peak-to-gene correlation, strongest first."""
        g = self._gene_symbol(gene)
        lim = _limit(limit, 50)
        lk = self.links
        rows = lk.iloc[self._link_by_gene.get(g, [])].sort_values("correlation", ascending=False)
        d1 = self.d1
        out = []
        for r in rows.head(lim).itertuples():
            p = int(self._row[r.element_id])
            out.append({"element_id": r.element_id, "correlation": _py(r.correlation), "FDR": _py(r.FDR),
                        "confidence_tier": _py(r.confidence_tier), "nearest_gene": _py(d1["nearest_gene"].iat[p]),
                        "dist_to_TSS_bp": _py(d1["dist_to_TSS_bp"].iat[p])})
        res = {"gene": rows.gene.iat[0] if len(rows) else g, "n_links": len(rows), "n_returned": len(out),
               "n_omitted": len(rows) - len(out), "elements": out, "about": TIER_RULE}
        if not len(rows):
            res["note"] = f"No peak-to-gene link names {g}. The links cover 9,828 genes."
        return res

    def differential(self, element_id: str | None = None, region: str | None = None, limit: int = 100) -> dict:
        """Every Table SM3 differential set that an element (or any element in a region) belongs to."""
        if bool(element_id) == bool(region):
            raise ValueError("Give exactly one of element_id or region.")
        lim = _limit(limit, 100)
        if element_id:
            ids = [self.d1.index[self._pos(element_id)]]
            query = {"element_id": ids[0]}
        else:
            chrom, s, e = parse_region(region)
            ids = list(self.d1.index[self._overlap(chrom, s, e)])
            query = {"region": f"{chrom}:{s}-{e}", "n_elements_in_region": len(ids)}
        s3 = self.sm03
        pos = [i for eid in ids for i in self._sm03_by_elem.get(eid, [])]
        rows = s3.iloc[pos] if pos else s3.iloc[[]]
        rows = rows.sort_values(["element_id", "layer", "contrast", "group", "FDR"])
        out = [{"element_id": r.element_id, "contrast": _pairwise_label(r.contrast, r.group), "group": r.group,
                "direction": r.direction, "more_open_in": r.more_open_in, "log2FC": _py(r.Log2FC), "FDR": _py(r.FDR)}
               for r in rows.head(lim).itertuples()]
        res = {"query": query, "n_rows": len(rows), "n_elements_with_rows": int(rows.element_id.nunique()),
               "n_returned": len(out), "n_omitted": len(rows) - len(out), "rows": out,
               "about": SET_RULE + " log2FC is as written in Table SM3; its sign is not uniform across contrasts "
                        "(per-cell-type tumour-vs-normal sets give positive values for both directions), so read "
                        "more_open_in for the side that is more accessible."}
        if not len(rows):
            res["note"] = "Not in any differential set. Most atlas elements are not (183,694 of 627,812 are)."
        return res

    def _set_page(self, contrast: str, group: str, direction: str, limit: int, offset: int) -> dict:
        s3 = self.sm03
        pos = self._sm03_by_set.get((contrast, group, direction), np.array([], dtype=int))
        rows = s3.iloc[pos].copy()
        rows["absfc"] = rows.Log2FC.abs()
        rows = rows.sort_values(["FDR", "absfc", "element_id"], ascending=[True, False, True])
        lim, off = _limit(limit, 50), max(0, int(offset or 0))
        page = rows.iloc[off:off + lim]
        d1 = self.d1
        members = []
        for r in page.itertuples():
            p = int(self._row[r.element_id])
            members.append({"element_id": r.element_id, "log2FC": _py(r.Log2FC), "FDR": _py(r.FDR),
                            "nearest_gene": _py(d1["nearest_gene"].iat[p]),
                            "cCRE_class": _py(d1["cCRE_class"].iat[p])})
        return {"n_regions": len(rows), "offset": off, "n_returned": len(members),
                "n_after_this_page": max(0, len(rows) - off - len(members)),
                "order": "FDR ascending, then larger absolute log2FC first", "members": members}

    def subtype_sets(self, subtype: str | None = None, direction: str = "opened", limit: int = 50,
                     offset: int = 0) -> dict:
        """Regions more (opened) or less (closed) accessible in one epithelial subtype than in the others."""
        self.sm03
        sizes = {f"{g} {d}": len(v) for (c, g, d), v in sorted(self._sm03_by_set.items()) if c == SUBTYPE_CONTRAST}
        res: dict[str, Any] = {"contrast": SUBTYPE_CONTRAST, "all_set_sizes": sizes, "about": SET_RULE}
        if subtype is None:
            return res
        groups = sorted({g for (c, g, d) in self._sm03_by_set if c == SUBTYPE_CONTRAST})
        lookup = {g.lower(): g for g in groups}
        lookup.update({"tamr": "Luminal_TamR", "luminal tamr": "Luminal_TamR", "luminal-tamr": "Luminal_TamR"})
        key = str(subtype).strip().lower()
        if key not in lookup:
            raise ValueError(f"subtype must be one of {groups}, not {subtype!r}.")
        g = lookup[key]
        dr = _norm_direction(direction, {"opened": "opened", "open": "opened", "up": "opened",
                                         "closed": "closed", "close": "closed", "down": "closed"})
        res.update({"subtype": g, "direction": dr, "more_open_in": _more_open_in(SUBTYPE_CONTRAST, g, dr)})
        res.update(self._set_page(SUBTYPE_CONTRAST, g, dr, limit, offset))
        return res

    def tumour_vs_normal(self, cell_type: str = "Luminal", direction: str = "gained", limit: int = 50,
                         offset: int = 0) -> dict:
        """Regions gained or lost in tumour against normal tissue, within one cell state or across all epithelium."""
        self.sm03
        sizes = {f"{g}: {d}": len(v) for (c, g, d), v in sorted(self._sm03_by_set.items())
                 if c in (TVN_CONTRAST, TVN_ALL_CONTRAST)}
        groups = sorted({g for (c, g, d) in self._sm03_by_set if c == TVN_CONTRAST}) + ["all epithelium"]
        lookup = {g.lower(): g for g in groups}
        lookup.update({"all": "all epithelium", "epithelium": "all epithelium"})
        key = str(cell_type).strip().lower()
        if key not in lookup:
            raise ValueError(f"cell_type must be one of {groups}, not {cell_type!r}.")
        g = lookup[key]
        dr = _norm_direction(direction, {"gained": "gained in tumour", "gained in tumour": "gained in tumour",
                                         "gain": "gained in tumour", "up": "gained in tumour",
                                         "lost": "lost in tumour", "lost in tumour": "lost in tumour",
                                         "loss": "lost in tumour", "down": "lost in tumour"})
        contrast = TVN_ALL_CONTRAST if g == "all epithelium" else TVN_CONTRAST
        res: dict[str, Any] = {"contrast": contrast, "cell_type": g, "direction": dr,
                               "more_open_in": "tumour" if dr == "gained in tumour" else "normal",
                               "all_set_sizes": sizes,
                               "about": SET_RULE + " A per-cell-type contrast compares nuclei of that chromatin state "
                                        "from tumour samples with nuclei of the same state from normal samples."}
        res.update(self._set_page(contrast, g, dr, limit, offset))
        if res["n_regions"] == 0:
            res["note"] = f"Table SM3 holds no regions for {g}, {dr}."
        return res

    def risk_regions(self) -> dict:
        """The 12 luminal tumour-gained regions that hold fine-mapped breast cancer risk variants."""
        with self._lock:
            if self._risk is None and self._risk_missing is None:
                try:
                    path = self._locate(F.RISK_REGIONS)
                    self._risk = pd.read_csv(path, sep="\t")
                except F.DataNotFound as e:
                    self._risk_missing = str(e)
        if self._risk is None:
            return {"available": False, "note": self._risk_missing}
        rr = self._risk
        lk = self.links
        d1 = self.d1
        out = []
        for r in rr.itertuples():
            eid = f"{r.chrom}:{r.start}-{r.end}"
            p = self._row.get(eid)
            links = lk.iloc[self._link_by_elem.get(eid, [])].sort_values("correlation", ascending=False)
            out.append({
                "element_id": eid, "locus": r.band, "variants": str(r.variants).split(","),
                "n_variants": _py(r.n_variants), "n_ER_positive_variants": _py(r.n_ER_positive),
                "log2FC_tumour_vs_normal_luminal": _py(r.log2FC),
                "nearest_gene": _py(d1["nearest_gene"].iat[int(p)]) if p is not None else None,
                "linked_genes": [{"gene": x.gene, "correlation": _py(x.correlation)} for x in links.itertuples()],
            })
        return {"available": True, "n_regions": len(out), "n_loci": int(rr.band.nunique()), "regions": out,
                "about": "Regions in the luminal tumour-gained set (luminal nuclei, tumour against normal) that "
                         "contain at least one strong credible causal breast cancer risk variant from the "
                         "fine-mapping of Fachal et al. 2020. A locus is a cytogenetic band. n_ER_positive_variants "
                         "counts the variants that are also ER-positive credible variants."}

    def overview(self) -> dict:
        """What the atlas holds, the 23 cell states, every differential set with its size, and where data came from."""
        d1 = self.d1
        s3 = self.sm03
        lk = self.links
        sets = [{"contrast": _pairwise_label(c, g), "group": g, "direction": d, "more_open_in": _more_open_in(c, g, d),
                 "n_regions": len(v)} for (c, g, d), v in sorted(self._sm03_by_set.items())]
        rr = self.risk_regions()
        return {
            "atlas": "SCARLET single-nucleus chromatin accessibility atlas of the human breast: 511,503 nuclei from "
                     "87 breast tissue samples in six published cohorts, 23 cell states, 627,812 accessible "
                     "elements (hg38).",
            "paper": "Ogundimu F, Syx L, Servant N, Toomey S, Furney SJ. A single-nucleus chromatin atlas of the "
                     "human breast reveals enrichment of inherited breast cancer risk in tumour-associated luminal "
                     "regulatory elements. Manuscript submitted.",
            "data_doi": F.ZENODO_DOI,
            "n_elements": len(d1),
            "coordinates": "hg38; element ids are chr:start-end with start and end 1-based and inclusive (501 bp).",
            "cell_states": self.states,
            "breadth_rule": BREADTH_RULE,
            "n_links": len(lk), "n_linked_elements": int(lk.element_id.nunique()), "n_linked_genes": int(lk.gene.nunique()),
            "n_differential_regions": int(s3.element_id.nunique()),
            "differential_sets": sets,
            "differential_rule": SET_RULE,
            "risk_regions_available": rr.get("available", False),
            "table_d1_columns": D1_GLOSSARY,
            "data_sources": dict(self._where),
        }

    def where(self) -> dict:
        """Where each loaded table was read from."""
        return dict(self._where)

    def verify(self) -> dict:
        """Load every table and check it against the released versions. Returns one line per file."""
        report = {}
        for df in (F.TABLE_D1, F.SM03):
            path = self._locate(df)
            got = F.content_md5(path)
            report[df.key] = {"path": str(path), "content_md5_matches_release": got == df.content_md5}
        self.d1, self.sm03, self.links
        self._open_states()
        report["rows"] = {"table_d1": len(self.d1), "sm03": len(self.sm03), "links": len(self.links),
                          "open_states": int(self._open.shape[0])}
        report["open_states_match_breadth"] = True  # _open_states() raises otherwise
        report["risk_regions"] = self.risk_regions().get("n_regions", "not found")
        return report
