"""Data access for the SCARLET single-nucleus chromatin atlas of the human breast.

    import scarlet_atlas as sa
    sa.element("chr11:69515134-69515634")
    sa.linked_genes("chr11:69515134-69515634")
    sa.subtype_sets("HER2", "opened")

The module-level functions share one ``Atlas`` that loads its tables on first use. Create your
own ``Atlas(paths={...})`` to point at particular files. See the README for where data is found.
"""

from __future__ import annotations

import threading

from ._files import ZENODO_DOI, DataNotFound, DownloadError, download
from .atlas import Atlas, DataIntegrityError, ElementNotFound, parse_region

__version__ = "0.1.0"

__all__ = [
    "Atlas", "DataIntegrityError", "DataNotFound", "DownloadError", "ElementNotFound", "ZENODO_DOI",
    "default_atlas", "differential", "download", "element", "find_elements", "linked_elements",
    "linked_genes", "overview", "parse_region", "risk_regions", "subtype_sets", "tumour_vs_normal",
]

_default: Atlas | None = None
_lock = threading.Lock()


def default_atlas() -> Atlas:
    """The shared Atlas used by the module-level functions."""
    global _default
    with _lock:
        if _default is None:
            _default = Atlas()
        return _default


def find_elements(gene=None, region=None, limit=50):
    return default_atlas().find_elements(gene=gene, region=region, limit=limit)


def element(element_id):
    return default_atlas().element(element_id)


def linked_genes(element_id):
    return default_atlas().linked_genes(element_id)


def linked_elements(gene, limit=50):
    return default_atlas().linked_elements(gene, limit=limit)


def differential(element_id=None, region=None, limit=100):
    return default_atlas().differential(element_id=element_id, region=region, limit=limit)


def subtype_sets(subtype=None, direction="opened", limit=50, offset=0):
    return default_atlas().subtype_sets(subtype, direction, limit=limit, offset=offset)


def tumour_vs_normal(cell_type="Luminal", direction="gained", limit=50, offset=0):
    return default_atlas().tumour_vs_normal(cell_type, direction, limit=limit, offset=offset)


def risk_regions():
    return default_atlas().risk_regions()


def overview():
    return default_atlas().overview()


for _f in (find_elements, element, linked_genes, linked_elements, differential, subtype_sets,
           tumour_vs_normal, risk_regions, overview):
    _f.__doc__ = getattr(Atlas, _f.__name__).__doc__
del _f
