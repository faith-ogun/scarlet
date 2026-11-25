"""MCP server for the SCARLET breast chromatin atlas (stdio transport).

Run it with the console script ``scarlet-mcp``, or ``python -m scarlet_atlas.mcp_server``.

    scarlet-mcp              serve over stdio (what Claude Desktop and other MCP clients launch)
    scarlet-mcp --check      say where each data file was found and check it, then exit
    scarlet-mcp --download   fetch Table D1 and Table SM3 from Zenodo into the cache, then exit

Nothing is written to standard output except MCP messages, because stdout is the transport.
"""

from __future__ import annotations

import argparse
import functools
import json
import logging
import sys
import threading
from typing import Any, Optional

try:  # mcp 2.x renamed FastMCP to MCPServer
    from mcp.server.mcpserver import MCPServer as _Server
    from mcp.server.mcpserver.exceptions import ToolError
except ImportError:  # mcp 1.x
    from mcp.server.fastmcp import FastMCP as _Server
    from mcp.server.fastmcp.exceptions import ToolError

from . import DataIntegrityError, __version__, default_atlas
from . import _files as F

log = logging.getLogger("scarlet_atlas")

INSTRUCTIONS = (
    "SCARLET is a single-nucleus chromatin accessibility atlas of the human breast: 511,503 nuclei from 87 "
    "tumour and normal samples, 23 cell states, and 627,812 accessible elements on hg38. These tools read the "
    "tables released with the paper; they do not run new analyses. Element ids look like "
    "chr11:69515134-69515634 (start and end both 1-based and inclusive). Call atlas_overview first if you need "
    "the cell-state names or the list of differential sets. Peak-to-gene links are correlations, not proof of "
    "regulation, and a nearest gene is position only. Report numbers as the tools give them."
)

mcp = _Server("scarlet-atlas", instructions=INSTRUCTIONS)

# Failures a caller can fix (a wrong id, an unknown subtype, a missing data file). Their message is
# passed to the model as a ToolError; any other exception is a bug and the SDK reports it generically.
_EXPECTED = (ValueError, KeyError, FileNotFoundError, F.DownloadError, DataIntegrityError)


def _tool(fn):
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except _EXPECTED as e:
            raise ToolError(str(e)) from e
    return mcp.tool()(wrapper)


@_tool
def atlas_overview() -> dict[str, Any]:
    """Describe the atlas: what it is, the 23 cell states, every differential set with its size, what each
    Table D1 column means, and where the data files were loaded from. Call this first when you need names
    to pass to the other tools. The first call can take several seconds while the tables load."""
    return default_atlas().overview()


@_tool
def find_elements(gene: Optional[str] = None, region: Optional[str] = None, limit: int = 50) -> dict[str, Any]:
    """Find atlas elements by gene, by region, or both.

    gene: a gene symbol such as "CCND1". Returns elements whose nearest gene is that gene and elements linked
    to it by a peak-to-gene link. Linked elements come first (strongest correlation first), then the rest
    (closest to the gene's transcription start site first). Each element says how it matched.
    region: "chr:start-end" on hg38, 1-based inclusive, for example "chr11:69,500,000-69,530,000", or
    "chr:position" for one base. Returns elements overlapping it, in genomic order.
    Give both to keep only elements that match the gene and lie in the region.
    limit: how many elements to return (1 to 500). The result says how many were found and how many omitted.
    """
    return default_atlas().find_elements(gene=gene, region=region, limit=limit)


@_tool
def element(element_id: str) -> dict[str, Any]:
    """Everything Table D1 holds for one element, plus the cell states it is open in.

    element_id: "chr:start-end" exactly as in Table D1, for example "chr11:69515134-69515634". If the id is not
    an element, the error names elements overlapping that span.
    Returns all 28 Table D1 fields (null where the table has NA), the accessibility breadth (0 to 23), the
    states the element is open in and not open in, and how many genes it is linked to.
    """
    return default_atlas().element(element_id)


@_tool
def linked_genes(element_id: str) -> dict[str, Any]:
    """Genes whose imputed expression correlates with this element's accessibility (peak-to-gene links),
    strongest first, each with its correlation, FDR and confidence tier (T1 strongest to T4 no independent
    support). Also gives the element's nearest gene for comparison. Most elements have no link."""
    return default_atlas().linked_genes(element_id)


@_tool
def linked_elements(gene: str, limit: int = 50) -> dict[str, Any]:
    """Elements linked to a gene by peak-to-gene correlation, strongest first, each with correlation, FDR,
    confidence tier and the element's own nearest gene. gene: a symbol such as "ESR1". limit: 1 to 500."""
    return default_atlas().linked_elements(gene, limit=limit)


@_tool
def differential(element_id: Optional[str] = None, region: Optional[str] = None, limit: int = 100) -> dict[str, Any]:
    """Every differential accessibility set (Table SM3) an element belongs to, or every set any element in a
    region belongs to. Give exactly one of element_id or region.

    Each row gives the contrast, the group, the direction, more_open_in (the side that is more accessible,
    stated plainly), log2FC and FDR. Contrasts: cell-type markers (one state against all others), subtype
    against the other subtypes, pairwise epithelial comparisons, tumour against normal per cell state, and
    tumour against normal across all epithelium. Read more_open_in rather than the sign of log2FC, because
    the sign convention differs between contrasts in Table SM3."""
    return default_atlas().differential(element_id=element_id, region=region, limit=limit)


@_tool
def subtype_sets(subtype: Optional[str] = None, direction: str = "opened", limit: int = 50,
                 offset: int = 0) -> dict[str, Any]:
    """Regions more open ("opened") or less open ("closed") in one epithelial subtype than in the other
    subtypes. subtype: Luminal, HER2, Basal or Luminal_TamR; leave it empty to get only the size of every set.
    Returns the set size and one page of members (most significant first), each with log2FC, FDR, nearest
    gene and cCRE class. Use offset to page through a set; limit is 1 to 500."""
    return default_atlas().subtype_sets(subtype, direction, limit=limit, offset=offset)


@_tool
def tumour_vs_normal(cell_type: str = "Luminal", direction: str = "gained", limit: int = 50,
                     offset: int = 0) -> dict[str, Any]:
    """Regions gained ("gained") or lost ("lost") in tumour compared with normal tissue.

    cell_type: Luminal, Normal_Myoepithelial or Normal_Epithelium_Mixed compare nuclei of that chromatin state
    from tumour samples with the same state from normal samples; "all epithelium" compares all epithelial
    nuclei. Cell-state names describe chromatin state, not the tissue a nucleus came from.
    Returns the size of every tumour-versus-normal set, then the size and one page of members of the chosen
    set (most significant first). Use offset to page; limit is 1 to 500."""
    return default_atlas().tumour_vs_normal(cell_type, direction, limit=limit, offset=offset)


@_tool
def risk_regions() -> dict[str, Any]:
    """The 12 luminal tumour-gained regions, at ten loci, that contain fine-mapped breast cancer risk
    variants (strong credible causal variants of Fachal et al. 2020). For each: the element, its locus
    (cytogenetic band), the variants, how many are ER-positive credible variants, the tumour-versus-normal
    log2FC in luminal cells, the nearest gene and the linked genes."""
    return default_atlas().risk_regions()


def _warm() -> None:
    """Load the tables in the background so the first tool call is quicker. Errors surface on that call."""
    try:
        a = default_atlas()
        a.d1, a.links, a.sm03
    except Exception as e:  # noqa: BLE001
        log.warning("background load stopped: %s", e)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="scarlet-mcp", description="MCP server for the SCARLET breast chromatin atlas.")
    ap.add_argument("--check", action="store_true", help="say where each data file is, check it, and exit")
    ap.add_argument("--download", action="store_true",
                    help=f"download Table D1 and Table SM3 from Zenodo (doi:{F.ZENODO_DOI}) into the cache, and exit")
    ap.add_argument("--version", action="version", version=f"scarlet-atlas {__version__}")
    args = ap.parse_args(argv)
    logging.basicConfig(stream=sys.stderr, level=logging.INFO, format="%(name)s: %(message)s")

    if args.download:
        try:
            got = F.download()
        except F.DownloadError as e:
            print(f"Download failed: {e}", file=sys.stderr)
            sys.exit(1)
        print(json.dumps(got, indent=2))
        return
    if args.check:
        try:
            print(json.dumps(default_atlas().verify(), indent=2, default=str))
        except Exception as e:  # noqa: BLE001
            print(f"Check failed: {e}", file=sys.stderr)
            sys.exit(1)
        return

    threading.Thread(target=_warm, daemon=True).start()
    mcp.run("stdio")


if __name__ == "__main__":
    main()
