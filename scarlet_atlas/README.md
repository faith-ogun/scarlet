# scarlet-atlas

`scarlet-atlas` gives programmatic access to the SCARLET single-nucleus chromatin atlas of the human breast: its 627,812 accessible elements, the differential accessibility sets, the peak-to-gene links, the cell states each element is open in, and the 12 risk-carrying regions. It is a Python package and a local MCP server, so the same queries can be run from Python or by an AI assistant such as Claude.

The atlas is described in: Ogundimu F, Syx L, Servant N, Toomey S, Furney SJ. *A single-nucleus chromatin atlas of the human breast reveals enrichment of inherited breast cancer risk in tumour-associated luminal regulatory elements.* Manuscript submitted. The data tables are deposited at Zenodo: https://doi.org/10.5281/zenodo.24333975.

## Install

Python 3.10 or later.

```bash
python -m venv .venv
source .venv/bin/activate
pip install ./scarlet_atlas          # from a clone of github.com/faith-ogun/scarlet
```

This installs the `scarlet_atlas` package and one command, `scarlet-mcp`.

## Get the data

Two tables are too large to ship in the package and are read from the Zenodo deposit:

| Table | File | Size |
|---|---|---|
| Table D1, the 627,812 atlas elements (28 columns) | `atlas_627812_peaks_CRE_map.csv.gz` | 34 MB |
| Table SM3, the consolidated differential accessibility table (448,679 rows) | `SM03_differential_accessibility_with_cCRE_annotation.csv.gz` | 25 MB |

Either download them once into the cache folder:

```bash
scarlet-mcp --download
```

or point `SCARLET_DATA_DIR` at a folder that already holds them:

```bash
export SCARLET_DATA_DIR=/path/to/folder
```

Then check that everything is found and matches the released tables:

```bash
scarlet-mcp --check
```

Three smaller files ship inside the package and need no download: the 67,301 peak-to-gene links with their confidence tiers (2.2 MB), a 0/1 flag per element per cell state (2.2 MB), and the 12 risk-carrying regions.

### How each file is found

For every file the first match wins:

1. a path passed in Python, `Atlas(paths={"table_d1": ...})`
2. the file's own environment variable: `SCARLET_TABLE_D1`, `SCARLET_SM03`, `SCARLET_LINKS`, `SCARLET_OPEN_STATES` or `SCARLET_RISK_REGIONS`
3. the folder in `SCARLET_DATA_DIR`
4. the cache folder, `SCARLET_CACHE_DIR` if set, otherwise `~/.cache/scarlet-atlas`
5. the copy inside the package (links, cell-state flags and risk regions only)

A file that is found is checked before use: Table D1 must have 627,812 rows and its 28 released columns, Table SM3 448,679 rows and the links 67,301 rows, and the cell-state flags must add up to Table D1's `accessibility_breadth` for every element. A file that fails a check raises an error; nothing falls back silently. A download is kept only if its uncompressed content has the same checksum as the table used in the paper.

## The tools

The same nine queries are available as MCP tools and as Python functions. Each returns a small dictionary. Lists are capped (default 50, at most 500), and every capped result says how many items it left out.

| Tool | What it returns |
|---|---|
| `atlas_overview()` | what the atlas is, the 23 cell states, every differential set with its size, what each Table D1 column means, and where each file was read from |
| `find_elements(gene, region, limit)` | elements whose nearest gene is the gene or that are linked to it (linked first, strongest correlation first), or elements overlapping a region, or both |
| `element(element_id)` | all 28 Table D1 fields for one element, its breadth, the cell states it is open in, and how many genes it is linked to |
| `linked_genes(element_id)` | the genes linked to an element, with correlation, FDR and confidence tier |
| `linked_elements(gene, limit)` | the elements linked to a gene, strongest first |
| `differential(element_id or region)` | every differential set the element (or any element in the region) belongs to: contrast, group, direction, the side that is more open, log2FC and FDR |
| `subtype_sets(subtype, direction, limit, offset)` | regions opened or closed in Luminal, HER2, Basal or Luminal_TamR epithelium against the other subtypes: set sizes and a page of members |
| `tumour_vs_normal(cell_type, direction, limit, offset)` | regions gained or lost in tumour against normal, per cell state (Luminal, Normal_Myoepithelial, Normal_Epithelium_Mixed) or across all epithelium: set sizes and a page of members |
| `risk_regions()` | the 12 luminal tumour-gained regions, at ten loci, holding fine-mapped breast cancer risk variants, with their variants, nearest gene and linked genes |

In Python:

```python
import scarlet_atlas as sa

sa.element("chr11:69515134-69515634")
sa.linked_genes("chr11:69515134-69515634")      # LTO1 0.677, CCND1 0.668
sa.find_elements(region="chr11:69,500,000-69,530,000")
sa.subtype_sets("HER2", "opened")["n_regions"]  # 4,280
```

### Reading the results

- **Coordinates.** hg38. An element id is `chr:start-end` exactly as in Table D1, with start and end both 1-based and inclusive, so every element is 501 bp. A region you type is read the same way, and `chr:position` finds the element containing one base.
- **Open in a cell state.** An element is open in a state when its accessibility, with each state scaled to its own total, is above that state's median element. Breadth is the number of the 23 states where this holds. The flags in the package reproduce Table D1's `accessibility_breadth` for all 627,812 elements.
- **Differential sets.** Every set holds regions at FDR below 0.05 and an absolute log2 fold change of at least 1. log2FC is positive for opened or gained regions and negative for closed or lost ones (tumour minus normal in the tumour-versus-normal sets; the deposited SM3 was corrected for this on 24 November 2026). Each row also states `more_open_in`, the side that is more accessible.
- **Links.** A peak-to-gene link is a correlation between an element's accessibility and imputed gene expression, not proof of regulation. Confidence tiers are those of Table SM35, T1 the best supported and T4 with no independent support.
- **Nearest gene** is position only. Annotation fields (nearest gene, cCRE class) always come from Table D1.

## Use with Claude Desktop

Add this to Claude Desktop's configuration file (Settings, Developer, Edit Config), then restart Claude Desktop. Use the full path to `scarlet-mcp`, which `which scarlet-mcp` prints inside the environment where you installed it, because Claude Desktop does not see your shell's `PATH`.

```json
{
  "mcpServers": {
    "scarlet-atlas": {
      "command": "/full/path/to/.venv/bin/scarlet-mcp",
      "env": {
        "SCARLET_DATA_DIR": "/path/to/folder/with/the/deposit/files"
      }
    }
  }
}
```

Leave out `env` if you used `scarlet-mcp --download`, because the cache folder is searched anyway. The server speaks MCP over stdio. It starts loading the tables in the background as soon as it is launched, so the first query takes one to two seconds.

## Tests

The tests run on the real released tables, never on stand-in data, and check the numbers reported in the paper: 627,812 elements; 67,301 links joining 45,556 elements to 9,828 genes; element chr11:69515134-69515634 linked to CCND1 (r 0.668) and LTO1 (r 0.677); subtype sets HER2 opened 4,280, Basal opened 10,044 and Basal closed 11,038; Luminal lost in tumour 5,101. They also compare 300 random elements field by field with the raw CSV, compare the bundled links with Table SM34/SM35, and start the server as a subprocess and call tools through the MCP client.

```bash
pip install "./scarlet_atlas[test]"
SCARLET_DATA_DIR=/path/to/folder pytest scarlet_atlas/tests
```

Without `SCARLET_DATA_DIR` the tests are skipped, not passed.

## Not yet tested

- **The Zenodo download.** Until the record is published on 4 December 2026 it is a private draft, so `scarlet-mcp --download` stops with an HTTP error and writes nothing. The code expects the deposit to hold the two files under the names in the table above. When the record is public, run `scarlet-mcp --download` followed by `scarlet-mcp --check` once to confirm.

## Rebuilding the bundled files

`tools/build_bundled_data.py` rebuilds the links, cell-state flags and risk regions from the analysis outputs, checks them against each other and against Table D1, and records sources and checksums in `src/scarlet_atlas/data/MANIFEST.json`. It is for maintainers and is not installed with the package.

## Licence

The code is MIT licensed, copyright RCSI University of Medicine and Health Sciences (see `LICENSE`). The bundled data files in `src/scarlet_atlas/data/` are under the Creative Commons Attribution 4.0 International licence (CC BY 4.0), not MIT, because they are derived in part from HTAN data shared under CC BY 4.0; `LICENSE-DATA.md` gives the sources and the attribution. If you use the data, please cite the article above and the Zenodo deposit.
