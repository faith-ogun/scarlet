"""Known answers from the paper, checked on the real tables."""

import csv
import gzip
import math
import os
import random

import pytest

from scarlet_atlas import ElementNotFound
from scarlet_atlas import _files as F
from scarlet_atlas.atlas import D1_COLUMNS

CCND1_ELEMENT = "chr11:69515134-69515634"


# ------------------------------------------------------------------ the paper's numbers

def test_table_d1_has_627812_elements(atlas):
    assert len(atlas.d1) == 627_812
    assert list(atlas.d1.columns) == D1_COLUMNS


def test_deposit_files_are_the_released_versions(atlas):
    report = atlas.verify()
    assert report["table_d1"]["content_md5_matches_release"]
    assert report["sm03"]["content_md5_matches_release"]


def test_links_67301_rows_45556_elements_9828_genes(atlas):
    lk = atlas.links
    assert len(lk) == 67_301
    assert lk.element_id.nunique() == 45_556
    assert lk.gene.nunique() == 9_828
    assert lk.element_id.isin(atlas.d1.index).all()


def test_ccnd1_element_links_to_ccnd1_and_lto1(atlas):
    res = atlas.linked_genes(CCND1_ELEMENT)
    r = {x["gene"]: x["correlation"] for x in res["links"]}
    assert set(r) == {"CCND1", "LTO1"}
    assert round(r["CCND1"], 3) == 0.668
    assert round(r["LTO1"], 3) == 0.677
    assert [x["gene"] for x in res["links"]] == ["LTO1", "CCND1"]   # strongest first


def test_sm03_has_448679_rows_and_183694_regions(atlas):
    assert len(atlas.sm03) == 448_679
    assert atlas.sm03.element_id.nunique() == 183_694
    assert atlas.sm03.element_id.isin(atlas.d1.index).all()


@pytest.mark.parametrize("subtype,direction,n", [("HER2", "opened", 4_280), ("Basal", "opened", 10_044),
                                                  ("Basal", "closed", 11_038)])
def test_subtype_set_sizes(atlas, subtype, direction, n):
    res = atlas.subtype_sets(subtype, direction, limit=5)
    assert res["n_regions"] == n
    assert res["all_set_sizes"][f"{subtype} {direction}"] == n
    assert res["n_returned"] == 5 and res["n_after_this_page"] == n - 5


def test_luminal_lost_in_tumour_has_5101(atlas):
    res = atlas.tumour_vs_normal("Luminal", "lost", limit=10)
    assert res["n_regions"] == 5_101
    assert res["more_open_in"] == "normal"


def test_luminal_gained_in_tumour_has_1832(atlas):
    assert atlas.tumour_vs_normal("Luminal", "gained")["n_regions"] == 1_832


# ------------------------------------------------------------------ per-state openness

def test_open_states_reproduce_breadth_for_every_element(atlas):
    M, states = atlas._open_states()
    assert len(states) == 23 and "Cycling_T" in states
    assert (M.sum(1) == atlas.d1["accessibility_breadth"].to_numpy()).all()


def test_element_reports_its_open_states(atlas):
    e = atlas.element(CCND1_ELEMENT)
    assert e["length_bp"] == 501
    assert len(e["open_in_states"]) == e["accessibility_breadth"] == e["fields"]["accessibility_breadth"]
    assert len(e["open_in_states"]) + len(e["not_open_in_states"]) == 23
    assert "Luminal" in e["open_in_states"]
    assert e["n_linked_genes"] == 2


# ------------------------------------------------------------------ fidelity to the released file

def test_element_fields_equal_the_raw_csv(atlas, data_dir):
    """300 random rows read with the csv module must come back unchanged through element()."""
    path = os.path.join(data_dir, F.TABLE_D1.names[0])
    rng = random.Random(1)
    want = set(rng.sample(range(627_812), 300)) | {0, 627_811}
    rows = {}
    with gzip.open(path, "rt", newline="") as f:
        rd = csv.reader(f)
        header = next(rd)
        for i, row in enumerate(rd):
            if i in want:
                rows[i] = dict(zip(header, row))
    assert len(rows) == len(want)
    for raw in rows.values():
        got = atlas.element(f"{raw['chr']}:{raw['start']}-{raw['end']}")["fields"]
        for col, text in raw.items():
            v = got[col]
            if text in ("NA", ""):
                assert v is None, (col, text, v)
            elif isinstance(v, str):
                assert v == text, (col, text, v)
            else:
                assert math.isclose(float(text), v, rel_tol=1e-12, abs_tol=0), (col, text, v)


def test_bundled_links_equal_published_sm33(atlas, data_dir):
    path = os.path.join(data_dir, "SM33_SM34_peak_to_gene_links_with_confidence_tiers.csv")
    if not os.path.exists(path):
        pytest.skip("SM33_SM34 table not in SCARLET_DATA_DIR")
    import pandas as pd
    sm = pd.read_csv(path).rename(columns={"peak": "element_id", "linked_gene": "gene"})
    m = atlas.links.merge(sm, on=["element_id", "gene"], how="outer", indicator=True)
    assert (m._merge == "both").all()
    assert (m.correlation_x == m.correlation_y).all()
    assert (m.FDR_x == m.FDR_y).all()
    assert (m.confidence_tier_x == m.confidence_tier_y).all()


# ------------------------------------------------------------------ risk-carrying regions

def test_risk_regions_12_at_10_loci(atlas):
    rr = atlas.risk_regions()
    assert rr["available"] and rr["n_regions"] == 12 and rr["n_loci"] == 10
    by_id = {r["element_id"]: r for r in rr["regions"]}
    cc = by_id[CCND1_ELEMENT]
    assert cc["locus"] == "11q13.3" and cc["n_variants"] == 4
    assert {g["gene"] for g in cc["linked_genes"]} == {"CCND1", "LTO1"}
    gained = atlas.sm03[(atlas.sm03.contrast == "tumour vs normal (per cell type)") & (atlas.sm03.group == "Luminal")
                        & (atlas.sm03.direction == "gained in tumour")]
    lfc = dict(zip(gained.element_id, gained.Log2FC))
    for eid, r in by_id.items():
        assert eid in lfc
        assert round(lfc[eid], 3) == pytest.approx(r["log2FC_tumour_vs_normal_luminal"])


# ------------------------------------------------------------------ queries behave

def test_find_by_position_returns_the_containing_element(atlas):
    res = atlas.find_elements(region="chr11:69,515,300")
    assert [e["element_id"] for e in res["elements"]] == [CCND1_ELEMENT]
    edge = atlas.find_elements(region="chr11:69515634-69515634")    # end is inclusive
    assert [e["element_id"] for e in edge["elements"]] == [CCND1_ELEMENT]
    assert atlas.find_elements(region="chr11:69515635-69515635")["n_found"] == 0


def test_find_by_region_counts_match_a_direct_filter(atlas):
    d = atlas.d1
    res = atlas.find_elements(region="chr11:69000000-70000000", limit=10)
    direct = ((d.chr == "chr11") & (d.start <= 70_000_000) & (d.end >= 69_000_000)).sum()
    assert res["n_found"] == direct and res["n_returned"] == 10 and res["n_omitted"] == direct - 10


def test_find_by_gene_puts_links_first(atlas):
    res = atlas.find_elements(gene="ccnd1", limit=500)
    assert res["query"]["gene"] == "CCND1"
    ids = [e["element_id"] for e in res["elements"]]
    assert CCND1_ELEMENT in ids
    n_link = res["n_by_link"]
    assert n_link == len(atlas.linked_elements("CCND1", limit=500)["elements"])
    assert all("peak-to-gene link" in e["matched_by"] for e in res["elements"][:n_link])
    corr = [e["link_correlation"] for e in res["elements"][:n_link]]
    assert corr == sorted(corr, reverse=True)
    near = (atlas.d1.nearest_gene == "CCND1").sum()
    assert res["n_by_nearest_gene"] == near


def test_differential_for_the_ccnd1_element(atlas):
    res = atlas.differential(CCND1_ELEMENT)
    assert res["n_rows"] == (atlas.sm03.element_id == CCND1_ELEMENT).sum()
    tvn = [r for r in res["rows"] if r["contrast"] == "tumour vs normal (per cell type)"]
    assert tvn and tvn[0]["group"] == "Luminal" and tvn[0]["more_open_in"] == "tumour"
    assert round(tvn[0]["log2FC"], 2) == 3.54


def test_pairwise_rows_name_the_more_open_side(atlas):
    res = atlas.differential(CCND1_ELEMENT)
    pw = {r["contrast"]: r["more_open_in"] for r in res["rows"] if r["contrast"].startswith("pairwise")}
    assert pw == {"pairwise: HER2Epi vs Luminal": "Luminal", "pairwise: Luminal vs BasalEMT": "Luminal"}


def test_an_element_in_no_set_says_so(atlas):
    lonely = atlas.d1.index[~atlas.d1.index.isin(atlas.sm03.element_id)][0]
    res = atlas.differential(lonely)
    assert res["n_rows"] == 0 and "note" in res


def test_paging_through_a_set_covers_it_once(atlas):
    seen = []
    off = 0
    while True:
        page = atlas.subtype_sets("HER2", "opened", limit=500, offset=off)
        seen += [m["element_id"] for m in page["members"]]
        if not page["n_after_this_page"]:
            break
        off += 500
    assert len(seen) == len(set(seen)) == 4_280


def test_results_are_json_safe(atlas):
    import json
    for res in (atlas.element(CCND1_ELEMENT), atlas.overview(), atlas.risk_regions(),
                atlas.find_elements(gene="ESR1", limit=20), atlas.differential(region="chr11:69500000-69530000")):
        json.dumps(res, allow_nan=False)


def test_bad_inputs_give_clear_errors(atlas):
    with pytest.raises(ElementNotFound, match="chr11:69515134-69515634"):
        atlas.element("chr11:69515200-69515210")
    with pytest.raises(ElementNotFound):
        atlas.element("CCND1")
    with pytest.raises(ValueError, match="region"):
        atlas.find_elements(region="eleven:1-2")
    with pytest.raises(ValueError, match="subtype"):
        atlas.subtype_sets("Normal", "opened")
    with pytest.raises(ValueError, match="direction"):
        atlas.tumour_vs_normal("Luminal", "sideways")
    with pytest.raises(ValueError, match="chrY"):
        atlas.find_elements(region="chrY:1-100")
    assert atlas.linked_elements("NOT_A_GENE")["n_links"] == 0


def test_missing_deposit_file_is_reported_not_faked(tmp_path, monkeypatch):
    from scarlet_atlas import Atlas, DataNotFound
    monkeypatch.setenv("SCARLET_DATA_DIR", str(tmp_path))
    monkeypatch.setenv("SCARLET_CACHE_DIR", str(tmp_path))
    with pytest.raises(DataNotFound, match="scarlet-mcp --download"):
        Atlas().element(CCND1_ELEMENT)
