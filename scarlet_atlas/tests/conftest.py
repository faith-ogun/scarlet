"""Tests run on the real released tables, never on synthetic stand-ins.

Set SCARLET_DATA_DIR to a folder holding atlas_627812_peaks_CRE_map.csv.gz and
SM03_differential_accessibility_with_cCRE_annotation.csv.gz (the Zenodo deposit files).
Without it every test is skipped with a message, rather than passing on nothing.
"""

import os

import pytest

PER_FILE_OVERRIDES = ("SCARLET_TABLE_D1", "SCARLET_SM03", "SCARLET_LINKS", "SCARLET_OPEN_STATES",
                      "SCARLET_RISK_REGIONS")


def _data_dir():
    d = os.environ.get("SCARLET_DATA_DIR")
    return d if d and os.path.isdir(d) else None


@pytest.fixture(scope="session")
def data_dir():
    d = _data_dir()
    if not d:
        pytest.skip("SCARLET_DATA_DIR is not set to a folder holding the released tables")
    return d


@pytest.fixture(scope="session")
def atlas(data_dir, tmp_path_factory):
    for k in PER_FILE_OVERRIDES:      # make sure the tests read the deposit files and the bundled data
        os.environ.pop(k, None)
    os.environ["SCARLET_CACHE_DIR"] = str(tmp_path_factory.mktemp("empty_cache"))
    from scarlet_atlas import Atlas
    return Atlas()
