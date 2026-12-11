"""barcode_names.py: resolving configured barcodes against a CRF bundle."""

import json

import barcode_names as bn
import pytest


@pytest.fixture
def bundle(tmp_path):
    (tmp_path / "metadata.json").write_text(
        json.dumps({"barcodes": [{"name": "ldx01"}, {"name": "ldx02"}]})
    )
    return tmp_path


def test_ldx_name_passes_through(bundle):
    assert bn.resolve_to_bundle("ldx01", bundle) == "ldx01"


def test_unknown_barcode_names_the_bundle_vocabulary(bundle):
    with pytest.raises(bn.BarcodeVocabularyError, match="ldx01, ldx02"):
        bn.resolve_to_bundle("ldx09", bundle)


def test_retired_nbc_names_are_not_translated(bundle):
    with pytest.raises(bn.BarcodeVocabularyError):
        bn.resolve_to_bundle("nbc01", bundle)


def test_wdx_label_maps_to_emitted_name():
    assert bn.label_to_emitted("barcode03") == "bc03"
    assert bn.emitted_to_label("bc03") == "barcode03"


def test_non_bundle_directory_declares_nothing(tmp_path):
    assert bn.bundle_barcode_names(tmp_path) == set()
