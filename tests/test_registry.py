import pytest
from varanno.registry import load_registry


def test_commercial_profile_excludes_restricted_sources():
    reg = load_registry()
    assert reg["clinvar"].allowed("commercial")
    assert reg["alphamissense"].allowed("commercial")
    for name in ("cadd", "spliceai", "cosmic", "oncokb"):
        assert not reg[name].allowed("commercial")
        assert reg[name].allowed("research")


def test_confirm_is_treated_as_not_allowed():
    assert not load_registry()["pangolin"].allowed("commercial")


def test_every_source_has_licence_and_review_date():
    for s in load_registry().values():
        assert s.licence and s.reviewed and s.url.startswith("https://")


def test_unknown_profile():
    with pytest.raises(ValueError):
        load_registry()["clinvar"].allowed("anything")
