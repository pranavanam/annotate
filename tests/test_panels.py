"""Built-in panel gene lists: counts as the source states them, provenance, and use in a report."""
import pytest

from varanno import panels


def test_every_list_has_its_source_and_the_stated_number_of_genes():
    assert len(panels.panels()) >= 9
    for p in panels.panels():
        assert p["source"]["url"].startswith("https://www.accessdata.fda.gov/") and p["source"]["where"] and len(p["source"]["sha256"]) == 64
        assert p["genes"] == sorted(set(p["genes"])) and len(p["genes"]) == p["genes_listed"]
        # an older symbol in the source never stays in the list
        assert not set(p.get("written_in_source_as", {})) & set(p["genes"])
    stated = {p["id"]: (p["genes_stated_by_source"], p["genes_listed"]) for p in panels.panels()}
    assert stated["f1cdx"] == (324, 324) and stated["tso_comprehensive"] == (517, 517) and stated["tempus_xt_cdx"] == (648, 648)
    assert stated["msk_impact_468"] == (468, 467)        # CDKN2A is listed twice in the source
    assert stated["oncomine_dx_target"] == (23, 24)      # plus ROS1, read from RNA


def test_known_genes_and_renamed_symbols():
    f1 = panels.get("F1CDx")
    assert {"BRCA1", "EGFR", "TERT", "EMSY", "NSD2"} <= set(f1["genes"]) and "C11orf30" not in f1["genes"]
    assert f1["written_in_source_as"]["C11orf30"] == "EMSY"
    assert set(panels.get("guardant360cdx")["fusion_genes"]) == {"ALK", "NTRK1", "RET", "ROS1"}
    with pytest.raises(KeyError, match="built in: f1cdx"):
        panels.get("no-such-panel")


def test_resolve_takes_a_file_or_a_built_in_id(tmp_path):
    f = tmp_path / "mine.txt"
    f.write_text("brca1\nBRCA2 # comment\n")
    assert panels.resolve(str(f)) == (["BRCA1", "BRCA2"], "mine", None)
    genes, name, source = panels.resolve("guardant360cdx")
    assert len(genes) == 55 and name == "Guardant360 CDx gene list" and source["id"] == "guardant360cdx"


def test_inherited_cancer_panel_is_built_in():
    p = panels.get("invitae_common_hereditary_cancers")
    assert p["genes_listed"] == p["genes_stated_by_source"] == 47 and {"BRCA1", "BRCA2", "MLH1", "EPCAM", "TP53"} <= set(p["genes"])
