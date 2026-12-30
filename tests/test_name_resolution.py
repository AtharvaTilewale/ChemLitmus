"""Name clean-up, OPSIN fallback and failure reasons (HTTP mocked)."""

from types import SimpleNamespace
from urllib.parse import unquote

import pytest
import requests
from typer.testing import CliRunner

import chemlitmus
from chemlitmus.cli.main import app
from chemlitmus.config import settings
from chemlitmus.core.names import clean_name, name_variants, split_alternatives
from chemlitmus.core.pubchem import PubChemClient

ETHANOL = {"status": "SUCCESS", "smiles": "CCO", "stdinchi": "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
           "stdinchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"}


class Resp:
    def __init__(self, status, payload=None):
        self.status_code, self._payload, self.text, self.content = status, payload, "", b"sdf"
    def json(self):
        return self._payload


@pytest.fixture
def web(monkeypatch):
    """Fake PubChem/OPSIN: fill ``names``, ``inchikeys``, ``opsin``; ``fail`` maps URL text to an exception/status."""
    w = SimpleNamespace(names={}, inchikeys={}, opsin={}, suggest=[], fail={}, calls=[])

    def props(cid):
        return Resp(200, {"PropertyTable": {"Properties": [{"CID": cid, "Title": f"T{cid}", "SMILES": "CCO"}]}}) if cid else Resp(404)

    def get(self, url, **kw):
        url = unquote(url)
        w.calls.append(url)
        for part, what in w.fail.items():
            if part in url:
                if isinstance(what, int):
                    return Resp(what, {})
                raise what
        if "/opsin/" in url:
            hit = w.opsin.get(url.split("/ws/")[1].removesuffix(".json"))
            return Resp(200, hit) if hit else Resp(404, {"status": "FAILURE"})
        if "/autocomplete/" in url:
            return Resp(200, {"dictionary_terms": {"compound": w.suggest}})
        if "/name/" in url:
            return props(w.names.get(url.split("/name/")[1].split("/property/")[0]))
        if "/inchikey/" in url:
            return props(w.inchikeys.get(url.split("/inchikey/")[1].split("/")[0]))
        return Resp(200, {}) if "record_type" in url else Resp(404)

    monkeypatch.setattr(requests.Session, "get", get)
    monkeypatch.setattr(PubChemClient, "_enforce_rate_limit", lambda self: None)
    return w


@pytest.mark.parametrize("raw, expected", [
    ("O-β-D-Glucopyranosyl-cis-zeatin", "O-beta-D-Glucopyranosyl-cis-zeatin"),
    ("3_4-Dihydroxymandelaldehyde", "3,4-Dihydroxymandelaldehyde"),
    ("1_2_3-triol", "1,2,3-triol"),
    ("3′_4′-diol", "3',4'-diol"),
    ("(−)-Sophorol", "(-)-Sophorol"),
    ("sample_A", "sample_A"),
])
def test_clean_name(raw, expected):
    assert clean_name(raw) == expected


@pytest.mark.parametrize("raw, expected", [
    ("Coniferylalcohol", "Coniferyl alcohol"),
    ("4-Methylumbelliferylacetate", "4-Methylumbelliferyl acetate"),
    ("Geranylacetate", "Geranyl acetate"),
])
def test_missing_space(raw, expected):
    assert name_variants(raw) == [(expected, "added missing space")]


@pytest.mark.parametrize("raw", ["phenylacetate", "4-Hydroxyphenylacetate", "indolylacetate", "trimethylacetate", "aspirin"])
def test_rewrites_that_change_the_compound_are_not_offered(raw):
    assert name_variants(raw) == []


def test_split_alternatives():
    assert split_alternatives("Epinephrine(OrL-Adrenaline)") == ("Epinephrine", "L-Adrenaline")
    assert split_alternatives("Aspirin (or acetylsalicylic acid)") == ("Aspirin", "acetylsalicylic acid")
    for one_name in ("Flavone (oroxylin)", "Iron(III) oxide", "N-(1,3-Dihydroxy-2-propanyl)benzamide"):
        assert split_alternatives(one_name) is None


def test_exact_match_makes_one_request(web):
    web.names = {"aspirin": 2244}
    r = PubChemClient().resolve("aspirin")
    assert r.compound.cid == 2244 and r.compound.match_method is None and len(web.calls) == 1


def test_variant_and_split_matches_are_recorded(web):
    web.names = {"Coniferyl alcohol": 1, "Epinephrine": 5, "L-Adrenaline": 5}
    c = PubChemClient().resolve("Coniferylalcohol").compound
    assert (c.cid, c.matched_name, c.match_method) == (1, "Coniferyl alcohol", "added missing space")
    c = PubChemClient().resolve("Epinephrine(OrL-Adrenaline)").compound
    assert (c.cid, c.matched_name) == (5, "Epinephrine")


def test_two_names_for_different_compounds_are_ambiguous(web):
    web.names = {"Aspirin": 1, "ibuprofen": 2}
    r = PubChemClient().resolve("Aspirin (or ibuprofen)")
    assert r.status == "ambiguous" and r.compound is None and "CID 1" in r.reason and "CID 2" in r.reason


def test_opsin_match(web):
    web.opsin, web.inchikeys = {"ethan-1-ol": ETHANOL}, {ETHANOL["stdinchikey"]: 702}
    c = PubChemClient().resolve("ethan-1-ol").compound
    assert c.cid == 702 and c.match_method == "OPSIN"


def test_opsin_structure_missing_from_pubchem_is_kept_but_not_cached(web):
    web.opsin = {"ethan-1-ol": ETHANOL}
    r = chemlitmus.lookup_detailed("ethan-1-ol")
    assert r.status == "found" and r.compound.cid is None and r.compound.canonical_smiles == "CCO" and "no record" in r.reason
    web.inchikeys = {ETHANOL["stdinchikey"]: 702}
    assert chemlitmus.lookup("ethan-1-ol").cid == 702


def test_opsin_guess_is_rejected_and_opsin_can_be_disabled(web, monkeypatch):
    web.opsin, web.inchikeys = {"ethan-1-ol": {**ETHANOL, "status": "WARNING"}}, {ETHANOL["stdinchikey"]: 702}
    assert PubChemClient().resolve("ethan-1-ol").status == "not found"
    monkeypatch.setattr(settings, "enable_opsin", False)
    web.calls.clear()
    assert PubChemClient().resolve("ethan-1-ol").reason == "Name not found in PubChem"
    assert not any("/opsin/" in u for u in web.calls)


def test_suggestions_are_listed_not_used(web):
    web.suggest = ["Something else"]
    r = PubChemClient().resolve("nothing here")
    assert r.compound is None and r.suggestions == ["Something else"] and "not used" in r.failure


@pytest.mark.parametrize("what, text", [
    (requests.exceptions.ConnectionError("x"), "Could not connect"),
    (requests.exceptions.ReadTimeout("x"), "timed out"),
    (requests.exceptions.RetryError("x"), "busy"),
    (403, "HTTP 403"),
])
def test_network_failure_is_an_error_not_a_miss(web, what, text):
    web.fail = {"/name/": what}
    r = PubChemClient().resolve("aspirin")
    assert r.status == "error" and text in r.reason and len(web.calls) == 1


def test_opsin_outage_is_mentioned(web):
    web.fail = {"/opsin/": requests.exceptions.ReadTimeout("x")}
    assert "OPSIN did not respond" in PubChemClient().resolve("nothing here").reason


def test_smiles_and_cid_do_not_use_name_fallbacks(web):
    assert "SMILES" in PubChemClient().resolve("CCO").reason
    assert "CID" in PubChemClient().resolve("999").reason
    assert not any("/opsin/" in u for u in web.calls)


def test_cache_keeps_match_details_for_the_name_only(web):
    web.names = {"Coniferyl alcohol": 1}
    chemlitmus.lookup("Coniferylalcohol")
    web.calls.clear()
    assert chemlitmus.lookup("Coniferylalcohol").matched_name == "Coniferyl alcohol"
    assert chemlitmus.lookup("1").matched_name is None and web.calls == []


@pytest.mark.parametrize("extra", [[], ["--gen", "missing"]])
def test_download_log_states_match_and_reason(web, tmp_path, extra):
    web.names = {"Coniferyl alcohol": 1}
    f = tmp_path / "n.csv"
    f.write_text("name\nConiferylalcohol\nnothinghere\n")
    r = CliRunner().invoke(app, ["download", "--file", str(f), "--output-dir", str(tmp_path / "o"), *extra])
    log = (tmp_path / "o" / "n_download_report.log").read_text(encoding="utf-8")
    assert r.exit_code == 0, r.output
    assert "matched as 'Coniferyl alcohol'" in log and "Name not found in PubChem" in log
    CliRunner().invoke(app, ["download", "--file", str(f), "--output-dir", str(tmp_path / "o"), *extra])
    rerun = (tmp_path / "o" / "n_download_report.log").read_text(encoding="utf-8")
    assert "[SKIPPED]" in rerun and "matched as 'Coniferyl alcohol'" in rerun


def test_download_and_lookup_single_failures_give_the_reason(web, tmp_path):
    web.fail = {"/name/": requests.exceptions.ReadTimeout("x")}
    for args in (["download", "zzz", "-o", str(tmp_path)], ["download", "zzz", "--gen", "missing", "-o", str(tmp_path)], ["lookup", "zzz"]):
        r = CliRunner().invoke(app, args)
        assert r.exit_code == 1 and "timed out" in r.output


# ---- lookup --file -----------------------------------------------------------------------

@pytest.fixture
def names_csv(web, tmp_path):
    web.names = {"aspirin": 1, "Coniferyl alcohol": 2}
    f = tmp_path / "n.csv"
    f.write_text("name\nConiferylalcohol\nnothinghere\naspirin\naspirin\n")
    return f


def test_lookup_file_table_and_exports(names_csv, tmp_path):
    out = tmp_path / "sub" / "r.csv"
    r = CliRunner().invoke(app, ["lookup", "--file", str(names_csv), "--output", str(out)])
    assert r.exit_code == 0 and "Found 2 of 3" in r.output, r.output
    rows = out.read_text(encoding="utf-8").splitlines()
    assert [x.split(",")[0] for x in rows] == ["input_query", "Coniferylalcohol", "nothinghere", "aspirin"]      # file order
    log = (tmp_path / "sub" / "r_report.log").read_text(encoding="utf-8")
    assert "matched as 'Coniferyl alcohol'" in log and "'nothinghere' -> Reason: Name not found" in log
    smi = tmp_path / "r.smi"
    assert CliRunner().invoke(app, ["lookup", "-f", str(names_csv), "-o", str(smi), "--keep-duplicates"]).exit_code == 0
    assert smi.read_text(encoding="utf-8") == "CCO\tConiferylalcohol\nCCO\taspirin\nCCO\taspirin\n"


def test_lookup_file_respects_type(names_csv, web):
    r = CliRunner().invoke(app, ["lookup", "-f", str(names_csv), "--type", "cid", "--no-cache"])
    assert r.exit_code == 1 and "Found 0 of 3" in r.output and not any("/name/" in u for u in web.calls)


@pytest.mark.parametrize("args", [[], ["aspirin", "-f", "x.csv"], ["aspirin", "-o", "x.csv"], ["-f", "missing.csv"], ["-f", "FILE", "-o", "x.pdf"]])
def test_lookup_file_bad_usage_makes_no_request(names_csv, web, args):
    assert CliRunner().invoke(app, ["lookup", *(str(names_csv) if a == "FILE" else a for a in args)]).exit_code == 1
    assert web.calls == []


def test_batch_still_writes_results_and_log(names_csv, tmp_path):
    r = CliRunner().invoke(app, ["batch", str(names_csv)])
    assert r.exit_code == 0 and (tmp_path / "n_results.csv").exists() and (tmp_path / "n_results_report.log").exists()
    assert CliRunner().invoke(app, ["batch", str(names_csv), "--format", "pdf"]).exit_code == 1
