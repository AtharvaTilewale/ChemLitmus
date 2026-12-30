"""COCONUT, LOTUS and ChemSpider providers (HTTP mocked)."""

from types import SimpleNamespace

import pytest
from pydantic import SecretStr

from chemlitmus.config import settings
from chemlitmus.providers import PROVIDERS, expand_sources, resolve
from chemlitmus.providers.base import Provider, ProviderError
from chemlitmus.providers.chemspider import ChemSpiderProvider
from chemlitmus.providers.coconut import CoconutProvider
from chemlitmus.providers.lotus import LotusProvider

IK = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
CAFFEINE = "CN1C(=O)C2=C(N=CN2C)N(C)C1=O"
ETHOXY = "CCOC1=NC2=C(C(=O)N(C)C(=O)N2C)N1C"


class Resp:
    def __init__(self, status, payload=None):
        self.status_code, self._payload = status, payload
    def json(self):
        return self._payload


@pytest.fixture(autouse=True)
def _fast(monkeypatch):
    monkeypatch.setattr(Provider, "_throttle", lambda self: None)
    monkeypatch.setattr("time.sleep", lambda s: None)
    monkeypatch.setattr(settings, "chemspider_api_key", None)


def session(provider, handler):
    calls = []
    def send(method):
        def f(url, timeout=None, **kw):
            calls.append((method, url, kw))
            return handler(method, url, kw)
        return f
    provider.session = SimpleNamespace(get=send("get"), post=send("post"))
    return calls


# ---- COCONUT -----------------------------------------------------------------------------

def coconut(rows):
    p = CoconutProvider()
    return p, session(p, lambda m, u, kw: Resp(200, {"data": {"data": rows}}))


ROWS = [{"identifier": "CNP0498246.0", "name": "8-Ethoxycaffeine", "canonical_smiles": ETHOXY, "annotation_level": 5},
        {"identifier": "CNP0228556.1", "name": "Caffeine", "canonical_smiles": CAFFEINE, "annotation_level": 2},
        {"identifier": "CNP0228556.0", "name": "caffeine", "iupac_name": "1,3,7-trimethylpurine-2,6-dione",
         "canonical_smiles": CAFFEINE, "annotation_level": 5, "organism_count": 135}]


def test_coconut_name_must_match_exactly():
    p, calls = coconut(ROWS)
    r = p.lookup("CAFFEINE", use_cache=False)
    assert r.source_id == "CNP0228556.0" and r.inchikey == IK and r.formula == "C8H10N4O2"
    assert r.extra["organism_count"] == 135 and r.synonyms == ["1,3,7-trimethylpurine-2,6-dione"]
    assert calls[0][0] == "post" and calls[0][2]["json"]["query"] == "CAFFEINE"
    assert p.lookup("caffein", use_cache=False) is None              # only derivatives and near names


def test_coconut_inchikey_and_id():
    p, _ = coconut(ROWS)
    assert p.lookup(IK, use_cache=False).source_id == "CNP0228556.1"
    assert p.lookup("CNP0228556", use_cache=False).source_id == "CNP0228556.0"      # no suffix: the parent
    assert p.lookup("cnp0228556.1", use_cache=False).source_id == "CNP0228556.1"
    assert p.lookup("CNP0228556.7", use_cache=False) is None
    assert coconut([])[0].lookup(IK, use_cache=False) is None


# ---- LOTUS -------------------------------------------------------------------------------

LOTUS = {"lotus_id": "LTS0075508", "wikidata_id": "http://www.wikidata.org/entity/Q60235", "traditional_name": "caffeine",
         "iupac_name": "1,3,7-trimethylpurine-2,6-dione", "synonyms": [], "cas": None, "smiles": CAFFEINE, "inchikey": IK,
         "molecular_formula": "C8H10N4O2", "molecular_weight": 194.19, "hBondDonorCount": 0,
         "chemicalTaxonomyNPclassifierPathway": "Alkaloids|Alkaloids",
         "taxonomyReferenceObjects": {"10$x$x$1248/CPB$x$x$55": {"NCBI": [{"organism_value": "Camellia sinensis"}],
                                                                "GBIF": [{"organism_value": "Camellia sinensis"}, {"organism_value": None}]},
                                      "10$x$x$1016/X": {"NCBI": [{"organism_value": "Coffea arabica"}]}}}


def test_lotus_record_carries_organisms_and_references():
    p = LotusProvider()
    session(p, lambda m, u, kw: Resp(200, {"naturalProducts": [{**LOTUS, "lotus_id": "LTS0000001", "traditional_name": "caffeine citrate", "iupac_name": None, "inchikey": "X"}, LOTUS]}))
    for q in ("Caffeine", IK, "LTS0075508"):
        r = p.lookup(q, use_cache=False)
        assert r.source_id == "LTS0075508" and r.cross_refs == {"wikidata": "Q60235"}
    assert r.extra["organisms"] == ["Camellia sinensis", "Coffea arabica"] and r.extra["organism_count"] == 2
    assert r.extra["references"] == ["10.1248/CPB.55", "10.1016/X"] and r.extra["np_pathway"] == "Alkaloids"
    assert p.lookup("caff", use_cache=False) is None


# ---- ChemSpider --------------------------------------------------------------------------

@pytest.fixture
def spider(monkeypatch):
    monkeypatch.setattr(settings, "chemspider_api_key", SecretStr("SECRET"))
    p = ChemSpiderProvider()
    p.state = SimpleNamespace(statuses=["Processing", "Complete"], ids=[9, 2424], records=[
        {"id": 9, "smiles": ETHOXY, "commonName": "Other", "referenceCount": 999},
        {"id": 2424, "smiles": CAFFEINE, "commonName": "Caffeine", "referenceCount": 500, "molecularWeight": 194.1906}])

    def handler(method, url, kw):
        assert kw["headers"] == {"apikey": "SECRET"} and "SECRET" not in url
        if url.endswith("/records/batch"):
            return Resp(200, {"records": [r for r in p.state.records if r["id"] in kw["json"]["recordIds"]]})
        if "/filter/q1/status" in url:
            return Resp(200, {"status": p.state.statuses.pop(0) if len(p.state.statuses) > 1 else p.state.statuses[0]})
        if "/filter/q1/results" in url:
            return Resp(200, {"results": p.state.ids})
        return Resp(200, {"queryId": "q1"})
    p.calls = session(p, handler)
    return p


def test_chemspider_search_polls_and_prefers_the_compound_with_that_name(spider):
    r = spider.lookup("caffeine", use_cache=False)
    assert r.source_id == "2424" and r.inchikey == IK and r.molecular_weight == 194.1906 and r.extra["name_matches"] == 2
    assert sum("/status" in c[1] for c in spider.calls) == 2


def test_chemspider_inchikey_and_id(spider):
    assert spider.lookup(IK, use_cache=False).source_id == "2424"
    spider.calls.clear()
    assert spider.lookup("CSID:2424", use_cache=False).source_id == "2424" and len(spider.calls) == 1
    spider.state.ids = []
    assert spider.lookup("nothing", use_cache=False) is None


def test_chemspider_failures_are_errors(spider):
    spider.state.statuses = ["Failed"]
    with pytest.raises(ProviderError, match="Failed"):
        spider.lookup("caffeine", use_cache=False)
    spider.state.statuses = ["Processing"]
    with pytest.raises(ProviderError, match="in time"):
        spider.lookup("caffeine", use_cache=False)
    session(spider, lambda m, u, kw: Resp(403))
    with pytest.raises(ProviderError, match="key was rejected") as e:
        spider.lookup("caffeine", use_cache=False)
    assert "SECRET" not in str(e.value) and "SECRET" not in repr(settings)


def test_chemspider_without_a_key(monkeypatch):
    assert "chemspider" not in expand_sources(["all"]) and set(expand_sources(["all"])) == set(PROVIDERS) - {"chemspider"}
    out = resolve("caffeine", sources=["chemspider"], unichem=False, use_cache=False).outcomes[0]
    assert out.status == "error" and "CHEMLITMUS_CHEMSPIDER_API_KEY" in out.error
    monkeypatch.setattr(settings, "chemspider_api_key", SecretStr("k"))
    assert "chemspider" in expand_sources(["all"])


# ---- live --------------------------------------------------------------------------------

@pytest.mark.integration
@pytest.mark.parametrize("cls", [CoconutProvider, LotusProvider])
def test_live_caffeine(cls, monkeypatch):
    monkeypatch.undo()
    assert cls().lookup("caffeine", use_cache=False).inchikey == IK
