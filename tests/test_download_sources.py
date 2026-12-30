"""download --sources: structures from other databases when PubChem has no record (databases mocked)."""

from pathlib import Path

import pytest
from typer.testing import CliRunner

import chemlitmus.cli.commands.structures as structures
import chemlitmus.providers as providers
from chemlitmus.cli.main import app
from chemlitmus.core.pubchem import LookupResult, PubChemCompound
from chemlitmus.providers import CompoundRecord, ResolveResult, SourceOutcome

runner = CliRunner()
CONIFERYL = "COc1cc(/C=C/CO)ccc1O"
CONIFERYL_KEY = "JMFRWRFFLBVWSI-NSCUHMNNSA-N"


def _text(result) -> str:
    """Command output with Rich's line wrapping undone, so a check does not depend on terminal width."""
    return " ".join(result.output.split())


def _rec(source, sid, name, smiles=CONIFERYL, inchikey=CONIFERYL_KEY):
    return CompoundRecord(source=source, source_id=sid, query="q", name=name, smiles=smiles, inchikey=inchikey)


@pytest.fixture
def offline(monkeypatch):
    """PubChem knows only 'aspirin' (CID 2244); ``state.records`` is what the other databases return."""
    class State:
        records = []
        calls = []
    state = State()

    def lookup_detailed(query, use_cache=True):
        if query == "aspirin":
            return LookupResult(query=query, status="found", compound=PubChemCompound(input_query=query, cid=2244, canonical_smiles="CC(=O)Oc1ccccc1C(=O)O"))
        return LookupResult(query=query, status="not found", reason="Name not found in PubChem")

    def download_structure(cid, fmt, dimension, output_dir, force):
        path = Path(output_dir) / f"{cid}_{dimension}.{fmt}"
        path.write_text("sdf")
        return "Downloaded"

    def resolve(query, sources=None, query_type="auto", unichem=True, timeout=40.0, use_cache=True):
        state.calls.append((query, list(sources), query_type))
        recs = list(state.records)
        keys = {r.inchikey for r in recs}
        return ResolveResult(query=query, query_type=query_type, sources_requested=list(sources),
                             outcomes=[SourceOutcome(source=s, status="found" if any(r.source == s for r in recs) else "not found") for s in sources],
                             records=recs, consensus_inchikey=recs[0].inchikey if recs else None,
                             agreement="unknown" if len(recs) < 2 else ("agree" if len(keys) == 1 else "disagree"))

    monkeypatch.setattr(structures, "lookup_detailed", lookup_detailed)
    monkeypatch.setattr(structures, "download_structure", download_structure)
    monkeypatch.setattr(providers, "resolve", resolve)
    return state


def test_download_builds_structure_from_another_database(offline, tmp_path):
    offline.records = [_rec("coconut", "CNP0001", "coniferyl alcohol")]
    r = runner.invoke(app, ["download", "Coniferyl alcohol", "-s", "coconut,lotus", "--2d", "-o", str(tmp_path)])
    assert r.exit_code == 0, r.output
    assert (tmp_path / "coconut_CNP0001_2d.sdf").exists()
    assert "structure from coconut CNP0001" in _text(r)
    assert offline.calls == [("Coniferyl alcohol", ["coconut", "lotus"], "auto")]


def test_download_rejects_a_record_found_under_another_name(offline, tmp_path):
    offline.records = [_rec("chebi", "CHEBI:9", "coniferyl alcohol 3-phosphate")]
    r = runner.invoke(app, ["download", "Coniferyl alcohol", "-s", "chebi", "-o", str(tmp_path)])
    assert r.exit_code == 1
    assert "not used" in _text(r) and not list(tmp_path.glob("*.sdf"))


def test_download_trusts_a_record_found_by_its_own_id(offline, tmp_path):
    offline.records = [_rec("coconut", "CNP0228556.0", "coniferyl alcohol")]
    r = runner.invoke(app, ["download", "CNP0228556", "-s", "coconut", "--2d", "-o", str(tmp_path)])
    assert r.exit_code == 0, r.output
    assert (tmp_path / "coconut_CNP0228556.0_2d.sdf").exists()


def test_download_accepts_two_databases_that_agree(offline, tmp_path):
    offline.records = [_rec("chebi", "CHEBI:1", "4-hydroxy-3-methoxycinnamyl alcohol"), _rec("chembl", "CHEMBL1", "CONIFERYL ALC")]
    r = runner.invoke(app, ["download", "Coniferyl alcohol", "-s", "chebi,chembl", "--2d", "-o", str(tmp_path)])
    assert r.exit_code == 0, r.output
    assert (tmp_path / "chebi_CHEBI_1_2d.sdf").exists()


def test_download_batch_logs_each_source_and_skips_databases_for_pubchem_hits(offline, tmp_path):
    offline.records = [_rec("lotus", "LTS0001", "Coniferyl alcohol")]
    f = tmp_path / "names.csv"
    f.write_text("name\naspirin\nConiferyl alcohol\n")
    out = tmp_path / "o"
    r = runner.invoke(app, ["download", "--file", str(f), "-s", "lotus", "--2d", "-o", str(out)])
    assert r.exit_code == 0, r.output
    log = (out / "names_download_report.log").read_text().splitlines()
    assert log[0].startswith("[DOWNLOADED] Query: 'aspirin' -> CID 2244")
    assert log[1].startswith("[GENERATED]  Query: 'Coniferyl alcohol'") and "structure from lotus LTS0001" in log[1]
    assert [c[0] for c in offline.calls] == ["Coniferyl alcohol"]


def test_download_reports_databases_that_found_nothing(offline, tmp_path):
    r = runner.invoke(app, ["download", "zzz", "-s", "coconut", "-o", str(tmp_path)])
    assert r.exit_code == 1 and "Name not found in PubChem; not found in coconut" in _text(r)


@pytest.mark.parametrize("args, message", [
    (["-s", "nosuchdb"], "Unknown source"),
    (["-s", "coconut", "--format", "png"], "built locally"),
    (["-s", "coconut", "--gen", "all"], "cannot use --sources"),
])
def test_download_source_options_are_checked_first(offline, tmp_path, args, message):
    r = runner.invoke(app, ["download", "x", "-o", str(tmp_path), *args])
    assert r.exit_code == 1 and message in _text(r) and offline.calls == []


def test_download_chemspider_without_key_says_so(offline, tmp_path, monkeypatch):
    from chemlitmus.config import settings
    monkeypatch.setattr(settings, "chemspider_api_key", None)
    r = runner.invoke(app, ["download", "x", "-s", "chemspider", "-o", str(tmp_path)])
    assert r.exit_code == 1 and "CHEMLITMUS_CHEMSPIDER_API_KEY" in _text(r)
