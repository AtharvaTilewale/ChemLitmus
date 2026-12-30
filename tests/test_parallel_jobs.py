"""--jobs: results must not depend on the number of CPU cores."""

import gzip
import random
from pathlib import Path

import pytest
from typer.testing import CliRunner

from chemlitmus.cli.main import app
from chemlitmus.utils.parallel import MIN_PARALLEL_ITEMS, parallel_map

runner = CliRunner()

def _square(x):
    return x * x


def test_parallel_map_keeps_order_and_counts():
    seen = []
    items = list(range(MIN_PARALLEL_ITEMS + 50))
    assert parallel_map(_square, items, jobs=2, on_result=seen.append) == [x * x for x in items]
    assert seen[-1] == len(items)
    assert parallel_map(_square, [3, 4], jobs=8) == [9, 16]


@pytest.fixture(scope="module")
def library_csv(tmp_path_factory):
    data = Path(__file__).parents[1] / "chemlitmus" / "data" / "reference_library.smi.gz"
    smiles = [line.split()[0] for line in gzip.open(data, "rt") if line.strip() and not line.startswith("#")]
    rows = random.Random(7).sample(smiles, MIN_PARALLEL_ITEMS + 100)
    rows[5] = "not_a_smiles"
    rows[9] = rows[3]
    f = tmp_path_factory.mktemp("lib") / "lib.csv"
    f.write_text("smiles\n" + "\n".join(rows) + "\n")
    return f


def test_audit_result_does_not_depend_on_jobs(library_csv):
    from chemlitmus.core.dataset_audit import audit_dataset
    one, two = audit_dataset(str(library_csv)), audit_dataset(str(library_csv), jobs=2)
    assert one.model_dump() == two.model_dump()
    assert one.summary.n_invalid == 1 and one.summary.issues_by_code.get("DUP_EXACT") == 1


def test_filter_output_does_not_depend_on_jobs(library_csv, tmp_path):
    outs = []
    for jobs in ("1", "2"):
        out = tmp_path / f"f{jobs}.csv"
        r = runner.invoke(app, ["filter", "--file", str(library_csv), "--rules", "lipinski,pains", "-o", str(out), "-j", jobs])
        assert r.exit_code == 0, r.output
        outs.append(out.read_text())
    assert outs[0] == outs[1] and outs[0].count("\n") > 100


def test_filter_bad_prep_fails_before_processing(library_csv):
    r = runner.invoke(app, ["filter", "--file", str(library_csv), "--prep", "nonsense", "-j", "2"])
    assert r.exit_code == 1 and "Unknown preparation" in r.output
