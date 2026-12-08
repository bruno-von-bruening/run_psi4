import pytest
import yaml


def test_run_linear_response(tmp_path, run_psi4_cli):
    run_psi4_cli(
        "polarizability_linear_response", "--geom", "dummy_h2",
        "--method", "hf", "--basis", "sto-3g", "--execute",
    )

    [storage_path] = tmp_path.glob("STORAGE_*.yaml")
    storage = yaml.safe_load(storage_path.read_text())
    properties = storage["results"]["properties"]
    assert properties["MolPol_LinRsp"]["z@z"] == pytest.approx(3.066295, abs=1e-5)
    assert storage["about_the_run"]["timings"]["linear_response"] > 0
