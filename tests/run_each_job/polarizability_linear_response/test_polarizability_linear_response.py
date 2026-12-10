import pytest
import yaml


def test_run_linear_response(tmp_path, run_psi4_cli):
    run_psi4_cli(
        "polarizability_linear_response", "--geom", "dummy_h2",
        "--method", "hf", "--basis", "sto-3g", "--execute",
    )

    [storage_path] = tmp_path.glob("STORAGE_*.yaml")
    storage = yaml.safe_load(storage_path.read_text())
    assert storage["settings"]["psi4_options"]["E_CONVERGENCE"] == storage["settings"]["e_convergence"] == 1e-10
    assert storage["settings"]["psi4_options"]["PROPERTIES_ORIGIN"] == storage["results"]["properties"]["expansion_center"]
    properties = storage["results"]["properties"]
    # Psi4's standalone HF/STO-3G response at 0.74 angstrom with its default DF integrals.
    assert storage["settings"]["psi4_options"]["SCF_TYPE"] == "DF"
    assert properties["MolPol_LinRsp"]["z@z"] == pytest.approx(3.06713, abs=1e-5)
    assert storage["about_the_run"]["timings"]["linear_response"] > 0
