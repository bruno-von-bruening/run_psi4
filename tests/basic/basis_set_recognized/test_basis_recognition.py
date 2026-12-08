import pytest


@pytest.mark.parametrize(
    "basis",
    [
        "d-aug-cc-pvdz",
        "d-aug-cc-pcvdz",
        "d-aug-cc-pwcvdz",
        "d-aug-pcseg-2",
        "def2-TZVPPD",
        "def2-QZVP",
        "def2-universal-jkfit",
        "aug-cc-pcvdz",
    ],
)
def test_basis_recognized(basis, run_psi4_cli, tmp_path):
    run_psi4_cli(
        "polarizability_finite_field", "--method", "hf", "--geom", "dummy_ne",
        "--basis", basis, "--generate",
    )

    assert list(tmp_path.glob("*.psi4inp"))
