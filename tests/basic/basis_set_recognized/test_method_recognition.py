import pytest
from run_psi4.types.method import process_method, psi4_method

@pytest.mark.parametrize(
    "arg1,  exception",
    [
        # success cases: exception is None
        ('m06-hf', None),
        ('lrc-wpbe0-grac', None),
        ('hf', None),
        ('ccsd', None),
        # failure cases: expected is None
        (None, Exception),
        ('pbe0-asdf', Exception),
    ],
)
def test_process_method(arg1, exception):
    if exception:
        with pytest.raises(exception):
            process_method(arg1)
    else:
        process_method(arg1)


@pytest.mark.parametrize("method, warns", [("HF", False), ("PBE0", True)])
def test_method_conflict_ignores_case(method, warns, caplog):
    model = psi4_method(method_tag="hf", method=method, basis_set="sto-3g")

    assert model.method == method
    assert ("parsed from method_tag" in caplog.text) == warns


@pytest.mark.parametrize(("method", "algorithm"), [
    ("hf", "df"), ("pbe0", "df"), ("mp2", "df"), ("mp3", "df"),
    ("mp4", "conv"), ("ccsd", "conv"), ("cisd", "conv"),
])
def test_default_integral_algorithm(method, algorithm):
    assert psi4_method(method_tag=method, basis_set="cc-pvdz").scf_type == algorithm
