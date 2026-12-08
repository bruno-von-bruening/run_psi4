from math import dist

import pytest
import yaml

from run_psi4.execution_and_recovery.execute import execute_psi4_shell
from run_psi4.main.main import psi4_run
from run_psi4.types.job import psi4_job


@pytest.fixture
def optimization_job(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PSI_SCRATCH", str(tmp_path))

    # Start with a stretched bond so the test requires a geometry change.
    geometry_file = tmp_path / "stretched_h2.xyz"
    geometry_file.write_text("2\nStretched H2\nH 0 0 0\nH 0 0 1.1\n")
    return psi4_job(
        jobtag="optimization",
        jobname="optimized_h2",
        geom={"xyz_file": str(geometry_file), "charge": 0, "multiplicity": 1},
        method={"method_tag": "hf", "basis_set": "sto-3g", "scf_type": "pk"},
        machine_settings={"num_threads": 1, "memory": "500MB"},
        job_settings={"maxiter": 20},
    )


def test_run_optimization(tmp_path, optimization_job):
    optimization_job.execute = True
    [(input_file, storage_file)] = psi4_run(optimization_job)

    input_text = (tmp_path / input_file).read_text()
    assert "#### FUNCTIONS" not in input_text
    assert "#### END FUNCTIONS" not in input_text

    storage = yaml.safe_load((tmp_path / storage_file).read_text())
    timings = storage["about_the_run"]["timings"]
    output = (tmp_path / "optimized_h2.psi4out").read_text()
    for name in ("Total Time for OPT", "geometry_optimization", "comp_grad_after_opt", "frequency_check"):
        assert timings[name] > 0
        assert f"Timing {name}: {timings[name]:.3f} s" in output
    assert timings["Total Time for OPT"] >= timings["geometry_optimization"]

    results = storage["results"]
    assert storage["settings"]["geom_maxiter"] == 20
    assert 1 < results["optimization_iterations"] <= 20
    assert results["energy"] == pytest.approx(-1.1175, abs=1e-4)
    assert results["vibrational_frequencies_cm1"] == pytest.approx([5481], abs=2)

    atom_count, _, *atom_lines = (tmp_path / "optimized_h2.xyz").read_text().splitlines()
    assert int(atom_count) == 2
    atoms = [line.split() for line in atom_lines]
    assert [symbol for symbol, *_ in atoms] == ["H", "H"]
    coordinates = [[float(value) for value in xyz] for _, *xyz in atoms]
    assert dist(*coordinates) == pytest.approx(0.71, abs=0.01)


@pytest.mark.parametrize("frequency", [-100.0, 0.0])
def test_nonpositive_frequency_keeps_optimization_storage(tmp_path, optimization_job, frequency):
    [(input_file, storage_file)] = psi4_run(optimization_job)
    input_path = tmp_path / input_file

    # Override the frequency result while running the generated Psi4 input.
    input_path.write_text(input_path.read_text().replace(
        "wfn.frequencies().to_array().tolist()", repr([frequency])
    ))

    with pytest.raises(SystemExit, match="nonpositive vibrational frequency"):
        execute_psi4_shell(input_file)

    results = yaml.safe_load((tmp_path / storage_file).read_text())["results"]
    assert results["energy"] == pytest.approx(-1.1175, abs=1e-4)
    assert results["optimized_geometry"]
    assert results["vibrational_frequencies_cm1"] == [frequency]
