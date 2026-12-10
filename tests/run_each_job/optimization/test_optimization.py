from math import atan2, degrees, dist
from pathlib import Path

import numpy as np
import pytest
import yaml

from run_psi4.execution_and_recovery.execute import execute_psi4_shell


@pytest.fixture
def optimization_config(tmp_path):
    # Start with a stretched bond so the test requires a geometry change.
    geometry_file = tmp_path / "stretched_h2.xyz"
    geometry_file.write_text("2\nStretched H2\nH 0 0 0\nH 0 0 1.1\n")
    config_path = tmp_path / "optimization.yaml"
    config_path.write_text(
        yaml.safe_dump({
            "jobname": "optimized_h2",
            "geom": {"xyz_file": str(geometry_file), "charge": 0, "multiplicity": 1},
            "method": {"method_tag": "hf", "basis_set": "sto-3g", "scf_type": "pk"},
            "machine_settings": {"num_threads": 1, "memory": "500MB"},
            "job_settings": {"maxiter": 50, "check_hessian": False},
        })
    )
    return config_path


def test_optimization_cli_overrides_config(tmp_path, run_psi4_cli):
    config_path = tmp_path / "job.yaml"
    config_path.write_text(
        "jobtag: optimization\n"
        "jobname: optimized_h2\n"
        "geom: {xyz_file: dummy_h2, charge: 0, multiplicity: 1}\n"
        "method: {method_tag: hf, method: hf, basis_set: sto-3g, scf_type: pk}\n"
        "job_settings: {maxiter: 50, check_hessian: true}\n"
    )
    run_psi4_cli("optimization", config_path, "--maxiter", 12, "--method", "pbe0", "--no-check-hessian")

    psi4_input = (tmp_path / "optimized_h2.psi4inp").read_text()
    assert "GEOM_maxiter = 12" in psi4_input
    assert 'method="PBE0"' in psi4_input
    assert " = freq(" not in psi4_input


def test_run_optimization(tmp_path, optimization_config, run_psi4_cli):
    run_psi4_cli("optimization", optimization_config, "--geom-maxiter", 20, "--check-hessian", "--execute")

    input_text = (tmp_path / "optimized_h2.psi4inp").read_text()
    assert "#### FUNCTIONS" not in input_text
    assert "#### END FUNCTIONS" not in input_text

    storage = yaml.safe_load((tmp_path / "STORAGE_optimized_h2.yaml").read_text())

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


def test_pbe0_pk_checkpoint_after_frequency_check(tmp_path, optimization_config, run_psi4_cli):
    # Reproduce the H2 calculation that segfaulted when fchk received the freq wavefunction.
    run_psi4_cli(
        "optimization", optimization_config, "--geom", "dummy_h2", "--method", "pbe0", "--basis", "cc-pvtz",
        "--check-hessian", "--execute",
    )

    # Keep conventional SCF and pass the optimized-geometry gradient wavefunction to fchk.
    input_text = (tmp_path / "optimized_h2.psi4inp").read_text()
    assert "Grad, gradient_wfn = gradient(" in input_text
    assert "fchk(gradient_wfn, fchk_file)" in input_text

    # Verify that both the frequency and the checkpoint survived the run.
    storage = yaml.safe_load((tmp_path / "STORAGE_optimized_h2.yaml").read_text())
    settings = storage["settings"]
    assert (settings["method"], settings["basis"], settings["scf_type"]) == ("PBE0", "cc-pvtz", "pk")
    assert storage["results"]["vibrational_frequencies_cm1"] == pytest.approx([4409.42], abs=2)
    checkpoint = tmp_path / storage["files"]["final_fchk"]
    assert "Cartesian Gradient" in checkpoint.read_text()


def water_bonds_and_angle(path):
    # Read the O, H, H coordinates in angstroms from the XYZ file.
    count, _, *rows = path.read_text().splitlines()
    atoms = [row.split() for row in rows]
    assert int(count) == 3
    assert [atom[0] for atom in atoms] == ["O", "H", "H"]
    oxygen, h1, h2 = np.array([atom[1:] for atom in atoms], dtype=float)

    # Internal coordinates are independent of the XYZ origin and orientation.
    oh1, oh2 = h1 - oxygen, h2 - oxygen
    angle = degrees(atan2(np.linalg.norm(np.cross(oh1, oh2)), np.dot(oh1, oh2)))
    return sorted((np.linalg.norm(oh1), np.linalg.norm(oh2))), angle


def test_water_optimization_matches_nist_geometry(tmp_path, run_psi4_cli):
    # Unequal O-H bonds and a right angle put the starting geometry outside both tolerances.
    start = tmp_path / "distorted_water.xyz"
    start.write_text("3\nDistorted water in angstroms\nO 0 0 0\nH 1.15 0 0\nH 0 0.85 0\n")
    config = tmp_path / "optimization.yaml"
    config.write_text("jobname: optimized_water\nmachine_settings: {num_threads: 1, memory: 500MB}\n")
    run_psi4_cli(
        "optimization", config, "--geom", start, "--method", "pbe0", "--basis", "pcseg-1",
        "--no-check-hessian", "--execute",
    )

    # Allow for the difference between the finite-basis calculation and experiment.
    reference = Path(__file__).resolve().parents[2] / "example_files" / "h2o_nist.xyz"
    expected_bonds, expected_angle = water_bonds_and_angle(reference)
    bonds, angle = water_bonds_and_angle(tmp_path / "optimized_water.xyz")
    assert bonds == pytest.approx(expected_bonds, abs=0.01)
    assert angle == pytest.approx(expected_angle, abs=1.0)


@pytest.mark.parametrize("frequency", [-100.0, 0.0])
def test_nonpositive_frequency_keeps_optimization_storage(
    tmp_path, monkeypatch, optimization_config, run_psi4_cli, frequency
):
    run_psi4_cli("optimization", optimization_config, "--check-hessian")
    input_path = tmp_path / "optimized_h2.psi4inp"

    # Override the frequency result while running the generated Psi4 input.
    input_path.write_text(input_path.read_text().replace(
        "wfn.frequencies().to_array().tolist()", repr([frequency])
    ))

    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="nonpositive vibrational frequency"):
        execute_psi4_shell(input_path.name)

    results = yaml.safe_load((tmp_path / "STORAGE_optimized_h2.yaml").read_text())["results"]
    assert results["energy"] == pytest.approx(-1.1175, abs=1e-4)
    assert results["optimized_geometry"]
    assert results["vibrational_frequencies_cm1"] == [frequency]
