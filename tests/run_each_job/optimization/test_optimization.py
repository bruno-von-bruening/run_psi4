import ast
from contextlib import nullcontext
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

    assert yaml.safe_load((tmp_path / "STORAGE_optimized_h2.yaml").read_text())["about_the_run"]["exit_code"] == -1
    assert "exit_code" not in yaml.safe_load(config_path.read_text())
    psi4_input = (tmp_path / "optimized_h2.psi4inp").read_text()
    assert "GEOM_maxiter = 12" in psi4_input
    assert 'method="PBE0"' in psi4_input
    assert " = freq(" not in psi4_input


def test_run_optimization(tmp_path, optimization_config, run_psi4_cli):
    run_psi4_cli("optimization", optimization_config, "--geom-maxiter", 20, "--check-hessian",
                 "--restart", "auto_restart", "--execute")
    assert not (tmp_path / "opt-restart-1").exists()

    input_text = (tmp_path / "optimized_h2.psi4inp").read_text()
    # Keep all three definitions above the three top-level execution blocks.
    definitions, execution = input_text.split("### EXECUTION\n######\n")
    assert [node.name for node in ast.parse(definitions).body if isinstance(node, ast.FunctionDef)][-3:] == [
        "setup_job", "run_job", "validate_job"]
    timer_assignment, *blocks = ast.parse(execution).body
    assert ast.unparse(timer_assignment) == "timer = Timer(storage['about_the_run']['timings'], print_out)"
    assert len(blocks) == 3 and all(isinstance(node, ast.Try) for node in blocks)
    assert [ast.unparse(node) for node in blocks[1].body] == ["with timer.time('total_run_time'):\n    run_job()"]

    storage = yaml.safe_load((tmp_path / "STORAGE_optimized_h2.yaml").read_text())

    assert storage["about_the_run"]["exit_code"] == 0
    timings = storage["about_the_run"]["timings"]
    output = (tmp_path / "optimized_h2.psi4out").read_text()
    for name in ("total_run_time", "geometry_optimization", "comp_grad_after_opt", "frequency_check"):
        assert timings[name] > 0
        assert f"Timing {name}: {timings[name]:.3f} s" in output
    assert timings["total_run_time"] >= sum(timings[name] for name in (
        "geometry_optimization", "comp_grad_after_opt", "frequency_check"))

    results = storage["results"]
    assert storage["settings"]["geom_maxiter"] == 20
    assert storage["settings"]["psi4_options"]["GEOM_MAXITER"] == 20
    assert 1 < results["optimization_iterations"] <= 20
    assert results["energy"] == pytest.approx(-1.1175, abs=1e-4)
    assert results["vibrational_frequencies_cm1"] == pytest.approx([5481], abs=2)
    assert results["modes_below_100_cm1"] == []
    assert storage["files"]["normal_modes"] == "optimized_h2.normal_modes.tsv"
    modes_path = tmp_path / storage["files"]["normal_modes"]
    assert "# mode\tfrequency_cm1\tatom\tdx_bohr\tdy_bohr\tdz_bohr" in modes_path.read_text()
    mode_rows = np.loadtxt(modes_path, delimiter="\t")
    np.testing.assert_array_equal(mode_rows[:, :3], [
        [1, results["vibrational_frequencies_cm1"][0], 1],
        [1, results["vibrational_frequencies_cm1"][0], 2],
    ])

    atom_count, _, *atom_lines = (tmp_path / "optimized_h2.xyz").read_text().splitlines()
    assert int(atom_count) == 2
    atoms = [line.split() for line in atom_lines]
    assert [symbol for symbol, *_ in atoms] == ["H", "H"]
    coordinates = [[float(value) for value in xyz] for _, *xyz in atoms]
    assert dist(*coordinates) == pytest.approx(0.71, abs=0.01)


@pytest.mark.parametrize("exit_code", [-5, 1])
def test_unrelated_failure_does_not_restart(tmp_path, optimization_config, run_psi4_cli, exit_code):
    # A negative mode alone cannot trigger a restart after pending validation or a generic failure.
    storage = tmp_path / "STORAGE_optimized_h2.yaml"
    storage.write_text(f"about_the_run: {{exit_code: {exit_code}}}\nresults: {{vibrational_frequencies_cm1: [-50]}}\n")
    executable = tmp_path / "psi4"
    executable.write_text("#!/bin/sh\ncp STORAGE_optimized_h2.yaml at_launch.yaml\n"
                          "echo 'ValueError: Optimization did not reach a minimum: nonpositive vibrational frequency' >&2\nexit 1\n")
    executable.chmod(0o755)

    # Even an identical log message cannot turn an unvalidated failure into a restart.
    result = run_psi4_cli("optimization", optimization_config, "--check-hessian", "--restart", "auto_restart",
                          "--executable", executable, "--execute", check=False)
    assert result.returncode != 0
    assert "Psi4 finished with return code 1" in result.stderr
    assert yaml.safe_load((tmp_path / "at_launch.yaml").read_text())["about_the_run"]["exit_code"] == -2
    assert yaml.safe_load(storage.read_text())["about_the_run"]["exit_code"] == 1
    assert not (tmp_path / "opt-restart-1").exists()


@pytest.mark.parametrize("fail_setup", [True, False], ids=["setup", "calculation"])
def test_failed_job_timing(tmp_path, optimization_config, run_psi4_cli, fail_setup):
    # Insufficient memory fails in setup. One iteration stops the stretched-H2 optimization.
    config = yaml.safe_load(optimization_config.read_text())
    if fail_setup:
        config["machine_settings"]["memory"] = "1MB"
    config["job_settings"]["maxiter"] = 1
    optimization_config.write_text(yaml.safe_dump(config))
    result = run_psi4_cli("optimization", optimization_config, "--execute", check=False)

    # Only a calculation that entered run_job has a total_run_time.
    assert result.returncode != 0
    run = yaml.safe_load((tmp_path / "STORAGE_optimized_h2.yaml").read_text())["about_the_run"]
    assert run["exit_code"] == 1
    if fail_setup:
        assert "Psi4 setup failed:" in result.stderr
        assert "total_run_time" not in run.get("timings", {})
    else:
        assert run["timings"]["total_run_time"] >= run["timings"]["geometry_optimization"] > 0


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


def test_hessian_preserves_optimized_xyz_frame(tmp_path, optimization_config, run_psi4_cli):
    # A translated, tilted bond makes accidental recentering or rotation visible.
    geometry = tmp_path / "tilted.xyz"
    geometry.write_text("2\nTilted H2\nH 1 2 3\nH 1.6 2.8 3\n")
    args = ("optimization", optimization_config, "--geom", geometry, "--execute")
    run_psi4_cli(*args, "--no-check-hessian")
    xyz = tmp_path / "optimized_h2.xyz"
    unchecked = np.loadtxt(xyz, skiprows=2, usecols=(1, 2, 3))

    # Check coordinates directly and verify that the saved stretch lies along the bond.
    run_psi4_cli(*args, "--check-hessian")
    checked = np.loadtxt(xyz, skiprows=2, usecols=(1, 2, 3))
    np.testing.assert_allclose(checked, unchecked, atol=1e-8, rtol=0)
    np.testing.assert_allclose(checked.mean(axis=0), [1.3, 2.4, 3.0], atol=1e-8)
    bond = checked[1] - checked[0]
    mode = np.loadtxt(tmp_path / "optimized_h2.normal_modes.tsv")[:, 3:]
    np.testing.assert_allclose(np.cross(mode[1] - mode[0], bond), 0, atol=1e-8)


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

    storage = yaml.safe_load((tmp_path / "STORAGE_optimized_water.yaml").read_text())
    assert storage["settings"]["psi4_options"]["SCF_TYPE"] == "DF"


@pytest.mark.parametrize("frequency", [-100.0, 0.0, 99.0, 100.0])
def test_low_frequency_mode_storage(
    tmp_path, monkeypatch, optimization_config, run_psi4_cli, frequency
):
    run_psi4_cli("optimization", optimization_config, "--check-hessian")
    input_path = tmp_path / "optimized_h2.psi4inp"

    # Capture the on-disk status at calculation and validation time.
    text = input_path.read_text().replace("wfn.frequencies().to_array().tolist()", repr([frequency]))
    for marker, expected in [("# Perform the geometry optimization", -2), ("# Record the Hessian validation result.", -5)]:
        assert marker in text
        text = text.replace(marker, f'assert yaml.safe_load(open(storage_file))["about_the_run"]["exit_code"] == {expected}')
    input_path.write_text(text)

    monkeypatch.chdir(tmp_path)
    outcome = pytest.raises(SystemExit, match="nonpositive vibrational frequency") if frequency <= 0 else nullcontext()
    with outcome:
        execute_psi4_shell(input_path.name)

    storage = yaml.safe_load((tmp_path / "STORAGE_optimized_h2.yaml").read_text())
    results = storage["results"]
    assert storage["about_the_run"]["exit_code"] == (101 if frequency <= 0 else 0)
    assert results["energy"] == pytest.approx(-1.1175, abs=1e-4)
    assert results["optimized_geometry"]
    assert results["vibrational_frequencies_cm1"] == [frequency]
    modes = results["modes_below_100_cm1"]
    mode_rows = np.loadtxt(tmp_path / storage["files"]["normal_modes"], delimiter="\t")
    np.testing.assert_array_equal(mode_rows[:, 1], [frequency, frequency])
    if frequency < 100:
        [mode] = modes
        assert mode["frequency_cm1"] == frequency
        displacements = np.asarray(mode["displacements_bohr"])
        np.testing.assert_array_equal(displacements, mode_rows[:, 3:])
        assert displacements.shape == (2, 3)
        assert np.linalg.norm(displacements) == pytest.approx(1)
        assert displacements[0] == pytest.approx(-displacements[1])
    else:
        assert modes == []


def test_restart_along_ammonia_imaginary_mode(tmp_path, run_psi4_cli, monkeypatch):
    geometry = tmp_path / "ammonia.xyz"
    geometry.write_text("4\nPlanar ammonia\nN 0 0 0\nH 1 0 0\nH -0.5 0.8660254038 0\nH -0.5 -0.8660254038 0\n")
    config = tmp_path / "ammonia.yaml"
    settings = {
        "jobname": "saddle",
        "geom": {"xyz_file": str(geometry), "charge": 0, "multiplicity": 1},
        "method": {"method_tag": "hf", "basis_set": "sto-3g", "scf_type": "df"},
        "machine_settings": {"num_threads": 1, "memory": "500MB"},
        "job_settings": {"check_hessian": True},
    }
    config.write_text(yaml.safe_dump(settings))
    run_psi4_cli("optimization", config)
    # Capture the independent Cartesian Hessian, isotopic masses and geometry from Psi4.
    input_path = tmp_path / "saddle.psi4inp"
    marker = "    mode_analysis = wfn.frequency_analysis"
    input_path.write_text(input_path.read_text().replace(marker, """
    mol = wfn.molecule()
    np.savez('reference.npz', hessian=wfn.hessian().np, geometry=mol.geometry().np,
             masses=[mol.mass(i) for i in range(mol.natom())])
""" + marker))
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="nonpositive vibrational frequency"):
        execute_psi4_shell(input_path.name)

    saddle = yaml.safe_load(Path("STORAGE_saddle.yaml").read_text())
    rows = np.loadtxt(saddle["files"]["normal_modes"])
    modes = rows[:, 3:].reshape(6, 12)
    frequencies = np.array(saddle["results"]["vibrational_frequencies_cm1"])
    [imaginary] = np.flatnonzero(frequencies < 0)
    with np.load("reference.npz") as ref:
        # For Cartesian displacement u, H u = lambda M u. Convert signed cm^-1 to lambda
        # in Hartree / (bohr^2 u) using the harmonic wavenumber conversion factor.
        eigenvalues = np.sign(frequencies) * (frequencies / 5140.487) ** 2
        mass_times_modes = modes * np.repeat(ref["masses"], 3)
        np.testing.assert_allclose(modes @ ref["hessian"].T, eigenvalues[:, None] * mass_times_modes, atol=2e-4)
        coordinates = np.loadtxt("saddle.xyz", skiprows=2, usecols=(1, 2, 3))
        np.testing.assert_allclose(coordinates, ref["geometry"] * 0.5291772109, atol=1e-8)

    # Scale the mode so the largest atomic displacement is 0.10 angstrom.
    direction = modes[imaginary].reshape(4, 3)
    displaced = coordinates + 0.10 * direction / np.linalg.norm(direction, axis=1).max()
    atoms = ["N", "H", "H", "H"]
    geometry.write_text("4\nDisplaced ammonia\n" + "".join(
        f"{atom} {x:.12f} {y:.12f} {z:.12f}\n" for atom, (x, y, z) in zip(atoms, displaced)
    ))
    settings["jobname"] = "minimum"
    config.write_text(yaml.safe_dump(settings))
    run_psi4_cli("optimization", config, "--execute")
    minimum = yaml.safe_load(Path("STORAGE_minimum.yaml").read_text())["results"]
    assert minimum["energy"] < saddle["results"]["energy"] - 1e-4
    assert len(minimum["vibrational_frequencies_cm1"]) == 6
    assert min(minimum["vibrational_frequencies_cm1"]) > 0
    nitrogen, h1, h2, h3 = np.loadtxt("minimum.xyz", skiprows=2, usecols=(1, 2, 3))
    plane_normal = np.cross(h2 - h1, h3 - h1)
    height = abs(np.dot(nitrogen - h1, plane_normal)) / np.linalg.norm(plane_normal)
    assert height > 0.1  # Nitrogen lies outside the plane of the three hydrogens.


def test_auto_restart_ammonia(tmp_path, run_psi4_cli):
    xyz = tmp_path / "ammonia.xyz"
    xyz.write_text("4\nPlanar ammonia\nN 0 0 0\nH 1 0 0\nH -0.5 0.8660254038 0\nH -0.5 -0.8660254038 0\n")
    config = tmp_path / "job.yaml"
    config.write_text(yaml.safe_dump({
        "jobname": "saddle",
        "geom": {"xyz_file": xyz.name, "charge": 0, "multiplicity": 1},
        "method": {"method_tag": "hf", "basis_set": "sto-3g", "scf_type": "df"},
        "machine_settings": {"num_threads": 1, "memory": "500MB"},
        "job_settings": {"check_hessian": True},
    }))
    run_psi4_cli("optimization", config, "--restart", "auto_restart", "--execute")
    directory = tmp_path / "opt-restart-1"
    retry = yaml.safe_load((directory / "restart.yaml").read_text())
    assert retry["geom"]["restart_geometry"] == "AUTO-DISPLACED_ammonia.xyz"
    saddle = yaml.safe_load((tmp_path / "STORAGE_saddle.yaml").read_text())["results"]
    retry_storage = yaml.safe_load((directory / "STORAGE_opt-restart-1.yaml").read_text())
    minimum = retry_storage["results"]

    # The retry's TSV pairs every frequency with one Cartesian displacement per atom.
    table = np.loadtxt(directory / retry_storage["files"]["normal_modes"])
    assert table.shape == (24, 6)
    np.testing.assert_array_equal(table[:, 1], np.repeat(minimum["vibrational_frequencies_cm1"], 4))
    assert np.linalg.norm(table[:, 3:].reshape(6, 12), axis=1) == pytest.approx(np.ones(6))
    assert min(saddle["vibrational_frequencies_cm1"]) < 0
    assert min(minimum["vibrational_frequencies_cm1"]) > 0
    assert minimum["energy"] < saddle["energy"]
    original_output = tmp_path / "saddle.psi4out"
    original_mtime = original_output.stat().st_mtime_ns
    run_psi4_cli("optimization", config, "--restart", "auto_restart", "--execute")
    assert original_output.stat().st_mtime_ns == original_mtime
    assert (tmp_path / "opt-restart-2" / "STORAGE_opt-restart-2.yaml").is_file()
