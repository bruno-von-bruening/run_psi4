import subprocess
from pathlib import Path

import numpy as np
import pytest
import yaml

from run_psi4.execution_and_recovery import optimization_restart as restart
from run_psi4.types.job import psi4_job


def test_perturb_all_imaginary_modes():
    # Two imaginary modes displace different atoms. The positive and zero modes are excluded.
    coordinates = np.array([[1., 0., 0.], [0., 2., 0.]])
    frequencies = [-40., 100., -40., 0.]
    vectors = [[[2, 0, 0], [0, 0, 0]], [[0, 3, 0], [0, 0, 0]],
               [[0, 0, 0], [0, -4, 0]], [[0, 0, 0], [0, 0, 5]]]
    modes = np.array([[i, f, j, *v] for i, (f, atoms) in enumerate(zip(frequencies, vectors), 1)
                      for j, v in enumerate(atoms, 1)])

    displaced, numbers = restart.perturb_imaginary_modes(coordinates, frequencies, modes)
    np.testing.assert_array_equal(numbers, [1, 3])
    np.testing.assert_allclose(displaced - coordinates, [[0.10, 0, 0], [0, -0.10, 0]])


@pytest.mark.parametrize(("counts", "limit", "error"), [
    ([2, 1, 0], 3, None),
    ([2, 2], 3, "did not decrease"),
    ([2, 1], 1, "max_restarts=1"),
])
def test_successive_restarts(tmp_path, monkeypatch, counts, limit, error):
    # Give each simulated Hessian its own geometry, frequencies and mode table.
    def save_attempt(directory, jobname, imaginary_count, position):
        frequencies = [-20.] * imaginary_count + [30.] * (2 - imaginary_count)
        rows = [[i, f, 1, *v] for i, (f, v) in enumerate(zip(frequencies, np.eye(3)), 1)]
        np.savetxt(directory / "modes.tsv", rows)
        (directory / f"{jobname}.xyz").write_text(f"1\noptimized\nHe {position} 0 0\n")
        storage = {"about_the_run": {"exit_code": 101 if imaginary_count else 0},
                   "results": {"vibrational_frequencies_cm1": frequencies}, "files": {"normal_modes": "modes.tsv"}}
        (directory / f"STORAGE_{jobname}.yaml").write_text(yaml.safe_dump(storage))
        return storage

    # Check that each child starts from the immediately preceding optimized geometry.
    attempts = []
    def run_child(command, cwd):
        index = len(attempts) + 1
        attempts.append(cwd.name)
        xyz = np.loadtxt(cwd / "AUTO-DISPLACED_dummy_he.xyz", skiprows=2, usecols=(1, 2, 3))
        assert np.linalg.norm(xyz - [index - 1, 0, 0]) == pytest.approx(0.10)
        save_attempt(cwd, cwd.name, counts[index], index)
        return subprocess.CompletedProcess(command, int(counts[index] > 0))

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(restart.subprocess, "run", run_child)
    job = psi4_job(jobtag="optimization", jobname="saddle", execute=True,
                   geom={"xyz_file": "dummy_he", "charge": 0, "multiplicity": 1},
                   method={"method_tag": "hf", "basis_set": "sto-3g"}, job_settings={"max_restarts": limit})
    original = save_attempt(Path("."), job.jobname, counts[0], 0)
    if error:
        with pytest.raises(RuntimeError, match=error):
            restart.restart_optimization(job, original)
    else:
        outputs = restart.restart_optimization(job, original)
        assert len(outputs) == len(counts) - 1
    assert attempts == [f"opt-restart-{i}" for i in range(1, len(counts))]
