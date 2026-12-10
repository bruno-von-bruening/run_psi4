from itertools import count
from pathlib import Path
import subprocess
import sys

import numpy as np
from qcp_global_utils.environment.file_handling import dump_content_to_file, load_json_or_yaml

from run_psi4.types.job_settings import JobExitCode


def has_imaginary_mode(storage):
    """An optimization can restart after a failed Hessian check with a negative mode."""
    frequencies = storage.get('results', {}).get('vibrational_frequencies_cm1', [])
    return (storage.get('about_the_run', {}).get('exit_code') == JobExitCode.NONPOSITIVE_FREQUENCY
            and any(frequency < 0 for frequency in frequencies))


def perturb_imaginary_modes(coordinates, frequencies, modes):
    """Combine all imaginary modes and return displaced coordinates (Å) and one-based mode numbers."""
    # Select strictly negative frequencies, including degenerate modes by index.
    coordinates = np.asarray(coordinates, dtype=float)
    mode_numbers = np.flatnonzero(np.asarray(frequencies) < 0) + 1
    if mode_numbers.size == 0:
        raise ValueError("No imaginary vibrational modes to perturb.")

    # Check the saved frequency and atom order before adding each unit Cartesian mode.
    direction = np.zeros_like(coordinates)
    atom_numbers = np.arange(1, len(coordinates) + 1)
    for number in mode_numbers:
        rows = modes[modes[:, 0] == number]
        if (rows.shape != (len(coordinates), 6) or not np.array_equal(rows[:, 2], atom_numbers)
                or not np.all(rows[:, 1] == frequencies[number - 1])):
            raise ValueError(f"Mode {number} does not match the saved frequency or XYZ atom order.")
        vector = rows[:, 3:]
        norm = np.linalg.norm(vector)
        if not np.isfinite(norm) or norm == 0:
            raise ValueError(f"Mode {number} has an invalid displacement vector.")
        direction += vector / norm

    # Scale the combined step so the furthest-moving atom travels 0.10 angstrom.
    largest_step = np.linalg.norm(direction, axis=1).max()
    if largest_step <= np.finfo(float).eps * len(mode_numbers):
        raise ValueError("The combined imaginary modes have no usable displacement.")
    return coordinates + 0.10 * direction / largest_step, mode_numbers


def next_restart_directory():
    """Reserve the first unused opt-restart directory in the original working directory."""
    for index in count(1):
        directory = Path(f"opt-restart-{index}")
        try:
            directory.mkdir()
            return directory
        except FileExistsError:
            continue


def prepare_restart(job, storage, previous_directory, previous_jobname):
    """Write the displaced geometry and a replayable config for one attempt."""
    # Load the geometry and Hessian produced by the same calculation.
    xyz_path = previous_directory / f"{previous_jobname}.xyz"
    atoms = [line.split() for line in xyz_path.read_text().splitlines()[2:] if line.strip()]
    coordinates = np.array([row[1:4] for row in atoms], dtype=float)
    frequencies = storage['results']['vibrational_frequencies_cm1']
    modes = np.loadtxt(previous_directory / storage['files']['normal_modes'], ndmin=2)
    displaced, numbers = perturb_imaginary_modes(coordinates, frequencies, modes)

    # Keep the mode indices and frequencies with the new starting geometry.
    directory = next_restart_directory()
    geometry_name = f"AUTO-DISPLACED_{Path(job.geom.xyz_file).stem}.xyz"
    mode_info = ", ".join(f"{n} ({frequencies[n - 1]:g} cm^-1)" for n in numbers)
    with (directory / geometry_name).open("w") as stream:
        print(len(atoms), file=stream)
        print(f"Displaced along modes {mode_info}", file=stream)
        for atom, (x, y, z) in zip(atoms, displaced):
            print(f"{atom[0]} {x:.12f} {y:.12f} {z:.12f}", file=stream)

    # The parent manages the retry limit. Each child executes one optimization.
    config = job.model_dump(mode="json", exclude={'files'})
    config['jobtag'] = 'optimization'
    config['jobname'] = directory.name
    if not job.geom.is_dummy(job.geom.xyz_file):
        config['geom']['xyz_file'] = str(Path(job.geom.xyz_file).resolve())
    config['geom']['restart_geometry'] = geometry_name
    config['job_settings']['restart'] = None
    if job.executable:
        config['executable'] = str(Path(job.executable).resolve())
    dump_content_to_file(config, str(directory / "restart.yaml"))
    return directory, len(numbers)


def restart_optimization(job, storage):
    """Retry from successive saddle points up to the configured limit."""
    previous_directory = Path(".")
    previous_jobname = job.jobname
    outputs = []
    for _ in range(job.job_settings.max_restarts):
        # Run from the previous attempt's optimized geometry and normal modes.
        directory, previous_count = prepare_restart(job, storage, previous_directory, previous_jobname)
        storage_path = directory / f"STORAGE_{directory.name}.yaml"
        print(f"Restarting optimization in {directory}", flush=True)
        result = subprocess.run([sys.executable, "-m", "run_psi4.main.main", "restart.yaml"], cwd=directory)
        outputs.append((str(directory / f"{directory.name}.psi4inp"), str(storage_path)))
        if result.returncode == 0:
            return outputs

        # Propagate unrelated failures and require progress at each subsequent Hessian.
        if not storage_path.is_file():
            result.check_returncode()
        storage = load_json_or_yaml(str(storage_path))
        if not has_imaginary_mode(storage):
            result.check_returncode()
        remaining = sum(f < 0 for f in storage['results']['vibrational_frequencies_cm1'])
        if remaining >= previous_count:
            raise RuntimeError(f"{directory}: imaginary mode count did not decrease ({previous_count} to {remaining}).")
        previous_directory, previous_jobname = directory, directory.name

    raise RuntimeError(f"Reached max_restarts={job.job_settings.max_restarts} with {remaining} imaginary mode(s) in {directory}.")
