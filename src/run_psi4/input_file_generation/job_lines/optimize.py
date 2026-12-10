from . import *
from ..functions.action import psi4_action
from ..storage import timed_lines
from run_psi4.types.job import psi4_job
from run_psi4.types.job_settings import JobExitCode


def _optimization_and_gradient_lines(job):
    # Optimize first and keep its wavefunction for jobs without a subsequent gradient.
    iterations = get_var("optimization_iteration")
    lines = []
    if job.method.method.lower().startswith(('cc', 'mp')):
        lines.append('# MP2 and CCSD energies do not correct the density matrix! But the gradient calculation does it!')
    lines += [
        "", "# Perform the geometry optimization",
        *timed_lines("geometry_optimization",
                     psi4_action(job, 'optimize', save_under="E_sp", wfn_var="optimization_wfn", return_wfn=True)),
        f"{iterations} = int(psi4.core.variable('OPTIMIZATION ITERATIONS'))",
    ]

    # Compute a density-corrected checkpoint wavefunction when gradients are available.
    if job.method.can_do_gradient:
        lines += [
            "", "# Compute the gradient at the optimized geometry",
            *timed_lines("comp_grad_after_opt",
                         psi4_action(job, 'gradient', save_under="Grad", wfn_var="gradient_wfn", return_wfn=True)),
        ]
    else:
        lines += ["", "# Cannot do gradient for given settings. Will hence not request it.", ""]
    return lines


def _frequency_lines(job):
    # Extract the vibrational modes in the same order as the signed frequencies.
    return [
        "",
        "# Compute the vibrational frequencies at the optimized geometry",
        *timed_lines("frequency_check", psi4_action(job, 'freq', return_wfn=True)),
        # Psi4 excludes translations and rotations and represents imaginary frequencies as negative values.
        "frequencies_cm1 = wfn.frequencies().to_array().tolist()",
        "soft_mode_cutoff_cm1 = 100",
        "# Use the same vibrational modes and order as wfn.frequencies().",
        "mode_analysis = wfn.frequency_analysis",
        "vibrational_modes = np.asarray(mode_analysis['TRV'].data) == 'V'",
        "cartesian_modes = mode_analysis['x'].data[:, vibrational_modes].T.reshape(-1, wfn.molecule().natom(), 3)",
        "low_frequency_modes = [",
        ind + "dict(",
        ind * 2 + "frequency_cm1=frequency,",
        ind * 2 + "displacements_bohr=cartesian_modes[index].tolist(),",
        ind + ")",
        ind + "for index, frequency in enumerate(frequencies_cm1)",
        ind + "if frequency < 0 or frequency < soft_mode_cutoff_cm1",
        "]",
        f"{job.var_names.storage}['results'][f'modes_below_{{soft_mode_cutoff_cm1}}_cm1'] = low_frequency_modes",
    ]


def _normal_mode_table_lines(job, stem):
    # Write each frequency and its Cartesian displacement vectors to one TSV.
    return [
        "",
        "# Save one row per atom per mode, in frequency order and then optimized-molecule atom order.",
        f"normal_modes_file = {f'{stem}.normal_modes.tsv'!r}",
        "n_modes, n_atoms, _ = cartesian_modes.shape",
        "mode_rows = np.column_stack((",
        ind + "np.repeat(np.arange(1, n_modes + 1), n_atoms),",
        ind + "np.repeat(frequencies_cm1, n_atoms),",
        ind + "np.tile(np.arange(1, n_atoms + 1), n_modes),",
        ind + "cartesian_modes.reshape(-1, 3),",
        "))",
        "np.savetxt(",
        ind + "normal_modes_file,",
        ind + "mode_rows,",
        ind + r'''delimiter="\t", fmt=("%d", "%.17g", "%d", "%.17g", "%.17g", "%.17g"),''',
        ind + r'''header=("One row per atom per mode. Mode and atom indices start at 1.\n"''',
        ind * 2 + r'''"Modes follow vibrational_frequencies_cm1. Atoms follow optimized-molecule order.\n"''',
        ind * 2 + r'''"Displacements are normalized Cartesian components in bohr. Negative frequencies are imaginary.\n"''',
        ind * 2 + r'''"mode\tfrequency_cm1\tatom\tdx_bohr\tdy_bohr\tdz_bohr"),''',
        ")",
        *job.store(('files', 'normal_modes'), 'normal_modes_file'),
    ]


def _checkpoint_lines(job, stem):
    # Save the gradient wavefunction when available, otherwise the optimization wavefunction.
    if not (job.method.can_do_gradient or job.method.mos_implicit):
        return []
    checkpoint_wfn = "gradient_wfn" if job.method.can_do_gradient else "optimization_wfn"
    job.files.fchk = stem + ".fchk"
    return [
        "", "# Save the wave function", "try:",
        ind + f"fchk_file='{job.files.fchk}'",
        ind + f"write_fchk({checkpoint_wfn}, fchk_file)",
        *[ind + line for line in job.store(('files', 'final_fchk'), 'fchk_file')],
        "except Exception as e:",
        ind + "print_out(f'Could not save fchk file due to {e}.')",
    ]


def _optimized_xyz_lines(job):
    # Save the optimized molecule in its current Cartesian frame.
    xyz_geom = get_var("xyz_geom")
    molecule = job.var_names.molecule_name
    return [
        f"{xyz_geom} = {molecule}.save_string_xyz()",
        f"with open({(job.jobname + '.xyz')!r}, 'w') as wr:",
        ind + f'wr.write(f"{{{molecule}.natom()}}\\nOptimized with psi4 '
              f'{{{job.method._func_var}}}/{{{job.method._basis_set_var}}};  Charge Multiplicity {{{xyz_geom}}}")',
    ]


def _result_storage_lines(job):
    # Store the quantities calculated for this job.
    results = dict(energy="E_sp", optimized_geometry=get_var("xyz_geom"),
                   optimization_iterations=get_var("optimization_iteration"))
    if job.method.can_do_gradient:
        results["gradient"] = "np.array(Grad, dtype=float).tolist()"
    if job.job_settings.check_hessian:
        results["vibrational_frequencies_cm1"] = "frequencies_cm1"
    return update_storage(job, {"results": results})


def _hessian_validation_lines(job):
    # Validate after the calculation has saved all frequencies and displacements.
    return [
        "",
        "# Record the Hessian validation result.",
        f"frequencies_cm1 = {job.var_names.storage}['results']['vibrational_frequencies_cm1']",
        "if frequencies_cm1:",
        ind + "minimum_frequency = min(frequencies_cm1)",
        ind + "if minimum_frequency <= 0:",
        ind * 2 + f"{job.var_names.storage}['about_the_run']['exit_code'] = {JobExitCode.NONPOSITIVE_FREQUENCY.value}",
        ind * 2 + 'raise ValueError(f"Optimization did not reach a minimum: nonpositive vibrational '
                  'frequency {minimum_frequency:g} cm^-1 (Hessian check).")',
        ind + 'print_out(f"Hessian check passed. Lowest vibrational frequency: {minimum_frequency:g} cm^-1\\n")',
    ]


@val_call
def optimization(job: psi4_job) -> Tuple[List[str], List[str]]:
    """Generate the optimization input and the validation to run after it."""
    # Build the calculation in execution order.
    var_mem.update(xyz_geom="xyz_geom", optimization_iteration="optimization_iterations")
    stem = job.jobname if job.jobname is not None else job.var_names.molecule_name
    lines = _optimization_and_gradient_lines(job)
    lines += _optimized_xyz_lines(job)
    validation = []
    if job.job_settings.check_hessian:
        lines += _frequency_lines(job)
        lines += _normal_mode_table_lines(job, stem)
        validation = _hessian_validation_lines(job)

    # Write the checkpoint and results before validating the Hessian.
    lines += _checkpoint_lines(job, stem)
    lines += _result_storage_lines(job)
    return lines, validation
