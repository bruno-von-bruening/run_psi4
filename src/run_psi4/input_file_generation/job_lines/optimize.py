from . import *
from ..functions.action import psi4_action
from ..storage import timed_lines
from run_psi4.types.job import psi4_job
from run_psi4.types.job_settings import JobExitCode

@val_call
def optimization(job:psi4_job) -> Tuple[List[str], List[str]]:
    """Generate the optimization input and the validation to run after saving results."""
    
    method=job.method.method
    molecule_name=job.var_names.molecule_name
    jobname=job.jobname

    var_mem.update(xyz_geom="xyz_geom", optimization_iteration="optimization_iterations")
    xyz_geom = get_var("xyz_geom")
    optimization_iterations = get_var("optimization_iteration")

    # Select the wavefunction to save at the optimized geometry.
    do_gradient = job.method.can_do_gradient
    checkpoint_wfn = "gradient_wfn" if do_gradient else "optimization_wfn"
    if method.lower().startswith(('cc', 'mp')):
        com=['# MP2 and CCSD energies do not correct the density matrix! But the gradient calculation does it!']
    else: com=[]
    E_var="E_sp"
    grad_var="Grad"

    kwargs=dict(
        return_wfn=True,
        molecule=molecule_name
    )

    lines=com+[
        f"",f"# Perform the geometry optimization",
        *timed_lines("geometry_optimization", psi4_action(job, 'optimize', save_under=E_var, wfn_var="optimization_wfn", **kwargs)),
        f"{optimization_iterations} = int(psi4.core.variable('OPTIMIZATION ITERATIONS'))",
    ]
    if do_gradient:
        lines+=[
            f"",f"# Compute the gradient at the optimized geometry",
            *timed_lines("comp_grad_after_opt", psi4_action(job, 'gradient', save_under=grad_var, wfn_var=checkpoint_wfn, **kwargs)),
        ]
    else:
        lines+= [ '', f"# Cannot do gradient for given settings. Will hence not request it.",""]
    if job.job_settings.check_hessian:
        lines += [
            "",
            "# Compute the vibrational frequencies at the optimized geometry",
            *timed_lines("frequency_check", psi4_action(job, 'freq', save_under="_", **kwargs)),
            # Psi4 excludes translations and rotations and represents imaginary frequencies as negative values.
            "frequencies_cm1 = wfn.frequencies().to_array().tolist()",
        ]

    if isinstance(jobname, type(None)):
        stem=f"{molecule_name}"
    else:
        stem=f"{jobname}"

    if do_gradient or job.method.mos_implicit:
        job.files.fchk=stem+".fchk"
        lines+= [
        f"",
        f"# Save the wave function",
        f"try:",
        ind+f"fchk_file=\'{job.files.fchk}\'",
        ind+f'fchk({checkpoint_wfn}, fchk_file)',
        *[ ind+x for x in  job.store(('files','final_fchk'), 'fchk_file') ],
        f"except Exception as e:",
        ind+f"print_out(f\'Could not save fchk file due to {{e}}.\')",
    ]

    lines+=[
        f"try:",
        ind+f"{xyz_geom}=Molecule.from_string({job.var_names.molecule_name}.save_string_xyz() ).save_string_xyz()",
        #ind+f"{job.var_names.molecule_name}.reorient()",
        f"except Exception as ex:",
        ind+f"{xyz_geom}={job.var_names.molecule_name}.save_string_xyz()",
        ind+f"print_out(f\"WARNING: could not cannonically orient the molecule: {{str(ex)}}\")",
        f"with open(\'{job.jobname}.xyz\', \'w\') as wr:",
        ind+f"wr.write(f\"{{{job.var_names.molecule_name}.natom()}}\\nOptimized with psi4 {{{job.method._func_var}}}/{{{job.method._basis_set_var}}};  Charge Multiplicity {{{xyz_geom}}}\")",
    ]

    saveargs=dict(
        files=dict(
        ),
        results=dict(
            energy=E_var,
            optimized_geometry=xyz_geom,
            optimization_iterations=optimization_iterations,
        )
    )
    if do_gradient:
        saveargs['results']['gradient'] = f"np.array({grad_var}, dtype=float).tolist()"

    validation_lines = []
    if job.job_settings.check_hessian:
        saveargs['results']['vibrational_frequencies_cm1'] = "frequencies_cm1"
        validation_lines = [
            "",
            "# Validate the Hessian after writing the results to the YAML storage file.",
            f"frequencies_cm1 = {job.var_names.storage}['results']['vibrational_frequencies_cm1']",
            "if frequencies_cm1:",
            ind + "minimum_frequency = min(frequencies_cm1)",
            ind + "if minimum_frequency <= 0:",
            ind * 2 + f"{job.var_names.storage}['about_the_run']['exit_code'] = {JobExitCode.NONPOSITIVE_FREQUENCY.value}",
            ind * 2 + 'raise ValueError(f"Optimization did not reach a minimum: nonpositive vibrational '
                      'frequency {minimum_frequency:g} cm^-1 (Hessian check).")',
            ind + 'print_out(f"Hessian check passed. Lowest vibrational frequency: {minimum_frequency:g} cm^-1\\n")',
        ]
    lines+=update_storage(job,saveargs)

    return lines, validation_lines
