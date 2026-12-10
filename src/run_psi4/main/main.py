from . import *
from run_psi4.types.geom import geometry, geometry_wrapper
from run_psi4.types.machine_settings import machine_settings, my_machine_settings
from run_psi4.types.job import allowed_job_choices, psi4_job

from pathlib import Path
from run_psi4.execution_and_recovery.execute import execute_psi4_shell
from run_psi4.execution_and_recovery.optimization_restart import has_imaginary_mode, restart_optimization
from run_psi4.types.job_settings import JobExitCode, optim_options
from run_psi4.input_file_generation.main import psi4_input_single, render_psi4_input
from qcp_global_utils.environment.file_handling import load_json_or_yaml, dump_content_to_file

    # total_charge    : int|None=None,
    # multiplicity    : int|None=None,
    # ac_shift        : float|None=None,


from .trim_input import psi4_basis_set_escapes, check_basis_known, check_func_known
def check_basis_set(v):
    if isinstance(v, str):
        try:
            basis_set=psi4_basis_set_escapes(v)
            basis_set=check_basis_known(basis_set)
            return basis_set
        except Exception as ex:
            raise ValueError(f"Basis set {v} not recognized!: {ex}")
    else: raise ValueError(f"Basis set has to be a string!")

my_method=Annotated[str, BeforeValidator(check_func_known)]
my_basis_set=Annotated[str, BeforeValidator(check_basis_set)]

@val_call
def psi4_run(
    job: psi4_job,
#     jobtag             : str,
#     geom            : List[geometry_wrapper]|geometry_wrapper|None=None,
#     method          : List[my_method]|my_method|None=None,
#     basis_set       : List[my_basis_set]|my_basis_set|None=None,
#     #
#     execute=False,
#     executable=None,
#     input_file_name=None,
#     do_test=False,
#     machine_settings : my_machine_settings = machine_settings(),
#     add_method_tags : bool = True,
#     do_mom: bool = True,
#     freeze_core: bool = True,
#     use_df: bool = True,
#     unrestricted: bool = False,
) -> List[Tuple[str,str]]:

    input_and_storage_files=[]

    # if not do_test:
    #     if geom is None:
    #         raise Exception(f"Did not provide any xyz files!")
    # else:
    #     # Generate dummy xyz
    #     xyz_file='H2_dummy.xyz'
    #     dummy_xyz='\n'.join(['2','Dummy file for tests','H 0 0 0','H .74 0 0'])
    #     with open(xyz_file,'w') as wr:
    #         wr.write(dummy_xyz)
    #     geom=geometry(xyz_file, charge=0, multiplicity=1)

    # if not isinstance(geom, list):
    #     geoms = [geom]
    # if not isinstance(basis_set, list):
    #     basis_sets = [basis_set]
    # if not isinstance(method, list):
    #     methods = [method]

    input_and_storage_files=[]
    auto_restart = isinstance(job.job_settings, optim_options) and job.job_settings.restart == "auto_restart"
    if auto_restart and not job.job_settings.check_hessian:
        raise ValueError("auto_restart requires check_hessian to identify the displacement direction.")
    if auto_restart and job.execute and Path(job.files.storage).is_file():
        previous = load_json_or_yaml(job.files.storage)
        if has_imaginary_mode(previous):
            # The timestamp changes on every generation. Compare the calculation itself before reusing it.
            saved_input = Path(job.files.input).read_text()
            requested_input = render_psi4_input(job)
            if saved_input.split("\n### IMPORTS\n", 1)[-1] != requested_input.split("\n### IMPORTS\n", 1)[-1]:
                raise ValueError("The saved saddle-point input differs from this job. Use a new jobname for a fresh run.")
            return [(job.files.input, job.files.storage), *restart_optimization(job, previous)]
    initial_status = JobExitCode.RUNNING if job.execute else JobExitCode.NOT_STARTED
    job=psi4_input_single(job, initial_status=initial_status)
    input_and_storage_files.append( (job.files.input, job.files.storage) )
    if job.execute:
        try:
            ret_data=execute_psi4_shell(job.files.input, psi4_executable=job.executable)
        except (Exception, SystemExit, KeyboardInterrupt):
            # The process can fail before its generated input saves a terminal code.
            storage = load_json_or_yaml(job.files.storage)
            run = storage['about_the_run']
            if run['exit_code'] <= JobExitCode.SUCCESS:
                run['exit_code'] = JobExitCode.GENERIC_FAILURE.value
                dump_content_to_file(storage, job.files.storage)
            if not auto_restart or not has_imaginary_mode(storage):
                raise
            input_and_storage_files.extend(restart_optimization(job, storage))
            return input_and_storage_files
        if ret_data is not None:
            try:
                resources=ret_data.get('resources', None)
                if resources is not None:
                    data=load_json_or_yaml(job.files.storage)
                    sec=data.get('about_the_run',{})
                    sec['resource_usage']=resources
                    data['about_the_run']=sec
                    dump_content_to_file(data, job.files.storage)
                else:
                    warn(f"Did not get resource usage information from the shell command execution (this is unexpected, but not critical, so I will continue without this information)")
            except Exception as ex:
                warn(f"Problem in saving resource usage information to storage file: {ex}")
        else:
            warn(f"Did not get resource usage information from the shell command execution (this is unexpected, but not critical, so I will continue without this information)")
    else:
        info(f"Wrote the instructions to {job.files.input}")

    # append resource usage to the storage file (if available)
    # for geom in geoms:
    #     for f in methods:
    #         for b in basis_sets:

    #             the_job=psi4_job(
    #                 jobtag=jobtag,
    #                 geom=geom,
    #                 method=dict(method_tag=f, freeze_core=freeze_core, use_df=use_df,basis_set=b, unrestricted=unrestricted),
    #                 execute=execute,
    #                 executable=executable,
    #                 machine_settings=machine_settings,
    #                 do_moments=do_mom,
    #             )
    #             the_job = psi4_input_single(
    #                 the_job
    #             )
    #             input_and_storage_files.append( (the_job.files.input, the_job.files.storage) )

    #             if execute:
    #                 execute_psi4_shell(the_job.files.input, psi4_executable=executable)
    #             else:
    #                 print(f"Wrote the instructions to {the_job.files.input}")

    return input_and_storage_files


if __name__ == "__main__":
    psi4_run(psi4_job(**load_json_or_yaml(sys.argv[1])))
