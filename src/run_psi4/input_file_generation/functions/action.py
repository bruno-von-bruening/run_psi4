
from run_psi4.util.import_helper import *
from run_psi4.types.job import psi4_job


@val_call
def psi4_action(job, action: str = Field(min_length=1), save_under: str = Field(default='_', min_length=1),
                *, wfn_var: str = "wfn", **kwargs):

    # Name the return values of the generated Psi4 call.
    line = save_under
    if kwargs.get('return_wfn'):
        line += f", {wfn_var}"

    # Use the job molecule unless the caller supplies one.
    if not 'molecule' in kwargs.keys():
        kwargs.update(
        molecule=job.var_names.molecule_name,
        )
    

    opts=' , '.join([job.method._func_var]+[f"{k}={v}" for k,v in kwargs.items()] )
    line+=f" = {action}( {opts} )"
    return [line]
