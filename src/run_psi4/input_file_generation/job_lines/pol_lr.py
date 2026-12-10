from . import *
from ..storage import timed_lines

from run_psi4.types.job import psi4_job, store
from run_psi4.types.method import method_types
from run_psi4.input_file_generation.functions.center_of import set_origin

from ..functions.center_of import center_of_charge_function
from inspect import getsource

def save_fchk(job:psi4_job, wfn_var='wfn'):
    return [
        f"# Save the wave function",
        f"try:",
        ind+f"fchk_file=\'{job.jobname}.fchk\'",
        ind+f"write_fchk({wfn_var}, fchk_file)",
        ind+f"",
        *[ ind+x for x in  store(job, ('files','final_fchk'), 'fchk_file') ],
        f"except Exception as e:",
        ind+f"print_out(f\'Could not save fchk file due to {{e}}.\')", 
    ]

def prop_calc(job:psi4_job):
    return [
    "# perform polarizability calculation",
    (
        "props = ['DIPOLE_POLARIZABILITIES','QUADRUPOLE_POLARIZABILITIES']" # if job.method_type!=method_types.cc else f"['{job.method.method']",
        if not job.method.method_type in [ method_types.CC ] else f"props=['POLARIZABILITY']"
    ),
    *timed_lines("linear_response", [
        f"E, wfn = properties(method, molecule={job.var_names.molecule_name}, properties= props, return_wfn=True)",
    ]),
    *save_fchk(job, wfn_var='wfn'),
    *store(job, ('results','energetic','energy'), 'E')
    ]

# Get the polarisabilities
def recover_polarisabilities_linrsp(method, the_variables):
    """ Polarizabilities are stored under e.g. 'CCSD(T) DIPOLE POLARIZABILITY XX' etc.
    Need to provide method since it changes the variable polarizabilities are saved under
    Provide the dictionary of psi4
    """
    # Define the keys under which psi4 stores the polarisabilities (important to get cc and mp!)
    key_per_rank={
        'dipole':'DIPOLE POLARIZABILITY',
        'quadrupole':'QUADRUPOLE POLARIZABILITY'
    }
    # For some reason they are named differently
    dip_entries=['x','y','z']
    quad_entries=['xx','yy','zz','xy','xz','yz']
    if any( method.lower().startswith(x) for x in [ 'cc','mp'] ):  
        keys= [ dip_entries] if method.lower().startswith('cc') else [dip_entries,quad_entries] # No quadrupoles for CCSD
        mod_rank_key=lambda key,el : f"{method.upper()} {key} @ INF NM"
    else:
        keys= [ dip_entries, quad_entries]
        mod_rank_key=lambda key,el : f"{key} {el}"
    # if any( method.lower().startswith(x) for x in [ 'cc','mp'] ): 
    #     raise Exception(the_variables['CCSD DIPOLE POLARIZABILITY @ INF NM'])
        
    # key_per_rank=dict(
    #     (k,method.upper()+' '+v) for k,v in key_per_rank.items()
    # )

    # Recover all the elements of the polarisability tensor (product of dipole and quadrupole entries)
    keys_to_cover=dict()
    for x in keys:
        for k in [
            (a,b) for a in x for b in x
        ]:
            keys_to_cover[k]=False

    # Recover all the entries
    pol_elements=dict()
    for a,b in keys_to_cover.keys():
        full_index=mod_rank_key(key_per_rank['dipole' if len(a)==1 else 'quadrupole'].upper(), a.upper()+b.upper())
        assert not keys_to_cover[(a,b)], f"Double read in of {{full_index}}?"
        keys_to_cover[(a,b)]=True
        value=the_variables[full_index]
        key=f"{a}@{b}"
        pol_elements.update({key:value})
    assert all(keys_to_cover.values()), f"Not all polarisability entries have been read in: {{keys_to_cover}}"
    return pol_elements


def generate_pol_lr_job_lines(job:psi4_job):
    """ Given a geometry calculate the Polarisabilities available in Psi4
    [ ] Provide starting guess (idk if that will be that much faster though)
    """

    # Get method information

    func_lines=[]

    var_mem.update({'center_of_charge':'center_of_charge'})

    # Polarizabilitiy origin
    origin_function, origin_settings = set_origin(job)
    func_lines += origin_function
    func_lines+=getsource(recover_polarisabilities_linrsp).split('\n')

    # Apply response settings and the multipole origin during Psi4 setup.
    func_lines += ["response_options = dict(e_convergence=1.e-10)", "set_options(response_options)",
                   *store(job, ('settings',), 'response_options', update=True), *origin_settings]
    pol_store_var='pol_linresp_els'
    lines=[
        # Property calculation
        *prop_calc(job),
        # Recover polarisabilities
        f"{pol_store_var}={recover_polarisabilities_linrsp.__name__}({job.method._func_var}, variables())",
        *store(job, ('results','properties','MolPol_LinRsp'), pol_store_var)
    ]

    return lines, func_lines
