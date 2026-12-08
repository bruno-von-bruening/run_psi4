from contextlib import contextmanager
from inspect import getsource
import time

from . import *
from run_psi4.types.job import job_tags

@val_call
def make_storage_variable(job:psi4_job) -> List[str]:
    # Storage creation
    storage_lines=[
        f"# Store variables here (eg IP)",
        f"def nested_dict(): return defaultdict(nested_dict) # Required for arbitrary depth",
        f"{job.var_names.storage}=defaultdict(nested_dict)",
        f"{job.var_names.storage}['files'] = dict() # store files here, e.g. fchk, etc.",
        # f"{job.var_names.storage}.update( files={{}}, results={{}}, settings={{}}, about_the_run={{ 'timings': {{}} }} )  # optional defaultdict will initialise anyway",
        f"{job.var_names.storage_file_name}=\'{job.files.storage}\' # will drop here at the end of the run",
    ]
    # Declare the geometry limit once for both Psi4 and the saved settings.
    if job.jobtag == job_tags.OPT:
        storage_lines += [
            "",
            "# Storage settings",
            f"GEOM_maxiter = {job.job_settings.maxiter}",
            f"{job.var_names.storage}['settings']['geom_maxiter'] = GEOM_maxiter",
            "",
        ]
    return storage_lines


class Timer:
    """Log elapsed time when a timed block exits."""

    def __init__(self, timings, log):
        self.timings = timings
        self.log = log

    @contextmanager
    def time(self, name):
        start = time.perf_counter()
        try:
            yield
        finally:
            elapsed = time.perf_counter() - start
            self.timings[name] = self.timings.get(name, 0) + elapsed
            self.log(f"Timing {name}: {elapsed:.3f} s\n")


def make_timer(storage_var: str) -> List[str]:
    return [
        *getsource(Timer).splitlines(),
        "",
        "# Save job and step timings in about_the_run.timings.",
        f"timer = Timer({storage_var}['about_the_run']['timings'], print_out)",
    ]


def timed_lines(name: str, lines: List[str]) -> List[str]:
    return [f"with timer.time({name!r}):", *[ind + line for line in lines]]


def dump_storage(storage_var, storage_file_var):
    # Storage dump
    storage_drop_lines=[
        f"# Time the complete run",
        f"{storage_var}['about_the_run']['timings'].update(",
        ind+f"total_run_time= time.time()-run_started_at",
        f")",
        f"# Drop the storage aclean_rec()s yaml file",
        f"def clean_rec(dic):",
        ind+f"if isinstance(dic, (defaultdict,dict)):",
        ind+ind+f"dic = {{k: clean_rec(v) for k,v in dic.items()}}",
        ind+f"return dic",
        f"def drop_yaml(storage, storage_file):",
        f"    with open(storage_file, 'w') as wr:",
        f"        yaml.dump(clean_rec({storage_var}),wr)",
        f"    print(f\"Dropped stored variables under {{storage_file}}\")",
            f"drop_yaml( dict({storage_var}), {storage_file_var})",
        ]
    return storage_drop_lines



def update_storage(
        job: psi4_job, 
        kwargs:dict=Field(min_length=1), # Do not pass empty dic!
):
    lines=[]
    store_var=job.var_names.storage

    # loop through the dict
    @val_call
    def loop(
            dic:dict, 
            origin:List[str]=[], # which keys led here
    )-> List[ Tuple[List[str],str] ]:
        """Get the direction and allways return string! """
        res=[]
        for k,v in dic.items():
            path=origin+[k]
            if isinstance(v, dict):
                res+= loop(v, path) 
            elif isinstance(v, str):
                res+=[ (path,v) ]
            else: raise Exception(f"Expected string at branch of dictionary, got: {origin}")
        return res
    
    entries=loop(kwargs)

    lines+=[
        f"try:",]+[
            ind+store_var+''.join( f"[\'{k}\']" for k in keys) + f" = {v}"
            for keys,v in entries
        ]+[
        f"except Exception as ex:",
        ind+f"print_out(f\"WARNING could not save: {{str(ex)}}\\n\") # probably not necessary as long as defaultdict is used"
    ]
    return lines


@val_call
def store_timing(job:psi4_job, key:str, start:str, add:bool=False):
    lines=[
        "try:",
        ind+(
            f"{job.var_names.storage}['about_the_run']['timings']['{key}'] = "
            f"{job.var_names.storage}['about_the_run']['timings'].get('{key}', 0) + (time.time()-{start})"
            if add else
            f"{job.var_names.storage}['about_the_run']['timings'].update({{ '{key}': time.time()-{start} }})"
        ),
        "except Exception as ex:",
        ind+f"print_out(f\"WARNING: could not save timing for '{key}': {{ex}}\")",
    ]
    return lines
