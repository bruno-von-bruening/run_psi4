from contextlib import contextmanager
from inspect import getsource
import time

from . import *

@val_call
def make_storage_variable(job:psi4_job) -> List[str]:
    # Storage creation
    storage_lines=[
        "# Create missing sections on demand, such as about_the_run and timings.",
        "def make_nested_storage():",
        ind + "return defaultdict(make_nested_storage)",
        f"{job.var_names.storage} = make_nested_storage()",
        f"{job.var_names.storage}['files'] = dict() # store files here, e.g. fchk, etc.",
        # f"{job.var_names.storage}.update( files={{}}, results={{}}, settings={{}}, about_the_run={{ 'timings': {{}} }} )  # optional defaultdict will initialise anyway",
        f"{job.var_names.storage_file_name}=\'{job.files.storage}\' # will drop here at the end of the run",
    ]
    return storage_lines


class Timer:
    """Log elapsed time when a timed block exits."""

    def __init__(self, timings, log):
        """Set the mapping for cumulative timings and the function that logs each duration."""
        self.timings = timings
        self.log = log

    @contextmanager
    def time(self, name):
        """Log the block's duration and add it to the total for the given name on exit."""
        start = time.perf_counter()
        try:
            yield
        finally:
            elapsed = time.perf_counter() - start
            self.timings[name] = self.timings.get(name, 0) + elapsed
            self.log(f"Timing {name}: {elapsed:.3f} s\n")


def make_timer() -> List[str]:
    return getsource(Timer).splitlines()


def timed_lines(name: str, lines: List[str]) -> List[str]:
    return [f"with timer.time({name!r}):", *[ind + line for line in lines]]


def dump_storage(storage_var, storage_file_var):
    # Storage dump
    storage_drop_lines=[
        "# Convert nested defaultdicts to plain dictionaries before writing YAML.",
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
