#!/usr/bin/env python

# The name of this file needs to be different that the name of the module.... (would prefer to just call it through run_psi4.py)

import os, sys, re, time
import numpy as np, yaml

from run_psi4.main.main import psi4_run, allowed_job_choices
from run_psi4.util.import_helper import warn, info
from qcp_global_utils.environment.file_handling import load_json_or_yaml

from run_psi4.types.job import psi4_job, geometry_wrapper

GEOM_KEY='geom'
_config_file_default='run_psi4_config.yaml'
_config_help = "YAML or JSON config file. Omit it to create an example config for the selected run type."


from run_psi4.util.import_helper import logger, logging, VERBOSE_LEVEL_NUM


def missing_job_type_message(program, example_help):
    descriptions = {
        "polarizability_linear_response": "Calculate polarizability using linear response.",
        "single_point": "Calculate the energy at a fixed molecular geometry.",
        "polarizability_finite_field": "Calculate polarizability by applying finite electric fields.",
        "optimization": "Optimize the molecular geometry.",
    }
    return "\n".join([
        "Cannot continue without a run type.",
        "",
        f"usage: {program} [config] [--job_type RUN_TYPE]",
        f"  config  {_config_help}",
        "",
        "Choose a run type from the list below using --job_type (-j) or jobtag in the config file.",
        *(f"  {choice:<31} {descriptions[choice]}" for choice in allowed_job_choices),
        "",
        example_help,
    ])


def main():
    description=None
    program = os.path.basename(sys.argv[0])
    epilog = f"To create a single-point example config, run\n  {program} --job_type single_point"
    import argparse as ap; par=ap.ArgumentParser(description=description, epilog=epilog, formatter_class=ap.RawDescriptionHelpFormatter)
    add=par.add_argument


    add(  'config',     
        nargs='?', type=str, default=None, help=_config_help)
    add(  '--exc', '-x',
        action='store_true', help=f"Exceute psi4 (requires conda environment that runs psi4)")
    add(  '--executable',
        type=str, help=f"Exceutable to run psi4 with!")
    add(  '--job_type', '-j', 
        help=f"What to do", choices=allowed_job_choices)
    add(  '--method', '-m', 
        help=f"Method to use (overrides config file)", default=None)
    add(  '--basis', '-b', 
        help=f"Basis to use (overrides config file)", default=None)
    add(  '--geom-maxiter', '--maxiter', type=int, metavar='N',
        help="Maximum geometry optimization steps (overrides job_settings.maxiter)")
    add(  '--verbose', '-v', 
        action='store_true', help=f"Verbose output")
    add(  '--edit', '-e',
         action='store_true', help=f"Open the config file in vim after creating it (only when creating example config file)")
    add(  '--geom', '-g', 
        type=str, help=f"Geometry to include in input file")
    add( '--version_info','-vinfo', action='store_true')
    add( '--generate','-gen',help=f"generate psi4 input file", action='store_true',),
    args=par.parse_args()

    if args.geom_maxiter is not None and args.geom_maxiter < 1:
        par.error("--geom-maxiter must be a positive integer")

    print_version_info=args.version_info
    if print_version_info:
        from run_psi4._version import __commit_id__
        import run_psi4
        print(f"{run_psi4.__name__} {__commit_id__}")
        return None


    if args.verbose:
        logger.setLevel(VERBOSE_LEVEL_NUM)
    else:
        logger.setLevel(logging.INFO)  # default; set to VERBOSE_LEVEL_NUM or logging.DEBUG for verbose output

    config_file=args.config
    exc=args.exc
    executable=args.executable
    job_type=args.job_type
    edit=args.edit

    method=args.method
    geom=args.geom
    basis=args.basis
    gen=args.generate
    #method=args.method

    if executable:
        if not os.path.isfile(executable): raise FileNotFoundError(f"Provided exectuable \'{executable}\' is not a file!")

    make_example= config_file is None

    if not make_example:
        assert os.path.isfile(config_file), f"Config file {config_file} not found!"
        config=load_json_or_yaml(config_file)
        if not isinstance(config, dict): raise ValueError( f"Config file {config_file} did not load to a dictionary!" )

        if job_type is None and config.get('jobtag') is None:
            sys.exit(missing_job_type_message(par.prog, epilog))

        if 'execute' in config:
            warn(f"Overriding execute flag in config file {config_file} with command line argument!")
        config['execute']=exc

        if executable:
            if 'executable' in config:
                warn(f"Overriding executable in config file {config_file} with command line argument!")
            config['executable']=executable

        if job_type:
            if 'jobtag' in config:
                warn(f"Overriding jobtag in config file {config_file} with command line argument!")
            config['jobtag']=job_type

        if args.method:
            if 'method' in config:
                warn(f"Overriding method in config file {config_file} with command line argument!")
            config['method']=args.method
    else:
        config_file=_config_file_default
        if not job_type:
            sys.exit(missing_job_type_message(par.prog, epilog))
        kwargs={}
        if any( [ x is not None for x in (method, basis)]):
            kwargs.update( method=dict(
                method_tag=method,
                basis_set=basis
            ))
        if geom:
            is_dummy = geometry_wrapper.is_dummy(geom)
            if not is_dummy and not os.path.isfile(geom):
                warn(f"Geometry path {geom!r} does not point to a file. Check it before running Psi4.")
            if geom.endswith('.xyz') or is_dummy:
                kwargs['geom']=dict(
                    xyz_file=geom,
                    charge=0,
                    multiplicity=1,
                )
            else: 
                print(f"Geometry not recognized either dummy tag or xyz file.")
                sys.exit(1) # e.g. dummy_...

        config=psi4_job.example(execute=exc, executable=executable, jobtag=job_type, **kwargs)

    if args.geom_maxiter is not None:
        if str(config['jobtag']).lower() not in ('optimization', 'opt'):
            par.error("--geom-maxiter requires an optimization job")
        config['job_settings'] = {**(config.get('job_settings') or {}), 'maxiter': args.geom_maxiter}

    if make_example:
        with open(config_file,'w') as wr:
            yaml.safe_dump(config, wr)
    config['execute']=exc

    if edit:
        try:
            os.system(f"nvim {config_file}")
        except Exception as e:
            warn(f"Could not open {config_file} in nvim: {e}")
        config=load_json_or_yaml(config_file)
    
    if (not make_example or gen) or exc: 
        try:
            job=psi4_job(**config)
        except Exception as e:
            raise RuntimeError(f"Config file {config_file} does not translate into valid psi4_job: {e}")

        psi4_run(job)

if __name__=='__main__':
    main()
