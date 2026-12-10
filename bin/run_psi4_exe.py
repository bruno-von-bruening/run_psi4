#!/usr/bin/env python

import argparse
from pathlib import Path
import subprocess
import sys

import yaml

from qcp_global_utils.environment.file_handling import load_json_or_yaml
from run_psi4._version import __commit_id__
from run_psi4.main.main import psi4_run
from run_psi4.types.geom import geometry_model
from run_psi4.types.job import job_tags, psi4_job
from run_psi4.util.import_helper import VERBOSE_LEVEL_NUM, logger, logging, warn


EXAMPLE_CONFIG = Path("run_psi4_config.yaml")
JOB_DESCRIPTIONS = {
    job_tags.SP: "Calculate the energy at a fixed molecular geometry.",
    job_tags.OPT: "Optimize the molecular geometry.",
    job_tags.POLARIZ_LR: "Calculate polarizability using linear response.",
    job_tags.POLARIZ_FF: "Calculate polarizability using finite electric fields.",
}
# Each key below names a field on the Pydantic settings model for that job.
JOB_OPTIONS = {
    job_tags.OPT: {
        "restart": (("--restart",), "Retry saddle-point optimizations along the imaginary modes."),
        "max_restarts": (("--max-restarts",), "Maximum optimization retries per run (default 3)."),
        "maxiter": (("--geom-maxiter", "--maxiter"), "Override the maximum number of geometry optimization steps."),
        "check_hessian": (("--check-hessian",), "Check the Hessian after optimization."),
    },
    job_tags.POLARIZ_FF: {
        "delta_dip": (("--delta-dip",), "Override the dipole perturbation step."),
        "delta_qad": (("--delta-quad", "--delta-qad"), "Override the quadrupole perturbation step."),
        "do_moments": (("--do-moments",), "Use correlated-density moments for finite differences when available."),
    },
}


def add_version_option(parser):
    parser.add_argument("--version-info", "--version_info", "-vinfo", action="version",
                        version=f"run_psi4 {__commit_id__}")


def add_job_options(parser, job_tag):
    job_options = JOB_OPTIONS.get(job_tag)
    if not job_options:
        return

    model = type(psi4_job.get_settings_for_job_type(job_tag))
    group = parser.add_argument_group("job-specific options")
    for name, (flags, help_text) in job_options.items():
        field = model.model_fields.get(name)
        if field is None:
            raise ValueError(f"{name!r} is not a setting for {job_tag.value}")

        if name == "restart":
            group.add_argument(*flags, choices=("none", "auto_restart"), help=help_text)
        elif field.annotation is bool:
            group.add_argument(*flags, dest=name, action=argparse.BooleanOptionalAction, help=help_text)
        else:
            group.add_argument(*flags, dest=name, type=field.annotation, help=help_text)


def make_parser():
    parser = argparse.ArgumentParser(
        description="Generate or run Psi4 input for the selected job type.",
        epilog="Run %(prog)s JOB_TYPE --help for options specific to that job.",
    )
    add_version_option(parser)

    general = argparse.ArgumentParser(add_help=False)
    general.add_argument("config", nargs="?", type=Path,
                         help="YAML or JSON config file. Omit it to create an example config.")
    general.add_argument("--execute", "--exc", "-x", action="store_true", help="Run Psi4.")
    general.add_argument("--executable", type=Path, help="Path to the Psi4 executable.")
    general.add_argument("--method", "-m", help="Override the method tag.")
    general.add_argument("--basis", "-b", help="Override the basis set.")
    general.add_argument("--geom", "-g", help="Override the geometry with an XYZ file or a dummy tag.")
    general.add_argument("--verbose", "-v", action="store_true", help="Show verbose output.")
    general.add_argument("--edit", "-e", action="store_true", help="Open the config file in Neovim.")
    general.add_argument("--generate", "-gen", action="store_true",
                         help="Generate Psi4 input even when creating an example config.")
    add_version_option(general)

    jobs = parser.add_subparsers(dest="job_type", metavar="JOB_TYPE", required=True)
    for name, job_tag in psi4_job.__job_mapper__.items():
        description = JOB_DESCRIPTIONS[job_tag]
        job_parser = jobs.add_parser(name, parents=[general], help=description, description=description)
        job_parser.set_defaults(job_tag=job_tag)
        add_job_options(job_parser, job_tag)
    return parser


def apply_parsopts_to_existing_config(config, args, method_options):
    configured_job = config.get("jobtag")
    job_tag = args.job_tag
    if configured_job is not None and str(configured_job).lower() not in (args.job_type, job_tag.value.lower()):
        warn(f"Using {args.job_type} and resetting the job-specific settings for {configured_job}.")
        config.pop("job_settings", None)
    config["jobtag"] = args.job_type
    config["execute"] = args.execute

    if args.executable is not None:
        if not args.executable.is_file():
            raise ValueError(f"Psi4 executable is not a file: {args.executable}")
        config["executable"] = str(args.executable.resolve())

    if method_options:
        method = {**(config.get("method") or {}), **method_options}
        if args.method is not None:
            method.pop("method", None)
        config["method"] = method

    if args.geom is not None:
        is_dummy = geometry_model.is_dummy(args.geom)
        geometry_path = Path(args.geom)
        if not is_dummy:
            if geometry_path.suffix.lower() != ".xyz":
                raise ValueError(f"Expected an XYZ file or a dummy geometry tag: {args.geom}")
            if not geometry_path.is_file():
                warn(f"Geometry path {args.geom!r} does not point to a file.")
        geometry = {"charge": 0, "multiplicity": 1}
        if isinstance(config.get("geom"), dict):
            geometry.update(config["geom"])
        geometry.pop("input", None)
        geometry.pop("restart_geometry", None)
        geometry["xyz_file"] = args.geom
        config["geom"] = geometry

    job_options = {
        key: value for key in JOB_OPTIONS.get(job_tag, {}) if (value := getattr(args, key)) is not None
    }
    if job_options:
        config["job_settings"] = {**(config.get("job_settings") or {}), **job_options}
    return config


def read_config(path):
    try:
        config = load_json_or_yaml(str(path))
    except Exception as exc:
        raise ValueError(str(exc)) from exc
    if not isinstance(config, dict):
        raise ValueError(f"Config file must contain a mapping: {path}")
    return config


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    # Match uppercase and hyphenated commands to the canonical job names.
    if argv and not argv[0].startswith("-"):
        argv[0] = argv[0].lower().replace("-", "_")

    parser = make_parser()
    args = parser.parse_args(argv)
    logger.setLevel(VERBOSE_LEVEL_NUM if args.verbose else logging.INFO)

    make_example = args.config is None
    config_path = EXAMPLE_CONFIG if make_example else args.config
    method_options = {
        key: value for key, value in {"method_tag": args.method, "basis_set": args.basis}.items()
        if value is not None
    }
    try:
        # Build an example with defaults for the selected method, or load the user's config.
        if make_example:
            example_options = {"method": method_options}
            if args.geom is not None:
                example_options["geom"] = {"xyz_file": args.geom, "charge": 0, "multiplicity": 1}
            config = psi4_job.example(jobtag=args.job_type, **example_options)
        else:
            config = read_config(config_path)

        # Apply CLI overrides before writing the example and reapply them after editing.
        config = apply_parsopts_to_existing_config(config, args, method_options)

        if make_example:
            with config_path.open("w") as stream:
                yaml.safe_dump(config, stream)
        if args.edit:
            subprocess.run(["nvim", str(config_path)], check=True)
            config = apply_parsopts_to_existing_config(read_config(config_path), args, method_options)

        # A standalone example can contain placeholders, so validate it only when generating input.
        if not make_example or args.generate or args.execute:
            job = psi4_job(**config)
        else:
            return
    except (ValueError, TypeError, OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))

    psi4_run(job)


if __name__ == "__main__":
    main()
