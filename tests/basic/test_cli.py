import os
from pathlib import Path
import sys

import pytest
import yaml


@pytest.mark.parametrize(("job_type", "option", "value"), [
    ("single_point", "--geom-maxiter", "12"),
    ("polarizability_linear_response", "--delta-dip", "0.002"),
    ("optimization", "--delta-qad", "0.0003"),
    ("polarizability_finite_field", "--geom-maxiter", "12"),
])
def test_cli_rejects_options_for_other_jobs(run_psi4_cli, job_type, option, value):
    result = run_psi4_cli(job_type, f"{option}={value}", check=False)

    assert result.returncode == 2
    assert f"unrecognized arguments: {option}" in result.stderr


@pytest.mark.parametrize("args", [("--version-info",), ("single_point", "-vinfo")])
def test_cli_reports_version(run_psi4_cli, args):
    result = run_psi4_cli(*args)

    assert result.stdout.startswith("run_psi4 ")


def test_cli_applies_overrides_after_editing(tmp_path, monkeypatch, run_psi4_cli):
    editor = tmp_path / "nvim"
    editor.write_text(
        f"#!{sys.executable}\n"
        "import sys\n"
        "from pathlib import Path\n"
        "import yaml\n"
        "path = Path(sys.argv[1])\n"
        "config = yaml.safe_load(path.read_text())\n"
        "config['jobname'] = 'edited_h2'\n"
        "config['method']['method_tag'] = 'pbe0'\n"
        "path.write_text(yaml.safe_dump(config))\n"
    )
    editor.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}{os.pathsep}{os.environ['PATH']}")
    executable = Path(sys.executable).with_name("psi4")

    run_psi4_cli(
        "SINGLE-POINT", "--geom", "dummy_h2", "--method", "hf", "--executable", executable,
        "--verbose", "--edit", "--generate",
    )

    config = yaml.safe_load((tmp_path / "run_psi4_config.yaml").read_text())
    assert config["executable"] == str(executable.resolve())
    assert config["method"]["method_tag"] == "pbe0"
    assert 'method="HF"' in (tmp_path / "edited_h2.psi4inp").read_text()
