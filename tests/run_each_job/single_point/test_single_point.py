from pathlib import Path

import pytest
import yaml


@pytest.mark.parametrize("config_name", ["config_pbe0_df.yaml", "config_MP2_df.yaml"])
def test_run_single_point(config_name, run_psi4_cli, tmp_path):
    run_psi4_cli("single_point", Path(__file__).with_name(config_name), "--execute")

    [storage_path] = tmp_path.glob("STORAGE_*.yaml")
    storage = yaml.safe_load(storage_path.read_text())
    assert storage["about_the_run"]["exit_code"] == 0
    results = storage["results"]
    assert results["energy"] < 0
    assert len(results["gradient"]) == 2


def test_conventional_mp2_single_point_rejects_gradient(run_psi4_cli):
    config_path = Path(__file__).with_name("config_MP2_conv.yaml")
    result = run_psi4_cli("single_point", config_path, "--execute", check=False)

    assert result.returncode != 0
    assert "Cannot do gradient" in result.stdout + result.stderr
