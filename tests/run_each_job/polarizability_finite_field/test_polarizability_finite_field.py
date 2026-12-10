import pytest
import yaml


def test_finite_field_cli_writes_job_options(tmp_path, run_psi4_cli):
    run_psi4_cli(
        "polarizability_finite_field", "--geom", "dummy_h2", "--basis", "cc-pvdz",
        "--delta-dip", "0.002", "--delta-qad", "0.0003", "--no-do-moments", "--generate",
    )

    config = yaml.safe_load((tmp_path / "run_psi4_config.yaml").read_text())
    assert config["method"]["basis_set"] == "cc-pvdz"
    assert config["job_settings"]["delta_dip"] == 0.002
    assert config["job_settings"]["delta_qad"] == 0.0003
    assert config["job_settings"]["do_moments"] is False
    assert list(tmp_path.glob("*.psi4inp"))


def test_run_finite_field_with_moments(tmp_path, run_psi4_cli):
    config_path = tmp_path / "finite_field.yaml"
    config_path.write_text(yaml.safe_dump({
        "jobname": "finite_field_h2",
        "geom": {"xyz_file": "dummy_h2", "charge": 0, "multiplicity": 1},
        "method": {"method_tag": "mp2", "basis_set": "sto-3g", "scf_type": "df"},
        "machine_settings": {"num_threads": 1, "memory": "500MB"},
        "job_settings": {"delta_dip": 0.002, "delta_qad": 0.0003, "do_moments": False},
    }))
    run_psi4_cli(
        "polarizability_finite_field", config_path, "--delta-dip", 0.001, "--delta-quad", 0.0001,
        "--do-moments", "--execute",
    )

    storage = yaml.safe_load((tmp_path / "STORAGE_finite_field_h2.yaml").read_text())
    assert storage["settings"]["ff_val_dip"] == 0.001
    assert storage["settings"]["ff_val_qad"] == 0.0001
    assert storage["settings"]["properties"]["did_fd_moms"] is True
    properties = storage["results"]["properties"]
    assert properties["MolPol_FinFie_through_eng"]["z@z"] == pytest.approx(2.910748, abs=1e-4)
    assert storage["about_the_run"]["timings"]["grad"] > 0


def test_hf_checkpoint_uses_standard_label_without_rename_warning(tmp_path, run_psi4_cli):
    run_psi4_cli(
        "polarizability_finite_field", "--geom", "dummy_h2", "--method", "HF",
        "--basis", "sto-3g", "--execute",
    )

    # Check the runtime log and the density header written to the checkpoint.
    [output] = tmp_path.glob("*.psi4out")
    [checkpoint] = tmp_path.glob("*.fchk")
    assert "FCHKWriter: !WARNING! method 'HF'' renamed to label 'HF'." not in output.read_text()
    assert "Total SCF Density" in checkpoint.read_text()
