from pathlib import Path
import subprocess
import sys

import pytest


@pytest.fixture
def run_psi4_cli(tmp_path, monkeypatch):
    script = Path(__file__).resolve().parents[1] / "bin" / "run_psi4_exe.py"
    monkeypatch.setenv("PSI_SCRATCH", str(tmp_path))

    def run(*args, check=True):
        result = subprocess.run(
            [sys.executable, str(script), *map(str, args)],
            cwd=tmp_path,
            capture_output=True,
            text=True,
        )
        if check:
            assert result.returncode == 0, result.stdout + result.stderr
        return result

    return run
