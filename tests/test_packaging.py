"""The built wheel must contain the report templates."""

import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

# Connection failures as pip and uv (the installers used by build) report them
NETWORK_ERRORS = ("NewConnectionError", "NameResolutionError", "ConnectTimeoutError", "ReadTimeoutError",
                  "ProxyError", "Failed to establish a new connection", "name resolution",
                  "Failed to fetch", "error sending request", "dns error")


def _no_network(stderr: str) -> bool:
    """
    True if build failed while installing the build requirements (before it
    asked the backend for anything) and the installer reported a connection
    failure. An unsatisfiable requirement or a broken project is not matched.
    """
    return ("Getting build dependencies" not in stderr
            and any(marker in stderr for marker in NETWORK_ERRORS))


@pytest.mark.slow
def test_wheel_contains_templates(tmp_path):
    # build.__main__, because a build/ directory on sys.path would also import as "build"
    pytest.importorskip("build.__main__", reason="the 'build' package is not installed")

    # Build from a copy: setuptools writes build/ and *.egg-info into the source
    # tree, and files left in an old build/ would end up in the wheel
    source = tmp_path / "source"
    source.mkdir()
    for name in ("pyproject.toml", "setup.py", "MANIFEST.in", "README.md", "LICENSE"):
        shutil.copy(ROOT / name, source)
    shutil.copytree(ROOT / "baitUtils", source / "baitUtils",
                    ignore=shutil.ignore_patterns("__pycache__"))

    dist = tmp_path / "dist"
    build = subprocess.run([sys.executable, "-m", "build", "--wheel", "--outdir", str(dist), str(source)],
                           capture_output=True, text=True, errors="replace")
    if build.returncode != 0:
        if _no_network(build.stderr):
            pytest.skip("the isolated build environment cannot be created: no access to the package index")
        pytest.fail(f"wheel build failed\n{build.stdout}\n{build.stderr}")
    with zipfile.ZipFile(next(dist.glob("*.whl"))) as wheel:
        names = wheel.namelist()
    assert "baitUtils/templates/report.css" in names
    assert "baitUtils/templates/report.js" in names
