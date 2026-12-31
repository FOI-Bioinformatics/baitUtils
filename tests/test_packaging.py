"""The built wheel must contain the report templates."""

import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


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
    subprocess.run([sys.executable, "-m", "build", "--wheel", "--outdir", str(dist), str(source)],
                   check=True)
    with zipfile.ZipFile(next(dist.glob("*.whl"))) as wheel:
        names = wheel.namelist()
    assert "baitUtils/templates/report.css" in names
    assert "baitUtils/templates/report.js" in names
