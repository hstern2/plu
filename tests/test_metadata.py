import tomllib
from pathlib import Path


def test_pdb_tools_scripts_are_reexported():
    pyproject = tomllib.loads(Path("pyproject.toml").read_text())
    scripts = pyproject["project"]["scripts"]

    assert scripts["contacts"] == "plu.contacts:app"
    assert scripts["pdb-desc"] == "plu.pdb_desc:app"
    assert scripts["split-pdb"] == "plu.split_pdb:app"
    assert scripts["pdb_tofasta"] == "pdbtools.pdb_tofasta:main"
    assert scripts["pdb_fetch"] == "pdbtools.pdb_fetch:main"
    assert scripts["pdb_selchain"] == "pdbtools.pdb_selchain:main"
