from typer.testing import CliRunner

import plu.split_pdb as split_pdb
from plu.contacts import app as contacts_app
from plu.pdb_desc import app as pdb_desc_app
from plu.split_pdb import app as split_pdb_app


runner = CliRunner()


def test_contacts_help():
    result = runner.invoke(contacts_app, ["--help"])
    assert result.exit_code == 0
    assert "--short" in result.stdout
    assert "--file" in result.stdout


def test_pdb_desc_help():
    result = runner.invoke(pdb_desc_app, ["--help"])
    assert result.exit_code == 0
    assert "--all-het" in result.stdout


def test_split_pdb_help():
    result = runner.invoke(split_pdb_app, ["--help"])
    assert result.exit_code == 0
    assert "obabel" in result.stdout


def test_split_pdb_prefers_obabel_next_to_python(tmp_path, monkeypatch):
    python_path = tmp_path / "bin" / "python"
    obabel_path = tmp_path / "bin" / "obabel"
    python_path.parent.mkdir()
    python_path.write_text("")
    obabel_path.write_text("")

    monkeypatch.setattr(split_pdb.sys, "executable", str(python_path))

    assert split_pdb.find_obabel() == str(obabel_path)
