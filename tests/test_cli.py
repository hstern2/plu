from typer.testing import CliRunner

import plu.contacts as contacts
import plu.split_pdb as split_pdb
from plu.pdb_desc import app as pdb_desc_app
from plu.split_pdb import app as split_pdb_app


runner = CliRunner()
contacts_app = contacts.app


def test_contacts_help():
    result = runner.invoke(contacts_app, ["--help"])
    assert result.exit_code == 0
    assert "--short" in result.stdout
    assert "--detailed" in result.stdout
    assert "--jobs" in result.stdout
    assert "--xml" in result.stdout
    assert "--txt" in result.stdout
    assert "--pics" in result.stdout
    assert "--pymol" in result.stdout
    assert "FILES" in result.stdout
    assert "--file" not in result.stdout


def test_contacts_accepts_positional_pdb_files(tmp_path, monkeypatch):
    pdb_paths = [tmp_path / "a.pdb", tmp_path / "b.pdb"]
    seen_paths = []

    def fake_analyze_file(path, options, **kwargs):
        seen_paths.append(path)
        return []

    monkeypatch.setattr(contacts, "analyze_file", fake_analyze_file)

    result = runner.invoke(contacts_app, [str(pdb_paths[0]), str(pdb_paths[1]), "--jobs", "1"])

    assert result.exit_code == 0
    assert seen_paths == pdb_paths
    assert "contact_types" in result.stdout
    assert "interaction_type" not in result.stdout


def test_contacts_detailed_csv_is_opt_in(tmp_path, monkeypatch):
    pdb_path = tmp_path / "a.pdb"

    def fake_analyze_file(path, options, **kwargs):
        return []

    monkeypatch.setattr(contacts, "analyze_file", fake_analyze_file)

    result = runner.invoke(contacts_app, [str(pdb_path), "--detailed", "--jobs", "1"])

    assert result.exit_code == 0
    assert "interaction_type" in result.stdout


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
