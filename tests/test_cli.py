from pathlib import Path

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


def test_split_pdb_falls_back_to_path_obabel(tmp_path, monkeypatch):
    python_path = tmp_path / "bin" / "python"
    python_path.parent.mkdir()
    python_path.write_text("")

    monkeypatch.setattr(split_pdb.sys, "executable", str(python_path))
    monkeypatch.setattr(split_pdb.shutil, "which", lambda name: "/usr/bin/obabel" if name == "obabel" else None)

    assert split_pdb.find_obabel() == "/usr/bin/obabel"


def pdb_line(record, serial, name, altloc, resname, chain, resseq, x, y, z, element):
    return (
        f"{record:<6}{serial:>5} {name:^4}{altloc:1}{resname:>3} {chain:1}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.0:>6.2f}{20.0:>6.2f}          {element:>2}\n"
    )


def test_split_pdb_writes_one_ligand_file_per_altloc(tmp_path, monkeypatch):
    pdb_path = tmp_path / "sample.pdb"
    pdb_path.write_text(
        "".join(
            [
                pdb_line("ATOM", 1, "CA", " ", "GLY", "A", 1, 0.0, 0.0, 0.0, "C"),
                pdb_line("HETATM", 2, "C1", "A", "LIG", "A", 401, 1.0, 0.0, 0.0, "C"),
                pdb_line("HETATM", 3, "C1", "B", "LIG", "A", 401, 2.0, 0.0, 0.0, "C"),
                pdb_line("HETATM", 4, "O1", " ", "LIG", "A", 401, 1.5, 1.0, 0.0, "O"),
                "END\n",
            ]
        )
    )
    obabel_calls = []

    def fake_run(args, check):
        obabel_calls.append(args)
        output_path = Path(args[-1])
        output_path.write_text("stub sdf\n")

    monkeypatch.setattr(split_pdb.subprocess, "run", fake_run)

    result = runner.invoke(split_pdb_app, [str(pdb_path)])

    assert result.exit_code == 0
    assert "altloc A" in result.stdout
    assert "altloc B" in result.stdout
    assert not (tmp_path / "sample_LIG_A.pdb").exists()
    assert (tmp_path / "sample_LIG_A_altA.sdf").exists()
    assert (tmp_path / "sample_LIG_A_altB.sdf").exists()
    assert len(obabel_calls) == 2

    alt_a = (tmp_path / "sample_LIG_A_altA.pdb").read_text()
    alt_b = (tmp_path / "sample_LIG_A_altB.pdb").read_text()
    assert " C1 ALIG" in alt_a
    assert " C1 BLIG" not in alt_a
    assert " O1  LIG" in alt_a
    assert " C1 BLIG" in alt_b
    assert " C1 ALIG" not in alt_b
    assert " O1  LIG" in alt_b
