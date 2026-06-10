from pathlib import Path

from plu.pdb_desc import format_description, parse_pdb


PDB_TEXT = """\
ATOM      1  N   MET A   1      11.104  13.207   2.100  1.00 20.00           N
ATOM      2  CA  MET A   1      12.560  13.207   2.100  1.00 20.00           C
ATOM      3  N   GLY A   2      13.104  14.207   2.100  1.00 20.00           N
ATOM      4  CA  GLY A   2      14.560  14.207   2.100  1.00 20.00           C
ATOM      5  N   SER B  10      15.104  15.207   2.100  1.00 20.00           N
ATOM      6  CA  SER B  10      16.560  15.207   2.100  1.00 20.00           C
HETATM    7  C1  LIG A 401      17.000  16.000   2.100  1.00 20.00           C
HETATM    8  O1  LIG A 401      17.500  16.000   2.100  1.00 20.00           O
HETATM    9  O   HOH A 501      18.000  16.000   2.100  1.00 20.00           O
END
"""


def test_parse_pdb_reports_chains_and_non_solvent_hets(tmp_path: Path):
    pdb_path = tmp_path / "sample.pdb"
    pdb_path.write_text(PDB_TEXT)

    description = parse_pdb(pdb_path)

    assert description.chains["A"] == "MG"
    assert description.chains["B"] == "S"
    assert len(description.het_groups) == 1
    assert description.het_groups[0].resname == "LIG"
    assert description.het_groups[0].atom_count == 2


def test_parse_pdb_can_include_solvent(tmp_path: Path):
    pdb_path = tmp_path / "sample.pdb"
    pdb_path.write_text(PDB_TEXT)

    description = parse_pdb(pdb_path, include_solvent=True)

    assert [group.resname for group in description.het_groups] == ["LIG", "HOH"]


def test_format_description_is_readable(tmp_path: Path):
    pdb_path = tmp_path / "sample.pdb"
    pdb_path.write_text(PDB_TEXT)

    output = format_description(parse_pdb(pdb_path))

    assert str(pdb_path) in output
    assert "A: MG (2 aa)" in output
    assert "B: S (1 aa)" in output
    assert "A LIG 401 (2 atoms)" in output
