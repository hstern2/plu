from pathlib import Path
import shutil
import subprocess
import sys
from typing import List

from Bio.PDB import PDBIO, PDBParser, Select
import typer

from plu import __version__

app = typer.Typer(
    add_completion=False,
    context_settings={"help_option_names": ["-h", "--help"]},
    help=(
        "Separate protein and ligand atoms from PDB files, then convert "
        f"ligands to SDF using obabel.\n\nVersion: {__version__}"
    ),
)


class ProteinSelect(Select):
    """Select standard ATOM residues."""

    def accept_residue(self, residue) -> bool:
        return residue.id[0].strip() == ""


def find_obabel() -> str:
    local_obabel = Path(sys.executable).with_name("obabel")
    if local_obabel.exists():
        return str(local_obabel)
    local_obabel_exe = Path(sys.executable).with_name("obabel.exe")
    if local_obabel_exe.exists():
        return str(local_obabel_exe)
    return shutil.which("obabel") or "obabel"


@app.command()
def split_pdb(
    pdb_files: List[Path] = typer.Argument(
        ..., exists=True, dir_okay=False, readable=True, help="One or more PDB files to process."
    ),
):
    """
    Write protein-only PDB files and ligand PDB/SDF files using obabel.
    """
    parser = PDBParser(QUIET=True)
    pdbio = PDBIO()
    obabel = find_obabel()
    skip_resnames = {"HOH", "WAT", "NA", "CL", "MG", "K", "SO4", "PO4"}

    for pdb_path in pdb_files:
        structure_id = pdb_path.stem
        typer.echo(f"Processing: {pdb_path}")

        with pdb_path.open() as original_file:
            seqres_lines = [line for line in original_file if line.startswith("SEQRES")]

        structure = parser.get_structure(structure_id, str(pdb_path))

        protein_output = pdb_path.with_suffix(".protein.pdb")
        pdbio.set_structure(structure)
        pdbio.save(str(protein_output), select=ProteinSelect())
        typer.echo(f"Wrote protein atoms (ATOM) to: {protein_output}")

        if seqres_lines:
            protein_data = protein_output.read_text()
            with protein_output.open("w") as f_out:
                f_out.writelines(seqres_lines)
                f_out.write(protein_data)
            typer.echo(f"Added {len(seqres_lines)} SEQRES line(s) to: {protein_output}")

        ligand_residues = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    hetfield = residue.id[0].strip()
                    resname = residue.resname.strip()
                    if hetfield.startswith("H_") and resname not in skip_resnames:
                        ligand_residues.append((chain.id, residue.id))

        unique_ligands = sorted(set(ligand_residues), key=lambda item: (item[0], item[1]))

        if not unique_ligands:
            typer.echo(f"No ligands found in {pdb_path}")
            continue

        ligand_counter = 0
        for chain_id, resid in unique_ligands:
            ligand_counter += 1
            ligand_id = f"{resid[0][2:]}_{chain_id}"
            ligand_pdb_path = pdb_path.with_name(f"{structure_id}_{ligand_id}.pdb")

            class SingleLigandSelect(Select):
                def accept_residue(self, residue_check):
                    ch = residue_check.get_full_id()[2]
                    rid = residue_check.get_id()
                    return (ch, rid) == (chain_id, resid)

            pdbio.set_structure(structure)
            pdbio.save(str(ligand_pdb_path), select=SingleLigandSelect())
            typer.echo(f" -> Wrote ligand to PDB: {ligand_pdb_path}")

            ligand_sdf_path = ligand_pdb_path.with_suffix(".sdf")
            try:
                subprocess.run(
                    [obabel, "-ipdb", str(ligand_pdb_path), "-osdf", "-O", str(ligand_sdf_path)],
                    check=True,
                )
                typer.echo(f" -> Created ligand SDF: {ligand_sdf_path}")
            except (FileNotFoundError, subprocess.CalledProcessError) as exc:
                typer.echo(f"Error running obabel on {ligand_pdb_path}: {exc}")

        typer.echo(f"Extracted {ligand_counter} ligand(s) from {pdb_path}")


def main():
    app()


if __name__ == "__main__":
    main()
