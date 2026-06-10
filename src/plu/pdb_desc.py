from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List

import typer

try:
    from Bio.Data.PDBData import protein_letters_3to1_extended
except ImportError:  # pragma: no cover - Biopython is a project dependency.
    protein_letters_3to1_extended = {}

app = typer.Typer(
    add_completion=False,
    context_settings={"help_option_names": ["-h", "--help"]},
    help="Print a compact description of PDB chains and ligand-like HETATM groups.",
)

SOLVENT_AND_IONS = {
    "HOH",
    "WAT",
    "DOD",
    "H2O",
    "NA",
    "CL",
    "K",
    "MG",
    "CA",
    "ZN",
    "MN",
    "FE",
    "CU",
    "CO",
    "NI",
    "CD",
    "HG",
    "SO4",
    "PO4",
    "NO3",
    "ACT",
    "EDO",
    "GOL",
    "PEG",
}

AA3_TO_1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "MSE": "M",
    **{key.upper(): value for key, value in protein_letters_3to1_extended.items()},
}


@dataclass(frozen=True)
class HetGroup:
    chain: str
    resname: str
    resnr: str
    icode: str
    atom_count: int


@dataclass(frozen=True)
class PdbDescription:
    path: Path
    chains: OrderedDict[str, str]
    het_groups: list[HetGroup]


def residue_label(resnr: str, icode: str) -> str:
    return f"{resnr}{icode}" if icode else resnr


def parse_pdb(path: Path, include_solvent: bool = False) -> PdbDescription:
    chains: OrderedDict[str, list[str]] = OrderedDict()
    seen_residues: set[tuple[str, str, str, str]] = set()
    het_counts: OrderedDict[tuple[str, str, str, str], int] = OrderedDict()

    with path.open() as handle:
        for line in handle:
            record = line[:6].strip()
            if record not in {"ATOM", "HETATM"}:
                continue

            resname = line[17:20].strip().upper()
            chain = line[21].strip() or "_"
            resnr = line[22:26].strip()
            icode = line[26].strip()
            key = (chain, resname, resnr, icode)

            if record == "ATOM":
                if key in seen_residues:
                    continue
                seen_residues.add(key)
                chains.setdefault(chain, []).append(AA3_TO_1.get(resname, "X"))
            elif include_solvent or resname not in SOLVENT_AND_IONS:
                het_counts[key] = het_counts.get(key, 0) + 1

    return PdbDescription(
        path=path,
        chains=OrderedDict((chain, "".join(seq)) for chain, seq in chains.items()),
        het_groups=[
            HetGroup(chain=chain, resname=resname, resnr=resnr, icode=icode, atom_count=atom_count)
            for (chain, resname, resnr, icode), atom_count in het_counts.items()
        ],
    )


def format_description(description: PdbDescription) -> str:
    lines = [str(description.path), "Chains:"]
    if description.chains:
        for chain, sequence in description.chains.items():
            lines.append(f"  {chain}: {sequence} ({len(sequence)} aa)")
    else:
        lines.append("  none")

    lines.append("HETATM groups:")
    if description.het_groups:
        for group in description.het_groups:
            lines.append(
                "  "
                f"{group.chain} {group.resname} {residue_label(group.resnr, group.icode)} "
                f"({group.atom_count} atoms)"
            )
    else:
        lines.append("  none")
    return "\n".join(lines)


def describe_paths(paths: Iterable[Path], include_solvent: bool = False) -> list[PdbDescription]:
    return [parse_pdb(path, include_solvent=include_solvent) for path in paths]


@app.command()
def pdb_desc(
    pdb_files: List[Path] = typer.Argument(
        ..., exists=True, dir_okay=False, readable=True, help="One or more PDB files to summarize."
    ),
    all_het: bool = typer.Option(False, "--all-het", help="Include solvent and common ion HETATM groups."),
):
    """Print chain sequences and ligand-like HETATM groups."""
    descriptions = describe_paths(pdb_files, include_solvent=all_het)
    typer.echo("\n\n".join(format_description(description) for description in descriptions))


def main():
    app()


if __name__ == "__main__":
    main()
