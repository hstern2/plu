# plu: protein-ligand utilities

Small command-line utilities for working with protein-ligand complexes,
especially PDB files.

## Install

```bash
uv tool install .
```

The package depends on `pdb-tools==2.5.0` and re-exports the usual `pdb_*`
commands from that project so `uv tool install .` links them as top-level tools.

## Commands

```bash
split-pdb complex.pdb
```

Writes `complex.protein.pdb`, ligand PDB files, and ligand SDF files using
`obabel`.

```bash
pdb-desc complex.pdb
```

Prints a compact summary of protein chains as one-letter amino acid sequences
and non-solvent HETATM groups.

```bash
contacts complex.pdb
contacts complex.pdb --detailed
contacts *.pdb --xml --txt --out plip-reports
```

Runs PLIP and prints contacts as CSV. The default output is one row per
unique contacting receptor residue per ligand; `--detailed` prints one row per
interaction. PDB files are analyzed in parallel by default using `os.cpu_count()`
workers; use `--jobs` to change this. Native PLIP XML, TXT/RST, picture, and
PyMOL outputs can be enabled with `--xml`, `--txt`, `--pics`, and `--pymol`.
