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
contacts -f complex.pdb
contacts -f complex.pdb --short
```

Runs PLIP and prints contacts as CSV. The default output is one row per
interaction; `--short` prints unique contacting receptor residues per ligand.
