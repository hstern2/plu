# plu: protein-ligand utilities

Small command-line utilities for working with protein-ligand complexes,
especially PDB files.

## Install

```bash
uv tool install .
```

The package depends on `pdb-tools==2.5.0` and re-exports the usual `pdb_*`
commands from that project so `uv tool install .` links them as top-level tools.
`split-pdb` needs the `obabel` executable on `PATH`. On Ubuntu:

```bash
sudo apt-get install openbabel
```

On macOS:

```bash
brew install open-babel
```

PLIP support for `contacts` is optional. To include it:

```bash
uv tool install '.[contacts]' --reinstall \
  --no-build-isolation-package plip
```

The extra flag is needed because upstream PLIP needs OpenBabel's Python binding
visible while it builds.

## Commands

```bash
split-pdb complex.pdb
```

Writes `complex.protein.pdb`, ligand PDB files, and ligand SDF files using
`obabel`. Ligand residues with alternate locations are written as separate
`_altX` ligand files.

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
