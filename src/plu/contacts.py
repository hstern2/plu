from __future__ import annotations

import ast
import concurrent.futures
import csv
import io
import os
import re
import sys
import tempfile
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, List, Optional, TextIO

import typer

app = typer.Typer(
    add_completion=False,
    context_settings={"help_option_names": ["-h", "--help"]},
    help="Print PLIP-detected protein-ligand contacts as CSV.",
)

DEFAULT_JOBS = os.cpu_count() or 1

COMMON_COLUMNS = [
    "input",
    "binding_site",
    "ligand_hetid",
    "ligand_chain",
    "ligand_resnr",
    "interaction_type",
    "reschain",
    "restype",
    "resnr",
    "reschain_lig",
    "restype_lig",
    "resnr_lig",
    "dist",
]

SHORT_COLUMNS = [
    "input",
    "binding_site",
    "ligand_hetid",
    "ligand_chain",
    "ligand_resnr",
    "reschain",
    "restype",
    "resnr",
    "contact_types",
    "contact_count",
]

DETAILED_EXTRA_COLUMNS = sorted(
    {
        "a",
        "a_orig_idx",
        "acc",
        "acc_angle",
        "acc_orig_idx",
        "acctype",
        "angle",
        "atype",
        "bsatom",
        "bsatom_orig_idx",
        "charge",
        "complexnum",
        "coordination_num",
        "d",
        "d_angle",
        "d_orig_idx",
        "distance_ad",
        "distance_ah",
        "distance_aw",
        "distance_dw",
        "don",
        "don_angle",
        "don_orig_idx",
        "donortype",
        "dtype",
        "geometry",
        "h",
        "ligandring",
        "ligatom",
        "ligatom_orig_idx",
        "location",
        "metal",
        "metal_orig_idx",
        "metal_type",
        "negative",
        "num_partners",
        "offset",
        "positive",
        "proteinring",
        "protcharged",
        "protisdon",
        "protispos",
        "ring",
        "rms",
        "sidechain",
        "target",
        "target_orig_idx",
        "target_type",
        "type",
        "w_angle",
        "water",
        "water_orig_idx",
    }
)
DETAILED_COLUMNS = COMMON_COLUMNS + DETAILED_EXTRA_COLUMNS

INTERACTION_COLLECTIONS = [
    ("hydrophobic", ("hydrophobic_contacts",)),
    ("hydrogen_bond", ("hbonds_pdon", "hbonds_ldon")),
    ("water_bridge", ("water_bridges",)),
    ("salt_bridge", ("saltbridge_lneg", "saltbridge_pneg")),
    ("pi_stacking", ("pistacking",)),
    ("pi_cation", ("pication_laro", "pication_paro")),
    ("halogen_bond", ("halogen_bonds",)),
    ("metal_complex", ("metal_complexes",)),
]

THRESHOLD_OPTIONS = {
    "aromatic_planarity": "angle",
    "hydroph_dist_max": "distance",
    "hbond_dist_max": "distance",
    "hbond_don_angle_min": "angle",
    "pistack_dist_max": "distance",
    "pistack_ang_dev": "other",
    "pistack_offset_max": "distance",
    "pication_dist_max": "distance",
    "saltbridge_dist_max": "distance",
    "halogen_dist_max": "distance",
    "halogen_acc_angle": "angle",
    "halogen_don_angle": "angle",
    "halogen_angle_dev": "other",
    "water_bridge_mindist": "distance",
    "water_bridge_maxdist": "distance",
    "water_bridge_omega_min": "angle",
    "water_bridge_omega_max": "angle",
    "water_bridge_theta_min": "angle",
}


@dataclass(frozen=True)
class ContactOptions:
    rawstring: bool = False
    breakcomposite: bool = False
    altlocation: bool = False
    nofix: bool = False
    nofixfile: bool = False
    nopdbcanmap: bool = False
    dnareceptor: bool = False
    peptides: tuple[str, ...] = ()
    intra: Optional[str] = None
    keepmod: bool = False
    nohydro: bool = False
    model: int = 1
    chains: Any = None
    regions: Any = None
    thresholds: dict[str, float] | None = None
    xml: bool = False
    txt: bool = False
    pics: bool = False
    pymol: bool = False
    plip_out: Path = Path(".")
    plip_name: str = "report"


@dataclass(frozen=True)
class ContactSite:
    input_name: str
    binding_site: str
    site: Any


def normalize_column_name(name: str) -> str:
    return name.strip().lower().replace("-", "_")


def serialize_value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, (str, int, float, bool)):
        return str(value)
    if isinstance(value, Path):
        return str(value)
    if hasattr(value, "coords"):
        return serialize_value(getattr(value, "coords"))
    if isinstance(value, dict):
        return ";".join(f"{serialize_value(k)}:{serialize_value(value[k])}" for k in sorted(value, key=serialize_value))
    if isinstance(value, set):
        return ";".join(sorted(serialize_value(item) for item in value))
    if isinstance(value, (list, tuple)):
        return ";".join(serialize_value(item) for item in value)
    return str(value)


def ligand_value(site: Any, attr: str) -> str:
    ligand = getattr(site, "ligand", None)
    return serialize_value(getattr(ligand, attr, "")) if ligand is not None else ""


def first_attr(obj: Any, names: Iterable[str]) -> Any:
    for name in names:
        if hasattr(obj, name):
            return getattr(obj, name)
    return ""


def interaction_distance(interaction: Any) -> str:
    return serialize_value(
        first_attr(
            interaction,
            (
                "distance",
                "distance_ad",
                "distance_ah",
                "distance_aw",
                "distance_dw",
                "centdist",
            ),
        )
    )


def iter_interactions(site: Any) -> Iterable[tuple[str, Any]]:
    for interaction_type, collections in INTERACTION_COLLECTIONS:
        for collection in collections:
            for interaction in getattr(site, collection, []) or []:
                yield interaction_type, interaction


def simple_public_attrs(obj: Any) -> OrderedDict[str, str]:
    rows: OrderedDict[str, str] = OrderedDict()
    if hasattr(obj, "_asdict"):
        attrs = obj._asdict()
    else:
        attrs = getattr(obj, "__dict__", {})
    for key, value in sorted(attrs.items()):
        if key.startswith("_"):
            continue
        column = normalize_column_name(key)
        if column in {
            "resnr",
            "restype",
            "reschain",
            "resnr_l",
            "restype_l",
            "reschain_l",
            "distance",
        }:
            continue
        if isinstance(value, (str, int, float, bool, Path, type(None), list, tuple, set, dict)) or hasattr(
            value, "coords"
        ):
            rows[column] = serialize_value(value)
    return rows


def interaction_to_row(input_name: str, binding_site: str, site: Any, interaction_type: str, interaction: Any) -> dict[str, str]:
    row = {
        "input": input_name,
        "binding_site": binding_site,
        "ligand_hetid": ligand_value(site, "hetid"),
        "ligand_chain": ligand_value(site, "chain"),
        "ligand_resnr": ligand_value(site, "position"),
        "interaction_type": interaction_type,
        "reschain": serialize_value(getattr(interaction, "reschain", "")),
        "restype": serialize_value(getattr(interaction, "restype", "")),
        "resnr": serialize_value(getattr(interaction, "resnr", "")),
        "reschain_lig": serialize_value(first_attr(interaction, ("reschain_l", "reschain_lig"))),
        "restype_lig": serialize_value(first_attr(interaction, ("restype_l", "restype_lig"))),
        "resnr_lig": serialize_value(first_attr(interaction, ("resnr_l", "resnr_lig"))),
        "dist": interaction_distance(interaction),
    }
    row.update(simple_public_attrs(interaction))
    return row


def detailed_rows(sites: Iterable[ContactSite]) -> list[dict[str, str]]:
    rows = []
    for contact_site in sites:
        for interaction_type, interaction in iter_interactions(contact_site.site):
            rows.append(
                interaction_to_row(
                    contact_site.input_name,
                    contact_site.binding_site,
                    contact_site.site,
                    interaction_type,
                    interaction,
                )
            )
    return rows


def short_rows(sites: Iterable[ContactSite]) -> list[dict[str, str]]:
    grouped: OrderedDict[tuple[str, ...], dict[str, Any]] = OrderedDict()
    for row in detailed_rows(sites):
        key = (
            row["input"],
            row["binding_site"],
            row["ligand_hetid"],
            row["ligand_chain"],
            row["ligand_resnr"],
            row["reschain"],
            row["restype"],
            row["resnr"],
        )
        item = grouped.setdefault(
            key,
            {
                "input": row["input"],
                "binding_site": row["binding_site"],
                "ligand_hetid": row["ligand_hetid"],
                "ligand_chain": row["ligand_chain"],
                "ligand_resnr": row["ligand_resnr"],
                "reschain": row["reschain"],
                "restype": row["restype"],
                "resnr": row["resnr"],
                "contact_types": set(),
                "contact_count": 0,
            },
        )
        item["contact_types"].add(row["interaction_type"])
        item["contact_count"] += 1

    output = []
    for item in grouped.values():
        output.append(
            {
                **{column: serialize_value(item[column]) for column in SHORT_COLUMNS if column not in {"contact_types", "contact_count"}},
                "contact_types": ";".join(sorted(item["contact_types"])),
                "contact_count": str(item["contact_count"]),
            }
        )
    return output


def csv_text(rows: list[dict[str, str]], preferred_columns: list[str]) -> str:
    extra_columns = sorted({column for row in rows for column in row if column not in preferred_columns})
    columns = preferred_columns + extra_columns
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=columns, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def parse_chains(chains: Optional[str]) -> Any:
    if not chains:
        return None
    quoted = re.sub(r"(?<!['\"])([A-Za-z0-9_]+)(?!['\"])", r'"\1"', chains)
    parsed = ast.literal_eval(quoted)
    if not isinstance(parsed, list) or not all(isinstance(group, list) for group in parsed):
        raise typer.BadParameter("--chains must be a list of chain groups, e.g. [['A'], ['B', 'C']]")
    return parsed


def expand_ranges(residue_ranges: str) -> list[int]:
    residues = []
    for part in residue_ranges.split(","):
        part = part.strip()
        if "-" in part:
            start, end = part.split("-", 1)
            residues.extend(range(int(start), int(end) + 1))
        else:
            residues.append(int(part))
    return residues


def parse_regions(regions: Optional[str]) -> Any:
    if not regions:
        return None
    try:
        quoted = re.sub(r"([{,]\s*)([a-zA-Z0-9_]+)\s*:", r'\1"\2":', regions)
        quoted = re.sub(r':\s*([0-9,\s\-]+?)\s*(?=,\s*"[a-zA-Z0-9_]+":|})', r': "\1"', quoted)
        ensure_tuples = re.sub(r"\((\s*{[^{}]*}\s*)\)", r"(\1,)", quoted)
        parsed = ast.literal_eval(ensure_tuples)
        if not isinstance(parsed, list):
            parsed = [parsed]
        if (
            not all(isinstance(lig_rec, tuple) for lig_rec in parsed)
            or any(len(lig_rec) > 2 for lig_rec in parsed)
            or not all(isinstance(region, dict) for lig_rec in parsed for region in lig_rec)
        ):
            raise ValueError
        normalized = [
            tuple({chain: expand_ranges(residues) for chain, residues in region.items()} for region in lig_rec)
            for lig_rec in parsed
        ]
        return [(lig_rec[0], None) if len(lig_rec) == 1 else (lig_rec[0], lig_rec[1]) for lig_rec in normalized]
    except (ValueError, SyntaxError):
        raise typer.BadParameter(
            "--regions must look like '({A: 1-20, 25}, {B: 17-46})' or a list of such tuples"
        ) from None


def plip_reports_enabled(options: ContactOptions) -> bool:
    return options.xml or options.txt or options.pics or options.pymol


def report_prefix(options: ContactOptions, batch: bool) -> str:
    return "report" if batch else options.plip_name


def file_report_outpath(path: Path | str, options: ContactOptions, batch: bool) -> Optional[Path]:
    if not plip_reports_enabled(options):
        return None
    if not batch:
        return options.plip_out
    name = "stdin" if str(path) == "-" else Path(path).stem
    return options.plip_out / name


def pdb_id_report_outpath(pdb_id: str, options: ContactOptions, batch: bool) -> Optional[Path]:
    if not plip_reports_enabled(options):
        return None
    if not batch:
        return options.plip_out
    normalized = pdb_id.upper()
    return options.plip_out / normalized[1:3] / normalized if len(normalized) >= 3 else options.plip_out / normalized


def configure_plip(config: Any, options: ContactOptions, outpath: str) -> None:
    config.MAXTHREADS = 1
    config.XML = options.xml
    config.TXT = options.txt
    config.COMPRESS = False
    config.PICS = options.pics
    config.PYMOL = options.pymol
    config.STDOUT = False
    config.RAWSTRING = options.rawstring
    config.OUTPATH = outpath
    config.BASEPATH = outpath
    config.BREAKCOMPOSITE = options.breakcomposite
    config.ALTLOC = options.altlocation
    config.PEPTIDES = list(options.peptides)
    config.INTRA = options.intra
    config.CHAINS = options.chains
    config.REGIONS = options.regions
    config.NOFIX = options.nofix
    config.NOFIXFILE = options.nofixfile
    config.NOPDBCANMAP = bool(options.nopdbcanmap or options.intra or options.peptides)
    config.KEEPMOD = options.keepmod
    config.DNARECEPTOR = options.dnareceptor
    config.OUTPUTFILENAME = options.plip_name
    config.NOHYDRO = options.nohydro
    config.MODEL = options.model

    for name, value in (options.thresholds or {}).items():
        if value is None:
            continue
        if value <= 0:
            raise typer.BadParameter(f"--{name} must be larger than zero")
        setattr(config, name.upper(), value)
        if THRESHOLD_OPTIONS.get(name) == "distance" and hasattr(config, "BS_DIST") and value > config.BS_DIST + 1:
            config.BS_DIST = value + 1


def import_plip_modules():
    try:
        from plip.basic import config
        from plip.exchange.webservices import fetch_pdb
        from plip.structure.preparation import PDBComplex
    except Exception as exc:  # pragma: no cover - depends on external OpenBabel bindings.
        raise typer.BadParameter(
            "Could not import PLIP/OpenBabel. Install contacts support with: "
            "uv tool install '.[contacts]' --reinstall --no-build-isolation-package plip. "
            f"Original error: {exc}"
        ) from exc
    return config, PDBComplex, fetch_pdb


def write_plip_reports(mol: Any, options: ContactOptions, output_prefix: str) -> None:
    if not plip_reports_enabled(options):
        return

    Path(mol.output_path).mkdir(parents=True, exist_ok=True)

    if options.pymol or options.pics:
        from plip.basic.remote import VisualizerData
        from plip.visualization.visualize import visualize_in_pymol

        complexes = [
            VisualizerData(mol, site)
            for site in sorted(mol.interaction_sets)
            if not len(mol.interaction_sets[site].interacting_res) == 0
        ]
        for complex_data in complexes:
            visualize_in_pymol(complex_data)

    if options.xml or options.txt:
        from plip.exchange.report import StructureReport

        report = StructureReport(mol, outputprefix=output_prefix)
        if options.xml:
            report.write_xml(as_string=False)
        if options.txt:
            report.write_txt(as_string=False)


def analyze_file(
    path: Path | str,
    options: ContactOptions,
    input_name: Optional[str] = None,
    report_outpath: Optional[Path] = None,
    output_prefix: Optional[str] = None,
) -> list[ContactSite]:
    config, PDBComplex, _fetch_pdb = import_plip_modules()
    with tempfile.TemporaryDirectory() as tmpdir:
        outpath = Path(report_outpath) if report_outpath is not None else Path(tmpdir)
        outpath.mkdir(parents=True, exist_ok=True)
        configure_plip(config, options, str(outpath))
        mol = PDBComplex()
        mol.output_path = str(outpath)
        if str(path) == "-":
            pdb_text = sys.stdin.read()
            if options.rawstring:
                pdb_text = bytes(pdb_text, "utf8").decode("unicode_escape")
            stdin_path = Path(tmpdir) / "stdin.pdb"
            stdin_path.write_text(pdb_text)
            source = str(stdin_path)
        else:
            source = str(path)
        mol.load_pdb(source)
        for ligand in mol.ligands:
            mol.characterize_complex(ligand)
        write_plip_reports(mol, options, output_prefix or options.plip_name)
        label = input_name or ("stdin" if str(path) == "-" else str(path))
        return [ContactSite(label, binding_site, site) for binding_site, site in sorted(mol.interaction_sets.items())]


def analyze_pdb_id(
    pdb_id: str,
    options: ContactOptions,
    report_outpath: Optional[Path] = None,
    output_prefix: Optional[str] = None,
) -> list[ContactSite]:
    config, PDBComplex, fetch_pdb = import_plip_modules()
    with tempfile.TemporaryDirectory() as tmpdir:
        outpath = Path(report_outpath) if report_outpath is not None else Path(tmpdir)
        outpath.mkdir(parents=True, exist_ok=True)
        configure_plip(config, options, str(outpath))
        pdb_string, fetched_id = fetch_pdb(pdb_id.lower())
        pdb_path = Path(tmpdir) / f"{fetched_id or pdb_id}.pdb"
        pdb_path.write_text(pdb_string)
        mol = PDBComplex()
        mol.output_path = str(outpath)
        mol.load_pdb(str(pdb_path))
        for ligand in mol.ligands:
            mol.characterize_complex(ligand)
        write_plip_reports(mol, options, output_prefix or options.plip_name)
        label = fetched_id or pdb_id
        return [ContactSite(label, binding_site, site) for binding_site, site in sorted(mol.interaction_sets.items())]


def write_contact_csv(
    files: Iterable[Path | str],
    pdb_ids: Iterable[str],
    options: ContactOptions,
    short: bool,
    stream: TextIO,
    jobs: int = 1,
) -> None:
    files = tuple(files)
    pdb_ids = tuple(pdb_ids)
    batch = len(files) + len(pdb_ids) > 1
    job_specs = [
        ("file", path, file_report_outpath(path, options, batch), report_prefix(options, batch)) for path in files
    ] + [
        ("pdb_id", pdb_id, pdb_id_report_outpath(pdb_id, options, batch), report_prefix(options, batch))
        for pdb_id in pdb_ids
    ]

    columns = SHORT_COLUMNS if short else DETAILED_COLUMNS
    writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    stream.flush()

    def write_rows(rows: list[dict[str, str]]) -> None:
        writer.writerows(rows)
        stream.flush()

    has_stdin = any(kind == "file" and str(value) == "-" for kind, value, _outpath, _prefix in job_specs)
    if jobs <= 1 or len(job_specs) <= 1 or has_stdin:
        for job_spec in job_specs:
            write_rows(run_analysis_job((job_spec, options, short)))
        return

    with concurrent.futures.ProcessPoolExecutor(max_workers=jobs) as executor:
        futures = [executor.submit(run_analysis_job, (job_spec, options, short)) for job_spec in job_specs]
        for future in concurrent.futures.as_completed(futures):
            write_rows(future.result())


def run_analysis_job(job: tuple[tuple[str, Path | str, Optional[Path], str], ContactOptions, bool]) -> list[dict[str, str]]:
    (kind, value, report_outpath, output_prefix), options, short = job
    if kind == "file":
        sites = analyze_file(value, options, report_outpath=report_outpath, output_prefix=output_prefix)
    else:
        sites = analyze_pdb_id(str(value), options, report_outpath=report_outpath, output_prefix=output_prefix)
    return short_rows(sites) if short else detailed_rows(sites)


@app.command()
def contacts(
    files: Optional[List[Path]] = typer.Argument(None, help="Input PDB file(s). Use '-' for stdin."),
    pdb_ids: Optional[List[str]] = typer.Option(None, "-i", "--input", help="PDB ID(s) to fetch and analyze."),
    output: Optional[Path] = typer.Option(None, "-o", "--output", help="Write CSV to this path instead of stdout."),
    short: bool = typer.Option(
        True,
        "--short/--detailed",
        help="Print unique contacting receptor residues, or detailed one-row-per-contact CSV.",
    ),
    jobs: int = typer.Option(
        DEFAULT_JOBS,
        "-j",
        "--jobs",
        min=1,
        help="Number of PLIP analyses to run in parallel. Defaults to os.cpu_count().",
    ),
    xml: bool = typer.Option(False, "-x", "--xml", help="Also write native PLIP XML report files."),
    txt: bool = typer.Option(False, "-t", "--txt", help="Also write native PLIP TXT/RST report files."),
    pics: bool = typer.Option(False, "-p", "--pics", help="Also write native PLIP picture files."),
    pymol: bool = typer.Option(False, "-y", "--pymol", help="Also write native PLIP PyMOL session files."),
    plip_out: Path = typer.Option(Path("."), "--out", "--plip-out", help="Directory for native PLIP output files."),
    plip_name: str = typer.Option(
        "report",
        "--name",
        help="Filename prefix for native PLIP TXT/XML files when analyzing one structure.",
    ),
    rawstring: bool = typer.Option(False, "--rawstring", help="Use Python raw strings for stdin."),
    breakcomposite: bool = typer.Option(
        False,
        "--breakcomposite",
        help="Treat covalently linked ligand fragments as single ligands.",
    ),
    altlocation: bool = typer.Option(False, "--altlocation", help="Consider alternate atom locations."),
    nofix: bool = typer.Option(False, "--nofix", help="Turn off PDB fixing."),
    nofixfile: bool = typer.Option(False, "--nofixfile", help="Turn off writing fixed PDB files."),
    nopdbcanmap: bool = typer.Option(False, "--nopdbcanmap", help="Turn off ligand canonical/PDB atom mapping."),
    dnareceptor: bool = typer.Option(False, "--dnareceptor", help="Treat nucleic acids as receptor."),
    peptides: Optional[List[str]] = typer.Option(
        None,
        "--peptides",
        "--inter",
        help="Define one or more chains as peptide ligands or detect inter-chain contacts.",
    ),
    intra: Optional[str] = typer.Option(None, "--intra", help="Define one chain for intra-chain contacts."),
    keepmod: bool = typer.Option(False, "--keepmod", help="Keep modified residues as ligands."),
    nohydro: bool = typer.Option(False, "--nohydro", help="Do not add polar hydrogens."),
    model: int = typer.Option(1, "--model", help="Model number for multi-model structures."),
    chains: Optional[str] = typer.Option(None, "--chains", help="Specify receptor/ligand chain groups."),
    regions: Optional[str] = typer.Option(None, "--regions", help="Specify receptor/ligand residue regions."),
    aromatic_planarity: Optional[float] = typer.Option(None, "--aromatic_planarity", help="PLIP threshold."),
    hydroph_dist_max: Optional[float] = typer.Option(None, "--hydroph_dist_max", help="PLIP threshold."),
    hbond_dist_max: Optional[float] = typer.Option(None, "--hbond_dist_max", help="PLIP threshold."),
    hbond_don_angle_min: Optional[float] = typer.Option(None, "--hbond_don_angle_min", help="PLIP threshold."),
    pistack_dist_max: Optional[float] = typer.Option(None, "--pistack_dist_max", help="PLIP threshold."),
    pistack_ang_dev: Optional[float] = typer.Option(None, "--pistack_ang_dev", help="PLIP threshold."),
    pistack_offset_max: Optional[float] = typer.Option(None, "--pistack_offset_max", help="PLIP threshold."),
    pication_dist_max: Optional[float] = typer.Option(None, "--pication_dist_max", help="PLIP threshold."),
    saltbridge_dist_max: Optional[float] = typer.Option(None, "--saltbridge_dist_max", help="PLIP threshold."),
    halogen_dist_max: Optional[float] = typer.Option(None, "--halogen_dist_max", help="PLIP threshold."),
    halogen_acc_angle: Optional[float] = typer.Option(None, "--halogen_acc_angle", help="PLIP threshold."),
    halogen_don_angle: Optional[float] = typer.Option(None, "--halogen_don_angle", help="PLIP threshold."),
    halogen_angle_dev: Optional[float] = typer.Option(None, "--halogen_angle_dev", help="PLIP threshold."),
    water_bridge_mindist: Optional[float] = typer.Option(None, "--water_bridge_mindist", help="PLIP threshold."),
    water_bridge_maxdist: Optional[float] = typer.Option(None, "--water_bridge_maxdist", help="PLIP threshold."),
    water_bridge_omega_min: Optional[float] = typer.Option(None, "--water_bridge_omega_min", help="PLIP threshold."),
    water_bridge_omega_max: Optional[float] = typer.Option(None, "--water_bridge_omega_max", help="PLIP threshold."),
    water_bridge_theta_min: Optional[float] = typer.Option(None, "--water_bridge_theta_min", help="PLIP threshold."),
):
    """Analyze protein-ligand contacts with PLIP and print CSV."""
    if not files and not pdb_ids:
        raise typer.BadParameter("Provide at least one PDB file or -i/--input.")
    if files and pdb_ids:
        raise typer.BadParameter("Use either PDB file arguments or -i/--input, not both.")

    thresholds = {
        "aromatic_planarity": aromatic_planarity,
        "hydroph_dist_max": hydroph_dist_max,
        "hbond_dist_max": hbond_dist_max,
        "hbond_don_angle_min": hbond_don_angle_min,
        "pistack_dist_max": pistack_dist_max,
        "pistack_ang_dev": pistack_ang_dev,
        "pistack_offset_max": pistack_offset_max,
        "pication_dist_max": pication_dist_max,
        "saltbridge_dist_max": saltbridge_dist_max,
        "halogen_dist_max": halogen_dist_max,
        "halogen_acc_angle": halogen_acc_angle,
        "halogen_don_angle": halogen_don_angle,
        "halogen_angle_dev": halogen_angle_dev,
        "water_bridge_mindist": water_bridge_mindist,
        "water_bridge_maxdist": water_bridge_maxdist,
        "water_bridge_omega_min": water_bridge_omega_min,
        "water_bridge_omega_max": water_bridge_omega_max,
        "water_bridge_theta_min": water_bridge_theta_min,
    }
    options = ContactOptions(
        rawstring=rawstring,
        breakcomposite=breakcomposite,
        altlocation=altlocation,
        nofix=nofix,
        nofixfile=nofixfile,
        nopdbcanmap=nopdbcanmap,
        dnareceptor=dnareceptor,
        peptides=tuple(peptides or ()),
        intra=intra,
        keepmod=keepmod,
        nohydro=nohydro,
        model=model,
        chains=parse_chains(chains),
        regions=parse_regions(regions),
        thresholds=thresholds,
        xml=xml,
        txt=txt,
        pics=pics,
        pymol=pymol,
        plip_out=plip_out,
        plip_name=plip_name,
    )

    if output is None:
        write_contact_csv(files or (), pdb_ids or (), options, short, sys.stdout, jobs=jobs)
    else:
        with output.open("w", newline="") as stream:
            write_contact_csv(files or (), pdb_ids or (), options, short, stream, jobs=jobs)


def main():
    app()


if __name__ == "__main__":
    main()
