import io
from collections import namedtuple
from pathlib import Path
from types import SimpleNamespace

import plu.contacts as contacts
from plu.contacts import ContactOptions, ContactSite, csv_text, detailed_rows, serialize_value, short_rows, write_contact_csv


def make_site(input_name="complex.pdb"):
    ligand = SimpleNamespace(hetid="LIG", chain="A", position=401)
    site = SimpleNamespace(
        ligand=ligand,
        hydrophobic_contacts=[
            SimpleNamespace(
                reschain="A",
                restype="VAL",
                resnr=25,
                reschain_l="A",
                restype_l="LIG",
                resnr_l=401,
                distance=3.7,
                ligatom_orig_idx=1001,
                bsatom_orig_idx=77,
            )
        ],
        hbonds_pdon=[
            SimpleNamespace(
                reschain="A",
                restype="ASP",
                resnr=30,
                reschain_l="A",
                restype_l="LIG",
                resnr_l=401,
                distance_ad=2.8,
                angle=151.2,
                protisdon=True,
            )
        ],
        hbonds_ldon=[
            SimpleNamespace(
                reschain="A",
                restype="ASP",
                resnr=30,
                reschain_l="A",
                restype_l="LIG",
                resnr_l=401,
                distance_ad=3.1,
                angle=144.0,
                protisdon=False,
            )
        ],
        water_bridges=[],
        saltbridge_lneg=[],
        saltbridge_pneg=[],
        pistacking=[],
        pication_laro=[],
        pication_paro=[],
        halogen_bonds=[],
        metal_complexes=[],
    )
    return ContactSite(input_name, "LIG:A:401", site)


def test_detailed_rows_include_common_and_extra_fields():
    rows = detailed_rows([make_site()])

    assert len(rows) == 3
    assert rows[0]["interaction_type"] == "hydrophobic"
    assert rows[0]["ligand_hetid"] == "LIG"
    assert rows[0]["reschain"] == "A"
    assert rows[0]["restype"] == "VAL"
    assert rows[0]["dist"] == "3.7"
    assert rows[0]["ligatom_orig_idx"] == "1001"
    assert rows[1]["interaction_type"] == "hydrogen_bond"
    assert rows[1]["dist"] == "2.8"


def test_short_rows_group_unique_contacting_residues():
    rows = short_rows([make_site()])

    assert rows == [
        {
            "input": "complex.pdb",
            "binding_site": "LIG:A:401",
            "ligand_hetid": "LIG",
            "ligand_chain": "A",
            "ligand_resnr": "401",
            "reschain": "A",
            "restype": "VAL",
            "resnr": "25",
            "contact_types": "hydrophobic",
            "contact_count": "1",
        },
        {
            "input": "complex.pdb",
            "binding_site": "LIG:A:401",
            "ligand_hetid": "LIG",
            "ligand_chain": "A",
            "ligand_resnr": "401",
            "reschain": "A",
            "restype": "ASP",
            "resnr": "30",
            "contact_types": "hydrogen_bond",
            "contact_count": "2",
        },
    ]


def test_csv_text_writes_header_for_empty_results():
    assert csv_text([], ["input", "binding_site"]) == "input,binding_site\n"


def test_contact_csv_streams_after_each_file(monkeypatch):
    pdb_paths = [Path("a.pdb"), Path("b.pdb")]
    stream = io.StringIO()
    seen_paths = []

    def fake_analyze_file(path, options, **kwargs):
        if seen_paths:
            assert "a.pdb" in stream.getvalue()
            assert "b.pdb" not in stream.getvalue()
        seen_paths.append(path)
        return [make_site(str(path))]

    monkeypatch.setattr(contacts, "analyze_file", fake_analyze_file)

    write_contact_csv(pdb_paths, (), ContactOptions(), False, stream)

    output = stream.getvalue()
    assert seen_paths == pdb_paths
    assert output.count("\n") == 7
    assert "a.pdb" in output
    assert "b.pdb" in output


def test_namedtuple_interactions_include_type_specific_fields():
    Hydrophobic = namedtuple(
        "Hydrophobic",
        "reschain restype resnr reschain_l restype_l resnr_l distance ligatom_orig_idx bsatom_orig_idx",
    )
    site = SimpleNamespace(
        ligand=SimpleNamespace(hetid="LIG", chain="A", position=401),
        hydrophobic_contacts=[Hydrophobic("A", "VAL", 25, "A", "LIG", 401, 3.7, 1001, 77)],
        hbonds_pdon=[],
        hbonds_ldon=[],
        water_bridges=[],
        saltbridge_lneg=[],
        saltbridge_pneg=[],
        pistacking=[],
        pication_laro=[],
        pication_paro=[],
        halogen_bonds=[],
        metal_complexes=[],
    )

    rows = detailed_rows([ContactSite("complex.pdb", "LIG:A:401", site)])

    assert rows[0]["ligatom_orig_idx"] == "1001"
    assert rows[0]["bsatom_orig_idx"] == "77"


def test_serialize_value_is_deterministic_for_unordered_values():
    assert serialize_value({"b": 2, "a": 1}) == "a:1;b:2"
    assert serialize_value({"salt", "hydrophobic"}) == "hydrophobic;salt"
