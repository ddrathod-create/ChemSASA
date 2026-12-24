"""Tests for the SASA class."""
from pathlib import Path
import json

import MDAnalysis as mda
import numpy as np
import pytest

from chemsasa.SASA import SASA
from chemsasa.UniqueResidues import UniqueResidues
from chemsasa.res_func_grp import BACKBONE, SIDECHAINS

DATA = Path(__file__).resolve().parent / "data"
CONFIG = str(DATA / "freesasa_richards1977.config")
UBQ = str(DATA / "1UBQ.pdb")
PROBE = 1.4
UBQ_TOTAL = 4815.1103330772685


def make_sasa(topology, tmp_path, **kwargs):
    return SASA(str(topology), unique_residues=UniqueResidues(),
                classifier_path=CONFIG, output_dir=tmp_path / "out", **kwargs)


def write_pdb(path, positions):
    """One ALA CB atom per x coordinate, each in its own residue."""
    lines = [
        f"ATOM  {i:5d}  CB  ALA A{i:4d}    "
        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C\n"
        for i, x in enumerate(positions, start=1)
    ]
    path.write_text("".join(lines) + "END\n")
    return path


@pytest.fixture
def ubq(tmp_path):
    return make_sasa(UBQ, tmp_path)


@pytest.fixture
def two_frames(tmp_path):
    """Protein PDB plus a TRR: original frame, then expanded by 5%."""
    protein = mda.Universe(UBQ).select_atoms("protein and not name H*")
    pdb, trr = tmp_path / "protein.pdb", tmp_path / "protein.trr"
    protein.write(str(pdb))
    start = protein.positions.copy()
    center = start.mean(axis=0)
    with mda.Writer(str(trr), protein.n_atoms) as writer:
        for scale in (1.0, 1.05):
            protein.positions = center + scale * (start - center)
            writer.write(protein)
    return pdb, trr


# ---------- answers worked out by hand ----------

def test_single_atom(tmp_path):
    sasa = make_sasa(write_pdb(tmp_path / "one.pdb", [0.0]), tmp_path)
    total = sasa.run_trajectory()[0]
    expected = 4 * np.pi * (sasa.radii[0] + PROBE) ** 2
    assert total[0] == pytest.approx(expected, rel=1e-3)


def test_two_overlapping_atoms(tmp_path):
    d = 3.0
    sasa = make_sasa(write_pdb(tmp_path / "two.pdb", [0.0, d]), tmp_path)
    total = sasa.run_trajectory()[0]
    R = sasa.radii[0] + PROBE
    expected = 4 * np.pi * R**2 + 2 * np.pi * R * d
    assert total[0] == pytest.approx(expected, rel=1e-2)


# ---------- ubiquitin ----------

def test_selection(ubq):
    assert len(ubq.atomgroup) == 602
    assert len(ubq.atomgroup.residues) == 76
    assert len(ubq.radii) == 602


def test_every_atom_has_a_group(ubq):
    unmapped = [
        (a.resname, a.resid, a.name) for a in ubq.atomgroup
        if a.name not in ubq.unique_residues.residues.get(a.resname, {})
    ]
    assert unmapped == []


def test_reference_total(ubq):
    total = ubq.run_trajectory()[0]
    assert total[0] == pytest.approx(UBQ_TOTAL, rel=1e-3)


def test_reference_functional_groups(ubq):
    text = (DATA / "func_grp_area_1UBQ.txt").read_text(encoding="utf-8")
    ref = dict(line.split() for line in text.splitlines()
               if line and not line.startswith("#"))
    groups = ubq.run_trajectory()[2][0]
    for name, area in zip(ubq.func_grp_labels, groups):
        assert area == pytest.approx(float(ref[name]), rel=1e-3, abs=0.1)


def test_breakdowns_sum_to_total(ubq):
    total, residue, groups, atom = ubq.run_trajectory()
    assert np.all(atom >= 0)
    for part in (residue, groups, atom):
        np.testing.assert_allclose(part.sum(axis=1), total)


@pytest.mark.parametrize("select", [
    "protein and not name H*",
    "protein and resid 1-10 and not name H*",
])
def test_structure_path_respects_selection(tmp_path, select):
    sasa = make_sasa(UBQ, tmp_path, select=select)
    structure, _ = sasa.calculate_sasa_structure()
    assert structure.nAtoms() == len(sasa.atomgroup)


# ---------- trajectories and output files ----------

def test_trajectory(two_frames, tmp_path):
    pdb, trr = two_frames
    sasa = make_sasa(pdb, tmp_path, trajectory=str(trr))
    total, residue, groups, atom = sasa.run_trajectory()
    assert total.shape == (2,)
    assert residue.shape == (2, 76)
    assert groups.shape == (2, len(sasa.func_grp_labels))
    assert atom.shape == (2, 602)
    assert total[0] == pytest.approx(UBQ_TOTAL, rel=1e-3)
    assert total[1] > total[0]


def test_structure_output_files(tmp_path, ubq):
    paths = ubq.write_output_files()
    assert all(p.is_file() for p in paths.values())
    last = paths["total"].read_text(encoding="utf-8").split()[-1]
    assert float(last) == pytest.approx(UBQ_TOTAL, rel=1e-3)


def test_trajectory_output_files(two_frames, tmp_path):
    pdb, trr = two_frames
    paths = make_sasa(pdb, tmp_path, trajectory=str(trr)).write_output_files()
    text = paths["total"].read_text(encoding="utf-8")
    rows = [line.split() for line in text.splitlines()
            if line and not line.startswith("#")]
    assert [int(r[0]) for r in rows] == [0, 1]


# ---------- setup helpers ----------

def test_default_radii(tmp_path):
    sasa = SASA(UBQ, output_dir=tmp_path)
    total = sasa.run_trajectory()[0]
    assert total[0] == pytest.approx(UBQ_TOTAL, rel=1e-3)

def test_setup_labels(ubq):
    expected = set(BACKBONE.values())
    for sidechain in SIDECHAINS.values():
        expected.update(sidechain.values())
    assert ubq.func_grp_labels == sorted(expected)
    assert len(ubq.residue_labels) == 76
    assert len(ubq.atom_labels) == 602


def test_unknown_atom_gets_default_radius(tmp_path, capsys):
    pdb = write_pdb(tmp_path / "odd.pdb", [0.0])
    pdb.write_text(pdb.read_text().replace(" CB ", " XX "))
    sasa = make_sasa(pdb, tmp_path)
    assert sasa.radii[0] == pytest.approx(1.4)
    assert "no classifier match" in capsys.readouterr().out


# ---------- structure (PDB) functions ----------

def test_run_structure(ubq):
    total, residues, groups, atoms = ubq.run_structure()
    assert len(atoms) == 602
    assert len(residues) == 76
    assert len(groups) == len(ubq.func_grp_labels)
    assert total == pytest.approx(UBQ_TOTAL, rel=1e-3)
    for part in (atoms, residues, groups):
        assert part["area"].sum() == pytest.approx(total)


def test_total_struct_area(ubq):
    _, result = ubq.calculate_sasa_structure()
    assert ubq.total_struct_area(result) == result.totalArea()


# ---------- coordinate (single-frame) functions ----------

def test_coordinate_functions(ubq):
    result = ubq.calculate_sasa_coords()
    total = result.totalArea()
    atoms = ubq.atom_areas_coords(result)
    residues = ubq.residue_areas_coords(result)
    groups = ubq.func_grp_coords(result)

    assert total == pytest.approx(UBQ_TOTAL, rel=1e-3)
    assert list(atoms["atom_name"]) == list(ubq.atomgroup.names)
    assert len(residues) == 76
    for part in (atoms, residues, groups):
        assert part["area"].sum() == pytest.approx(total)


# ---------- printing and file helpers ----------

def test_sanity_checks_structure(ubq, capsys):
    ubq.print_sanity_checks()
    out = capsys.readouterr().out
    assert "atomgroup atom count: 602" in out
    assert "freesasa Structure atom count: 602" in out
    assert "unmapped" not in out


def test_sanity_checks_trajectory(two_frames, tmp_path, capsys):
    pdb, trr = two_frames
    make_sasa(pdb, tmp_path, trajectory=str(trr)).print_sanity_checks()
    out = capsys.readouterr().out
    assert "structure-based checks skipped" in out
    assert "number of frames: 2" in out


def test_header(ubq):
    header = ubq._header("Total Area")
    assert "# This file: Total Area" in header
    assert "# Atom count: 602" in header
    assert all(line.startswith("#") for line in header.splitlines())


def test_default_output_dir(two_frames):
    pdb, _ = two_frames
    sasa = SASA(str(pdb), unique_residues=UniqueResidues(),
                classifier_path=CONFIG)
    paths = sasa._output_paths()
    assert paths["total"] == pdb.parent / "sasa" / "total_area_protein.txt"
    assert paths["total"].parent.is_dir()


# ---------- functional-group definitions ----------

def test_mapping_matches_json():
    data = json.loads((DATA / "res-func-grp.json").read_text(encoding="utf-8"))
    assert data["backbone"] == BACKBONE
    assert data["sidechains"] == SIDECHAINS


# ---------- defaults ----------

def test_without_unique_residues(tmp_path):
    sasa = SASA(UBQ, classifier_path=CONFIG, output_dir=tmp_path)
    groups = sasa.run_trajectory()[2]
    assert groups.sum() > 0
