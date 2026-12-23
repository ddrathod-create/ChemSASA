"""Tests for UniqueResidues."""
from pathlib import Path

import freesasa
import MDAnalysis as mda
import pytest

from chemsasa.UniqueResidues import UniqueResidues

UBQ = str(Path(__file__).resolve().parents[1] / "data" / "1UBQ.pdb")


EXPECTED = {"aliphatic_C": 6, "amide_N": 2, "carbonyl_O": 2, "hydroxyl_O": 1}


@pytest.fixture
def small_pdb(tmp_path):
    atoms = [("ATOM", name, "ALA", 1) for name in ("N", "CA", "C", "O", "CB")]
    atoms += [("ATOM", name, "SER", 2)
              for name in ("N", "CA", "C", "O", "CB", "OG")]
    atoms += [("HETATM", "O", "HOH", 3)]
    lines = [
        f"{record:<6s}{i:5d} {name:^4s} {resname} A{resid:4d}    "
        f"{3.0 * i:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           "
        f"{name[0]}\n"
        for i, (record, name, resname, resid) in enumerate(atoms, start=1)
    ]
    path = tmp_path / "small.pdb"
    path.write_text("".join(lines) + "END\n")
    return str(path)


def as_dict(result):
    return {str(g): int(n) for g, n in result["counts"]}


def test_backbone_in_every_residue():
    for groups in UniqueResidues().residues.values():
        assert groups["N"] == "amide_N"
        assert groups["O"] == "carbonyl_O"


def test_count_from_universe(small_pdb):
    result = UniqueResidues().count_func_grp_from_universe(mda.Universe(small_pdb))
    assert as_dict(result) == EXPECTED
    assert result["total"] == 11


def test_count_from_structure(small_pdb):
    structure = freesasa.Structure(small_pdb)
    result = UniqueResidues().count_func_grp_from_structure(structure)
    assert as_dict(result) == EXPECTED
    assert result["total"] == 11


def test_ubiquitin_total():
    result = UniqueResidues().count_func_grp_from_universe(mda.Universe(UBQ))
    assert result["total"] == 602
