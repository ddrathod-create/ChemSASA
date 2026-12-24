"""Tests on a real trajectory from MDAnalysisTests."""
import numpy as np
import pytest
from MDAnalysisTests.datafiles import PSF, DCD

from chemsasa.SASA import SASA
from chemsasa.tests.test_sasa import CONFIG


@pytest.fixture(scope="module")
def adk():
    sasa = SASA(PSF, trajectory=DCD, classifier_path=CONFIG)
    sasa.run_trajectory()
    return sasa


def test_shapes(adk):
    n_atoms = len(adk.atomgroup)
    assert adk.total_area.shape == (98,)
    assert adk.residue_area.shape == (98, 214)
    assert adk.atom_area.shape == (98, n_atoms)


def test_sums(adk):
    for part in (adk.residue_area, adk.atom_area):
        np.testing.assert_allclose(part.sum(axis=1), adk.total_area)
    # terminal oxygens have no group, so groups can be less than the total
    assert np.all(adk.func_grp_area.sum(axis=1) <= adk.total_area + 1e-6)


def test_last_frame(adk):
    adk.universe.trajectory[-1]
    result = adk.calculate_sasa_coords()
    assert adk.total_area[-1] == pytest.approx(result.totalArea())
    assert adk.total_area[-1] != pytest.approx(adk.total_area[0])
