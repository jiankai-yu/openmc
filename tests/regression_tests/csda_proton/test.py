"""Pure CSDA transport of a proton pencil beam in a water slab.

Without straggling, multiple scattering, or nuclear interactions, every proton
travels in a straight line and stops at its CSDA range (about 7.7 cm in water
at 100 MeV), depositing its full energy in the slab.
"""

import glob

import numpy as np
import openmc
import pytest

from tests.testing_harness import PyAPITestHarness

ENERGY = 100.0e6


def csda_model():
    model = openmc.Model()

    water = openmc.Material(name='water')
    water.add_nuclide('H1', 2.0)
    water.add_nuclide('O16', 1.0)
    water.set_density('g/cm3', 1.0)
    water.mean_excitation_energy = 75.0
    model.materials = [water]

    # Water slab 0 < x < 10 cm, split at x = 5 cm, surrounded by vacuum
    x0 = openmc.XPlane(0.0, boundary_type='vacuum')
    x1 = openmc.XPlane(5.0)
    x2 = openmc.XPlane(10.0, boundary_type='vacuum')
    y0 = openmc.YPlane(-5.0, boundary_type='vacuum')
    y1 = openmc.YPlane(5.0, boundary_type='vacuum')
    z0 = openmc.ZPlane(-5.0, boundary_type='vacuum')
    z1 = openmc.ZPlane(5.0, boundary_type='vacuum')
    lateral = +y0 & -y1 & +z0 & -z1
    front = openmc.Cell(fill=water, region=+x0 & -x1 & lateral)
    back = openmc.Cell(fill=water, region=+x1 & -x2 & lateral)
    model.geometry = openmc.Geometry([front, back])

    model.settings.run_mode = 'fixed source'
    model.settings.particles = 100
    model.settings.batches = 2
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((1.0e-6, 0.0, 0.0)),
        angle=openmc.stats.Monodirectional((1.0, 0.0, 0.0)),
        energy=openmc.stats.Discrete([ENERGY], [1.0]),
        particle='proton'
    )
    model.settings.csda = {'energy_fraction': 0.95, 'substeps': 5}

    # Depth-dose curve with a track-length estimator
    mesh = openmc.RegularMesh()
    mesh.lower_left = (0.0, -5.0, -5.0)
    mesh.upper_right = (10.0, 5.0, 5.0)
    mesh.dimension = (50, 1, 1)
    depth_dose = openmc.Tally(name='depth dose')
    depth_dose.filters = [openmc.MeshFilter(mesh)]
    depth_dose.scores = ['heating']

    # Cell heating with a collision estimator, which receives the CSDA
    # deposition along each substep
    cell_heating = openmc.Tally(name='cell heating')
    cell_heating.filters = [openmc.CellFilter([front, back])]
    cell_heating.scores = ['heating']
    cell_heating.estimator = 'collision'

    # Proton track length
    flux = openmc.Tally(name='proton flux')
    flux.filters = [openmc.ParticleFilter(['proton'])]
    flux.scores = ['flux']

    # Heating apportioned to nuclides by their share of the electrons
    nuclide_heating = openmc.Tally(name='nuclide heating')
    nuclide_heating.nuclides = ['H1', 'O16']
    nuclide_heating.scores = ['heating']

    model.tallies = [depth_dose, cell_heating, flux, nuclide_heating]
    return model


class CsdaTestHarness(PyAPITestHarness):
    def _get_results(self):
        # Every proton must deposit exactly its source energy
        statepoint = glob.glob(self._sp_name)[0]
        with openmc.StatePoint(statepoint) as sp:
            for name in ('depth dose', 'cell heating'):
                heating = sp.get_tally(name=name).mean.sum()
                assert heating == pytest.approx(ENERGY, rel=1e-10)

            # The proton stops in the front half of the second cell, beyond
            # the 5 cm boundary but short of 10 cm
            dose = sp.get_tally(name='depth dose').mean.ravel()
            assert np.all(dose[:25] > 0.0)
            assert dose[-5:].sum() == 0.0

            # Substeps are shorter than the mesh bins, so the dose rises
            # strictly with depth up to the Bragg peak
            assert np.all(np.diff(dose[:35]) > 0.0)
            track_length = sp.get_tally(name='proton flux').mean.item()
            assert 7.6 < track_length < 7.8
            tally = sp.get_tally(name='nuclide heating')
            assert tally.mean.sum() == pytest.approx(ENERGY, rel=1e-10)

            # Hydrogen carries 2 of the 10 electrons in water
            h1 = tally.get_values(nuclides=['H1']).item()
            assert h1 == pytest.approx(0.2 * ENERGY, rel=1e-10)
        return super()._get_results()


def test_csda_proton():
    harness = CsdaTestHarness('statepoint.2.h5', csda_model())
    harness.main()
