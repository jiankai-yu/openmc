"""CSDA transport of a proton pencil beam in water with multiple Coulomb
scattering.

The protons change direction after every substep, so the beam spreads
laterally while the path length (CSDA range) is unchanged; the slab is wide
enough that every proton deposits its full energy. The slab is split into
two cells to exercise scattering across an internal boundary.
"""

import glob

import numpy as np
import openmc
import pytest

from tests.testing_harness import PyAPITestHarness

ENERGY = 100.0e6


def scattering_model():
    model = openmc.Model()

    water = openmc.Material(name='water')
    water.add_nuclide('H1', 2.0)
    water.add_nuclide('O16', 1.0)
    water.set_density('g/cm3', 1.0)
    water.mean_excitation_energy = 75.0
    model.materials = [water]

    x0 = openmc.XPlane(0.0, boundary_type='vacuum')
    x1 = openmc.XPlane(4.0)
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
    model.settings.particles = 200
    model.settings.batches = 2
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((1.0e-6, 0.0, 0.0)),
        angle=openmc.stats.Monodirectional((1.0, 0.0, 0.0)),
        energy=openmc.stats.Discrete([ENERGY], [1.0]),
        particle='proton'
    )
    model.settings.csda = {'energy_fraction': 0.95, 'substeps': 5,
                           'scattering': True}

    # Dose in depth and in the lateral direction y
    mesh = openmc.RegularMesh()
    mesh.lower_left = (0.0, -1.0, -5.0)
    mesh.upper_right = (10.0, 1.0, 5.0)
    mesh.dimension = (10, 10, 1)
    dose = openmc.Tally(name='dose')
    dose.filters = [openmc.MeshFilter(mesh)]
    dose.scores = ['heating']

    total = openmc.Tally(name='total heating')
    total.scores = ['heating']

    flux = openmc.Tally(name='proton flux')
    flux.filters = [openmc.ParticleFilter(['proton'])]
    flux.scores = ['flux']

    model.tallies = [dose, total, flux]
    return model


class ScatteringTestHarness(PyAPITestHarness):
    def _get_results(self):
        statepoint = glob.glob(self._sp_name)[0]
        with openmc.StatePoint(statepoint) as sp:
            # Energy is conserved
            heating = sp.get_tally(name='total heating').mean.sum()
            assert heating == pytest.approx(ENERGY, rel=1e-10)

            # The path length is still the CSDA range
            track_length = sp.get_tally(name='proton flux').mean.item()
            assert 7.6 < track_length < 7.8

            # The beam spreads: off-axis dose grows with depth. Mesh bins are
            # ordered with x varying fastest, so transpose to [x, y].
            dose = sp.get_tally(name='dose').mean.reshape(10, 10).T
            # (dose at 0.2 < |y| < 0.4 cm relative to the dose at that depth)
            off_axis = dose[:, [3, 6]].sum(axis=1) / dose.sum(axis=1)
            assert off_axis[6] > 0.05
            assert off_axis[6] > off_axis[1]
        return super()._get_results()


def test_csda_scattering():
    harness = ScatteringTestHarness('statepoint.2.h5', scattering_model())
    harness.main()
