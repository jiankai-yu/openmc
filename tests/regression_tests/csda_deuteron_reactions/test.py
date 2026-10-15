"""Nuclear reactions of 20 MeV deuterons in a thick lithium target.

The deuteron reaction data are synthetic: a nonelastic cross section rising
from 0.2 to 0.8 b, with one neutron and half a proton emitted per reaction
according to laboratory-frame angle-energy tables (ACE law 67 format). The
number of neutrons produced must equal the deuteron fluence in the target
folded with the reaction rate of the data.
"""

import glob
import os

import numpy as np
import openmc
import openmc.data
import pytest

from tests.testing_harness import PyAPITestHarness

ENERGY = 20.0e6
GRID = np.array([1.0e5, 1.0e6, 1.0e7, 3.0e7])
XS = np.array([0.0, 0.2, 0.5, 0.8])
YIELDS = {'neutron': 1.0, 'proton': 0.5}
E_D_BINS = np.geomspace(1.0e5, 2.0e7, 201)
DATA_FILE = 'Li7_deuteron.h5'
XS_FILE = 'cross_sections_deuteron.xml'


def lab_distribution(e_max):
    """Forward-peaked angular distribution and flat outgoing energy spectra
    whose upper limit grows with the cosine."""
    energy = np.array([1.0e5, 3.0e7])
    mu_tables = [(2, np.array([-1.0, 1.0]), np.array([0.25, 0.75]),
                  np.array([0.0, 1.0]))] * 2
    xmu = np.array([-1.0, 1.0])
    tables = []
    for top in (0.5 * e_max, e_max):
        ep = np.array([1.0e5, top])
        pdf = np.full(2, 1.0 / (top - 1.0e5))
        tables.append((2, ep, pdf, np.array([0.0, 1.0])))
    eout_tables = [(2, xmu, tables)] * 2
    return openmc.data.TabulatedLabAngleEnergy(
        energy, [2], [2], mu_tables, eout_tables)


def write_data(path):
    data = openmc.data.IncidentChargedParticle(
        'Li7', 'deuteron', 3, 7, 6.955732)
    data.energy = GRID
    data.elastic = np.zeros_like(GRID)
    products = []
    for particle, y in YIELDS.items():
        p = openmc.data.Product(particle)
        p.yield_ = openmc.data.Tabulated1D(GRID[[0, -1]], [y, y])
        p.distribution = [lab_distribution(2.0e7 if particle == 'neutron'
                                           else 1.0e7)]
        products.append(p)
    data.reactions[5] = {'xs': XS, 'threshold_idx': 0, 'Q': 0.0,
                         'products': products}
    data.export_to_hdf5(path, 'w')


def write_cross_sections(path):
    lib = openmc.data.DataLibrary.from_xml()
    lib.register_file(os.path.abspath(DATA_FILE))
    lib.export_to_xml(path)


def deuteron_model():
    model = openmc.Model()
    li = openmc.Material()
    li.add_nuclide('Li7', 1.0)
    li.set_density('g/cm3', 0.534)
    model.materials = openmc.Materials([li])
    model.materials.cross_sections = XS_FILE

    cyl = openmc.ZCylinder(r=1.0)
    front = openmc.ZPlane(z0=0.0)
    back = openmc.ZPlane(z0=0.6)
    sphere = openmc.Sphere(r=10.0, boundary_type='vacuum')
    target = openmc.Cell(fill=li, region=-cyl & +front & -back)
    void = openmc.Cell(region=-sphere & ~target.region)
    model.geometry = openmc.Geometry([target, void])

    model.settings.run_mode = 'fixed source'
    model.settings.particles = 1000
    model.settings.batches = 2
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, -1.0e-6)),
        angle=openmc.stats.Monodirectional((0.0, 0.0, 1.0)),
        energy=openmc.stats.Discrete([ENERGY], [1.0]), particle='deuteron')
    model.settings.csda = {'nuclear_reactions': True, 'nuclear_bias': 10.0}

    leakage = openmc.Tally(name='leakage')
    leakage.filters = [
        openmc.SurfaceFilter([sphere]),
        openmc.ParticleFilter(['neutron']),
        openmc.PolarFilter(np.radians([0.0, 30.0, 60.0, 90.0, 180.0])),
        openmc.EnergyFilter(np.linspace(0.0, 2.0e7, 11))]
    leakage.scores = ['current']

    fluence = openmc.Tally(name='fluence')
    fluence.filters = [openmc.CellFilter([target]),
                       openmc.ParticleFilter(['deuteron']),
                       openmc.EnergyFilter(E_D_BINS)]
    fluence.scores = ['flux']

    protons = openmc.Tally(name='protons')
    protons.filters = [openmc.CellFilter([target]),
                       openmc.ParticleFilter(['proton'])]
    protons.scores = ['flux']
    model.tallies = [leakage, fluence, protons]
    return model


class DeuteronTestHarness(PyAPITestHarness):
    def _build_inputs(self):
        write_data(DATA_FILE)
        write_cross_sections(XS_FILE)
        super()._build_inputs()

    def _get_results(self):
        statepoint = glob.glob(self._sp_name)[0]
        with openmc.StatePoint(statepoint) as sp:
            leak = sp.get_tally(name='leakage')
            phi = sp.get_tally(name='fluence').mean.ravel()
            n_leak = leak.mean.sum()
            spectrum = leak.mean.reshape(4, 10)

        # Neutrons leaving the target equal the neutrons produced (scattering
        # in the thin target changes their direction, not their number,
        # except for a small number of nonelastic collisions)
        E = np.sqrt(E_D_BINS[1:] * E_D_BINS[:-1])
        density = 0.534 * openmc.data.AVOGADRO / openmc.data.atomic_mass(
            'Li7') * 1e-24
        produced = (phi * density * np.interp(E, GRID, XS)).sum()
        assert n_leak == pytest.approx(produced, rel=0.1)

        # Emission is forward peaked: 5/8 of the neutrons go forward
        assert spectrum[:3].sum() > spectrum[3:].sum()
        return super()._get_results()

    def _cleanup(self):
        super()._cleanup()
        for f in (DATA_FILE, XS_FILE):
            if os.path.exists(f):
                os.remove(f)


def test_csda_deuteron_reactions():
    harness = DeuteronTestHarness('statepoint.2.h5', deuteron_model())
    harness.main()
