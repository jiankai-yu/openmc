"""Reaction-rate tallies of deuterons transported with the CSDA.

Synthetic deuteron data for two nuclides: Li7 with two reactions (MT 50 and
MT 600) and Li6 with one (MT 5). Track-length tallies with a deuteron
particle filter score the total nonelastic rate, single MT numbers, and the
redundant MT 103 (sum of MT 600-649), per nuclide and for the material. The
rates must add up, and agree with the deuteron fluence spectrum folded with
the cross sections of the data.
"""

import glob
import os

import numpy as np
import openmc
import openmc.data
import pytest

from tests.testing_harness import PyAPITestHarness

ENERGY = 10.0e6
GRID = np.array([1.0e5, 1.0e6, 1.0e7, 3.0e7])
XS = {('Li7', 50): np.array([0.0, 0.1, 0.3, 0.4]),
      ('Li7', 600): np.array([0.0, 0.0, 0.2, 0.3]),
      ('Li6', 5): np.array([0.0, 0.4, 0.6, 0.6])}
PRODUCT = {50: 'neutron', 600: 'proton', 5: 'neutron'}
E_D_BINS = np.linspace(0.0, ENERGY * 1.0001, 401)
LI6_FRACTION = 0.3
SCORES = ['total', '50', '600', '103', '5']


def isotropic():
    """Isotropic emission with a flat energy spectrum up to 5 MeV."""
    energy = np.array([1.0e5, 3.0e7])
    mu_tables = [(2, np.array([-1.0, 1.0]), np.array([0.5, 0.5]),
                  np.array([0.0, 1.0]))] * 2
    xmu = np.array([-1.0, 1.0])
    ep = np.array([1.0e5, 5.0e6])
    pdf = np.full(2, 1.0 / (5.0e6 - 1.0e5))
    table = (2, ep, pdf, np.array([0.0, 1.0]))
    eout_tables = [(2, xmu, [table, table])] * 2
    return openmc.data.TabulatedLabAngleEnergy(
        energy, [2], [2], mu_tables, eout_tables)


def write_data(nuclide, Z, A, awr):
    data = openmc.data.IncidentChargedParticle(nuclide, 'deuteron', Z, A, awr)
    data.energy = GRID
    data.elastic = np.zeros_like(GRID)
    for (nuc, mt), xs in XS.items():
        if nuc != nuclide:
            continue
        p = openmc.data.Product(PRODUCT[mt])
        p.yield_ = openmc.data.Tabulated1D(GRID[[0, -1]], [1.0, 1.0])
        p.distribution = [isotropic()]
        data.reactions[mt] = {'xs': xs, 'threshold_idx': 0, 'Q': 0.0,
                              'products': [p]}
    path = f'{nuclide}_deuteron.h5'
    data.export_to_hdf5(path, 'w')
    return path


def model():
    model = openmc.Model()
    li = openmc.Material()
    li.add_nuclide('Li6', LI6_FRACTION)
    li.add_nuclide('Li7', 1.0 - LI6_FRACTION)
    li.set_density('g/cm3', 0.5)
    model.materials = openmc.Materials([li])
    model.materials.cross_sections = 'cross_sections_deuteron.xml'

    cyl = openmc.ZCylinder(r=1.0)
    front = openmc.ZPlane(z0=0.0)
    back = openmc.ZPlane(z0=0.3)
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

    cf = openmc.CellFilter([target])
    pf = openmc.ParticleFilter(['deuteron'])
    rates = openmc.Tally(name='rates')
    rates.filters = [cf, pf]
    rates.nuclides = ['Li6', 'Li7', 'total']
    rates.scores = SCORES
    fluence = openmc.Tally(name='fluence')
    fluence.filters = [cf, pf, openmc.EnergyFilter(E_D_BINS)]
    fluence.scores = ['flux']
    model.tallies = [rates, fluence]
    return model


class ReactionTallyHarness(PyAPITestHarness):
    def _build_inputs(self):
        lib = openmc.data.DataLibrary.from_xml()
        for nuc, Z, A, awr in (('Li6', 3, 6, 5.963), ('Li7', 3, 7, 6.956)):
            lib.register_file(os.path.abspath(write_data(nuc, Z, A, awr)))
        lib.export_to_xml('cross_sections_deuteron.xml')
        super()._build_inputs()

    def _get_results(self):
        statepoint = glob.glob(self._sp_name)[0]
        with openmc.StatePoint(statepoint) as sp:
            t = sp.get_tally(name='rates')
            # Scores in the order given (MT scores are renamed in the file)
            rr = t.mean.reshape(3, len(SCORES))
            phi = sp.get_tally(name='fluence').mean.ravel()
        r = {nuc: dict(zip(SCORES, rr[i]))
             for i, nuc in enumerate(('Li6', 'Li7', 'total'))}

        # The rates add up over reactions and nuclides
        for nuc in r:
            assert r[nuc]['total'] == pytest.approx(
                r[nuc]['50'] + r[nuc]['600'] + r[nuc]['5'], rel=1e-12)
            assert r[nuc]['103'] == pytest.approx(r[nuc]['600'], rel=1e-12)
        for s in SCORES:
            assert r['total'][s] == pytest.approx(
                r['Li6'][s] + r['Li7'][s], rel=1e-12)
        assert r['Li6']['50'] == 0.0 and r['Li7']['5'] == 0.0

        # Fold of the fluence spectrum with the cross sections
        E = 0.5 * (E_D_BINS[1:] + E_D_BINS[:-1])
        mass = (LI6_FRACTION * openmc.data.atomic_mass('Li6') +
                (1 - LI6_FRACTION) * openmc.data.atomic_mass('Li7'))
        n_total = 0.5 * openmc.data.AVOGADRO / mass * 1e-24
        frac = {'Li6': LI6_FRACTION, 'Li7': 1 - LI6_FRACTION}
        for (nuc, mt), xs in XS.items():
            expected = (phi * n_total * frac[nuc] *
                        np.interp(E, GRID, xs)).sum()
            assert r[nuc][str(mt)] == pytest.approx(expected, rel=0.01)
        return super()._get_results()

    def _cleanup(self):
        super()._cleanup()
        for f in ('Li6_deuteron.h5', 'Li7_deuteron.h5',
                  'cross_sections_deuteron.xml'):
            if os.path.exists(f):
                os.remove(f)


def test_csda_reaction_tallies():
    harness = ReactionTallyHarness('statepoint.2.h5', model())
    harness.main()
