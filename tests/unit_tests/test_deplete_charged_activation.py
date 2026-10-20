"""Tests for charged-particle activation channels in depletion."""

from pathlib import Path

import numpy as np
import pytest

import openmc
import openmc.deplete as dep
from openmc.deplete.chain import is_charged_reaction, reaction_secondaries
from openmc.deplete.reaction_rates import ReactionRates


def test_reaction_names():
    assert dep.charged_reaction_name('proton', 'Re184') == '(p,x)Re184'
    assert dep.gas_reaction_name('alpha', 'He4') == '(a,gas)He4'
    assert is_charged_reaction('(p,x)Re184')
    assert is_charged_reaction('(d,x)Hf178_m2')
    assert is_charged_reaction('(n,x)W183_m1')
    assert dep.charged_reaction_name('neutron', 'W183_m1') == '(n,x)W183_m1'
    assert is_charged_reaction('(p,gas)H1')
    assert not is_charged_reaction('(n,2n)')
    assert not is_charged_reaction('(p,gas)Re184')
    assert reaction_secondaries('(p,gas)He4') == ('He4',)
    assert reaction_secondaries('(p,x)Re184') == ()
    assert reaction_secondaries('(n,a)') == ('He4',)


@pytest.fixture
def data():
    energy = np.array([1.0e6, 1.0e7, 1.0e8])
    return dep.ChargedActivationData(
        'proton', 'W184', energy,
        residuals={'Re184': np.array([0.0, 2.0, 2.0]),
                   'Re183': np.array([0.0, 0.0, 1.0])},
        gases={'He4': np.array([0.0, 0.5, 0.5])})


def test_group_xs(data):
    xs = data.group_xs([2.0e7, 5.0e7, 1.0e8])
    assert np.allclose(xs['(p,x)Re184'], 2.0)
    assert np.allclose(xs['(p,gas)He4'], 0.5)
    # Re183 rises linearly in energy from 10 to 100 MeV
    assert np.all(xs['(p,x)Re183'] > 0.0)
    assert xs['(p,x)Re183'][1] > xs['(p,x)Re183'][0]


def test_from_endf_mts(endf_data):
    path = Path(endf_data) / 'neutrons' / 'n-026_Fe_056.endf'
    full = dep.ChargedActivationData.from_endf(path, 'neutron')
    capture = dep.ChargedActivationData.from_endf(path, 'neutron', mts=[102])
    assert set(capture.residuals) == {'Fe57'}
    assert not capture.gases
    assert len(full.residuals) > 1
    assert 'Fe57' in full.residuals


def test_emitted_particles():
    from openmc.deplete.activation import _emitted_particles
    assert _emitted_particles(28) == {'n': 1, 'p': 1}
    assert _emitted_particles(17) == {'n': 3}
    assert _emitted_particles(45) == {'n': 1, 'p': 1, 'a': 1}
    assert _emitted_particles(91) == {'n': 1}
    assert _emitted_particles(649) == {'p': 1}
    assert _emitted_particles(102) == {}
    assert _emitted_particles(5) is None


def test_group_xs_histogram():
    # Group data: 1 b from 1 to 2 MeV, 3 b from 2 to 4 MeV
    d = dep.ChargedActivationData(
        'proton', 'W184', [1e6, 2e6, 4e6],
        residuals={'Re184': np.array([1.0, 3.0, 0.0])}, gases={},
        interpolation='histogram')
    xs = d.group_xs([1e5, 1e6, 2e6, 4e6, 8e6])['(p,x)Re184']
    assert xs == pytest.approx([0.0, 1.0, 3.0, 0.0])
    # One group over the whole range: lethargy-weighted mean
    xs = d.group_xs([1e6, 4e6])['(p,x)Re184']
    assert xs[0] == pytest.approx((np.log(2) + 3*np.log(2)) / np.log(4))


class _Mat:
    def __init__(self, densities):
        self.densities = densities

    def get_nuclide_atom_densities(self):
        return self.densities


class _Step:
    def __init__(self, time, source_rate, densities):
        self.time = [time]
        self.source_rate = source_rate
        self.volume = {'1': 2.0}
        self.densities = densities

    def get_material(self, mat_id):
        return _Mat(self.densities)


class _Results(list):
    def get_times(self, units):
        return np.array([r.time[0] for r in self])


def test_displacement_energy():
    assert dep.displacement_energy('W184') == 55.0
    assert dep.displacement_energy('Fe56') == 40.0
    assert dep.displacement_energy('U238') == 25.0
    assert dep.displacement_energy('W184', {'W': 90.0}) == 90.0
    assert dep.displacement_energy('Fe56', 30.0) == 30.0


def test_dpa():
    # W184 with damage energy, He4 without; 10 s at 1e15 /s, then cooling
    dens = {'W184': 0.06, 'He4': 0.02}
    results = _Results([_Step(0.0, 1e15, dens), _Step(10.0, 0.0, dens),
                        _Step(20.0, 0.0, dens)])
    damage = {'W184': np.array([1000.0, 2000.0])}
    flux = np.array([1.0, 0.5])            # cm per source particle
    times, rate, dpa = dep.get_dpa(results, '1', [(damage, flux)])
    # eta * n * sum(d phi) / (2 Ed) / total atoms
    expected = 0.8 * 0.06 * 2000.0 / (2 * 55.0) / (0.08 * 1e24 * 2.0)
    assert rate == pytest.approx([1e15 * expected, 0.0, 0.0])
    assert dpa == pytest.approx([0.0, 1e16 * expected, 1e16 * expected])
    _, rate_a, _, by_nuc = dep.get_dpa(results, '1', [(damage, flux)],
                                       rate_units='1/a', by_nuclide=True)
    assert rate_a[0] == pytest.approx(rate[0] * 365.25 * 86400)
    assert by_nuc[0]['W184'] == pytest.approx(rate_a[0])
    with pytest.raises(ValueError):
        dep.get_dpa(results, '1', [(damage, np.ones(3))])


def test_coulomb_displacement():
    E = np.array([1e6, 1e7, 1e8])
    sp = dep.coulomb_displacement_xs('proton', 'W184', E)
    assert np.all(sp > 0.0)
    assert sp[0] > sp[1] > sp[2]               # ~1/E
    # Same velocity: sigma ~ Z1^2 / beta^2, plus more energetic recoils of
    # the heavier alpha (T_max ~ m1^2 v^2)
    sa = dep.coulomb_displacement_xs('alpha', 'W184', E * 3.9726)
    assert np.all((sa / sp > 4.0) & (sa / sp < 6.0))
    # Higher displacement energy, fewer displacements
    s90 = dep.coulomb_displacement_xs('proton', 'W184', E,
                                      displacement_energies=90.0)
    assert np.all(s90 < sp)
    # Below the threshold of the recoil energy: none
    assert dep.coulomb_displacement_xs('proton', 'W184', [100.0])[0] == 0.0
    # Group damage energy reproduces sigma_d in get_dpa form
    edges = [9.9e6, 1.01e7]
    d = dep.coulomb_damage_xs('proton', ['W184'], edges)['W184']
    assert d[0] * 0.8 / (2 * 55.0) == pytest.approx(sp[1], rel=0.01)


def test_robinson_partition():
    from openmc.deplete.damage import _robinson
    T = np.array([1e2, 1e4, 1e6])
    own = _robinson(T, 74, 183.84)
    assert np.allclose(own, _robinson(T, 74, 183.84, 74, 183.84))
    assert np.all(own < T) and np.all(np.diff(own / T) < 0)
    # Lighter recoil in W: larger electronic losses at the same energy
    assert _robinson(1e6, 2, 4.0, 74, 183.84) < own[2]


def test_gas():
    # W184 with H1 and He4 growing during 10 s at 1e15 /s, then cooling
    steps = [_Step(0.0, 1e15, {'W184': 0.06}),
             _Step(10.0, 0.0, {'W184': 0.06, 'H1': 1e-6, 'He4': 2e-7}),
             _Step(20.0, 0.0, {'W184': 0.06, 'H1': 1e-6, 'He4': 2e-7})]
    results = _Results(steps)
    times, gas = dep.get_gas(results, '1')
    total = 0.06 + 1.2e-6
    assert gas['H1'][1] == pytest.approx(1e-6 / total * 1e6)
    assert gas['He'][2] == pytest.approx(2e-7 / total * 1e6)
    assert gas['H3'][1] == 0.0
    _, atoms = dep.get_gas(results, '1', 'atoms')
    assert atoms['H'][1] == pytest.approx(1e-6 * 1e24 * 2.0)
    # Implanted: 0.5 H1 per source particle during the 10 s
    _, imp = dep.get_gas(results, '1', 'atoms', implanted={'H1': 0.5})
    assert imp['H1'][2] - atoms['H1'][2] == pytest.approx(0.5 * 1e16)
    t, rate = dep.get_gas_rate(results, '1', 'atoms/s')
    assert list(t) == [0.0, 10.0]
    assert rate['He4'] == pytest.approx([2e-7 * 2e24 / 10.0, 0.0])
    with pytest.raises(ValueError):
        dep.get_gas(results, '1', implanted={'W184': 1.0})


def test_removal(data):
    # Inelastic scattering (residual = target) does not remove the projectile
    data.residuals['W184'] = np.array([0.5, 0.5, 0.5])
    assert np.allclose(data.removal, data.nonelastic - 0.5)
    material = openmc.Material()
    material.add_nuclide('W184', 0.06, 'ao')
    material.set_density('atom/b-cm', 0.06)
    edges = [2.0e7, 1.0e8]
    flux = [0.1]
    f = dep.stopped_fraction(material, [data], edges, flux, leakage=0.01)
    assert f == pytest.approx(1.0 - 0.06 * data.group_removal(edges)[0]
                              * 0.1 - 0.01)


_PKA_FILE = """\
          (n,elastic) recoil matrix    2 0.30000E+08         4         3         1         2
  1.0000000E-06  1.0000000E-03  1.0000000E+00  1.0000000E+01
         1         1  2.0000000E+00  0.0000000E+00
         2         2  3.0000000E+00  0.0000000E+00
         3         2  1.0000000E+00  0.0000000E+00
         3         3  1.0000000E+00  0.0000000E+00
            (n,p) recoil matrix  103 0.30000E+08         4         3         1         2
         3         3  5.0000000E-01  0.0000000E+00
            (n,p) proton matrix  103 0.30000E+08         4         3         1         2
         3         3  5.0000000E-01  0.0000000E+00
           (n,g) cross section  102 0.30000E+08         4         1         1
  1.0000000E-06  1.0000000E-03  1.0000000E+00  1.0000000E+01
         1    4.0000000E+00
         2    1.0000000E+00
         3    0.0000000E+00
"""


def test_pka_spectra(tmp_path):
    path = tmp_path / 'Fe56s.asc'
    path.write_text(_PKA_FILE)
    data = dep.PKAData.from_spectra_pka(path, 'Fe56')
    assert np.allclose(data.incident_edges, [1.0, 1e3, 1e6, 1e7])
    recoils = {ch.label: ch.recoil for ch in data.channels}
    assert recoils['(n,elastic) recoil matrix'] == 'Fe56'
    assert recoils['(n,p) recoil matrix'] == 'Mn56'
    assert recoils['(n,p) proton matrix'] == 'H1'
    assert recoils['estimated (n,g) recoil matrix'] == 'Fe57'

    # Flux of 1e24 /cm2/s in each group, i.e. 1 /b/s
    flux = np.full(3, 1e24)
    res = dep.pka_spectra({'Fe56': 1.0}, [data], flux, data.incident_edges)
    elastic = next(c for c in res.channels if c['recoil'] == 'Fe56')
    assert elastic['spectrum'] == pytest.approx([2.0, 4.0, 1.0])
    capture = next(c for c in res.channels if c['recoil'] == 'Fe57')
    assert capture['spectrum'].sum() == pytest.approx(5.0)   # sigma phi
    assert res.by_element['Mn'].sum() == pytest.approx(0.5)
    assert res.by_element['H'].sum() == pytest.approx(0.5)
    # total: heavy recoils only
    assert res.total.sum() == pytest.approx(7.0 + 0.5 + 5.0)
    # All recoils here are far above 2 E_d / eta: the threshold does not
    # change the NRT displacements (see test_pka_coulomb for low energies)
    res_t = dep.pka_spectra({'Fe56': 1.0}, [data], flux,
                            data.incident_edges, threshold=True)
    assert res_t.dpa['total'] == pytest.approx(res.dpa['total'])

    # Rebinning conserves the flux in the overlap
    f = dep.rebin_flux([0.0, 1.0, 3.0], [2.0, 4.0], [0.0, 2.0, 3.0])
    assert f == pytest.approx([4.0, 2.0])


def test_pka_coulomb():
    # PKAs of a narrow incident group reproduce the displacement cross
    # section of the DPA module (NRT with threshold)
    from openmc.deplete.damage import _nrt, _robinson
    inc = [9.9e6, 1.01e7]
    rec = np.geomspace(1.0, 1e6, 301)
    data = dep.PKAData.coulomb('proton', 'W184', inc, rec)
    ch = data.channels[0]
    sig = np.bincount(ch.cols, ch.values, minlength=300)
    mid = np.sqrt(rec[:-1] * rec[1:])
    nu = _nrt(_robinson(mid, 74, 183.95), 55.0, 0.8)
    ref = dep.coulomb_displacement_xs('proton', 'W184', [1e7])[0]
    assert (sig * nu).sum() == pytest.approx(ref, rel=0.03)


def test_chain_matrix(data):
    chain = dep.Chain()
    for name, half_life in (('W184', None), ('Re184', 3.3e6), ('He4', None)):
        nuc = dep.Nuclide(name)
        nuc.half_life = half_life
        if half_life is not None:
            nuc.add_decay_mode('ec/beta+', 'W184', 1.0)
        chain.add_nuclide(nuc)
    added = dep.add_charged_channels(chain, [data])
    assert added == {'Re183': ['W184']}     # added as stable
    assert '(p,x)Re184' in chain.reactions
    assert '(p,gas)He4' in chain.reactions

    nucs = [n.name for n in chain.nuclides]
    rates = ReactionRates(['1'], nucs, chain.reactions)
    r_re184, r_re183, r_he = 3.0, 1.0, 0.5
    rates[0, rates.index_nuc['W184'], rates.index_rx['(p,x)Re184']] = r_re184
    rates[0, rates.index_nuc['W184'], rates.index_rx['(p,x)Re183']] = r_re183
    rates[0, rates.index_nuc['W184'], rates.index_rx['(p,gas)He4']] = r_he
    m = chain.form_rxn_matrix(rates[0]).toarray()
    i = chain.nuclide_dict
    # Loss of the target counts the residual channels only; the gas channel
    # leaves the target unchanged
    assert m[i['W184'], i['W184']] == pytest.approx(-(r_re184 + r_re183))
    assert m[i['Re184'], i['W184']] == pytest.approx(r_re184)
    assert m[i['Re183'], i['W184']] == pytest.approx(r_re183)
    assert m[i['He4'], i['W184']] == pytest.approx(r_he)


def test_combine_microxs(data):
    edges = [2.0e7, 5.0e7, 1.0e8]
    micro_p = dep.charged_microxs([data], edges)
    assert micro_p.data.shape == (1, 3, 2)
    micro_n = dep.MicroXS(np.full((1, 1, 1), 0.1), ['W184'], ['(n,2n)'])
    micro, flux = dep.combine_microxs([(micro_n, [4.0]),
                                       (micro_p, [1.0, 2.0])])
    assert micro.data.shape == (1, 4, 3)
    assert list(flux) == [4.0, 1.0, 2.0]
    rate = (micro['W184', '(p,x)Re184'] * flux).sum()
    assert rate == pytest.approx(2.0 * 3.0)
    rate = (micro['W184', '(n,2n)'] * flux).sum()
    assert rate == pytest.approx(0.4)
    with pytest.raises(ValueError):
        dep.combine_microxs([(micro_p, [1.0])])
