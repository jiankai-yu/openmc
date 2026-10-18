"""Tests for charged-particle activation channels in depletion."""

import numpy as np
import pytest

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
