"""(alpha,n) neutron source terms: thick-target yields, kinematics, library
I/O and the Material interface, with synthetic data."""

import numpy as np
import pytest

import openmc
import openmc.data
from openmc.data import AlphaNLibrary, AlphaNTarget, alpha_n_yield
from openmc.data.alpha_n import _ALPHA_MASS, _NEUTRON_MASS, _kinematic_limits

E_MAX = 12.0e6
S_BE = 2.0e-14   # stopping cross sections [eV cm^2]
S_O = 5.0e-14


def make_library(xs=None, continuum=False):
    """Be9 target with a constant 0.1 b cross section above 0 eV"""
    e = np.array([0.0, E_MAX])
    s = np.array([0.1, 0.1]) if xs is None else xs
    kwargs = {}
    if continuum:
        kwargs = dict(continuum_energy=e, continuum_xs=0.5 * s,
                      continuum_dist=[(0.0, np.array([0.0, 2.0e6]),
                                       np.array([5.0e-7, 5.0e-7])),
                                      (E_MAX, np.array([0.0, 2.0e6]),
                                       np.array([5.0e-7, 5.0e-7]))])
    be9 = AlphaNTarget('Be9', e, s, 5.701e6, [0.0, 4.439e6],
                       e, [[0.6, 0.4], [0.6, 0.4]], **kwargs)
    stopping = {sym: (np.array([0.0, E_MAX]), np.array([v, v]))
                for sym, v in (('Be', S_BE), ('O', S_O), ('Pu', S_O))}
    sf = {'Pu238': {'nubar': 2.2, 'watt_a': 0.8e6, 'watt_b': 4.0e-6}}
    return AlphaNLibrary({'Be9': be9}, stopping, spontaneous_fission=sf)


def test_constant_xs_yield():
    lib = make_library()
    # Y = f sigma E / eps with eps the mean stopping per atom
    comp = {'Be9': 0.5, 'O16': 0.5}
    eps = 0.5 * S_BE + 0.5 * S_O
    for E in (3.0e6, 5.5e6, 7.123e6):
        y, spec = alpha_n_yield(comp, E, library=lib, step=37.0e3)
        assert y == pytest.approx(0.5 * 0.1e-24 * E / eps, rel=1e-9)
        assert spec.sum() == pytest.approx(y)
    # Several lines with intensities: linear superposition
    y2, _ = alpha_n_yield(comp, [3.0e6, 5.5e6], [2.0, 1.0], library=lib)
    assert y2 == pytest.approx(0.5e-25 * 11.5e6 / eps, rel=1e-9)


def test_linear_xs_exact_integration():
    # sigma = c (E - E0) above E0: Y = f c (E - E0)^2 / (2 eps), exactly
    # even with steps much coarser than the cross section grid
    E0, c = 2.0e6, 1.0e-7
    e = np.array([0.0, E0, E_MAX])
    lib = make_library(xs=np.array([0.0, 0.0, c * (E_MAX - E0)]))
    lib.targets['Be9'] = AlphaNTarget(
        'Be9', e, [0.0, 0.0, c * (E_MAX - E0)], 5.701e6, [0.0], e,
        [[1.0], [1.0], [1.0]])
    E = 6.3e6
    y, _ = alpha_n_yield({'Be9': 1.0}, E, library=lib, step=0.5e6)
    assert y == pytest.approx(c * 1e-24 * (E - E0)**2 / (2 * S_BE), rel=1e-9)


def test_kinematic_limits():
    # Compare with the energies of a neutron emitted forward and backward,
    # from momentum and energy conservation (non-relativistic)
    q = 5.701e6
    m_res = openmc.data.atomic_mass('C12')
    for E in (1.0e6, 5.0e6):
        lo, hi, valid = _kinematic_limits(np.array([E]), q, m_res)
        assert valid[0]
        for theta, ref in ((0.0, hi[0]), (np.pi, lo[0])):
            # E_n solves sqrt(E_n) = [b + sqrt(b^2 + (mn + mr) c)] / (mn+mr)
            ma, mn = _ALPHA_MASS, _NEUTRON_MASS
            b = np.sqrt(ma * mn * E) * np.cos(theta)
            c = m_res * q + (m_res - ma) * E
            root = (b + np.sqrt(b**2 + (mn + m_res) * c)) / (mn + m_res)
            assert root**2 == pytest.approx(ref, rel=1e-12)
    # Below the threshold of an endothermic channel nothing is emitted
    lo, hi, valid = _kinematic_limits(np.array([0.5e6]), -1.0e6, 30.0)
    assert not valid[0]


def test_spectrum_within_limits():
    lib = make_library()
    bins = np.linspace(0.0, 15.0e6, 301)
    E = 5.0e6
    _, spec = alpha_n_yield({'Be9': 1.0}, E, library=lib, energy_bins=bins)
    _, hi, _ = _kinematic_limits(np.array([E]), 5.701e6,
                                 openmc.data.atomic_mass('C12'))
    assert spec[bins[:-1] > hi[0]].sum() == 0.0
    assert spec[bins[1:] <= hi[0]].sum() > 0.99 * spec.sum()


def test_continuum():
    lib = make_library(continuum=True)
    # Ground state only: its neutrons are above 3 MeV for these energies
    be9 = lib['Be9']
    be9.levels = np.array([0.0])
    be9.branching = np.ones((len(be9.branching_energy), 1))
    bins = np.linspace(0.0, 15.0e6, 151)
    y, spec = alpha_n_yield({'Be9': 1.0}, 5.0e6, library=lib,
                            energy_bins=bins)
    assert y == pytest.approx(0.1e-24 * 5.0e6 / S_BE, rel=1e-9)
    # Half of the neutrons (sigma_91 / sigma) are uniform below 2 MeV
    assert spec[bins[1:] <= 2.0e6].sum() == pytest.approx(0.5 * y, rel=1e-6)


def test_library_hdf5_roundtrip(run_in_tmpdir):
    lib = make_library(continuum=True)
    lib.export_to_hdf5('an.h5')
    new = AlphaNLibrary.from_hdf5('an.h5')
    t, t2 = lib['Be9'], new['Be9']
    assert t2.q_value == t.q_value
    assert np.array_equal(t2.branching, t.branching)
    assert len(t2.continuum_dist) == 2
    assert np.array_equal(t2.continuum_dist[1][2], t.continuum_dist[1][2])
    assert new.spontaneous_fission['Pu238']['nubar'] == 2.2
    assert alpha_n_yield({'Be9': 1.0}, 5e6, library=new)[0] == \
        pytest.approx(alpha_n_yield({'Be9': 1.0}, 5e6, library=lib)[0])


def _chain_and_library(lam=2.5e-10):
    from openmc.deplete import Chain, Nuclide
    pu = Nuclide('Pu238')
    pu.half_life = np.log(2.0) / lam
    pu.add_decay_mode('alpha', 'U234', 1.0)
    pu.sources = {'alpha': openmc.stats.Discrete([5.0e6], [lam])}
    chain = Chain()
    for nuc in (pu, Nuclide('U234'), Nuclide('Be9')):
        chain.add_nuclide(nuc)
    chain.export_to_xml('chain.xml')
    lib = make_library()
    lib.stopping['C'] = (np.array([0.0, E_MAX]), np.array([3e-14, 3e-14]))
    return lib


def test_interface(run_in_tmpdir):
    lam = 2.5e-10
    lib = _chain_and_library(lam)
    src = openmc.Material()
    src.add_nuclide('Pu238', 0.05)
    be = openmc.Material()
    be.add_nuclide('Be9', 0.12)
    with openmc.config.patch('chain_file', 'chain.xml'):
        res = openmc.data.alpha_n_interface(src, be, library=lib, step=20e3)
        # S/4 alphas per unit range: Y = S sigma E0^2 / (8 eps_C S_A)
        S = 0.05e24 * lam
        S_A = 0.05e24 * S_O
        E0 = 5.0e6
        assert res.alpha_current == pytest.approx(S / 4 * E0 / S_A, rel=1e-9)
        expected = S * 0.1e-24 * E0**2 / (8 * S_BE * S_A)
        assert res.neutron_yield == pytest.approx(expected, rel=1e-6)
        assert res.distribution().integral() == pytest.approx(expected)

        # A layer of the target material adds up to the same total
        layered = openmc.data.alpha_n_interface(
            src, be, layers=[(be, 2e-4)], library=lib, step=20e3)
        assert layered.neutron_yield == pytest.approx(expected, rel=1e-4)
        assert layered.layers[0].sum() > 0.0
        # A layer thicker than the range stops everything
        carbon = openmc.Material()
        carbon.add_element('C', 0.1)
        thick = openmc.data.alpha_n_interface(
            src, be, layers=[(carbon, 1.0)], library=lib)
        assert thick.neutron_yield == 0.0
        # A thin inert layer removes alpha energy: fewer neutrons
        thin = openmc.data.alpha_n_interface(
            src, be, layers=[(carbon, 5e-4)], library=lib, step=20e3)
        assert 0.0 < thin.neutron_yield < expected
        assert thin.layers[0].sum() == 0.0


def test_material_source(run_in_tmpdir):
    from openmc.deplete import Chain, Nuclide
    lam = 2.5e-10
    pu = Nuclide('Pu238')
    pu.half_life = np.log(2.0) / lam
    pu.add_decay_mode('alpha', 'U234', 0.99)
    pu.add_decay_mode('sf', None, 0.01)
    pu.sources = {'alpha': openmc.stats.Discrete([5.0e6, 5.5e6],
                                                 [0.3 * lam, 0.69 * lam])}
    chain = Chain()
    for nuc in (pu, Nuclide('U234'), Nuclide('Be9')):
        chain.add_nuclide(nuc)
    chain.export_to_xml('chain.xml')
    lib = make_library()
    lib.export_to_hdf5('an.h5')

    mat = openmc.Material()
    mat.add_nuclide('Pu238', 0.001)
    mat.add_nuclide('Be9', 0.02)
    mat.volume = 3.0
    eps = (0.001 * S_O + 0.02 * S_BE) / 0.021
    n_pu = 0.001e24
    alphas = n_pu * lam * np.array([0.3, 0.69])
    expected = (0.02 / 0.021) * 0.1e-24 / eps * (alphas @ [5.0e6, 5.5e6])

    with openmc.config.patch('chain_file', 'chain.xml'), \
            openmc.config.patch('alpha_n_library', 'an.h5'):
        src = mat.get_alpha_n_source(units='n/s/cm3')
        assert src.integral() == pytest.approx(expected, rel=1e-9)
        assert mat.get_alpha_n_source().integral() == \
            pytest.approx(3.0 * expected, rel=1e-9)
        sf = mat.get_alpha_n_source(units='n/s/cm3', spontaneous_fission=True)
        assert sf.integral() - src.integral() == pytest.approx(
            n_pu * 0.01 * lam * 2.2, rel=1e-3)
        assert mat.get_alpha_n_source(units='n/s/cm3',
                                      exclude_nuclides=['Pu238']) is None
        with pytest.raises(ValueError):
            openmc.Material().get_alpha_n_source(units='n/s')
