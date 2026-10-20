"""Quadratic depletion of Gd isotopes (QuadraticDepletionIntegrator) on a
self-shielded Gd pin model without transport noise."""
from types import SimpleNamespace

import numpy as np
import pytest
import scipy.sparse.linalg as sla
from uncertainties import ufloat

import openmc.deplete as dep
from openmc.deplete import Chain, Nuclide, ReactionRates
from openmc.deplete.abc import OperatorResult, TransportOperator

GD = {'Gd154': 3.66e-5, 'Gd155': 2.49e-4, 'Gd156': 3.44e-4,
      'Gd157': 2.63e-4, 'Gd158': 4.17e-4}
SIG = {'Gd154': 85.0, 'Gd155': 60900.0, 'Gd156': 1.8, 'Gd157': 254000.0,
       'Gd158': 2.2}


def gd_chain():
    chain = Chain()
    names = list(GD) + ['Gd159']
    for name, target in zip(names[:-1], names[1:]):
        nuc = Nuclide(name)
        nuc.add_reaction('(n,gamma)', target, 0.0, 1.0)
        chain.add_nuclide(nuc)
    chain.add_nuclide(Nuclide('Gd159'))
    return chain


class GdPin(TransportOperator):
    """Equal-area rings; thermal flux attenuated from the outside in by the
    Gd155/Gd157 absorption (or constant if shielding is False)"""

    def __init__(self, n_rings=3, shielding=True, phi=1e13):
        self.chain = gd_chain()
        self.prev_res = None
        self.output_dir = '.'
        self.n = n_rings
        self.shielding = shielding
        self.phi = phi
        r = 0.41 * np.sqrt(np.arange(n_rings + 1) / n_rings)
        self.t = np.diff(r)
        self.area = np.pi * np.diff(r**2)
        self.local_mats = [str(i + 1) for i in range(n_rings)]
        self.nucs = [n.name for n in self.chain.nuclides]
        self.number = SimpleNamespace(volume=self.area)
        self.calls = 0

    def rates(self, vec):
        dens = [v / a * 1e-24 for v, a in zip(vec, self.area)]
        i5, i7 = self.nucs.index('Gd155'), self.nucs.index('Gd157')
        phi = np.ones(self.n)
        if self.shielding:
            incoming = 1.0
            for k in range(self.n - 1, -1, -1):
                x = 1.5 * self.t[k] * (0.3 + SIG['Gd155'] * dens[k][i5] +
                                       SIG['Gd157'] * dens[k][i7])
                phi[k] = incoming * (1 - np.exp(-x)) / x
                incoming *= np.exp(-x)
        rr = ReactionRates(self.local_mats, self.nucs, ['(n,gamma)'])
        for k in range(self.n):
            for i, nuc in enumerate(self.nucs):
                rr[k, i, 0] = SIG.get(nuc, 0.0) * 1e-24 * self.phi * \
                    (0.05 + phi[k])
        return rr

    def __call__(self, vec, source_rate):
        self.calls += 1
        return OperatorResult(ufloat(1.0, 0.0), self.rates(vec))

    def initial_condition(self):
        out = []
        for a in self.area:
            v = np.zeros(len(self.nucs))
            for nuc, d in GD.items():
                v[self.nucs.index(nuc)] = d * 1e24 * a
            out.append(v)
        return out

    def get_results_info(self):
        return (dict(zip(self.local_mats, self.area)), self.nucs,
                self.local_mats, self.local_mats, [''] * self.n)

    def write_bos_data(self, step):
        pass

    def finalize(self):
        pass

    def exact(self, t_end):
        from scipy.integrate import solve_ivp
        y0 = np.concatenate(self.initial_condition())

        def rhs(t, y):
            vec = np.split(y, self.n)
            rr = self.rates(vec)
            return np.concatenate([self.chain.form_matrix(rr[k]) @ vec[k]
                                   for k in range(self.n)])
        sol = solve_ivp(rhs, (0, t_end), y0, method='LSODA', rtol=1e-10,
                        atol=1e-20)
        return np.split(sol.y[:, -1], self.n)


class SharedPin(GdPin):
    """Like CoupledOperator: the initial condition shares memory with the
    atom numbers that each transport solution overwrites"""

    def initial_condition(self):
        self._numbers = super().initial_condition()
        return self._numbers

    def __call__(self, vec, source_rate):
        for own, new in zip(self._numbers, vec):
            own[:] = new
        return super().__call__(vec, source_rate)


def gd155(op, vec):
    i = op.nucs.index('Gd155')
    return sum(v[i] for v in vec)


@pytest.fixture(autouse=True)
def no_pool(monkeypatch):
    monkeypatch.setattr(dep.pool, 'USE_MULTIPROCESSING', False)


def test_fit_through_points():
    fit = dep.QuadraticDepletionIntegrator._fit
    a, b, c, lo, hi = fit(-2.0, 5.0, 1.0, 3.0, 4.0)
    for x, y in ((-2.0, 5.0), (0.0, 1.0), (3.0, 4.0)):
        assert a * x * x + b * x + c == pytest.approx(y)
    assert (lo, hi) == (-2.0, 3.0)
    # First step: linear through two points
    a, b, c, lo, hi = fit(None, None, 1.0, 2.0, 3.0)
    assert a == 0.0 and b == pytest.approx(1.0) and (lo, hi) == (0.0, 2.0)


def test_constant_rates_exact(run_in_tmpdir):
    """Without self-shielding all variants reproduce the exponential"""
    op = GdPin(shielding=False)
    dt = 20 * 86400.0
    for opts in ({}, {'quadratic': False, 'postcorrection': False}):
        op = GdPin(shielding=False)
        it = dep.QuadraticDepletionIntegrator(op, [dt] * 3, source_rates=1.0,
                                              **opts)
        it.integrate(output=False)
        res = dep.Results('depletion_results.h5')
        n0 = op.initial_condition()
        rr = op.rates(n0)
        for k in range(op.n):
            a = op.chain.form_matrix(rr[k])
            exact = sla.expm_multiply(a * 3 * dt, n0[k])
            assert np.allclose(res[-1].data[k], exact, rtol=1e-8, atol=1e3)
        assert op.calls == 4            # one transport per step + initial
        assert len(res) == 4


def test_quadratic_beats_predictor_corrector(run_in_tmpdir):
    dt, n_steps = 10 * 86400.0, 12
    exact = gd155(GdPin(), GdPin().exact(dt * n_steps))
    n0 = gd155(GdPin(), GdPin().initial_condition())
    errors = {}
    for label, opts in (('pc', {'quadratic': False,
                                'postcorrection': False}),
                        ('qd', {})):
        op = GdPin()
        dep.QuadraticDepletionIntegrator(
            op, [dt] * n_steps, source_rates=1.0, **opts).integrate(
                output=False, path=f'{label}.h5')
        res = dep.Results(f'{label}.h5')
        errors[label] = abs(gd155(op, res[-1].data) - exact) / n0
    assert errors['qd'] < 0.5 * errors['pc']


def test_postcorrection_factors(run_in_tmpdir):
    op = GdPin()
    it = dep.QuadraticDepletionIntegrator(op, [10 * 86400.0] * 3,
                                          source_rates=1.0)
    it.integrate(output=False)
    f = it.postcorrection_factors['3']          # outer ring
    lo, hi = it.factor_limits
    assert np.all((f >= lo) & (f <= hi))
    assert set(it.postcorrection_factors) == {'1', '2', '3'}
    with pytest.raises(ValueError):
        dep.QuadraticDepletionIntegrator(op, [1.0], source_rates=1.0,
                                         variable='Gd157')


@pytest.mark.parametrize('opts', [{}, {'quadratic': False,
                                       'postcorrection': False}])
def test_operator_sharing_initial_condition(run_in_tmpdir, opts):
    """The stored initial state and the depletion do not depend on whether
    the operator's initial condition shares memory with its atom numbers"""
    dt = [0.25 * 86400.0, 6 * 86400.0, 10 * 86400.0]
    out = {}
    for label, op in (('own', GdPin()), ('shared', SharedPin())):
        dep.QuadraticDepletionIntegrator(op, dt, source_rates=1.0,
                                         **opts).integrate(
            output=False, path=f'{label}.h5')
        out[label] = dep.Results(f'{label}.h5')
    n0 = GdPin().initial_condition()
    for k in range(len(n0)):
        assert np.array_equal(out['shared'][0].data[k], n0[k])
        assert np.allclose(out['shared'][-1].data[k], out['own'][-1].data[k],
                           rtol=1e-12)
