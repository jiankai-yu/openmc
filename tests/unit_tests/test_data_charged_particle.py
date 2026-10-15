"""Tests for incident charged-particle reaction data."""

import h5py
import numpy as np
import openmc.data
import pytest


@pytest.fixture
def lab_dist():
    energy = np.array([1.0e6, 2.0e7])
    mu_tables = [
        (1, np.array([-1.0, 0.0, 1.0]), np.array([0.2, 0.8, 0.8]),
         np.array([0.0, 0.2, 1.0])),
        (2, np.array([-1.0, 1.0]), np.array([0.5, 0.5]), np.array([0.0, 1.0])),
    ]
    eout_tables = []
    for e in energy:
        xmu = np.array([-1.0, 0.5, 1.0])
        tables = []
        for top in (0.2 * e, 0.6 * e, e):
            ep = np.array([0.0, 0.5 * top, top])
            pdf = np.array([0.0, 2.0, 0.0]) / top
            tables.append((2, ep, pdf, np.array([0.0, 0.5, 1.0])))
        eout_tables.append((2, xmu, tables))
    return openmc.data.TabulatedLabAngleEnergy(
        energy, [2], [2], mu_tables, eout_tables)


def test_lab_angle_energy_roundtrip(lab_dist, tmp_path):
    path = tmp_path / 'lab.h5'
    with h5py.File(path, 'w') as f:
        lab_dist.to_hdf5(f.create_group('dist'))
    with h5py.File(path, 'r') as f:
        group = f['dist']
        assert group.attrs['type'].decode() == 'laboratory'
        dist = openmc.data.AngleEnergy.from_hdf5(group)

    assert isinstance(dist, openmc.data.TabulatedLabAngleEnergy)
    np.testing.assert_array_equal(dist.energy, lab_dist.energy)
    for a, b in zip(dist.mu_tables, lab_dist.mu_tables):
        assert a[0] == b[0]
        for x, y in zip(a[1:], b[1:]):
            np.testing.assert_allclose(x, y)
    for (ia, xa, ta), (ib, xb, tb) in zip(dist.eout_tables,
                                          lab_dist.eout_tables):
        assert ia == ib
        np.testing.assert_allclose(xa, xb)
        assert len(ta) == len(tb)
        for a, b in zip(ta, tb):
            assert a[0] == b[0]
            for x, y in zip(a[1:], b[1:]):
                np.testing.assert_allclose(x, y)


def test_incident_charged_particle_export(lab_dist, tmp_path):
    data = openmc.data.IncidentChargedParticle('Li7', 'deuteron', 3, 7, 6.9557)
    data.energy = np.array([1.0e6, 1.0e7, 2.0e7])
    data.elastic = np.zeros(3)
    product = openmc.data.Product('neutron')
    product.yield_ = openmc.data.Tabulated1D([1.0e6, 2.0e7], [0.5, 1.0])
    product.distribution = [lab_dist]
    data.reactions[5] = {'xs': np.array([0.0, 0.3, 0.8]), 'threshold_idx': 1,
                         'Q': -1.0e6, 'products': [product]}

    path = tmp_path / 'Li7.h5'
    data.export_to_hdf5(path, 'w')

    # Registered in a data library as a deuteron library
    lib = openmc.data.DataLibrary()
    lib.register_file(path)
    assert lib[0]['type'] == 'deuteron'
    assert lib[0]['materials'] == ['Li7']

    with h5py.File(path, 'r') as f:
        g = f['Li7']
        assert g.attrs['incident_particle'].decode() == 'deuteron'
        rx = g['reactions/reaction_005']
        assert rx.attrs['mt'] == 5
        assert rx.attrs['Q_value'] == -1.0e6
        assert rx['xs'].attrs['threshold_idx'] == 1
        np.testing.assert_array_equal(rx['xs'][()], [0.3, 0.8])
        p = openmc.data.Product.from_hdf5(rx['product_0'])
    assert p.particle == 'neutron'
    assert p.yield_(2.0e7) == pytest.approx(1.0)
    assert isinstance(p.distribution[0], openmc.data.TabulatedLabAngleEnergy)
