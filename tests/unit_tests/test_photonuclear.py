"""Photonuclear reactions of transported photons."""

import os
from pathlib import Path

import numpy as np
import pytest

import openmc
import openmc.data

# Directory with ENDF-6 photonuclear evaluations (e.g. the ENDF/B-VIII.0
# "gammas" sublibrary); the data tests are skipped without it
ENDF_DIR = os.environ.get('OPENMC_PHOTONUCLEAR_ENDF')
needs_endf = pytest.mark.skipif(
    ENDF_DIR is None or not (Path(ENDF_DIR or '.') / 'g-001_H_002.endf').exists(),
    reason='OPENMC_PHOTONUCLEAR_ENDF with g-001_H_002.endf is not set')


def test_photonuclear_setting_roundtrip(run_in_tmpdir):
    settings = openmc.Settings()
    assert settings.photonuclear is None
    settings.photon_transport = True
    settings.photonuclear = True
    settings.export_to_xml()
    assert openmc.Settings.from_xml().photonuclear is True
    settings.photonuclear = False
    settings.export_to_xml()
    assert openmc.Settings.from_xml().photonuclear is False
    with pytest.raises(TypeError):
        settings.photonuclear = 1


@needs_endf
def test_h2_two_body(run_in_tmpdir):
    data = openmc.data.IncidentPhotonuclear.from_endf(
        Path(ENDF_DIR) / 'g-001_H_002.endf')
    assert data.name == 'H2'
    assert list(data.reactions) == [50]
    rx = data.reactions[50]
    # Only the neutron is emitted; the residual proton is not written
    assert [p.particle for p in rx.products] == ['neutron']
    energy = rx.products[0].distribution[0].energy
    assert isinstance(energy, openmc.data.LevelInelastic)
    awr = data.atomic_weight_ratio
    m_p = 0.99862347
    assert energy.mass_ratio == pytest.approx((awr - 1.0)/awr)
    assert energy.threshold == pytest.approx(2.2246e6, rel=1e-3)
    # The deuteron photodisintegration cross section peaks at about 2.5 mb
    e = np.linspace(2.3e6, 3.0e7, 500)
    assert 2.0e-3 < data.total_xs(e).max() < 3.0e-3

    data.export_to_hdf5('H2.h5', 'w')
    back = openmc.data.IncidentPhotonuclear.from_hdf5('H2.h5')
    assert back['name'] == 'H2'
    assert np.allclose(back['xs'][50], data.total_xs(back['energy']))


@needs_endf
def test_d2o_photoneutron_yield(run_in_tmpdir):
    """6 MeV photons on a thin D2O target: photoneutron yield n_D sigma t and
    the two-body neutron energy."""
    data = openmc.data.IncidentPhotonuclear.from_endf(
        Path(ENDF_DIR) / 'g-001_H_002.endf')
    data.export_to_hdf5('H2_pn.h5', 'w')
    lib = openmc.data.DataLibrary.from_xml(os.environ['OPENMC_CROSS_SECTIONS'])
    lib.register_file('H2_pn.h5')
    lib.export_to_xml('cross_sections.xml')

    rho, t = 0.011056, 100.0
    d2o = openmc.Material()
    d2o.add_nuclide('H2', 2.0)
    d2o.add_nuclide('O16', 1.0)
    d2o.set_density('g/cm3', rho)
    mats = openmc.Materials([d2o])
    mats.cross_sections = 'cross_sections.xml'
    sphere = openmc.Sphere(r=500.0, boundary_type='vacuum')
    slab = -openmc.ZCylinder(r=5.0) & +openmc.ZPlane(z0=0.0) & -openmc.ZPlane(z0=t)
    geom = openmc.Geometry([openmc.Cell(fill=d2o, region=slab),
                            openmc.Cell(region=-sphere & ~slab)])
    s = openmc.Settings()
    s.run_mode = 'fixed source'
    s.particles = 200000
    s.batches = 5
    s.photon_transport = True
    s.photonuclear = True
    s.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, -1.0)),
        angle=openmc.stats.Monodirectional((0.0, 0.0, 1.0)),
        energy=openmc.stats.Discrete([6.0e6], [1.0]), particle='photon')
    tally = openmc.Tally()
    tally.filters = [openmc.SurfaceFilter(sphere),
                     openmc.ParticleFilter(['neutron']),
                     openmc.EnergyFilter([0.0, 1.5e6, 2.1e6, 2.0e7])]
    tally.scores = ['current']
    model = openmc.Model(geometry=geom, materials=mats, settings=s,
                         tallies=openmc.Tallies([tally]))
    sp_path = model.run()
    with openmc.StatePoint(sp_path) as sp:
        current = sp.tallies[tally.id].mean.ravel()

    sigma = data.total_xs(6.0e6)
    n_d = 2*rho*openmc.data.AVOGADRO/(2*openmc.data.atomic_mass('H2') +
                                      openmc.data.atomic_mass('O16'))
    expected = n_d*sigma*1e-24*t
    # About 280 photoneutrons: 6% statistical uncertainty
    assert current.sum() == pytest.approx(expected, rel=0.25)
    # Uncollided two-body neutrons lie between 1.70 and 2.08 MeV; none above
    assert current[2] == 0.0
    assert current[1] > 0.8*current.sum()
