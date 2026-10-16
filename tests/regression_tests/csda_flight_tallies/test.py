"""Track-length tallies of CSDA protons scored per flight and per substep.

Tallies that depend only on the path (flux score with cell, mesh, or particle
filters) are scored once per straight segment of constant weight; tallies
with energy filters or other scores are scored on every substep. Both must
give the results of scoring every substep. The reference results were
generated with per-substep scoring of all tallies.
"""

import numpy as np
import openmc

from tests.testing_harness import PyAPITestHarness


def flight_model():
    model = openmc.Model()

    water = openmc.Material(name='water')
    water.add_nuclide('H1', 2.0)
    water.add_nuclide('O16', 1.0)
    water.set_density('g/cm3', 1.0)
    water.mean_excitation_energy = 75.0
    model.materials = [water]

    # Water slab 0 < x < 8 cm, split at x = 3 cm, surrounded by vacuum
    x0 = openmc.XPlane(0.0, boundary_type='vacuum')
    x1 = openmc.XPlane(3.0)
    x2 = openmc.XPlane(8.0, boundary_type='vacuum')
    y0 = openmc.YPlane(-4.0, boundary_type='vacuum')
    y1 = openmc.YPlane(4.0, boundary_type='vacuum')
    z0 = openmc.ZPlane(-4.0, boundary_type='vacuum')
    z1 = openmc.ZPlane(4.0, boundary_type='vacuum')
    lateral = +y0 & -y1 & +z0 & -z1
    front = openmc.Cell(fill=water, region=+x0 & -x1 & lateral)
    back = openmc.Cell(fill=water, region=+x1 & -x2 & lateral)
    model.geometry = openmc.Geometry([front, back])

    model.settings.run_mode = 'fixed source'
    model.settings.particles = 200
    model.settings.batches = 2
    # Protons in a cone about +x, so that tracks cross mesh elements
    # obliquely
    model.settings.source = openmc.IndependentSource(
        space=openmc.stats.Point((1.0e-6, 0.0, 0.0)),
        angle=openmc.stats.PolarAzimuthal(
            mu=openmc.stats.Uniform(0.7, 1.0),
            phi=openmc.stats.Uniform(0.0, 2.0 * np.pi),
            reference_uvw=(1.0, 0.0, 0.0), reference_vwu=(0.0, 1.0, 0.0)),
        energy=openmc.stats.Discrete([80.0e6], [1.0]),
        particle='proton'
    )
    model.settings.csda = {'energy_fraction': 0.95, 'substeps': 5}

    proton = openmc.ParticleFilter(['proton'])

    # Path-only tallies (scored per flight)
    box = openmc.RegularMesh()
    box.lower_left = (0.0, -4.0, -4.0)
    box.upper_right = (8.0, 4.0, 4.0)
    box.dimension = (16, 8, 8)
    t_box = openmc.Tally(name='regular mesh flux')
    t_box.filters = [openmc.MeshFilter(box), proton]
    t_box.scores = ['flux']

    cyl = openmc.CylindricalMesh(
        r_grid=[0.0, 0.5, 1.0, 2.0, 4.0], z_grid=[0.0, 2.0, 4.0, 6.0, 8.0],
        phi_grid=[0.0, np.pi, 2.0 * np.pi])
    cyl_filter = openmc.MeshFilter(cyl)
    cyl_filter.rotation = (0.0, 90.0, 0.0)   # mesh axis along x
    t_cyl = openmc.Tally(name='cylindrical mesh flux')
    t_cyl.filters = [cyl_filter]
    t_cyl.scores = ['flux']

    t_cell = openmc.Tally(name='cell flux')
    t_cell.filters = [proton, openmc.CellFilter([front, back])]
    t_cell.scores = ['flux']

    # Tallies scored on every substep
    t_energy = openmc.Tally(name='mesh flux by energy')
    t_energy.filters = [openmc.MeshFilter(box),
                        openmc.EnergyFilter([0.0, 20.0e6, 50.0e6, 1.0e8])]
    t_energy.scores = ['flux']

    t_heat = openmc.Tally(name='cell flux and heating')
    t_heat.filters = [openmc.CellFilter([front, back])]
    t_heat.scores = ['flux', 'heating']

    # Excludes protons
    t_neutron = openmc.Tally(name='neutron flux')
    t_neutron.filters = [openmc.ParticleFilter(['neutron']),
                         openmc.MeshFilter(box)]
    t_neutron.scores = ['flux']

    model.tallies = [t_box, t_cyl, t_cell, t_energy, t_heat, t_neutron]
    return model


def test_csda_flight_tallies():
    harness = PyAPITestHarness('statepoint.2.h5', flight_model())
    harness.main()
