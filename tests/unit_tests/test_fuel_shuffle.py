"""Fuel shuffling between depletion cycles (openmc.deplete.FuelShuffle)."""

import numpy as np
import pytest

import openmc
from openmc.deplete import FuelShuffle
from openmc.deplete.shuffle import transform_index

LABELS = [['A1', 'B1', 'C1'],
          ['A2', 'B2', 'C2'],
          ['A3', 'B3', '-']]


def make_model():
    """3x3 core of 2x2-pin assemblies (the last corner is water)"""
    fuel = openmc.Material(name='fuel')
    fuel.add_nuclide('U235', 1.0e-3)
    fuel.add_nuclide('U238', 2.0e-2)
    fuel.add_nuclide('O16', 4.2e-2)
    fuel.depletable = True
    water = openmc.Material(name='water')
    water.add_nuclide('H1', 6.6e-2)
    water.add_nuclide('O16', 3.3e-2)
    cyl = openmc.ZCylinder(r=0.4)
    pin = openmc.Universe(cells=[openmc.Cell(fill=fuel, region=-cyl),
                                 openmc.Cell(fill=water, region=+cyl)])
    asm = openmc.RectLattice()
    asm.pitch = (1.0, 1.0)
    asm.lower_left = (-1.0, -1.0)
    asm.universes = [[pin, pin], [pin, pin]]
    asm_u = openmc.Universe(cells=[openmc.Cell(fill=asm)])
    wat_u = openmc.Universe(cells=[openmc.Cell(fill=water)])
    core = openmc.RectLattice()
    core.pitch = (2.0, 2.0)
    core.lower_left = (-3.0, -3.0)
    core.universes = [[asm_u, asm_u, asm_u],
                      [asm_u, asm_u, asm_u],
                      [asm_u, asm_u, wat_u]]
    box = openmc.model.RectangularPrism(6.0, 6.0, boundary_type='reflective')
    geom = openmc.Geometry([openmc.Cell(fill=core, region=-box)])
    model = openmc.Model(geom, openmc.Materials([fuel, water]))
    model.differentiate_depletable_mats()
    for m in model.materials:
        if m.depletable:
            m.volume = 0.5
    return model, core


def tag_model(shuffle):
    """Mark each pin by its U235 density: 1e-3 * (1 + position + pin)"""
    tags = {}
    for p, (label, mats) in enumerate(sorted(shuffle.assemblies.items())):
        for loc, mat in mats.items():
            idx = _pin_index(loc)
            tag = 1e-3 * (1.0 + 0.1 * p + 0.01 * (2 * idx[1] + idx[0]))
            mat.remove_nuclide('U235')
            mat.add_nuclide('U235', tag)
            tags[label, idx] = tag
    return tags


def _pin_index(loc):
    import re
    m = re.search(r'l\d+\((\d+),(\d+)\)', loc)
    return int(m.group(1)), int(m.group(2))


def u235(mat):
    return mat.get_nuclide_atom_densities()['U235']


def test_transform_index():
    shape = (4, 4)
    idx = (1, 0)
    assert transform_index(idx, shape, 90) == (3, 1)
    assert transform_index(idx, shape, 180) == (2, 3)
    x = idx
    for _ in range(4):
        x = transform_index(x, shape, 90)
    assert x == idx
    assert transform_index(idx, shape, 180, 'x') == \
        transform_index(idx, shape, 0, 'y')


def test_paths_and_positions():
    model, core = make_model()
    s = FuelShuffle(model, core, LABELS)
    assert s.positions['A1'] == (0, 2) and s.positions['B3'] == (1, 0)
    assert len(s.assemblies) == 8
    assert all(len(m) == 4 for m in s.assemblies.values())
    with pytest.raises(ValueError):
        FuelShuffle(model, core, [['A', 'A', 'B']] * 3)


def test_shuffle_moves_rotates_and_discharges():
    model, core = make_model()
    s = FuelShuffle(model, core, LABELS)
    tags = tag_model(s)
    reload = [['B2', 'A1', 'NEW'],
              ['C2', 'A3', 'C1'],
              ['A2', 'B3', '-']]
    rotation = [[90, 0, 0],
                [0, 180, 0],
                [0, 0, 0]]
    flip = [['-', '-', '-'],
            ['-', 'x', '-'],
            ['-', '-', '-']]
    report = s.shuffle(reload, rotation=rotation, flip=flip)
    # A1 <- B2 rotated by 90: the pin at T(i) of A1 has B2's pin i
    for (label, idx), tag in tags.items():
        if label == 'B2':
            t = transform_index(idx, (2, 2), 90)
            mat = next(m for loc, m in s.assemblies['A1'].items()
                       if _pin_index(loc) == t)
            assert u235(mat) == pytest.approx(tag)
        if label == 'A3':        # into B2, reflected in x, then 180
            t = transform_index(idx, (2, 2), 180, 'x')
            mat = next(m for loc, m in s.assemblies['B2'].items()
                       if _pin_index(loc) == t)
            assert u235(mat) == pytest.approx(tag)
        if label == 'B3':        # stays
            mat = next(m for loc, m in s.assemblies['B3'].items()
                       if _pin_index(loc) == idx)
            assert u235(mat) == pytest.approx(tag)
    # NEW: initial composition of C1 (before tagging)
    assert all(u235(m) == pytest.approx(1.0e-3)
               for m in s.assemblies['C1'].values())
    # The assembly of C1 went to C2; B1's assembly is discharged
    assert set(report.discharged) == {'B1'}
    assert report.loading['A1'] == 'B2' and report.loading['C2'] == 'C1'
    assert report.loading['C1'] == 'NEW-c1-1'
    assert s.cycle == 1


def test_fresh_options_and_errors():
    model, core = make_model()
    s = FuelShuffle(model, core, LABELS)
    fresh = openmc.Material()
    fresh.add_nuclide('U235', 2.0e-3)
    fresh.add_nuclide('U238', 1.9e-2)
    keep = [['-'] * 3 for _ in range(3)]
    reload = [row[:] for row in keep]
    reload[0][0] = 'F'
    reload[0][1] = 'G'
    s.shuffle(reload, fresh={'F': fresh, 'G': 'C2'})
    assert all(u235(m) == pytest.approx(2.0e-3)
               for m in s.assemblies['A1'].values())
    assert all(m.get_nuclide_atom_densities().keys() ==
               {'U235', 'U238', 'O16'} for m in s.assemblies['B1'].values())

    bad = [row[:] for row in keep]
    bad[0][0], bad[0][1] = 'C2', 'C2'
    with pytest.raises(ValueError, match='twice'):
        s.shuffle(bad)
    bad = [row[:] for row in keep]
    bad[0][0] = 'C2'                       # C2 itself is kept
    with pytest.raises(ValueError, match='kept'):
        s.shuffle(bad)
    bad = [row[:] for row in keep]
    bad[2][2] = 'A1'                       # unlabelled position
    with pytest.raises(ValueError, match='unlabelled'):
        s.shuffle(bad)


def test_fima():
    model, core = make_model()
    s = FuelShuffle(model, core, LABELS)
    # Burn 10% of the heavy metal of A1 (U238 -> fission products)
    comp = {}
    for label, mats in s.assemblies.items():
        for m in mats.values():
            c = m.clone()
            if label == 'A1':
                d = c.get_nuclide_atom_densities()
                c.remove_nuclide('U235')
                c.remove_nuclide('U238')
                c.add_nuclide('U235', 0.9 * d['U235'])
                c.add_nuclide('U238', 0.9 * d['U238'])
            comp[m.id] = c
    report = s.shuffle([['-'] * 3] * 3, compositions=comp)
    assert report.fima['A1'] == pytest.approx(10.0)
    assert report.fima['B1'] == pytest.approx(0.0)
