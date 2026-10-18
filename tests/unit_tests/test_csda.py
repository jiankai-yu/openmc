import pytest

import openmc


def test_csda_settings_roundtrip(run_in_tmpdir):
    s = openmc.Settings(run_mode='fixed source', batches=1, particles=10)
    s.csda = {'energy_fraction': 0.9, 'energy_bounds': (1.0e3, 5.0e8),
              'points_per_decade': 100, 'substeps': 4, 'scattering': True}
    s.cutoff = {'energy_proton': 1.0e4, 'energy_alpha': 2.0e4,
                'time_deuteron': 1.0e-6}
    s.export_to_xml()

    s = openmc.Settings.from_xml()
    assert s.csda == {'energy_fraction': 0.9, 'energy_bounds': (1.0e3, 5.0e8),
                      'points_per_decade': 100, 'substeps': 4,
                      'scattering': True}
    assert s.cutoff == {'energy_proton': 1.0e4, 'energy_alpha': 2.0e4,
                        'time_deuteron': 1.0e-6}


@pytest.mark.parametrize('options', [
    {'energy_fraction': 1.0},
    {'energy_fraction': 0.0},
    {'energy_bounds': (1.0e6, 1.0e3)},
    {'energy_bounds': (1.0e3,)},
    {'points_per_decade': 5},
    {'substeps': 0},
    {'scattering': 'yes'},
    {'step_size': 1.0},
])
def test_csda_settings_invalid(options):
    s = openmc.Settings()
    with pytest.raises((ValueError, TypeError)):
        s.csda = options


def test_material_stopping_properties():
    m = openmc.Material()
    m.add_nuclide('H1', 2.0)
    m.add_nuclide('O16', 1.0)
    m.set_density('g/cm3', 1.0)
    assert m.mean_excitation_energy is None
    assert m.gas is None

    m.mean_excitation_energy = 75.0
    m.gas = False
    elem = m.to_xml_element()
    assert elem.get('mean_excitation_energy') == '75.0'
    assert elem.get('gas') == 'false'

    new = openmc.Material.from_xml_element(elem)
    assert new.mean_excitation_energy == 75.0
    assert new.gas is False

    with pytest.raises(ValueError):
        m.mean_excitation_energy = -1.0
    with pytest.raises(TypeError):
        m.gas = 'yes'


def test_material_xml_omits_unset_stopping_properties():
    m = openmc.Material()
    m.add_nuclide('H1', 1.0)
    m.set_density('g/cm3', 1.0)
    elem = m.to_xml_element()
    assert 'mean_excitation_energy' not in elem.attrib
    assert 'gas' not in elem.attrib


def test_heavy_charged_particle_types():
    assert openmc.ParticleType('helion') == openmc.ParticleType('He3')
    assert openmc.ParticleType.HELION.pdg_number == 1000020030
    source = openmc.IndependentSource(particle='proton')
    elem = source.to_xml_element()
    assert openmc.ParticleType(elem.get('particle')) == openmc.ParticleType.PROTON


def test_csda_incl_settings(run_in_tmpdir):
    settings = openmc.Settings()
    settings.csda = {'nuclear_reactions': True, 'incl': True,
                     'incl_energy': 1.5e8}
    settings.export_to_xml()
    read = openmc.Settings.from_xml()
    assert read.csda['incl'] is True
    assert read.csda['incl_energy'] == pytest.approx(1.5e8)
    with pytest.raises(ValueError):
        settings.csda = {'incl_energy': -1.0}
    with pytest.raises(TypeError):
        settings.csda = {'incl': 'yes'}
