"""Settings of the on-the-fly critical boron concentration search."""

import pytest

import openmc


def test_boron_search_roundtrip(run_in_tmpdir):
    water = openmc.Material(material_id=5)
    settings = openmc.Settings()
    settings.boron_search = {'initial': 800.0, 'k_to_ppm': 0.12,
                             'k_target': 1.002, 'b10_fraction': 0.2,
                             'materials': [water, 7]}
    assert settings.boron_search['materials'] == [5, 7]
    settings.export_to_xml()
    new = openmc.Settings.from_xml()
    assert new.boron_search == {'initial': 800.0, 'k_to_ppm': 0.12,
                                'k_target': 1.002, 'b10_fraction': 0.2,
                                'materials': [5, 7]}

    settings.boron_search = {}
    settings.export_to_xml()
    assert openmc.Settings.from_xml().boron_search == {}
    settings.boron_search = None
    settings.export_to_xml()
    assert openmc.Settings.from_xml().boron_search is None


def test_boron_search_invalid():
    settings = openmc.Settings()
    with pytest.raises(ValueError):
        settings.boron_search = {'initial': -1.0}
    with pytest.raises(ValueError):
        settings.boron_search = {'k_to_ppm': 0.0}
    with pytest.raises(ValueError):
        settings.boron_search = {'b10_fraction': 1.5}
    with pytest.raises(ValueError):
        settings.boron_search = {'gain': 0.1}
