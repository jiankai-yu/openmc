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


def test_lib_boron_search_settings():
    import openmc.lib
    old = openmc.lib.boron_search_settings()
    try:
        openmc.lib.boron_search(initial=1200.0, k_to_ppm=0.08, materials=[3])
        s = openmc.lib.boron_search_settings()
        assert s['active']
        assert s['initial'] == 1200.0
        assert s['k_to_ppm'] == 0.08
        assert s['materials'] == [3]
        # options not given keep their values
        openmc.lib.boron_search(k_target=1.001)
        s = openmc.lib.boron_search_settings()
        assert s['initial'] == 1200.0 and s['k_target'] == 1.001
        with pytest.raises(openmc.exceptions.InvalidArgumentError):
            openmc.lib.boron_search(k_to_ppm=-1.0)
        openmc.lib.boron_search(active=False)
        assert not openmc.lib.boron_search_settings()['active']
        with pytest.raises(openmc.exceptions.InvalidArgumentError):
            openmc.lib.critical_boron()
    finally:
        openmc.lib.boron_search(old['active'], old['initial'],
                                old['k_to_ppm'], old['k_target'],
                                old['b10_fraction'], old['materials'])


def test_depletion_boron_results():
    import numpy as np
    import openmc.deplete as dep
    from uncertainties import ufloat

    # OperatorResult carries the critical boron, None by default
    assert dep.OperatorResult(ufloat(1.0, 0.001), None).boron is None
    r = dep.OperatorResult(ufloat(1.0, 0.001), None, ufloat(1500.0, 5.0))
    assert r.boron.nominal_value == 1500.0

    class _Step:
        def __init__(self, t, boron):
            self.time = [t, t]
            self.boron = boron

    results = dep.Results.__new__(dep.Results)
    list.__init__(results, [_Step(0.0, (1500.0, 5.0)),
                            _Step(86400.0, (1400.0, 4.0)),
                            _Step(2 * 86400.0, None)])
    t, b = results.get_boron_concentration('d')
    assert np.allclose(t, [0.0, 1.0, 2.0])
    assert np.allclose(b[:2], [[1500.0, 5.0], [1400.0, 4.0]])
    assert np.all(np.isnan(b[2]))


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
