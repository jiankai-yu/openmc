"""Settings and results of the on-the-fly control rod position search."""

import numpy as np
import pytest

import openmc


def test_rod_search_roundtrip(run_in_tmpdir):
    rod = openmc.Cell(cell_id=12)
    settings = openmc.Settings()
    settings.rod_search = {'cells': [rod, 14], 'axis': 'z', 'initial': -5.0,
                           'limits': (-50.0, 50.0), 'k_target': 1.001,
                           'gain': 0.002, 'direction': -1, 'max_step': 2.0}
    assert settings.rod_search['cells'] == [12, 14]
    settings.export_to_xml()
    new = openmc.Settings.from_xml()
    assert new.rod_search == {'cells': [12, 14], 'axis': 'z',
                              'initial': -5.0, 'limits': (-50.0, 50.0),
                              'k_target': 1.001, 'gain': 0.002,
                              'direction': -1, 'max_step': 2.0}

    settings.rod_search = {'cells': [3]}
    settings.export_to_xml()
    assert openmc.Settings.from_xml().rod_search == {'cells': [3]}
    settings.rod_search = None
    settings.export_to_xml()
    assert openmc.Settings.from_xml().rod_search is None


def test_rod_search_invalid():
    settings = openmc.Settings()
    with pytest.raises(ValueError):
        settings.rod_search = {'axis': 'z'}
    with pytest.raises(ValueError):
        settings.rod_search = {'cells': [1], 'axis': 'r'}
    with pytest.raises(ValueError):
        settings.rod_search = {'cells': [1], 'limits': (10.0, -10.0)}
    with pytest.raises(ValueError):
        settings.rod_search = {'cells': [1], 'limits': (0.0, 10.0),
                               'initial': 20.0}
    with pytest.raises(ValueError):
        settings.rod_search = {'cells': [1], 'gain': 0.0}
    with pytest.raises(ValueError):
        settings.rod_search = {'cells': [1], 'direction': 2}
    with pytest.raises(ValueError):
        settings.rod_search = {'cells': [1], 'speed': 1.0}


def test_lib_rod_search_settings():
    import openmc.lib
    old = openmc.lib.rod_search_settings()
    try:
        openmc.lib.rod_search(cells=[4, 5], axis='x', initial=1.0,
                              limits=(-2.0, 3.0), gain=0.004)
        s = openmc.lib.rod_search_settings()
        assert s['active'] and s['cells'] == [4, 5] and s['axis'] == 'x'
        assert s['limits'] == (-2.0, 3.0) and s['gain'] == 0.004
        # options not given keep their values
        openmc.lib.rod_search(k_target=1.002, direction=-1)
        s = openmc.lib.rod_search_settings()
        assert s['initial'] == 1.0 and s['k_target'] == 1.002
        assert s['direction'] == -1
        with pytest.raises(openmc.exceptions.InvalidArgumentError):
            openmc.lib.rod_search(initial=10.0)
        with pytest.raises(openmc.exceptions.InvalidArgumentError):
            openmc.lib.rod_search(gain=-1.0)
        openmc.lib.rod_search(active=False)
        assert not openmc.lib.rod_search_settings()['active']
        with pytest.raises(openmc.exceptions.InvalidArgumentError):
            openmc.lib.critical_rod_position()
    finally:
        if old['cells']:
            openmc.lib.rod_search(old['active'], old['cells'], old['axis'],
                                  old['initial'], old['limits'],
                                  old['k_target'], old['gain'],
                                  old['direction'], old['max_step'])
        else:
            openmc.lib.rod_search(active=False)


def test_depletion_rod_results():
    import openmc.deplete as dep
    from uncertainties import ufloat

    r = dep.OperatorResult(ufloat(1.0, 0.001), None)
    assert r.boron is None and r.rod is None
    r = dep.OperatorResult(ufloat(1.0, 0.001), None, rod=ufloat(-7.9, 0.2))
    assert r.rod.nominal_value == -7.9

    class _Step:
        def __init__(self, t, rod):
            self.time = [t, t]
            self.rod = rod

    results = dep.Results.__new__(dep.Results)
    list.__init__(results, [_Step(0.0, (-7.9, 0.2)),
                            _Step(86400.0, (-6.5, 0.3)),
                            _Step(2 * 86400.0, None)])
    t, z = results.get_rod_position('d')
    assert np.allclose(t, [0.0, 1.0, 2.0])
    assert np.allclose(z[:2], [[-7.9, 0.2], [-6.5, 0.3]])
    assert np.all(np.isnan(z[2]))
