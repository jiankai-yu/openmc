"""Critical control rod position search during the eigenvalue iterations."""

from ctypes import c_bool, c_double, c_int, c_int32, c_size_t, POINTER, byref

import numpy as np
from uncertainties import ufloat

from . import _dll
from .error import _error_handler

__all__ = ['rod_search', 'rod_search_settings', 'critical_rod_position',
           'rod_search_history', 'rod_position', 'set_rod_position']

_dll.openmc_rod_search_set.argtypes = [
    c_bool, POINTER(c_int32), c_int32, c_int] + [c_double] * 7
_dll.openmc_rod_search_set.restype = c_int
_dll.openmc_rod_search_set.errcheck = _error_handler
_dll.openmc_rod_search_get.argtypes = [
    POINTER(c_bool), POINTER(POINTER(c_int32)), POINTER(c_int32),
    POINTER(c_int)] + [POINTER(c_double)] * 7
_dll.openmc_rod_search_get.restype = c_int
_dll.openmc_rod_search_get.errcheck = _error_handler
_dll.openmc_rod_search_result.argtypes = [
    POINTER(c_double), POINTER(c_double), POINTER(c_double)]
_dll.openmc_rod_search_result.restype = c_int
_dll.openmc_rod_search_result.errcheck = _error_handler
_dll.openmc_rod_search_history.argtypes = [
    POINTER(POINTER(c_double)), POINTER(c_size_t)]
_dll.openmc_rod_search_history.restype = c_int
_dll.openmc_rod_search_history.errcheck = _error_handler
_dll.openmc_set_rod_position.argtypes = [c_double]
_dll.openmc_set_rod_position.restype = c_int
_dll.openmc_set_rod_position.errcheck = _error_handler

_AXES = 'xyz'
_FLOAT_KEYS = ('initial', 'lower', 'upper', 'k_target', 'gain', 'direction',
               'max_step')


def rod_search_settings():
    """Settings of the critical rod position search

    Returns
    -------
    dict
        'active', 'cells' (cell IDs), 'axis' ('x', 'y' or 'z'), 'initial'
        [cm], 'limits' ([cm], [cm]), 'k_target', 'gain' [cm/pcm],
        'direction' (+1 if a positive displacement withdraws the rods) and
        'max_step' [cm]

    """
    active = c_bool()
    ids = POINTER(c_int32)()
    n = c_int32()
    axis = c_int()
    values = [c_double() for _ in _FLOAT_KEYS]
    _dll.openmc_rod_search_get(byref(active), byref(ids), byref(n),
                               byref(axis), *[byref(v) for v in values])
    v = dict(zip(_FLOAT_KEYS, (x.value for x in values)))
    return {'active': active.value,
            'cells': [ids[i] for i in range(n.value)],
            'axis': _AXES[axis.value], 'initial': v['initial'],
            'limits': (v['lower'], v['upper']), 'k_target': v['k_target'],
            'gain': v['gain'], 'direction': int(v['direction']),
            'max_step': v['max_step']}


def rod_search(active=True, cells=None, axis=None, initial=None, limits=None,
               k_target=None, gain=None, direction=None, max_step=None):
    """Turn on or configure the critical rod position search

    The cells of the control group are moved together along the axis; their
    displacement is counted from the translations they have when first
    selected. The search takes effect at the next :func:`openmc.lib.run`
    (or :func:`openmc.lib.simulation_init`). Options that are not given keep
    their current values.

    Parameters
    ----------
    active : bool
        Whether to search the rod position
    cells : iterable of int or openmc.lib.Cell, optional
        Cells filled with the rod universes, moved together
    axis : {'x', 'y', 'z'}, optional
        Axis of the motion
    initial : float, optional
        Initial displacement [cm]
    limits : tuple of float, optional
        Lower and upper limits of the displacement [cm]
    k_target : float, optional
        Target k-effective
    gain : float, optional
        Gain of the correction [cm per pcm], about the inverse of the largest
        differential rod worth
    direction : {1, -1}, optional
        1 if a positive displacement withdraws the rods (raises k)
    max_step : float, optional
        Largest move in one generation [cm]

    """
    s = rod_search_settings()
    if cells is not None:
        s['cells'] = [getattr(c, 'id', c) for c in cells]
    if axis is not None:
        if axis not in _AXES:
            raise ValueError(f'Invalid rod search axis "{axis}".')
        s['axis'] = axis
    if limits is not None:
        s['limits'] = tuple(limits)
    for key, value in (('initial', initial), ('k_target', k_target),
                       ('gain', gain), ('direction', direction),
                       ('max_step', max_step)):
        if value is not None:
            s[key] = value
    ids = (c_int32 * len(s['cells']))(*s['cells'])
    _dll.openmc_rod_search_set(
        bool(active), ids, len(s['cells']), _AXES.index(s['axis']),
        s['initial'], s['limits'][0], s['limits'][1], s['k_target'],
        s['gain'], float(s['direction']), s['max_step'])


def _result():
    pos, err, current = c_double(), c_double(), c_double()
    _dll.openmc_rod_search_result(byref(pos), byref(err), byref(current))
    return pos.value, err.value, current.value


def critical_rod_position():
    """Critical rod displacement of the last eigenvalue calculation

    Returns
    -------
    uncertainties.UFloat
        Average displacement over the active generations [cm] and its
        standard error

    """
    pos, err, _ = _result()
    return ufloat(pos, err)


def rod_position():
    """Current displacement of the control group [cm]"""
    return _result()[2]


def rod_search_history():
    """Displacement [cm] used in each generation of the last calculation

    Returns
    -------
    numpy.ndarray

    """
    ptr = POINTER(c_double)()
    n = c_size_t()
    _dll.openmc_rod_search_history(byref(ptr), byref(n))
    return np.array([ptr[i] for i in range(n.value)])


def set_rod_position(position):
    """Move the control group of the rod search to a displacement

    Parameters
    ----------
    position : float
        Displacement [cm] from the translations the cells had when first
        selected

    """
    _dll.openmc_set_rod_position(float(position))
