"""Critical boron concentration search during the eigenvalue iterations."""

from collections.abc import Iterable
from ctypes import c_bool, c_double, c_int, c_int32, c_size_t, POINTER, byref

import numpy as np
from uncertainties import ufloat

from . import _dll
from .error import _error_handler

__all__ = ['boron_search', 'boron_search_settings', 'critical_boron',
           'boron_search_history', 'boron_concentration',
           'set_boron_concentration']

_dll.openmc_boron_search_set.argtypes = [
    c_bool, c_double, c_double, c_double, c_double, POINTER(c_int32), c_int32]
_dll.openmc_boron_search_set.restype = c_int
_dll.openmc_boron_search_set.errcheck = _error_handler
_dll.openmc_boron_search_get.argtypes = [
    POINTER(c_bool), POINTER(c_double), POINTER(c_double), POINTER(c_double),
    POINTER(c_double), POINTER(POINTER(c_int32)), POINTER(c_int32)]
_dll.openmc_boron_search_get.restype = c_int
_dll.openmc_boron_search_get.errcheck = _error_handler
_dll.openmc_boron_search_result.argtypes = [
    POINTER(c_double), POINTER(c_double), POINTER(c_double)]
_dll.openmc_boron_search_result.restype = c_int
_dll.openmc_boron_search_result.errcheck = _error_handler
_dll.openmc_boron_search_history.argtypes = [
    POINTER(POINTER(c_double)), POINTER(c_size_t)]
_dll.openmc_boron_search_history.restype = c_int
_dll.openmc_boron_search_history.errcheck = _error_handler
_dll.openmc_set_boron_concentration.argtypes = [c_double]
_dll.openmc_set_boron_concentration.restype = c_int
_dll.openmc_set_boron_concentration.errcheck = _error_handler

_B10_NATURAL = 0.184309848289843


def boron_search_settings():
    """Settings of the critical boron concentration search

    Returns
    -------
    dict
        'active', 'initial' [ppm], 'k_to_ppm' [ppm/pcm], 'k_target',
        'b10_fraction' and 'materials' (material IDs; empty for all
        materials with H1, O16 and B10)

    """
    active = c_bool()
    values = [c_double() for _ in range(4)]
    ids = POINTER(c_int32)()
    n = c_int32()
    _dll.openmc_boron_search_get(byref(active), *[byref(v) for v in values],
                                 byref(ids), byref(n))
    initial, k_to_ppm, k_target, b10 = (v.value for v in values)
    return {'active': active.value, 'initial': initial, 'k_to_ppm': k_to_ppm,
            'k_target': k_target, 'b10_fraction': b10,
            'materials': [ids[i] for i in range(n.value)]}


def boron_search(active=True, initial=None, k_to_ppm=None, k_target=None,
                 b10_fraction=None, materials=None):
    """Turn on or configure the critical boron concentration search

    The search takes effect at the next :func:`openmc.lib.run` (or
    :func:`openmc.lib.simulation_init`). Options that are not given keep
    their current values.

    Parameters
    ----------
    active : bool
        Whether to search the boron concentration
    initial : float, optional
        Initial concentration [ppm of the water mass]
    k_to_ppm : float, optional
        Gain of the correction [ppm per pcm]
    k_target : float, optional
        Target k-effective
    b10_fraction : float, optional
        Mass fraction of B10 in boron
    materials : iterable of int or openmc.lib.Material, optional
        Materials of the search (empty: all with H1, O16 and B10)

    """
    s = boron_search_settings()
    if initial is not None:
        s['initial'] = initial
    if k_to_ppm is not None:
        s['k_to_ppm'] = k_to_ppm
    if k_target is not None:
        s['k_target'] = k_target
    if b10_fraction is not None:
        s['b10_fraction'] = b10_fraction
    if materials is not None:
        s['materials'] = [getattr(m, 'id', m) for m in materials]
    ids = (c_int32 * len(s['materials']))(*s['materials'])
    _dll.openmc_boron_search_set(bool(active), s['initial'], s['k_to_ppm'],
                                 s['k_target'], s['b10_fraction'], ids,
                                 len(s['materials']))


def critical_boron():
    """Critical boron concentration of the last eigenvalue calculation

    Returns
    -------
    uncertainties.UFloat
        Average concentration over the active generations [ppm] and its
        standard error

    """
    ppm, err, current = c_double(), c_double(), c_double()
    _dll.openmc_boron_search_result(byref(ppm), byref(err), byref(current))
    return ufloat(ppm.value, err.value)


def boron_concentration():
    """Current boron concentration of the search materials [ppm]"""
    ppm, err, current = c_double(), c_double(), c_double()
    _dll.openmc_boron_search_result(byref(ppm), byref(err), byref(current))
    return current.value


def boron_search_history():
    """Concentration [ppm] used in each generation of the last calculation

    Returns
    -------
    numpy.ndarray

    """
    ptr = POINTER(c_double)()
    n = c_size_t()
    _dll.openmc_boron_search_history(byref(ptr), byref(n))
    return np.array([ptr[i] for i in range(n.value)])


def set_boron_concentration(ppm):
    """Set the boron concentration of the search materials

    The B10 and B11 atom densities of the materials of the search (see
    :func:`boron_search`) are set for a boron mass of ppm*1e-6 per water
    mass (H and O isotopes).

    Parameters
    ----------
    ppm : float
        Boron concentration [ppm]

    """
    _dll.openmc_set_boron_concentration(float(ppm))
