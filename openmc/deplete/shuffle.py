"""Fuel shuffling (refueling) between depletion cycles.

The assemblies of a core lattice are labelled on a core map. At the end of a
cycle, the depleted compositions of each assembly are moved to the positions
given by a reload map, optionally rotated or reflected; fresh assemblies are
loaded and the others discharged. This follows the refueling module of the
Monte Carlo code MCS (initial-core / reloaded-core maps of assembly labels,
rotation of the assemblies, reflections for the symmetry of partial cores).

"""
from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass, field
import re

import openmc
import openmc.checkvalue as cv

__all__ = ['FuelShuffle', 'ShuffleReport']

_ROTATIONS = (0, 90, 180, 270)
_FLIPS = (None, 'x', 'y')
_LATTICE_TOKEN = re.compile(r'l(\d+)\(([-\d,]+)\)')


def _rotate(index, shape, rotation):
    """Index after a counter-clockwise rotation (as seen from +z) of a
    lattice, x and y counted from the lower left"""
    x, y = index[0], index[1]
    nx, ny = shape
    for _ in range((rotation % 360) // 90):
        x, y = ny - 1 - y, x
        nx, ny = ny, nx
    return (x, y) + tuple(index[2:])


def _flip(index, shape, flip):
    x, y = index[0], index[1]
    if flip == 'x':
        x = shape[0] - 1 - x
    elif flip == 'y':
        y = shape[1] - 1 - y
    return (x, y) + tuple(index[2:])


def transform_index(index, shape, rotation=0, flip=None):
    """Lattice index of an assembly element after a reflection followed by
    a rotation (the transformation applied to a loaded assembly)"""
    return _rotate(_flip(index, shape, flip), shape, rotation)


@dataclass
class ShuffleReport:
    """Result of a shuffle.

    Attributes
    ----------
    loading : dict of str to str
        Name of the assembly in each position after the shuffle. Assemblies
        keep their names through the cycles (the label of their first
        position; fresh ones are named '<key>-c<cycle>-<n>').
    moves : list of tuple
        (target position, source position or fresh key, rotation, flip)
    discharged : dict of str to dict
        Discharged assemblies by the position they leave: {location in the
        assembly: openmc.Material} at the end of the cycle
    discharged_names : dict of str to str
        Name of each discharged assembly by position
    fima : dict of str to float
        Fissions per initial metal atom [%] of each assembly at the end of
        the cycle, by assembly name (from the heavy-metal atoms, Z >= 90)

    """
    loading: dict = field(default_factory=dict)
    moves: list = field(default_factory=list)
    discharged: dict = field(default_factory=dict)
    discharged_names: dict = field(default_factory=dict)
    fima: dict = field(default_factory=dict)

    def __repr__(self):
        return (f'<ShuffleReport: {len(self.moves)} positions loaded, '
                f'{len(self.discharged)} assemblies discharged>')


class FuelShuffle:
    """Refueling of a core lattice between depletion cycles.

    Each labelled position of the core lattice holds an assembly whose
    depletable materials are distinct objects (see
    :meth:`openmc.Model.differentiate_depletable_mats`). A material is
    identified by its position in the core and its location inside the
    assembly (the rest of its path through the geometry), so that a moved
    assembly brings each of its materials to the corresponding location of
    the new position, after an optional reflection and rotation of the
    assembly lattice. Depletable materials outside the labelled positions
    are left as they are.

    Parameters
    ----------
    model : openmc.Model
        Model whose depletable materials are differentiated
    core_lattice : openmc.RectLattice
        Lattice of the core (2D, or 3D with one axial level)
    core_map : sequence of sequence of str
        Label of each position, rows from the top as in
        :attr:`openmc.RectLattice.universes`; '-' or None for positions that
        are not refuelled (reflector, baffle...)

    Attributes
    ----------
    positions : dict of str to tuple of int
        Lattice index (x, y from the lower left) of each label
    assemblies : dict of str to dict
        Materials of each position: {location in the assembly: Material}
    initial : dict of str to dict
        Copies of the materials of each position at construction
    loading : dict of str to str
        Name of the assembly in each position
    cycle : int
        Number of shuffles done

    """

    def __init__(self, model, core_lattice, core_map):
        cv.check_type('core lattice', core_lattice, openmc.RectLattice)
        self.model = model
        self.lattice = core_lattice
        shape = tuple(core_lattice.shape)
        if len(shape) == 3 and shape[2] != 1:
            raise ValueError('The core lattice must have one axial level.')
        self.positions = {}
        for (ix, iy), label in self._grid(core_map, 'core map').items():
            if label in (None, '-'):
                continue
            label = str(label)
            if label in self.positions:
                raise ValueError(f'Label {label} is used twice.')
            self.positions[label] = (ix, iy)
        by_index = {v: k for k, v in self.positions.items()}

        # Depletable materials by position and location in the assembly
        model.geometry.determine_paths()
        self.assemblies = {label: {} for label in self.positions}
        token = f'l{core_lattice.id}('
        for mat in model.materials:
            if not mat.depletable:
                continue
            if not any(token in p for p in mat.paths):
                continue
            if len(mat.paths) != 1:
                raise ValueError(
                    f'Material {mat.id} fills {len(mat.paths)} locations; '
                    'differentiate the depletable materials first.')
            _, rest = mat.paths[0].split(token, 1)
            index, location = rest.split(')', 1)
            index = tuple(int(i) for i in index.split(','))[:2]
            label = by_index.get(index)
            if label is not None:
                # Location in the assembly, without the material itself
                location = re.sub(r'->m\d+$', '', location.lstrip('->'))
                self.assemblies[label][location] = mat
        empty = [lab for lab, mats in self.assemblies.items() if not mats]
        if empty:
            raise ValueError('No depletable material in positions: ' +
                             ', '.join(empty))

        self.initial = {label: {loc: deepcopy(m) for loc, m in mats.items()}
                        for label, mats in self.assemblies.items()}
        self.loading = {label: label for label in self.positions}
        self._hm_initial = {label: self._hm_atoms(mats)
                            for label, mats in self.initial.items()}
        self.cycle = 0

    # ------------------------------------------------------------ helpers
    def _grid(self, grid, name):
        """Entries of a core-shaped map keyed by lattice index (x, y)"""
        rows = [list(r) for r in grid]
        nx, ny = self.lattice.shape[0], self.lattice.shape[1]
        if len(rows) != ny or any(len(r) != nx for r in rows):
            raise ValueError(f'The {name} must have {ny} rows of {nx} '
                             'entries.')
        return {(ix, ny - 1 - row): v for row, values in enumerate(rows)
                for ix, v in enumerate(values)}

    def _lattice_shape(self, lattice_id):
        lat = self.model.geometry.get_all_lattices().get(lattice_id)
        if not isinstance(lat, openmc.RectLattice):
            raise ValueError('Only rectangular assembly lattices can be '
                             'rotated or reflected.')
        return tuple(lat.shape[:2])

    def _source_location(self, location, rotation, flip):
        """Location in the loaded assembly of the material that ends up at
        the given location of the position (inverse transformation of the
        assembly lattice index)"""
        if rotation == 0 and flip is None:
            return location
        m = _LATTICE_TOKEN.search(location)
        if m is None:
            raise ValueError('Rotating or reflecting an assembly needs an '
                             'assembly lattice.')
        lat_id = int(m.group(1))
        shape = self._lattice_shape(lat_id)
        index = tuple(int(i) for i in m.group(2).split(','))
        src = _flip(_rotate(index, shape, -rotation), shape, flip)
        new = f'l{lat_id}(' + ','.join(str(i) for i in src) + ')'
        return location[:m.start()] + new + location[m.end():]

    @staticmethod
    def _hm_atoms(mats):
        """Heavy metal atoms (Z >= 90) of a set of materials"""
        total = 0.0
        for mat in mats.values():
            vol = mat.volume if mat.volume is not None else 1.0
            for nuc, dens in mat.get_nuclide_atom_densities().items():
                if openmc.data.zam(nuc)[0] >= 90:
                    total += dens * 1e24 * vol
        return total

    def _compositions(self, results, compositions):
        """Compositions at the end of the cycle by material ID"""
        mats = [m for mats in self.assemblies.values() for m in mats.values()]
        if results is not None:
            if not isinstance(results, openmc.deplete.Results):
                results = openmc.deplete.Results(results)
            step = results[-1]
            return {m.id: step.get_material(str(m.id)) for m in mats}
        if compositions is not None:
            if isinstance(compositions, Mapping):
                return {int(k): v for k, v in compositions.items()}
            return {m.id: m for m in compositions}
        return {m.id: deepcopy(m) for m in mats}

    @staticmethod
    def _assign(target, source):
        """Give the target material the nuclide densities of the source"""
        dens = source.get_nuclide_atom_densities()
        for nuc in list(target.get_nuclide_densities()):
            target.remove_nuclide(nuc)
        for nuc, value in dens.items():
            if value > 0.0:
                target.add_nuclide(nuc, value)
        target.set_density('sum')

    def _fresh(self, key, fresh, label):
        value = fresh.get(key, label if key == 'NEW' else None)
        if value is None:
            raise ValueError(f'Unknown label or fresh assembly: {key}')
        if isinstance(value, str):
            if value not in self.initial:
                raise ValueError(f'Unknown label for fresh fuel: {value}')
            return self.initial[value]
        if isinstance(value, openmc.Material):
            return {loc: value for loc in self.assemblies[label]}
        if isinstance(value, Mapping):
            return dict(value)
        raise TypeError(f'Invalid fresh assembly for {key}.')

    # ------------------------------------------------------------ shuffle
    def shuffle(self, reload_map, results=None, compositions=None,
                rotation=None, flip=None, fresh=None):
        """Load the core for the next cycle.

        The materials of the model are updated in place; a depletion
        operator created afterwards (e.g.
        :class:`openmc.deplete.CoupledOperator`) starts from them.

        Parameters
        ----------
        reload_map : sequence of sequence of str
            For each position (same layout as the core map): the label of the
            position whose assembly is moved there, a key of ``fresh`` (or
            'NEW') for a fresh assembly, or '-' to leave the position as it
            is. Unlabelled positions must be '-' or None.
        results : openmc.deplete.Results or path-like, optional
            Depletion results of the cycle; the compositions of the last
            step are used
        compositions : dict or iterable of openmc.Material, optional
            Compositions by material ID, if no results are given; default
            the current compositions of the model
        rotation : sequence of sequence of int, optional
            Rotation of the assembly loaded in each position: 0, 90, 180 or
            270 degrees, counter-clockwise as seen from +z
        flip : sequence of sequence of str, optional
            Reflection of the loaded assembly, applied before the rotation:
            'x' (x -> -x), 'y' (y -> -y), or '-' / None. Reflections map
            assemblies between the quadrants of partial-core models.
        fresh : dict, optional
            Fresh assemblies by key: an openmc.Material (composition of all
            depletable materials of the assembly), a dict {location in the
            assembly: Material}, or a label whose initial assembly (at the
            construction of this object) is used. 'NEW' defaults to the
            initial assembly of the position being loaded.

        Returns
        -------
        ShuffleReport

        """
        reload = self._grid(reload_map, 'reload map')
        rot = self._grid(rotation, 'rotation') if rotation is not None else {}
        flp = self._grid(flip, 'flip') if flip is not None else {}
        fresh = dict(fresh or {})
        labelled = set(self.positions.values())
        for idx, v in reload.items():
            if v not in (None, '-') and idx not in labelled:
                raise ValueError(f'Reload entry {v} at the unlabelled '
                                 f'position {idx}.')

        comp = self._compositions(results, compositions)
        old = {label: {loc: comp[m.id] for loc, m in mats.items()}
               for label, mats in self.assemblies.items()}
        report = ShuffleReport()
        for label, mats in old.items():
            name = self.loading[label]
            hm0 = self._hm_initial.get(name)
            if hm0:
                report.fima[name] = 100.0 * (1.0 - self._hm_atoms(mats) / hm0)

        new_loading = dict(self.loading)
        used, plan, n_fresh = set(), {}, 0
        for label, idx in self.positions.items():
            src = reload.get(idx)
            src = '-' if src is None else str(src)
            r = int(rot.get(idx) or 0) if rot.get(idx) != '-' else 0
            f = flp.get(idx)
            f = None if f in (None, '-', 'None', '') else str(f)
            cv.check_value('rotation', r, _ROTATIONS)
            cv.check_value('flip', f, _FLIPS)
            if src == '-':
                if r or f:
                    raise ValueError(f'Position {label} is kept but rotated '
                                     'or reflected.')
                continue
            if src in self.positions:
                if src in used:
                    raise ValueError(f'The assembly of {src} is loaded twice.')
                used.add(src)
                source = old[src]
                new_loading[label] = self.loading[src]
            else:
                source = self._fresh(src, fresh, label)
                n_fresh += 1
                name = f'{src}-c{self.cycle + 1}-{n_fresh}'
                new_loading[label] = name
                self._hm_initial[name] = self._hm_atoms(source)
            mapping = {}
            for loc in self.assemblies[label]:
                sloc = self._source_location(loc, r, f)
                if sloc not in source:
                    raise ValueError(
                        f'The assembly loaded in {label} has no material at '
                        f'{sloc}: assemblies of different designs.')
                mapping[loc] = source[sloc]
            plan[label] = mapping
            report.moves.append((label, src, r, f))

        kept = [lab for lab in used if lab not in plan]
        if kept:
            raise ValueError('Assemblies moved from positions that are kept: '
                             + ', '.join(sorted(kept)))

        # Apply once all sources are known (sources are also targets)
        for label, mapping in plan.items():
            for loc, source in mapping.items():
                self._assign(self.assemblies[label][loc], source)

        for label in plan:
            if label not in used:
                report.discharged[label] = old[label]
                report.discharged_names[label] = self.loading[label]
        self.loading = new_loading
        report.loading = dict(new_loading)
        self.cycle += 1
        return report

    def assembly_map(self, values, fill='-'):
        """Arrange per-position values on the core map (rows from the top).

        Parameters
        ----------
        values : dict of str to object
            Value of each position label
        fill : object
            Value of unlabelled positions

        Returns
        -------
        list of list

        """
        nx, ny = self.lattice.shape[0], self.lattice.shape[1]
        out = [[fill] * nx for _ in range(ny)]
        for label, (ix, iy) in self.positions.items():
            if label in values:
                out[ny - 1 - iy][ix] = values[label]
        return out
