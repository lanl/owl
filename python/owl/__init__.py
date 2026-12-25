#
# © 2026. Triad National Security, LLC. All rights reserved.
#
# Python interface to the modeling solvers of OWL.
#
# The Fortran libraries (libowl2.so and libowl3.so) do the modeling; this package is a ctypes
# wrapper around them and does not reimplement any algorithm.
#
# Usage:
#
#     import numpy as np
#     import owl
#
#     s = owl.elastic2(vp=vp, vs=vs, rho=rho, dx=10, dz=10, tmax=2, data_dt=2e-3)
#     s.source(x=1000, z=20, f0=10, amp=1e6)
#     s.receivers(x=np.arange(0, 2001, 20), z=0)
#     s.forward()
#
#     vz = s.data_z       # numpy array, shape (nt, nr)
#
# The parameter names are those of the parameter files (see doc/README.md). python/README.md
# describes the differences from the parameter files and the results.
#

import atexit
import ctypes
import difflib
import os
import sys
import tempfile
import threading
import warnings

import numpy as np


__all__ = ['acoustic2', 'acoustic3', 'elastic2', 'elastic3', 'tti2', 'tti3']

# Allowed values of the string parameters
_choices = {
    'anisotropy_type': ['iso', 'thomsen', 'a-t', 'cij'],
    'free_surface_method': ['refined-mesh', 'energy-preserving'],
    'medium_average': ['layered', 'arithmetic'],
    'topo_interp': ['nearest', 'linear', 'mba', 'biharmonic', 'cubic', 'hermite', 'pchip']}

_wavelets = ['ricker', 'gaussian', 'gaussian_deriv', 'gaussian_deriv1', 'gaussian_deriv_deriv',
             'gaussian_deriv2', 'gaussian_deriv_deriv_deriv', 'gaussian_deriv3', 'ricker_deriv',
             'ricker_deriv1', 'ormsby', 'morlet', 'cosine', 'custom']

_libs = {}                  # loaded libraries, {2: libowl2.so, 3: libowl3.so}
_tables = {}                # parameters of the solvers, {solver: {name: (kind, default)}}
_lock = threading.Lock()    # a library holds one shot at a time


def _load(dim):
    """Load the library for 2D or 3D and start MPI."""
    if dim in _libs:
        return _libs[dim]
    path = os.path.join(os.environ.get('OWL_LIB') or os.path.dirname(os.path.abspath(__file__)),
                        'libowl%d.so' % dim)
    if not os.path.isfile(path):
        raise OSError('%s not found. Build it with "ruby install.rb python=yes" in owl/src, or set the '
                      'environment variable OWL_LIB to the folder that contains it.' % path)
    lib = ctypes.CDLL(path)
    i, d, s, h = ctypes.c_int, ctypes.c_double, ctypes.c_char_p, ctypes.c_void_p
    ints, floats, doubles = [np.ctypeslib.ndpointer(t, flags='F') for t in (np.int32, np.float32, np.float64)]
    # Results and arguments of the functions
    functions = {
        'start': (None, ints, ints),
        'set_group': (None, i, i, i),
        'finalize': (None,),
        'set_geometry': (None, h, i, d, i, i, doubles, doubles, doubles, doubles),
        'set_source': (None, h, i, s, s, s, i, doubles),
        'get_shape': (None, h, ints),
        'get_data': (None, h, i, i, floats)}
    for solver in ('acoustic_iso', 'elastic_vhtiort', 'elastic_tti'):
        for name, types in {
                'table': (None, i, s),
                'create': (h,),
                'free': (None, h),
                'set_num': (i, h, s, d),
                'set_string': (i, h, s, s),
                'set_array': (i, h, s, i, i, i, floats),
                'geometry': (h, h),
                'forward': (None, h),
                'gather': (h, h, s),
                'state': (None, floats, i, ints, i, ints)}.items():
            functions['%s_%dd_%s' % (solver, dim, name)] = types
    for name, types in functions.items():
        f = getattr(lib, 'owl_' + name)
        f.restype, f.argtypes = types[0], types[1:]
    rank, nrank = np.zeros(1, np.int32), np.zeros(1, np.int32)
    lib.owl_start(rank, nrank)
    atexit.register(lib.owl_finalize)
    lib.rank, lib.nrank, lib.group = int(rank[0]), int(nrank[0]), None
    _libs[dim] = lib
    return lib


def _convert(kind, value):
    """Convert the value of a parameter to the kind that the library needs."""
    if kind == 'logical':
        if not isinstance(value, (bool, np.bool_)):
            raise TypeError('must be True or False')
        return bool(value)
    if kind == 'string':
        if not isinstance(value, str):
            raise TypeError('must be a string')
        return value
    if kind in ('int', 'real'):
        if isinstance(value, (bool, np.bool_, str)) or np.ndim(value) > 0:
            raise TypeError('must be a number')
        value = float(value)
        if not np.isfinite(value) or (kind == 'int' and value != int(value)):
            raise ValueError('must be ' + ('an integer' if kind == 'int' else 'finite'))
        return int(value) if kind == 'int' else value
    if kind == 'snaps':
        value = np.atleast_1d(np.asarray(value, dtype=np.float64))
        if value.tolist() != [-1.0] and not (value.shape == (3,) and np.isfinite(value).all()
                                             and 0 <= value[0] <= value[2] and value[1] > 0):
            raise ValueError('must be begin, interval, and end, e.g., [0.1, 0.1, 1.0], or -1 for no snapshots')
        return tuple(value.tolist())
    # An own copy, in the order of the Fortran arrays
    return np.array(value, dtype=np.float32 if kind == 'model' else np.float64, order='F')


def _columns(**values):
    """Broadcast numbers and 1D arrays to 1D arrays of the same length."""
    for name, v in values.items():
        values[name] = np.atleast_1d(np.asarray(v, dtype=np.float64))
        if values[name].ndim > 1 or not np.isfinite(values[name]).all():
            raise ValueError('%s must be a finite number or a 1D array of finite numbers' % name)
    if len({v.size for v in values.values() if v.size != 1}) > 1:
        raise ValueError('Different numbers of values: '
                         + ', '.join('%s %d' % (name, v.size) for name, v in values.items() if v.size != 1))
    return dict(zip(values, [np.array(v) for v in np.broadcast_arrays(*values.values())]))


class _Solver:

    _solver = None      # name of the Fortran solver
    _dim = None         # 2 or 3
    _data = None        # available data components
    _snap = None        # components of the wavefield snapshots

    def __init__(self, **parameters):
        self._values = {}           # parameters set by the user
        self._results = {}          # results of the last run
        self._source = None
        self._receivers = None
        for name, value in parameters.items():
            setattr(self, name, value)

    # ------------------------------------------------------------------------------------------
    # Parameters and results as attributes

    @property
    def _axes(self):
        return ('nz', 'nx') if self._dim == 2 else ('nz', 'ny', 'nx')

    @property
    def _table(self):
        """Parameters with their kinds and defaults, {name: (kind, default)}."""
        solver = '%s_%dd' % (self._solver, self._dim)
        if solver not in _tables:
            text = ctypes.create_string_buffer(65536)
            getattr(_load(self._dim), 'owl_%s_table' % solver)(len(text), text)
            convert = {'int': int, 'real': float, 'logical': lambda v: v == '1', 'string': str}
            table = {}
            for entry in text.value.decode().split(';')[:-1]:
                name, kind, default = entry.split(' ')
                table[name] = kind, convert[kind](default) if kind in convert else None
            # Without a folder from the user, the files go to a temporary one
            table['dir_synthetic'] = table['dir_snapshot'] = 'string', None
            # As in the parameter files; the solver has the list of the times instead
            table['snaps'] = 'snaps', (-1.0,)
            # Parameters that are not in the solver type
            table['id'] = 'int', 1
            table['f0_factor'] = 'real', 1.0
            table['data_name'] = 'data_name', 'p' if 'p' in self._data else self._data
            if self._dim == 3:
                table['rankx'] = table['ranky'] = table['rankz'] = 'int', 1
            if 'file_topo' in table:
                table['topo'] = 'topo', None
            _tables[solver] = table
        return _tables[solver]

    @property
    def _outputs(self):
        return (['data_' + c for c in self._data] + ['data_t']
                + ['snap_' + c for c in self._snap] + ['snap_t', 'dt_used'])

    def _unknown(self, name):
        text = '%s has no parameter "%s"' % (type(self).__name__, name)
        close = difflib.get_close_matches(name, list(self._table) + self._outputs, 1)
        return text + ('. Did you mean "%s"?' % close[0] if close else '')

    def __setattr__(self, name, value):
        if name.startswith('_'):
            object.__setattr__(self, name, value)
            return
        if name in self._outputs:
            raise AttributeError('%s is a result of forward() and cannot be set' % name)
        if name not in self._table:
            raise AttributeError(self._unknown(name))
        if value is None:
            # Back to the default
            self._values.pop(name, None)
            return
        kind = self._table[name][0]
        try:
            if kind == 'data_name':
                names = [c for c in value if c not in ', ']
                if not names or not set(names) <= set(self._data):
                    raise ValueError('must be a selection of ' + ', '.join(self._data))
                value = ''.join(c for c in self._data if c in names)
            else:
                value = _convert(kind, value)
            if name in _choices and value not in _choices[name]:
                raise ValueError('must be one of ' + ', '.join(_choices[name]))
            if kind == 'model' and value.ndim not in (0, self._dim):
                raise ValueError('must be a number or an array of the shape (%s)' % ', '.join(self._axes))
        except (TypeError, ValueError) as e:
            raise type(e)('%s.%s: %s' % (type(self).__name__, name, e)) from None
        self._values[name] = value

    def __getattr__(self, name):
        # Python calls this function only if there is no regular attribute with this name
        if name.startswith('_'):
            raise AttributeError(name)
        if name in self._results:
            return self._results[name]
        if name in self._values:
            return self._values[name]
        if name in self._axes:
            shape = self._shape()
            return shape[self._axes.index(name)] if shape else 0
        if name in self._table:
            return self._table[name][1]
        if name in self._outputs:
            raise AttributeError('%s is not available. Call forward() first%s.' % (name, {
                'data': ', with the component in data_name', 'snap': ', with snaps'}.get(name[:4], '')))
        raise AttributeError(self._unknown(name))

    def __dir__(self):
        return [n for n in object.__dir__(self) if not n.startswith('_')] + list(self._table) + self._outputs

    # ------------------------------------------------------------------------------------------
    # Sources and receivers

    def source(self, *, x, z, f0, y=None, mechanism=None, wavelet=None, amp=1.0, t0=0.0, polar=0.0,
               azimuth=0.0, mt=None, stf=None, ormsby_freqs=None, morlet_cycle=3):
        """
        Set the source of the shot; it replaces the previous one.

        x, y, z         location; 3D needs y
        f0              frequency of the wavelet (Hz); with stf, its dominant frequency
        mechanism       'explosion' (default), 'force', or 'mt' (elastic media; default if mt is given)
        wavelet         'ricker' (default), 'gaussian', 'gaussian_deriv', 'ricker_deriv', 'ormsby',
                        'morlet', 'cosine', or 'custom' (default if stf is given)
        amp             amplitude; it multiplies the wavelet
        t0              origin time (s)
        polar, azimuth  direction of the force (degrees), with the components sin(polar)*cos(azimuth),
                        sin(polar)*sin(azimuth), and cos(polar) in x, y, and z; z is positive downward
        mt              moment tensor (Mxx, Myy, Mzz, Mxy, Mxz, Myz)
        stf             source time function (t, a); the times increase from 0
        ormsby_freqs    the four corner frequencies (Hz); default (0.01, 0.1, 2.9, 3)*f0
        morlet_cycle    number of cycles of the Morlet wavelet

        x, y, z, f0, amp, t0, polar, and azimuth can be arrays: the ns point sources then act together
        in one shot. mt can have the shape (ns, 6), and a the shape (nt, ns).
        """
        if self._dim == 3 and y is None:
            raise ValueError('A source in 3D needs y')
        v = _columns(x=x, y=0.0 if y is None else y, z=z, f0=f0, amp=amp, t0=t0, polar=polar, azimuth=azimuth)
        ns = v['x'].size
        if ns == 0 or np.any(v['f0'] <= 0):
            raise ValueError('A shot needs at least one point source, with a positive f0')

        mechanism = mechanism or ('explosion' if mt is None else 'mt')
        allowed = ['explosion', 'force'] + ([] if self._solver == 'acoustic_iso' else ['mt'])
        if mechanism not in allowed:
            raise ValueError('mechanism must be one of ' + ', '.join(allowed))
        if (mechanism == 'mt') != (mt is not None):
            raise ValueError('mt and mechanism="mt" need each other')
        if mechanism != 'force' and (np.any(v['polar'] != 0) or np.any(v['azimuth'] != 0)):
            raise ValueError('polar and azimuth need mechanism="force"')

        wavelet = wavelet or ('ricker' if stf is None else 'custom')
        if wavelet not in _wavelets:
            raise ValueError('wavelet must be one of ' + ', '.join(_wavelets))
        if (wavelet == 'custom') != (stf is not None):
            raise ValueError('stf and wavelet="custom" need each other')
        if ormsby_freqs is not None and wavelet != 'ormsby':
            raise ValueError('ormsby_freqs needs wavelet="ormsby"')

        def table(name, value, n):
            value = np.asarray(value, dtype=np.float64)
            if value.shape not in ((n,), (ns, n)) or not np.isfinite(value).all():
                raise ValueError('%s must be finite and have the shape (%d,) or (%d, %d)' % (name, n, ns, n))
            return np.broadcast_to(value, (ns, n))

        mt = table('mt', np.zeros(6) if mt is None else mt, 6)
        if ormsby_freqs is None:
            ormsby_freqs = np.outer(v['f0'], [0.01, 0.1, 2.9, 3.0])
        ormsby_freqs = table('ormsby_freqs', ormsby_freqs, 4)
        if np.any(np.diff(ormsby_freqs) <= 0):
            raise ValueError('ormsby_freqs must increase')
        if stf is not None:
            t, a = [np.asarray(q, dtype=np.float64) for q in stf]
            if t.ndim != 1 or t.size < 2 or a.shape not in ((t.size,), (t.size, ns)):
                raise ValueError('stf must be (t, a), with t of the shape (nt,) and a of the shape (nt,) or (nt, %d)' % ns)
            if t[0] != 0 or np.any(np.diff(t) <= 0) or not np.isfinite(t[-1]) or not np.isfinite(a).all():
                raise ValueError('stf needs finite values and times that increase from 0')
            stf = t, np.broadcast_to(a.reshape(t.size, -1), (t.size, ns)).copy()
        self._source = dict(v, mechanism=mechanism, wavelet=wavelet, stf=stf, morlet_cycle=_convert('int', morlet_cycle),
                            table=np.column_stack(list(v.values()) + [mt, ormsby_freqs]))

    def receivers(self, *, x, z, y=None, weight=1.0):
        """
        Set the receivers of the shot; they replace the previous ones.

        x, y, z     locations (numbers or arrays); 3D needs y
        weight      factors of the traces; 0 gives a zero trace
        """
        if self._dim == 3 and y is None:
            raise ValueError('Receivers in 3D need y')
        v = _columns(x=x, y=0.0 if y is None else y, z=z, weight=weight)
        if v['x'].size == 0:
            raise ValueError('A shot needs at least one receiver')
        self._receivers = v

    # ------------------------------------------------------------------------------------------
    # MPI

    def _groups(self):
        """Library and number of MPI ranks for each shot."""
        lib = _load(self._dim)
        n = 1 if self._dim == 2 else self.rankx*self.ranky*self.rankz
        if n < 1 or lib.nrank % n > 0:
            raise ValueError('Cannot divide %d MPI ranks into groups of rankx*ranky*rankz = %d ranks' % (lib.nrank, n))
        return lib, n

    @property
    def ngroup(self):
        """Number of groups of MPI ranks. Each group models its own shots."""
        lib, n = self._groups()
        return lib.nrank//n

    @property
    def group(self):
        """Group of this MPI rank, from 0 to ngroup - 1."""
        lib, n = self._groups()
        return lib.rank//n

    @property
    def group_rank(self):
        """Number of this MPI rank in its group. Rank 0 of a group holds the results."""
        lib, n = self._groups()
        return lib.rank % n

    # ------------------------------------------------------------------------------------------
    # Modeling

    def _shape(self):
        """Shape of the model arrays; None if there is no array."""
        for name, v in self._values.items():
            if self._table[name][0] == 'model' and v.ndim > 0:
                return v.shape
        return None

    def _check(self):
        """Check the parameters, and return them with the defaults that depend on other parameters."""
        p = {name: self._values.get(name, default) for name, (_, default) in self._table.items()}
        me = type(self).__name__
        axes = [a[1] for a in self._axes]

        # Grid
        shape = tuple(self._values.get(a, 0) for a in self._axes)
        for name, v in self._values.items():
            if self._table[name][0] == 'model' and v.ndim > 0:
                if any(n not in (0, m) for n, m in zip(shape, v.shape)):
                    raise ValueError('%s has the shape %s, which differs from the other models or from %s'
                                     % (name, v.shape, ', '.join(self._axes)))
                shape = v.shape
        if min(shape) < 1:
            raise ValueError('Give a model as an array of the shape (%s), or set %s'
                             % (', '.join(self._axes), ', '.join(self._axes)))
        p.update(zip(self._axes, shape))
        for name in ['d' + a for a in axes] + ['tmax', 'f0_factor']:
            if p[name] <= 0:
                raise ValueError('%s must be positive' % name)
        if p['dt'] < 0 or p['npml'] < 1:
            raise ValueError('dt must not be negative, and npml must be at least 1')
        p['data_dt'] = p['data_dt'] or p['dt']
        if p['data_dt'] <= 0:
            raise ValueError('Set data_dt, the sampling interval of the data')
        p['data_tmax'] = self._values.get('data_tmax', p['tmax'])
        if not 0 < p['data_tmax'] <= p['tmax']:
            raise ValueError('data_tmax must be positive and at most tmax')

        # Medium: models that are needed, and the defaults of the others
        models = [name for name, (kind, _) in self._table.items() if kind == 'model']
        stiffness = [name for name in models if name[1:].isdigit()]
        medium = p.get('anisotropy_type')
        if medium == 'cij':
            needed = [c for c in stiffness if c in ('c11', 'c12', 'c13', 'c22', 'c23', 'c33', 'c44', 'c55', 'c66')]
            used = stiffness
        else:
            needed = used = ['vp'] if medium is None else ['vp', 'vs']
            if medium in ('thomsen', 'a-t'):
                angle = {'thomsen': 'delta', 'a-t': 'eta'}[medium]
                used = needed + [name for name in ('epsilon', angle, 'gamma', 'theta', 'phi') if name in models]
        used = used + ['rho']
        kind = '' if medium is None else ' with anisotropy_type = "%s"' % medium
        for name in models:
            if name in needed and name not in self._values:
                raise ValueError('%s needs %s%s' % (me, name, kind))
            if name not in used and name in self._values:
                raise ValueError('%s does not use %s%s' % (me, name, kind))
        for name in used:
            v = p[name] = self._values.get(name, np.float32(name == 'rho'))
            if not np.isfinite(v).all():
                raise ValueError('%s contains values that are not finite' % name)
            if name in ('vp', 'rho', 'c11', 'c22', 'c33') and np.min(v) <= 0:
                raise ValueError('%s must be positive' % name)
            if name in ('vs', 'c44', 'c55', 'c66') and (np.min(v) < 0 or np.max(v) == 0):
                raise ValueError('%s must not be negative, and not zero everywhere' % name)
            if name in ('theta', 'phi') and self._solver == 'elastic_vhtiort' and np.any(np.abs(np.sin(2.0*v)) > 1e-4):
                raise ValueError('%s needs %s in multiples of pi/2. tti%d supports any angle' % (me, name, self._dim))
        p['models'] = used

        # Free surface
        free = p['yn_free_surface']
        if medium is not None:
            if p['free_surface_method'] == 'energy-preserving':
                p['free_surface_dz_refine'] = self._values.get('free_surface_dz_refine', 1.0)
                if p['free_surface_dz_refine'] != 1:
                    raise ValueError('free_surface_method = "energy-preserving" needs free_surface_dz_refine = 1')
            if p['free_surface_dz_refine'] < 1:
                raise ValueError('free_surface_dz_refine must be at least 1')
            if 'dz_max' not in self._values:
                p['dz_max'] = 1.5*p['dz'] if free else p['dz']
        topography = p.get('topo') is not None or bool(p.get('file_topo'))
        if topography:
            if not free or (p['topo'] is not None and p['file_topo']):
                raise ValueError('Topography needs yn_free_surface = True, and either topo or file_topo')
            if p['topo'] is not None and (p['topo'].shape != shape[1:] or not np.isfinite(p['topo']).all()):
                raise ValueError('topo must be a finite array of the shape (%s)' % ', '.join(self._axes[1:]))
            if p['topo'] is not None and np.ptp(p['topo']) >= (p['nz'] - 1)*p['dz']:
                raise ValueError('The relief of topo must be smaller than the height of the model')
        if medium is not None and free and (p['oz'] < 0 or (topography and p['oz'] != 0)):
            # The solvers place sources with z < 0 on the surface, and elevations are relative to z = 0
            raise ValueError('oz must not be negative with a free surface, and must be 0 with topography')
        if p.get('yn_save_mesh') and not p['dir_synthetic']:
            raise ValueError('yn_save_mesh needs dir_synthetic, the folder of the mesh file')

        # Snapshots: their times. Those after tmax do not exist
        p['snap_t'] = np.zeros(0)
        if p['snaps'] != (-1.0,):
            begin, interval, end = p['snaps']
            if begin > p['tmax']:
                raise ValueError('snaps must begin before tmax')
            p['snap_t'] = begin + interval*np.arange(int((min(end, p['tmax']) - begin)/interval + 1e-4) + 1)

        # Sources and receivers. The solvers skip those outside the model
        if self._source is None or self._receivers is None:
            raise ValueError('Call source() and receivers() before forward()')
        for what, points, test in ('source', self._source, np.any), ('receiver', self._receivers, np.all):
            for a in axes:
                if a == 'z' and topography:
                    continue
                low, up = p['o' + a], p['o' + a] + (p['n' + a] - 1)*p['d' + a]
                if test((points[a] < low - 1e-3*p['d' + a]) | (points[a] > up + 1e-3*p['d' + a])):
                    raise ValueError('%s %s outside the model: %s ranges from %g to %g'
                                     % ('A' if what == 'source' else 'Every', what + ' is', a, low, up))
        return p

    def _files(self, p, folder):
        """Write the input files of the solver, and return the names of the source time functions."""
        for name in ('dir_synthetic', 'dir_snapshot'):
            p[name] = os.path.abspath(os.path.expanduser(p[name])) if p[name] else folder
            os.makedirs(p[name], exist_ok=True)
        if p.get('file_topo'):
            p['file_topo'] = os.path.abspath(os.path.expanduser(p['file_topo']))
            if not os.path.isfile(p['file_topo']):
                raise FileNotFoundError(p['file_topo'])
        if p.get('topo') is not None:
            # The solver needs the elevation also in the absorbing layers
            n = p['npml'] + 1
            grid = [p['o' + a[1]] + (np.arange(p[a] + 2*n) - n)*p['d' + a[1]] for a in self._axes[:0:-1]]
            points = [*np.meshgrid(*grid), np.pad(p['topo'], n, mode='edge')]
            p['file_topo'] = os.path.join(folder, 'topo.txt')
            np.savetxt(p['file_topo'], np.column_stack([q.ravel() for q in points]), fmt='%.9g')
        names = [b'']*self._source['x'].size
        if self._source['stf'] is not None:
            t, a = self._source['stf']
            for i in range(len(names)):
                file = os.path.join(folder, 'stf_%d.txt' % (i + 1))
                np.savetxt(file, np.column_stack([t, a[:, i]]), fmt='%.9e')
                names[i] = file.encode()
        return names

    def forward(self):
        """Model the shot. The results are data_*, snap_*, and dt_used."""
        self._results = {}
        p = self._check()
        lib, n = self._groups()
        root = lib.rank % n == 0

        def call(name, *arguments):
            return getattr(lib, 'owl_%s_%dd_%s' % (self._solver, self._dim, name))(*arguments)

        with _lock, tempfile.TemporaryDirectory(prefix='owl_') as folder:
            group = (1, 1, 1) if self._dim == 2 else (p['rankx'], p['ranky'], p['rankz'])
            if lib.group != group:
                lib.owl_set_group(*group)
                lib.group = group
            stf = self._files(p, folder)
            snapshot = _Snapshots(p, self._snap)
            if root:
                snapshot.remove()
            h = call('create')
            try:
                # Parameters
                shape = (p[self._axes[0]], p[self._axes[1]], 1 if self._dim == 2 else p[self._axes[2]])
                for name, (kind, _) in self._table.items():
                    ok = 1
                    if name in ('id', 'f0_factor', 'data_name', 'topo', 'rankx', 'ranky', 'rankz'):
                        continue
                    if kind in ('int', 'real', 'logical'):
                        ok = call('set_num', h, name.encode(), p[name])
                    elif kind == 'string':
                        ok = call('set_string', h, name.encode(), p[name].encode())
                    elif name == 'snaps':
                        n = p['snap_t'].size
                        if n > 0:
                            # In single precision, as in owl_modeling2 and owl_modeling3
                            begin, interval = np.float32(p['snaps'][:2])
                            ok = call('set_array', h, b'snaps', n, 1, 1, begin + interval*np.arange(n, dtype=np.float32))
                    elif name in p['models']:
                        v = p[name] if np.ndim(p[name]) > 0 else np.full(shape, p[name], np.float32, order='F')
                        ok = call('set_array', h, name.encode(), *shape, v)
                    if not ok:
                        raise RuntimeError('The library has no parameter ' + name)
                for c in self._data:
                    call('set_num', h, b'comp' + c.encode(), c in p['data_name'])

                # Sources and receivers
                g = call('geometry', h)
                s, r = self._source, self._receivers
                lib.owl_set_geometry(g, p['id'], p['f0_factor'], len(stf), r['x'].size, r['x'], r['y'], r['z'], r['weight'])
                for i, file in enumerate(stf):
                    lib.owl_set_source(g, i + 1, s['mechanism'].encode(), s['wavelet'].encode(), file,
                                       s['morlet_cycle'], s['table'][i])

                # The library writes its messages directly to the terminal
                sys.stdout.flush()
                sys.stderr.flush()
                call('forward', h)

                # Results
                dt = np.zeros(1, np.float32)
                source_used, receiver_used = np.zeros(len(stf), np.int32), np.zeros(r['x'].size, np.int32)
                call('state', dt, len(stf), source_used, r['x'].size, receiver_used)
                # Rank 0 of a group holds the results; they are None on its other ranks
                results = dict.fromkeys(['data_' + c for c in p['data_name']] + ['data_t'])
                if p['snap_t'].size > 0:
                    results.update(dict.fromkeys(['snap_' + c for c in self._snap] + ['snap_t']))
                if root:
                    for c in p['data_name']:
                        d, size = call('gather', h, c.encode()), np.zeros(2, np.int32)
                        lib.owl_get_shape(d, size)
                        results['data_' + c] = np.empty(size, np.float32, order='F')
                        lib.owl_get_data(d, *size.tolist(), results['data_' + c])
                    results['data_t'] = np.arange(size[0])*p['data_dt']
                    results.update(snapshot.read(shape[:self._dim]))
            finally:
                call('free', h)

        results['dt_used'] = float('%.7g' % dt[0])
        if root:
            self._warn(p, results, source_used, receiver_used)
        self._results = results

    def _warn(self, p, results, source_used, receiver_used):
        """Warn of a shot that has not run as requested."""
        def warn(text):
            warnings.warn('%s, shot %d: %s' % (type(self).__name__, p['id'], text), stacklevel=4)

        for what, unused in ('sources', source_used == 0), ('receivers', (receiver_used == 0) & (self._receivers['weight'] != 0)):
            if unused.any():
                warn('%d of %d %s are outside the model or above the surface; the first one is number %d'
                     % (unused.sum(), unused.size, what, np.argmax(unused) + 1))
        if results['dt_used'] > p['tmax']:
            warn('tmax is shorter than the time step of %g s' % results['dt_used'])
        if not all(np.isfinite(results['data_' + c]).all() for c in p['data_name']):
            warn('the data contain values that are not finite; check dt and the medium')
        if p['snap_t'].size > 0 and results['snap_t'].size < p['snap_t'].size:
            warn('only the first %d of %d snapshots exist; the interval must be at least one time step (%g s)'
                 % (results['snap_t'].size, p['snap_t'].size, results['dt_used']))


class _Snapshots:
    """Files of the wavefield snapshots of a shot."""

    def __init__(self, p, components):
        self.t = p['snap_t']
        self.components = components
        self.base = os.path.join(p['dir_snapshot'], 'shot_%d_forward_wavefield_' % p['id'])

    def binary(self, i):
        """Binary files of the snapshot i, one for each component."""
        return ['%s%s_%d.bin' % (self.base, c, i + 1) for c in self.components]

    def hdf5(self, i):
        """HDF5 file of the snapshot i, from a library built with hdf5io=yes."""
        return '%s%d.h5' % (self.base, i + 1)

    def remove(self):
        """Remove the files of an earlier run, so that read() cannot mistake them for new ones."""
        for i in range(self.t.size):
            for file in self.binary(i) + [self.hdf5(i)]:
                if os.path.isfile(file):
                    os.remove(file)

    def read(self, shape):
        """Snapshots as arrays of the shape (number of times, nz, nx) or (number of times, nz, ny, nx)."""
        if self.t.size == 0:
            return {}
        snaps = []
        for i in range(self.t.size):
            if all(os.path.isfile(file) for file in self.binary(i)):
                snaps.append([np.fromfile(file, np.float32).reshape(shape, order='F') for file in self.binary(i)])
            elif os.path.isfile(self.hdf5(i)):
                import h5py
                with h5py.File(self.hdf5(i), 'r') as f:
                    # h5py reverses the order of the axes of Fortran arrays
                    snaps.append([f['p' if c == 'p' else 'v' + c][()].T for c in self.components])
            else:
                break
        results = {'snap_t': self.t[:len(snaps)].copy()}
        for c, component in enumerate(self.components):
            results['snap_' + component] = np.zeros((len(snaps),) + shape, np.float32)
            for i, v in enumerate(snaps):
                results['snap_' + component][i] = v[c]
        return results


class acoustic2(_Solver):
    """2D modeling in isotropic acoustic media (which_medium = acoustic-iso)."""

    _solver, _dim, _data, _snap = 'acoustic_iso', 2, 'pxz', 'p'


class acoustic3(_Solver):
    """3D modeling in isotropic acoustic media (which_medium = acoustic-iso)."""

    _solver, _dim, _data, _snap = 'acoustic_iso', 3, 'pxyz', 'p'


class elastic2(_Solver):
    """2D modeling in isotropic, VTI, HTI, or orthorhombic elastic media (which_medium = elastic-iso or elastic-vhtiort)."""

    _solver, _dim, _data, _snap = 'elastic_vhtiort', 2, 'xz', 'xz'


class elastic3(_Solver):
    """3D modeling in isotropic, VTI, HTI, or orthorhombic elastic media (which_medium = elastic-iso or elastic-vhtiort)."""

    _solver, _dim, _data, _snap = 'elastic_vhtiort', 3, 'xyz', 'xyz'


class tti2(_Solver):
    """2D modeling in general anisotropic elastic media, also with topography (which_medium = elastic-tti)."""

    _solver, _dim, _data, _snap = 'elastic_tti', 2, 'xz', 'xz'


class tti3(_Solver):
    """3D modeling in general anisotropic elastic media, also with topography (which_medium = elastic-tti)."""

    _solver, _dim, _data, _snap = 'elastic_tti', 3, 'xyz', 'xyz'
