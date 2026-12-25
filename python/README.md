# OWL Python interface

A thin `ctypes` wrapper around the modeling solvers of `OWL`. The solvers are those of `owl_modeling2` and `owl_modeling3`; no algorithm is reimplemented in Python. Models, seismograms, and wavefield snapshots are numpy arrays, so no parameter, geometry, or model files are needed. The interface supports forward modeling, but not FWI.

## Build and install

```bash
# 1. Build the executables and the shared libraries python/owl/libowl2.so and python/owl/libowl3.so
#    (requires FLIT v1.4.7 or later, and python3)
cd owl/src
ruby install.rb python=yes

# 2. Install the Python package (editable)
pip install -e ../python
```

If you move the shared libraries, set the environment variable `OWL_LIB` to their folder.

## Usage

```python
import numpy as np
import owl

# vp, vs, and rho are arrays of the shape (nz, nx)
s = owl.elastic2(vp=vp, vs=vs, rho=rho, dx=10, dz=10, tmax=2, data_dt=2e-3)
s.yn_free_surface = True
s.snaps = [0.1, 0.1, 1.0]       # begin, interval, and end
s.source(x=1000, z=20, f0=10, amp=1e6)
s.receivers(x=np.arange(0, 2001, 20), z=0)
s.forward()

vx, vz = s.data_x, s.data_z     # seismograms, shape (nt, nr)
wavefield = s.snap_z            # wavefield snapshots, shape (number of snapshots, nz, nx)
```

| Class | `which_medium` | Data components | Wavefield snapshots |
|-------|----------------|-----------------|---------------------|
| `acoustic2` | `acoustic-iso` | `p`, `x`, `z` (default `p`) | `p` |
| `acoustic3` | `acoustic-iso` | `p`, `x`, `y`, `z` (default `p`) | `p` |
| `elastic2` | `elastic-iso`, `elastic-vhtiort` | `x`, `z` | `x`, `z` |
| `elastic3` | `elastic-iso`, `elastic-vhtiort` | `x`, `y`, `z` | `x`, `y`, `z` |
| `tti2` | `elastic-tti` | `x`, `z` | `x`, `z` |
| `tti3` | `elastic-tti` | `x`, `y`, `z` | `x`, `y`, `z` |

`p` is the pressure, and `x`, `y`, and `z` are the particle velocities.

## Examples

Each script models one or more shots and plots the results with `matplotlib`.

| Script | Class | Description |
|--------|-------|-------------|
| [example_acoustic_2d.py](../example/python/example_acoustic_2d.py) | `acoustic2` | Marine model with a salt body; pressure and particle velocity |
| [example_elastic_2d.py](../example/python/example_elastic_2d.py) | `elastic2` | Random geological model with a free surface; requires [`RGM`](https://github.com/lanl/rgm) and [`pymplot`](https://github.com/lanl/pymplot) |
| [example_tti_2d.py](../example/python/example_tti_2d.py) | `tti2` | Dipping anisotropic layers with topography; vertical force |
| [example_elastic_3d.py](../example/python/example_elastic_3d.py) | `elastic3` | 3-D basin; moment tensor with a source time function |
| [example_source_types.py](../example/python/example_source_types.py) | `elastic2` | Explosion, forces, moment tensor, source time function, and several point sources in one shot |
| [example_shots.py](../example/python/example_shots.py) | `acoustic2` | Several shots with MPI |

## Parameters

The parameters have the names, meanings, and defaults of the parameter files; see [doc/README.md](../doc/README.md). Set them as keyword arguments of the class or as attributes. `None` restores the default. An unknown name or a wrong value raises an error.

The following parameters differ from the parameter files:

| Parameter | In Python |
|-----------|-----------|
| `vp`, `vs`, `rho`, `epsilon`, ..., `c66` | Arrays of the shape `(nz, nx)` in 2-D and `(nz, ny, nx)` in 3-D, as in `RGM`, or numbers for constant models; they replace `model_name` and `file_<name>` |
| `nx`, `ny`, `nz` | Follow from the shape of the models |
| `topo` | Elevation of the free surface at the grid points, an array of the shape `(nx)` in 2-D and `(ny, nx)` in 3-D; an alternative to `file_topo` in `tti2` and `tti3` |
| `yn_free_surface` and other logical parameters | `True` or `False` |
| `data_name` | A string or a list, e.g., `'xz'` or `['x', 'z']` |
| `data_dt` | Required if `dt` is not set |
| `id` | Number of the shot in messages and file names (default 1) |
| `dir_synthetic`, `dir_snapshot` | Folders for the SU files and the snapshot files; by default, `OWL` keeps no files |

The angles `theta` and `phi` are in radians. The interface has no parameters for the geometry file, for the selection of sources and receivers, for resampled or restricted model grids, or for data processing.

### Source and receivers

`source()` and `receivers()` replace the previous source and receivers. All arguments are keyword arguments.

| Argument of `source()` | Description | Default |
|------------------------|-------------|---------|
| `x`, `y`, `z` | Location; `y` only in 3-D | required |
| `f0` | Frequency of the wavelet in Hz; with `stf`, its dominant frequency | required |
| `mechanism` | `explosion`, `force`, or, in elastic media, `mt` | `explosion`; `mt` if `mt` is given |
| `polar`, `azimuth` | Direction of the force in degrees | `0`, `0` (downward) |
| `mt` | Moment tensor `(Mxx, Myy, Mzz, Mxy, Mxz, Myz)` | |
| `wavelet` | Name of the source time function, as in the geometry file | `ricker`; `custom` if `stf` is given |
| `stf` | Source time function `(t, a)`: times that increase from 0, and amplitudes | |
| `amp` | Amplitude; it multiplies the source time function | `1` |
| `t0` | Origin time in s | `0` |
| `ormsby_freqs` | Four corner frequencies of the Ormsby wavelet in Hz | `(0.01, 0.1, 2.9, 3)*f0` |
| `morlet_cycle` | Number of cycles of the Morlet wavelet | `3` |

`x`, `y`, `z`, `f0`, `amp`, `t0`, `polar`, and `azimuth` can be arrays of `n` values: the `n` point sources then act together in one shot. In this case, `mt` can have the shape `(n, 6)`, and `a` the shape `(nt, n)`.

| Argument of `receivers()` | Description | Default |
|---------------------------|-------------|---------|
| `x`, `y`, `z` | Locations, numbers or arrays; `y` only in 3-D | required |
| `weight` | Factors of the traces | `1` |

## Results

| Attribute | Description |
|-----------|-------------|
| `data_p`, `data_x`, `data_y`, `data_z` | Seismograms, shape `(nt, nr)` |
| `data_t` | Times of the samples |
| `snap_p`, `snap_x`, `snap_y`, `snap_z` | Wavefield snapshots, shape `(number of snapshots, nz, nx)` in 2-D and `(number of snapshots, nz, ny, nx)` in 3-D |
| `snap_t` | Times of the snapshots |
| `dt_used` | Time step of the modeling; `OWL` reduces a `dt` that is not stable |

With topography, the first row of the models and of the snapshots is at the highest elevation.

## MPI

Each group of MPI ranks models its own shots:

```python
# mpirun -np 4 python3 shots.py
s = owl.acoustic2(vp=vp, dx=10, dz=10, tmax=2, data_dt=2e-3)
s.receivers(x=np.arange(0, 2001, 20), z=0)
for i in range(s.group, len(sx), s.ngroup):
    s.id = i + 1
    s.source(x=sx[i], z=20, f0=10)
    s.forward()
    np.save('shot_%d.npy' % s.id, s.data_p)
```

| Attribute | Description |
|-----------|-------------|
| `rankx`, `ranky`, `rankz` | Numbers of subdomains of a 3-D model; a group consists of `rankx*ranky*rankz` ranks (default 1) |
| `ngroup` | Number of groups |
| `group` | Group of this rank, from 0 to `ngroup - 1` |
| `group_rank` | Number of this rank in its group; only rank 0 of a group holds the results, which are `None` on the other ranks |

`mpirun` must belong to the MPI library that `OWL` is built with. `OMP_NUM_THREADS` sets the number of threads of each rank.

## Limits

| Topic | Behavior |
|-------|----------|
| Shots | A process models one shot at a time; use MPI for several shots |
| Memory | The library keeps the wavefields of a shot in memory until the next shot or the end of Python |
| Ctrl-C | Takes effect when the shot ends |
| Errors | An error inside a solver ends Python with a message and the exit code 1 |
| Temporary files | `OWL` writes snapshots to a temporary folder, from which Python reads them; set `dir_snapshot` or `TMPDIR` if the default folder is too small |
| HDF5 | If `OWL` is built with `hdf5io=yes`, reading the snapshots requires [`h5py`](https://www.h5py.org) |

## The C-interoperable shim

The shim `module_owl_c.f90` between the solvers and Python is not part of the repository. The build generates it with `python3 python/generate_shim.py` from `python/shim_template.f90` and the solver types in `src/solver/*/interface.f90`, and regenerates it whenever they change. The shared libraries contain the shim; the executables do not.
