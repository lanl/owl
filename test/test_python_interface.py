"""
Test 11: the Python interface (python/owl) against the executables.

owl_modeling2 or owl_modeling3 and the Python interface model the same five small shots:

    acoustic2   free surface, p, vx, and vz data, inclined force
    elastic2    VTI medium, energy-preserving free surface, custom source time function
    tti2        TTI medium, topography, moment tensor, depths below the surface
    acoustic3   3D explosion
    elastic3    3D, free surface with the refined mesh, two point sources

The executables read the model, geometry, and topography files, and write SU data and snapshot files.
In Python, all of these are numpy arrays. The solvers are the same, so the results must agree.

Pass criteria: relative L2 difference of each data component and of each component of the snapshots
below 1e-6. Observed: 0.

The test needs the shared libraries in python/owl: ruby install.rb python=yes in src.
"""

import os
import sys
import shutil
import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'python'))
from owl_test_utils import (Source, read_model, read_su, rel_err, report, run_owl, write_geometry, write_model,
                            write_param, write_stf)
import owl

WORK = os.path.join(HERE, 'work', 'python_interface')
PLOT = os.path.join(HERE, 'plots')

D, AMP, NPML, TOL = 10.0, 1.0e6, 15, 1.0e-6
SNAPS, NSNAP = [0.1, 0.1, 0.2], 2       # begin, interval, and end; number of snapshots


def models(shape):
    """Vp, vs, and density with lateral variations and a step; shape is (nz, nx) or (nz, ny, nx)."""
    z, x = [np.arange(n) for n in (shape[0], shape[-1])]
    vp = 2000.0 + 10.0*z[:, None] + 100.0*np.sin(x/9.0)
    vp[z > 0.6*shape[0]] += 500.0
    if len(shape) == 3:
        vp = vp[:, None, :] + 60.0*np.cos(np.arange(shape[1])/8.0)[None, :, None]
    return dict(vp=vp, vs=vp/1.8, rho=1000.0 + 0.4*vp)


def cases():
    """(name, class, which_medium, models, parameters, point sources, receivers x, y, z)"""
    m2, m3 = models((61, 121)), models((31, 33, 41))
    acoustic = [{k: m[k] for k in ('vp', 'rho')} for m in (m2, m3)]
    vti = dict(m2, epsilon=np.full((61, 121), 0.15), delta=np.full((61, 121), 0.05))
    t = np.arange(0.0, 0.1501, 1.0e-3)
    stf = t, np.exp(-((t - 0.07)/0.02)**2)*np.sin(2.0*np.pi*18.0*(t - 0.07))
    x = np.arange(100.0, 1101.0, 100.0)
    x3 = np.arange(40.0, 361.0, 40.0)
    elevation = 50.0*np.exp(-((np.arange(121)*D - 700.0)/150.0)**2)
    free = dict(yn_free_surface=True)
    return [
        ('Acoustic 2D', owl.acoustic2, 'acoustic-iso', acoustic[0], dict(free, data_name='pxz', tmax=0.6),
         [dict(x=604.0, z=57.0, f0=15.0, amp=AMP, mechanism='force', polar=30.0)], (x, 0.0, 20.0)),
        ('Elastic 2D, VTI', owl.elastic2, 'elastic-vhtiort', vti,
         dict(free, free_surface_method='energy-preserving', anisotropy_type='thomsen', tmax=0.6),
         [dict(x=604.0, z=57.0, f0=18.0, amp=AMP, stf=stf)], (x, 0.0, 0.0)),
        ('Elastic 2D, TTI, topography', owl.tti2, 'elastic-tti', dict(vti, theta=np.full((61, 121), 0.5)),
         dict(free, anisotropy_type='thomsen', topo=elevation, measure_source_depth_from_surface=True,
              measure_receiver_depth_from_surface=True, tmax=0.6),
         [dict(x=604.0, z=210.0, f0=12.0, amp=AMP, mt=(1.0, 0.0, -0.5, 0.0, 0.7, 0.0))], (x, 0.0, 0.0)),
        ('Acoustic 3D', owl.acoustic3, 'acoustic-iso', acoustic[1], dict(dy=D, tmax=0.3),
         [dict(x=204.0, y=153.0, z=57.0, f0=20.0, amp=AMP)], (x3, 160.0, 20.0)),
        ('Elastic 3D', owl.elastic3, 'elastic-iso', m3, dict(free, dy=D, tmax=0.2),
         [dict(x=204.0, y=153.0, z=57.0, f0=20.0, amp=AMP), dict(x=120.0, y=200.0, z=120.0, f0=15.0, amp=AMP)], (x3, 160.0, 0.0)),
    ]


def run_executable(name, medium, m, par, sources, rec, comp, snap):
    """Data and snapshots of the executable, {'data_x': (nt, nr), 'snap_x': (number of snapshots, nz, (ny,) nx), ...}"""
    wd = os.path.join(WORK, name.replace(',', '').replace(' ', '_'))
    shutil.rmtree(wd, ignore_errors=True)
    shape = m['vp'].shape
    p = dict(zip(('nz', 'nx') if len(shape) == 2 else ('nz', 'ny', 'nx'), shape))
    p.update({k: 'y' if v is True else v for k, v in par.items() if k not in ('topo', 'data_name')})
    p.update(dx=D, dz=D, npml=NPML, data_dt=1.0e-3, ns=1, which_medium=medium, data_name=', '.join(comp), model_name=', '.join(m),
             file_geometry='./geometry/geometry.txt', dir_synthetic='./data', dir_snapshot='./snapshot',
             snaps=', '.join(str(q) for q in SNAPS))
    for k, v in m.items():
        write_model(os.path.join(wd, 'model', k + '.bin'), v)
        p['file_' + k] = f'./model/{k}.bin'
    if 'topo' in par:
        # The file also covers the absorbing layers
        n = NPML + 1
        x = (np.arange(shape[1] + 2*n) - n)*D
        np.savetxt(os.path.join(wd, 'topo.txt'), np.column_stack([x, np.pad(par['topo'], n, mode='edge')]))
        p['file_topo'] = './topo.txt'
    points = []
    for s in sources:
        s = dict(s)
        if 'mt' in s:
            s['mechanism'] = 'mt ' + ' '.join(str(q) for q in s.pop('mt'))
        elif 'polar' in s:
            s['mechanism'] = f"force {s.pop('polar')} 0.0"
        if 'stf' in s:
            write_stf(os.path.join(wd, 'stf.txt'), *s.pop('stf'))
            s.update(wavelet='custom', stf_file=os.path.join(wd, 'stf.txt'))
        points.append(Source(**s))
    write_geometry(os.path.join(wd, 'geometry'), [points], [tuple(r) for r in np.column_stack(np.broadcast_arrays(*rec))])
    write_param(os.path.join(wd, 'param.rb'), p)
    run_owl(f'owl_modeling{len(shape)}', 'param.rb', wd)
    out = {'data_' + c: read_su(os.path.join(wd, 'data', f'shot_1_seismogram_{c}.su'))[0] for c in comp}
    for c in snap:
        out['snap_' + c] = np.stack([read_model(os.path.join(wd, 'snapshot', f'shot_1_forward_wavefield_{c}_{i + 1}.bin'), shape)
                                     for i in range(NSNAP)])
    return out


def run_python(cls, m, par, sources, rec):
    s = cls(**m, **par, dx=D, dz=D, npml=NPML, data_dt=1.0e-3, snaps=SNAPS)
    if len(sources) == 1:
        s.source(**sources[0])
    else:
        # Point sources that act together are arrays
        s.source(**{k: [q[k] for q in sources] for k in sources[0]})
    s.receivers(x=rec[0], y=rec[1], z=rec[2])
    s.forward()
    return s


def run(plot=True):
    os.makedirs(PLOT, exist_ok=True)
    details, panels = {}, []
    for name, cls, medium, m, par, sources, rec in cases():
        s = run_python(cls, m, par, sources, rec)
        comp, snap = s.data_name, 'p' if medium == 'acoustic-iso' else s.data_name
        ref = run_executable(name, medium, m, par, sources, rec, comp, snap)
        errs = {k: rel_err(getattr(s, k), v) for k, v in ref.items()}
        details[name] = max(errs.values())
        print(f'  {name}: relative L2 difference ' + ', '.join(f'{k} {e:.1e}' for k, e in errs.items()))
        c = 'data_' + comp[-1]
        panels.append((name + ', ' + ('P' if c == 'data_p' else 'V' + comp[-1]), rec[0], s.data_t, ref[c], getattr(s, c)))
    passed = all(e < TOL for e in details.values())
    report('Python interface against the executables', passed, f'largest relative difference {max(details.values()):.1e}')
    if plot:
        make_plot(panels, passed)
    return passed, details


def make_plot(panels, passed):
    with plt.rc_context({'font.family': 'Arial', 'font.size': 11}):
        fig, axs = plt.subplots(2, 3, figsize=(12.0, 7.0), constrained_layout=True)
        for ax, (name, x, t, ref, data) in zip(axs.ravel(), panels):
            for i in range(0, x.size, 2):
                a = np.abs(ref[:, i]).max()
                ax.plot(t, x[i] + 0.8*(x[1] - x[0])*ref[:, i]/a, '-', color='black', lw=2.2)
                ax.plot(t, x[i] + 0.8*(x[1] - x[0])*data[:, i]/a, '--', color='red', lw=1.2)
            ax.set_xlim(0.0, t[-1])
            ax.set_yticks(x[::2])
            ax.set_xlabel('Time (s)')
            ax.set_ylabel('Receiver X (m)')
            ax.set_title(name, fontsize=11)
        ax = axs[1, 2]
        ax.axis('off')
        ax.plot([], [], '-', color='black', lw=2.2, label='Executable')
        ax.plot([], [], '--', color='red', lw=1.2, label='Python interface')
        ax.legend(loc='center', frameon=False)
        fig.suptitle(f'Test 11: Python interface against the executables [{"PASSED" if passed else "FAILED"}]', fontsize=12)
        fig.savefig(os.path.join(PLOT, 'test11_python_interface.png'), dpi=150)
        plt.close(fig)


if __name__ == '__main__':
    sys.exit(0 if run()[0] else 1)
