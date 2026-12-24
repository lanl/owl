"""
Experiment 2: Lamb's problem on a plane surface tilted by 30 degrees, modeled with OWL.

A force normal to the surface of a homogeneous elastic half-space, receivers on the surface. The exact
solution is the solution for a flat surface, rotated by 30 degrees. owl_modeling2 (elastic-tti) runs with
both free-surface methods on the same grid, with 8.7 grid points per S wavelength at the dominant
frequency, and with the same time step:

    Refinement           free_surface_method = refined-mesh with free_surface_dz_refine = 4
    Energy conserving    free_surface_method = energy-preserving

Amplitudes and times are absolute; nothing is fitted.

    python lamb_30deg.py [path of owl_modeling2]
"""

import os
import sys
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
TEST = os.path.dirname(HERE)
sys.path.insert(0, TEST)
from owl_test_utils import Source, read_model, read_su, run_owl, write_geometry, write_model, write_param
from halfspace_reference import halfspace_velocity

EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else 'owl_modeling2'
WORK = os.path.join(TEST, 'work', 'lamb_30deg')

VP, VS, RHO, F0 = 3000.0, 1732.0, 2000.0, 20.0
NX, NZ, D, PML = 161, 241, 10.0, 30
DT, DATA_DT, TMAX = 1.0e-4, 1.0e-3, 1.05
XS = 200.0                                    # source position
OFFSETS = np.arange(200.0, 1401.0, 100.0)     # distances along the surface
TILT = np.radians(30.0)
METHODS = {'Refinement': ('refined-mesh', 'blue', '-', 'v'), 'Energy conserving': ('energy-preserving', 'red', '--', 'o')}


def depth_of_surface(x):
    return x*np.tan(TILT)


def owl(method):
    """Velocities (component, time, receiver) and the snapshot of vz at 0.4 s."""
    d = os.path.join(WORK, method)
    shutil.rmtree(d, ignore_errors=True)
    for name, value in (('vp', VP), ('vs', VS), ('rho', RHO)):
        write_model(os.path.join(d, 'model', name + '.bin'), np.full((NZ, NX), value))
    x = np.arange(-(PML + 2)*D, (NX + PML + 2)*D, D)
    np.savetxt(os.path.join(d, 'model', 'topo.txt'), np.c_[x, -depth_of_surface(x)])
    force = Source(x=XS, z=0.0, f0=F0, mechanism=f'force {-np.degrees(TILT)} 0')
    write_geometry(os.path.join(d, 'geometry'), [force], [(XS + r*np.cos(TILT), 0.0) for r in OFFSETS])
    write_param(os.path.join(d, 'param.rb'), {
        'nx': NX, 'nz': NZ, 'dx': D, 'dz': D, 'npml': PML, 'dt': DT, 'data_dt': DATA_DT, 'tmax': TMAX, 'ns': 1,
        'file_geometry': 'geometry/geometry.txt', 'f0_factor': 1.5, 'which_medium': 'elastic-tti',
        'model_name': 'vp, vs, rho', 'file_vp': 'model/vp.bin', 'file_vs': 'model/vs.bin', 'file_rho': 'model/rho.bin',
        'yn_free_surface': 'y', 'free_surface_method': method, 'file_topo': 'model/topo.txt',
        'measure_source_depth_from_surface': 'y', 'measure_receiver_depth_from_surface': 'y',
        'snaps': '0.0, 0.4, 0.8', 'dir_snapshot': 'snapshot', 'dir_synthetic': 'data'})
    run_owl(EXE, 'param.rb', d)
    v = np.array([read_su(os.path.join(d, 'data', f'shot_1_seismogram_{c}.su'))[0] for c in 'xz'], dtype=float)
    return v, read_model(os.path.join(d, 'snapshot', 'shot_1_forward_wavefield_z_2.bin'), (NZ, NX))


def exact(nt):
    """Flat half-space with a vertical force, rotated. OWL's velocities belong to half a time step earlier."""
    a = (np.pi*(F0*(np.arange(nt)*DATA_DT - 0.5*DT) - 1.5))**2
    along, normal = halfspace_velocity(OFFSETS, 0.0*OFFSETS, 0.0, nt, DATA_DT, VP, VS, RHO, F0, fz=1.0, cell=D*D,
                                       stf=(1.0 - 2.0*a)*np.exp(-a), smooth=0.7)
    s, c = np.sin(TILT), np.cos(TILT)
    return np.array([c*along - s*normal, s*along + c*normal])


def figure(ref, v, error, snapshot):
    """Snapshot, error at all receivers, and seismograms of the last receiver."""
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'xtick.direction': 'in', 'ytick.direction': 'in'})
    fig, ((ax, bx), (cx, dx)) = plt.subplots(2, 2, figsize=(7.2, 6.6))

    x, top = np.arange(NX)*D, -depth_of_surface((PML + 1)*D)      # the grid starts at the highest elevation
    z = top + np.arange(NZ)*D
    w = np.where(z[:, None] < depth_of_surface(x), np.nan, snapshot)
    clip = 0.1*np.nanmax(abs(w))
    ax.imshow(w, extent=(0, x[-1]/1e3, z[-1]/1e3, z[0]/1e3), cmap='seismic', vmin=-clip, vmax=clip, aspect='auto')
    ax.plot(x/1e3, depth_of_surface(x)/1e3, color='black', lw=1.5)
    r = XS + OFFSETS*np.cos(TILT)
    ax.plot(r/1e3, depth_of_surface(r)/1e3 - 0.05, 'v', color='blue', ms=5, label='Receiver')
    ax.plot(XS/1e3, depth_of_surface(XS)/1e3 - 0.05, '*', color='red', ms=11, label='Force')
    ax.set_xlabel('Horizontal position (km)')
    ax.set_ylabel('Depth (km)')
    ax.legend(loc='upper right', frameon=False, handletextpad=0.1)
    ax.text(0.97, 0.04, 'Vertical velocity at 0.4 s', transform=ax.transAxes, ha='right')

    lines = []
    for name, (_, color, _, marker) in METHODS.items():
        lines += bx.plot(OFFSETS/1e3, error[name], color=color, marker=marker, lw=1.8)
    bx.set_xlabel('Distance along the surface (km)')
    bx.set_ylabel('Error (%)')
    bx.set_ylim(0, 8)
    bx.grid(color='0.85', lw=0.6)

    t = np.arange(ref.shape[1])*DATA_DT
    for a, k, component in ((cx, 0, 'Horizontal'), (dx, 1, 'Vertical')):
        r = ref[k, :, -1]
        scale = 1.0/abs(r).max()
        exact, = a.plot(t, scale*r, color='black', lw=3.0)
        for name, (_, color, style, _) in METHODS.items():
            a.plot(t, scale*v[name][k, :, -1], style, color=color, lw=1.4)
            a.plot(t, 5.0*scale*(v[name][k, :, -1] - r) - 1.6, color=color, lw=1.4)
        a.set_xlim(0.86, 1.04)
        a.set_ylim(-2.2, 1.2)
        a.set_yticks([-1.0, 0.0, 1.0])
        a.set_xlabel('Time (s)')
        a.set_ylabel(f'{component} velocity at {OFFSETS[-1]/1e3:.1f} km')
        a.text(0.03, 0.24, 'Error x 5', transform=a.transAxes)
    fig.tight_layout(rect=(0, 0.045, 1, 1), pad=0.3, w_pad=1.5, h_pad=1.0)
    fig.legend([exact] + lines, ['Exact'] + list(METHODS), loc='lower center', ncol=3, frameon=False)
    panel = ax.get_window_extent()
    ax.set_ylim((top + x[-1]*panel.height/panel.width)/1e3, top/1e3)      # equal scales, 30 degrees look like 30 degrees
    fig.savefig(os.path.join(HERE, 'lamb_30deg.png'), dpi=300)


if __name__ == '__main__':
    v, snapshot = {}, {}
    for name, (method, _, _, _) in METHODS.items():
        v[name], snapshot[name] = owl(method)
    if np.array_equal(v['Refinement'], v['Energy conserving']):
        sys.exit(f'{EXE} does not know free_surface_method. Rebuild OWL.')
    ref = exact(v['Refinement'].shape[1])
    norm = np.sqrt((ref**2).sum(axis=(0, 1)))
    error = {name: 100.0*np.sqrt(((a - ref)**2).sum(axis=(0, 1)))/norm for name, a in v.items()}
    print('Error (%) of the surface velocity\nDistance (m)      ' + ''.join(f'{r:7.0f}' for r in OFFSETS))
    for name in METHODS:
        print(f'{name:18s}' + ''.join(f'{e:7.2f}' for e in error[name]))
    figure(ref, v, error, snapshot['Energy conserving'])
