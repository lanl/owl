"""
Test 7: 2D elastic modeling vs. the Lamb problem on a TILTED free surface.

A homogeneous isotropic elastic half-space with a *planar* free surface tilted
by angle theta is exactly Lamb's problem rotated by theta.  With a point force
applied along the surface normal and receivers along the surface, the response
— expressed in surface-normal / surface-tangential particle velocity — must be
identical to the flat (theta=0) Lamb solution for EVERY theta.  Any
theta-dependence exposes an error in OWL's topographic free-surface scheme.

Reference: native discrete-wavenumber half-space solution (lamb_reference.py).
owl side: owl_modeling2, which_medium=elastic-tti / anisotropy_type=iso, an
immersed free surface from a tilted topography file, source/receiver depths
measured from the surface so they sit exactly on it.  Both free-surface methods
(free_surface_method) run on the same grid and with the same time step:
refined-mesh with near-surface dz refinement (free_surface_dz_refine), and
energy-preserving.

Geometry: surface deepens downdip, z_surf(x) = z0 + (x-xc)*tan(theta).  Force is
along the inward normal (OWL polar = -theta).  Receivers at fixed along-surface
offsets r, so x_r = xc + r*cos(theta) and the SAME reference serves all angles.
Rotation of owl velocities into the surface frame:
    v_normal = -sin(theta)*vx + cos(theta)*vz
    v_tang   =  cos(theta)*vx + sin(theta)*vz

Pass criterion: for each method, every tilt angle and both components, the
normalized waveform misfit vs. the (single) reference stays small and does NOT
grow with theta.
"""

import os, sys, shutil
import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from owl_test_utils import (write_model, read_model, write_param, write_geometry,
                            run_owl, read_su, Source)
from lamb_reference import lamb_halfspace_velocity

PLOT = os.path.join(HERE, 'plots')
os.makedirs(PLOT, exist_ok=True)

# ── medium / acquisition ────────────────────────────────────────────────────
VP, VS, RHO = 3000.0, 1732.0, 2000.0     # Poisson solid (vp/vs = sqrt3)
F0   = 20.0
DX = DZ = 10.0
DT   = 2.0e-4
DATA_DT = 1.0e-3
TMAX = 0.6
AMP  = 1.0e6

# free_surface_method: free_surface_dz_refine, tolerance, and line in the figure
METHODS = {'refined-mesh':      (4.0, 0.20, 'Refinement', 'b-'),
           'energy-preserving': (1.0, 0.02, 'Energy conserving', 'r--')}

NX, NZ = 121, 241                         # 1200 m x 2000 m
PML = 15                                  # keep explicit: OWL's elastic-tti default
XC   = 250.0                              # source position (updip side of spread)
EXT  = 200.0                              # topo extension beyond the domain (m)
OFFSETS = np.array([150., 250., 350., 450., 550.])   # along-surface, downdip (m)

ANGLES = [0.0, 5.0, 10.0, 20.0, 25.0]
POLAR_SIGN = -1.0     # descending-downdip surface: slopex=-dz/dx on the receiver
                      # side, so the inward surface normal is (-sin th, cos th)
SRC_DEPTH = 0.0       # source depth below the free surface (m)
REC_DEPTH = 0.0       # receiver depth below the free surface (m)
MECH = 'force'        # 'force' (surface-normal)

SNAPS = '0.0, 0.05, 0.6'   # OWL snapshot times: 0, 0.05, ..., 0.6 s (index 1..13)
SNAP_L = 6                 # snapshot index to draw; t = (SNAP_L-1)*0.05 s


def topo_elevation(theta_deg, x):
    return -x * np.tan(np.radians(theta_deg))


def owl_topo_sample_x():
    return np.arange(-(PML + 1) * DX, (NX + PML) * DX + 0.5 * DX, DX)


def owl_topo_max(theta_deg):
    return float(np.max(topo_elevation(theta_deg, owl_topo_sample_x())))


def write_topo(path, theta_deg):
    """Continuous planar free surface, anchored at elevation z = 0 at x = 0 and
    descending downdip (toward the receivers) with slope tan(theta).  It extends
    LINEARLY beyond the model on both sides -- a true tilted plane, no flat
    clamp.  Flat case (theta=0) -> z = 0 everywhere."""
    xmax = (NX - 1) * DX
    x = np.arange(-EXT, xmax + EXT + DX, DX)
    z = topo_elevation(theta_deg, x)              # continuous plane, z = 0 at x = 0
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        for xi, zi in zip(x, z):
            f.write(f"{xi:.4f} {zi:.6f}\n")


def work_dir(method, theta_deg):
    return os.path.join(HERE, 'work', f"lamb_{method}_t{int(round(theta_deg))}")


def run_owl_angle(method, theta_deg):
    """Run one tilted-surface elastic simulation; return (vx, vz)."""
    work = work_dir(method, theta_deg)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work, exist_ok=True)
    th = np.radians(theta_deg)

    # constant half-space models
    for nm, val in [('vp', VP), ('vs', VS), ('rho', RHO)]:
        write_model(os.path.join(work, 'model', f'{nm}.bin'),
                    np.full((NZ, NX), val))

    write_topo(os.path.join(work, 'model', 'topo.txt'), theta_deg)

    # source on/below surface.  MECH selects 'force ...' (normal force) or
    # 'explosion' (isotropic, for the localisation test).
    mech = (f"force {POLAR_SIGN * theta_deg:.6f} 0.0" if MECH == 'force'
            else 'explosion')
    src = Source(x=XC, z=SRC_DEPTH, f0=F0, amp=AMP, mechanism=mech)
    recvs = [(XC + r * np.cos(th), REC_DEPTH) for r in OFFSETS]
    write_geometry(os.path.join(work, 'geometry'), [src], recvs)

    write_param(os.path.join(work, 'param.rb'), {
        'nx': NX, 'nz': NZ, 'dx': DX, 'dz': DZ,
        'npml': PML,
        'dt': DT, 'data_dt': DATA_DT, 'tmax': TMAX, 'ns': 1,
        'file_geometry': './geometry/geometry.txt',
        'which_medium': 'elastic-tti', 'anisotropy_type': 'iso',
        'model_name': 'vp, vs, rho',
        'file_vp': './model/vp.bin', 'file_vs': './model/vs.bin',
        'file_rho': './model/rho.bin',
        'yn_free_surface': 'y', 'file_topo': './model/topo.txt',
        'free_surface_method': method,
        'free_surface_dz_refine': METHODS[method][0],
        'measure_source_depth_from_surface': 'y',
        'measure_receiver_depth_from_surface': 'y',
        'dir_synthetic': './syn', 'verbose': 'n',
        'snaps': SNAPS, 'dir_snapshot': './snap',
    })
    run_owl('owl_modeling2', 'param.rb', work)
    vx, _ = read_su(os.path.join(work, 'syn', 'shot_1_seismogram_x.su'))
    vz, _ = read_su(os.path.join(work, 'syn', 'shot_1_seismogram_z.su'))
    return vx.astype(np.float64), vz.astype(np.float64)


def read_snapshot(method, theta_deg, comp, l):
    """Read an OWL regular-mesh wavefield snapshot (NZ x NX); z=0 row is at the
    highest topography elevation, the air above the surface is zero."""
    p = os.path.join(work_dir(method, theta_deg), 'snap',
                     f'shot_1_forward_wavefield_{comp}_{l}.bin')
    return read_model(p, (NZ, NX))


def best_scale_misfit(a, ref):
    """Global least-squares scale (allowing sign) then normalised L2 misfit."""
    s = np.dot(a.ravel(), ref.ravel()) / np.dot(a.ravel(), a.ravel())
    mis = np.linalg.norm(s * a - ref) / np.linalg.norm(ref)
    return s, mis


def shape_misfit(a, b):
    """Per-trace shape misfit: amplitude-normalise each trace (sign allowed),
    then normalized L2.  Measures waveform SHAPE, not absolute level."""
    m = []
    for i in range(a.shape[1]):
        ai, bi = a[:, i], b[:, i]
        s = np.dot(ai, bi) / (np.dot(ai, ai) or 1.0)     # zero trace: misfit 1
        m.append(np.linalg.norm(s * ai - bi) / np.linalg.norm(bi))
    return np.array(m)


def run_method(method):
    """Compare one free-surface method with the reference at all tilt angles."""
    nt = int(round(TMAX / DATA_DT)) + 1
    # single reference (flat Lamb, surface-aligned frame), rotated per-angle to
    # OWL's (x,z) lab frame.  Surface normal (force) = (sin th, cos th);
    # along-surface +r tangent = (cos th, -sin th)  (elevation-up convention).
    # OWL's velocities belong to half a time step before the recorded time.
    ref_n, ref_t = lamb_halfspace_velocity(OFFSETS, nt, DATA_DT, VP, VS, RHO, F0,
                                           lag=0.5 * DT)

    def fit(a):
        b = np.zeros((nt, a.shape[1]))
        b[:min(a.shape[0], nt)] = a[:nt]
        return b

    owl = {}
    for th in ANGLES:
        vx, vz = run_owl_angle(method, th)
        owl[th] = (fit(vx), fit(vz))

    # one global calibration scale K from the flat case (no per-trace, no per-
    # angle normalisation): the solutions are then compared as-is.
    vx0, vz0 = owl[0.0]
    a = np.concatenate([vx0.ravel(), vz0.ravel()])
    b = np.concatenate([ref_t.ravel(), ref_n.ravel()])   # th=0: vx=tang, vz=norm
    K = np.dot(a, b) / np.dot(a, a)

    results = {}
    for th in ANGLES:
        s, c = np.sin(np.radians(th)), np.cos(np.radians(th))
        # descending-downdip surface: normal=(-sin,cos), tangent(+r)=(cos,sin)
        ref_vx = c * ref_t - s * ref_n
        ref_vz = s * ref_t + c * ref_n
        vx, vz = owl[th]        
        owlx, owlz = K * vx, K * vz                # as-is, single global scale
        # both reported as RELATIVE ERRORS (0 = perfect):
        #   shape err = per-trace amplitude-normalized waveform L2 error,
        #               mean of both components
        #   amp   err = |OWL/ref energy ratio - 1|
        sh = 0.5 * (shape_misfit(vx, ref_vx) + shape_misfit(vz, ref_vz))
        eo = np.sqrt((owlx ** 2 + owlz ** 2).sum())
        er = np.sqrt((ref_vx ** 2 + ref_vz ** 2).sum())
        amperr = abs(eo / er - 1.0)
        results[th] = dict(vx=owlx, vz=owlz, rvx=ref_vx, rvz=ref_vz,
                           shape=sh, amperr=amperr)
        print(f'  tilt angle={th:4.0f} deg :  shape err={sh.mean():.3f}   amp err={amperr:.3f}')

    tol = METHODS[method][1]
    worst = max(max(r['shape'].mean(), r['amperr']) for r in results.values())
    passed = worst < tol
    print(f'\n  worst-case error (shape or amplitude) = {worst:.3f}')
    print(f'  {"PASSED" if passed else "FAILED"} (tol {tol:.2f})')
    return passed, results


def run():
    passed, results = {}, {}
    for method in METHODS:
        print(f'\n  free_surface_method = {method}')
        passed[method], results[method] = run_method(method)
    _plot(results)
    return all(passed.values()), results


def _plot(results):
    """One column per tilt angle.  Rows: snapshot of the energy-preserving run, vertical
    and horizontal velocity of both methods, and shape error at each receiver."""
    exact = results['energy-preserving']                   # holds the reference, too
    t = np.arange(exact[0.0]['rvz'].shape[0]) * DATA_DT
    sc = 80.0 / max(np.abs(r['rvz']).max() for r in exact.values())
    xext, zext = (NX - 1) * DX, (NZ - 1) * DZ

    with plt.rc_context({'font.family': 'Arial', 'font.size': 9,
                         'xtick.direction': 'in', 'ytick.direction': 'in'}):
        fig, axes = plt.subplots(4, len(ANGLES), figsize=(7.2, 7.8), sharex='row', sharey='row',
                                 gridspec_kw={'height_ratios': [0.9, 2, 2, 1]})
        for thd, (ax, bx, cx, dx) in zip(ANGLES, axes.T):
            th = np.radians(thd)

            # map_irregular_to_regular writes the regular snapshot on
            # z = (j - 1)*DZ - topo_max, so plot depth below z=0 with that shift.
            snap = read_snapshot('energy-preserving', thd, 'z', SNAP_L)
            clip = 0.25 * (np.percentile(np.abs(snap), 99.5) or 1.0)
            topo_max = owl_topo_max(thd)
            ax.imshow(snap, cmap='bwr', vmin=-clip, vmax=clip, aspect='auto',
                      extent=[0, xext, zext - topo_max, -topo_max])
            xs = np.array([0.0, xext])
            ax.plot(xs, -topo_elevation(thd, xs), 'k-', lw=1.2)
            rxs = XC + OFFSETS * np.cos(th)
            ax.plot(rxs, -topo_elevation(thd, rxs), 'bv', ms=3.5, clip_on=False,
                    label='Receiver')
            ax.plot(XC, -topo_elevation(thd, XC), 'r*', ms=8, clip_on=False, label='Force')
            ax.set(xlim=(0, xext), xticks=(0, 500, 1000))
            ax.set_title(f'Tilt {thd:.0f}°', fontsize=9, pad=8)

            for a, key in ((bx, 'vz'), (cx, 'vx')):
                a.plot(t, OFFSETS + sc * exact[thd]['r' + key], 'k-', lw=2.2, label='Exact')
                for method, (_, _, name, line) in METHODS.items():
                    a.plot(t, OFFSETS + sc * results[method][thd][key], line, lw=1.0, label=name)
                a.set(xlim=(0, TMAX), ylim=(650, 50), xticks=(0.1, 0.3, 0.5))
            for method, (_, _, name, line) in METHODS.items():
                dx.plot(OFFSETS, 100 * results[method][thd]['shape'], line, marker='o', ms=3)
            dx.set(xlim=(100, 600), ylim=(0, 7), xticks=(200, 400), yticks=(0, 2, 4, 6))

        for a, label in zip(axes[:, 0], ('Depth (m)', 'Vertical velocity\nOffset (m)',
                                         'Horizontal velocity\nOffset (m)', 'Shape error (%)')):
            a.set_ylabel(label)
        for a, label in zip(axes[:, len(ANGLES) // 2], ('Horizontal position (m)', 'Time (s)',
                                                        'Time (s)', 'Offset (m)')):
            a.set_xlabel(label)
        fig.align_ylabels(axes[:, 0])
        fig.tight_layout(rect=(0, 0.035, 1, 1), pad=0.3, w_pad=0.6, h_pad=0.8)
        panel = axes[0, 0].get_window_extent()              # equal scales in x and z
        axes[0, 0].set_ylim(xext * panel.height / panel.width, 0)
        lines = axes[0, 0].get_lines()[1:] + axes[1, 0].get_lines()[::len(OFFSETS)]
        fig.legend(handles=lines, loc='lower center', ncol=len(lines), frameon=False)
        fig.savefig(os.path.join(PLOT, 'test7_elastic_lamb_tilt.png'), dpi=300)
        plt.close()
    print('figure ->', os.path.join(PLOT, 'test7_elastic_lamb_tilt.png'))


if __name__ == '__main__':
    passed, _ = run()
    sys.exit(0 if passed else 1)
