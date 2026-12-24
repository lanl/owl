"""
Experiment 1: accuracy of three free-surface methods against the grid spacing.

A horizontal force acts on the flat surface of a homogeneous elastic half-space (vp/vs = sqrt(3)). A
receiver on the surface records the horizontal velocity 20 S wavelengths away. Three finite-difference
schemes on the standard staggered grid are compared with the exact solution of Lamb's problem:

    Summation-by-parts FD   stencils of order 8/4 of Prochnow et al. (2017)
    Refinement              free_surface_method = refined-mesh with free_surface_dz_refine = 4
    Energy conserving       free_surface_method = energy-preserving

The schemes differ only in the rows and the z derivatives near the surface. For each of them, the
script computes the vibration modes of the grid for every horizontal wavenumber and sums them to a
seismogram. This needs no run of OWL and has no time-step error. The stencils of the energy-conserving
method come from src/lib/free_surface_tables.f90.

    python error_vs_sampling.py
"""

import os
import re
from multiprocessing import Pool

os.environ['OMP_NUM_THREADS'] = '1'           # one thread per process; must precede numpy
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.path.join(HERE, '..', '..', 'src', 'lib', 'free_surface_tables.f90')

# The S velocity, the density, and the grid spacing are 1
VP = np.sqrt(3.0)
RAYLEIGH_SPEED = 0.9194
WAVELENGTHS = 20                              # distance in S wavelengths
SAMPLING = [6, 7, 8, 9, 10, 11, 13]           # grid points per S wavelength at the dominant frequency
SHOW = 9                                      # sampling of the seismograms in the figure

# Stencils inside the medium: order 16 of OWL (module_fdcoef.f90), and order 8 of the summation-by-parts FD
C16 = np.array([0.1259312e+1, -0.1280347e+0, 0.3841945e-1, -0.1473229e-1,
                0.5924913e-2, -0.2248618e-2, 0.7179226e-3, -0.1400855e-3])
C8 = np.array([1225/1024, -245/3072, 49/5120, -5/7168])

# Summation-by-parts FD near the surface: first 8 x 8 block of the derivative from integer to half-integer
# rows (times the row height), and row heights. From https://github.com/ooreilly/sbp (MIT License,
# Copyright (c) 2017 ooreilly)
SBP_D = np.array([
    [-1.15927791, 1.08649665, 0.08235828, -0.02341742, 0.05989919, -0.05749909, 0.00612609, 0.00531421],
    [0.10225822, -0.73581319, 0.73697749, 0.14732251, -0.49388162, 0.27400663, -0.01021500, -0.02065504],
    [0.12235496, -0.64690415, -0.31951655, -0.16790851, 1.47204955, -0.49788063, 0.01915544, 0.01864990],
    [-0.06474950, 0.33246488, -0.70323144, 0.43717880, -0.25559666, 0.37638358, -0.15088274, 0.02843307],
    [-0.01800063, 0.03361733, 0.17030986, -0.67749666, -0.13077615, 0.34419036, 0.34375282, -0.06489940],
    [0.02778298, -0.10332517, 0.03624585, 0.39016118, -0.77657850, -0.51023038, 0.94647018, -0.01939891],
    [-0.01396330, 0.03694653, 0.01207587, -0.12208548, 0.10750882, 0.08348590, -1.17428112, 1.14119262],
    [0.00359516, -0.00348289, -0.01521935, 0.01624558, 0.01737537, -0.01315392, 0.02874710, -1.15951628]])
SBP_HI = [0.33898156, 1.21708442, 1.18336149, 0.25493269, 1.95588907, 0.35257601, 1.23193178, 0.96524297]
SBP_HH = [1.20701826, 0.36874069, 1.85461416, 0.39080476, 1.14223509, 1.09549745, 0.92610472, 1.01498488]


# ----------------------------------------------------------------------------------------------------
# Free-surface methods. Each function returns
#     dh    z derivative at the half-integer rows of a velocity at the integer rows
#     di    z derivative at the integer rows of a velocity at the half-integer rows
#     hi    heights of the integer rows (the first one is on the surface)
#     hh    heights of the half-integer rows
# ----------------------------------------------------------------------------------------------------
def staggered(c, n):
    """Staggered z derivative without a surface, from the integer to the half-integer rows."""
    d = np.zeros((n, n))
    for m, a in enumerate(c, 1):
        i = np.arange(n)
        d[i[i + m < n], (i + m)[i + m < n]] = a
        d[i[i - m + 1 >= 0], (i - m + 1)[i - m + 1 >= 0]] = -a
    return d


def summation_by_parts(depth, ppw):
    n = depth
    d = staggered(C8, n)
    d[:8, :8] = SBP_D
    hi, hh = np.ones(n), np.ones(n)
    hi[:8], hh[:8] = SBP_HI, SBP_HH
    return d/hh[:, None], -d.T/hi[:, None], hi, hh


def refinement(depth, ppw):
    """OWL's refined mesh: dz/4 down to half a wavelength, then 2.5% larger from row to row up to 1.5 dz."""
    dz = 0.25
    z = list(np.arange(0.0, np.ceil(0.5*ppw) - 1.0 + 0.5*dz, dz))
    while z[-1] < depth:
        dz = min(1.025*dz, 1.5)
        z.append(z[-1] + dz)
    n = len(z) - 1
    z = np.array(z)
    hi = np.gradient(z)[:n]
    hh = np.gradient(np.r_[-0.5*z[1], 0.5*(z[1:] + z[:-1])])[1:]

    # The velocities above the surface are mirror images
    dh, di = np.zeros((n, n)), np.zeros((n, n))
    for m, a in enumerate(C16, 1):
        for i in range(n):
            if i + m < n:
                dh[i, i + m] += a
            dh[i, abs(i - m + 1)] -= a
            if i + m - 1 < n:
                di[i, i + m - 1] += a
            di[i, i - m if i >= m else m - i - 1] -= a
    dh, di = dh/hh[:, None], di/hi[:, None]
    hi[0] *= 0.5
    return dh, di, hi, hh


def energy_conserving(depth, ppw):
    """One-sided stencils and row heights of OWL for the stencil order 16."""
    text = open(TABLES).read().split('#ifdef _fdorder16_')[1].split('#endif')[0]

    def table(name):
        numbers = re.search(name + r' = (?:reshape\()?\[(.*?)\]', text, re.S)[1]
        return np.array([float(a) for a in numbers.replace('&', '').split(',')])

    n = depth
    hi, hh = np.ones(n), np.ones(n)
    m = len(table('fs_hi'))
    hi[:m], hh[:m] = table('fs_hi'), table('fs_hh')
    dh = staggered(C16, n)
    di = -dh.T
    a, b = table('fs_dih').reshape(m, -1), table('fs_dhi').reshape(m, -1)
    dh[:m, :a.shape[1]], di[:m, :b.shape[1]] = a, b
    return dh, di, hi, hh


METHODS = {'Summation-by-parts FD': (summation_by_parts, 'magenta', 's', '-'),
           'Refinement': (refinement, 'blue', 'v', '-'),
           'Energy conserving': (energy_conserving, 'red', 'o', '--')}


# ----------------------------------------------------------------------------------------------------
# Seismogram on the grid
# ----------------------------------------------------------------------------------------------------
def one_wavenumber(stencils, k, t, wmax):
    """Velocity of the first integer row for a unit impulse on it, horizontal wavenumber k."""
    dh, di, hi, hh = stencils
    n = len(hi) - 8                           # the last velocities are zero (rigid bottom)
    dh, di, zero = dh[:, :n], di[:, :n], np.zeros((n + 8, n))
    kx = 2.0*np.sum(C16*np.sin((np.arange(8) + 0.5)*k))*np.eye(n + 8, n)

    # Strains from vx (integer rows) and vz (half-integer rows)
    exx, ezz, exz = np.hstack([kx, zero]), np.hstack([zero, di]), np.hstack([dh, -kx])

    # Elastic constants times the row heights; szz = 0 on the surface
    lam, l2m = VP**2 - 2.0, VP**2
    c11, c13, c33, c55 = l2m*hi, lam*hi, l2m*hi, hh
    c11[0], c13[0], c33[0] = hi[0]*(l2m - lam**2/l2m), 0.0, 0.0

    stiffness = (exx.T @ (c11[:, None]*exx + c13[:, None]*ezz) + ezz.T @ (c13[:, None]*exx + c33[:, None]*ezz)
                 + exz.T @ (c55[:, None]*exz))
    m = 1.0/np.sqrt(np.r_[hi[:n], hh[:n]])
    w2, u = np.linalg.eigh(m[:, None]*stiffness*m)
    w = np.sqrt(np.maximum(w2, 0.0))
    low = w < wmax
    return np.cos(np.outer(t, w[low])) @ (u[0, low]*m[0])**2


def grid_solution(method, ppw, x, t, pool):
    T = t[-1]
    depth = int(np.sqrt((0.5*VP*T)**2 - 0.25*x**2)) + 11      # no reflection from the bottom before T
    stencils = method(depth, ppw)
    dk = 2.0*np.pi/(x + VP*T)
    k = (np.arange(int(min(5.0*2.0*np.pi/ppw, 0.98*np.pi)/dk)) + 0.5)*dk
    v = pool.starmap(one_wavenumber, [(stencils, a, t, 5.5*2.0*np.pi/ppw) for a in k], chunksize=2)
    v = np.cos(k*x) @ np.array(v)*dk/np.pi
    v[0] *= 0.5
    n, dt = len(t), t[1] - t[0]
    return np.fft.irfft(np.fft.rfft(v, 2*n)*np.fft.rfft(ricker(t, ppw), 2*n), 2*n)[:n]*dt


# ----------------------------------------------------------------------------------------------------
# Exact solution
# ----------------------------------------------------------------------------------------------------
def ricker(t, period):
    a = (np.pi*(t/period - 1.5))**2
    return (1.0 - 2.0*a)*np.exp(-a)


def exact_solution(ppw, x, t):
    """Integral over the wavenumber and the frequency; a complex frequency keeps the integrand smooth."""
    n, dt = 2*len(t), t[1] - t[0]
    T, damp = n*dt, 4.0/(n*dt)
    decay = np.exp(-damp*np.arange(n)*dt)
    source = np.fft.rfft(np.r_[ricker(t, ppw), 0.0*t]*decay)
    f = np.fft.rfftfreq(n, dt)
    dk = np.pi/(x + VP*T)
    k = (np.arange(int(6.0*2.0*np.pi/ppw/dk)) + 0.5)*dk
    v = np.zeros(len(f), complex)
    for i in range(1, np.searchsorted(f, 5.0/ppw)):
        w = 2.0*np.pi*f[i] - 1j*damp
        a, b, q = np.sqrt(k**2 - (w/VP)**2), np.sqrt(k**2 - w**2), 2.0*k**2 - w**2
        green = -w**2*b/(q**2 - 4.0*k**2*a*b)
        v[i] = 1j*w*source[i]*np.sum(green*np.cos(k*x))*dk/np.pi
    return (np.fft.irfft(v, n)/decay)[:len(t)]


# ----------------------------------------------------------------------------------------------------
if __name__ == '__main__':
    error, show = {name: [] for name in METHODS}, {}
    print(f'Error (%) of the horizontal surface velocity after {WAVELENGTHS} S wavelengths')
    print('Points per S wavelength' + ''.join(f'{name:>24s}' for name in METHODS))
    with Pool() as pool:
        for ppw in SAMPLING:
            x = float(WAVELENGTHS*ppw)
            t = np.arange(0.0, x/RAYLEIGH_SPEED + 4.0*ppw, 0.25)
            ref = exact_solution(ppw, x, t)
            use = t < x/RAYLEIGH_SPEED + 3.0*ppw
            v = {name: grid_solution(method, ppw, x, t, pool) for name, (method, _, _, _) in METHODS.items()}
            for name in METHODS:
                error[name].append(100.0*np.linalg.norm((v[name] - ref)[use])/np.linalg.norm(ref[use]))
            print(f'{ppw:23d}' + ''.join(f'{error[name][-1]:24.2f}' for name in METHODS), flush=True)
            if ppw == SHOW:
                show = {'time': t/ppw, 'Exact': ref/abs(ref).max(), **{name: a/abs(ref).max() for name, a in v.items()}}

    plt.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'xtick.direction': 'in', 'ytick.direction': 'in'})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.3))
    exact, = bx.plot(show['time'], show['Exact'], color='black', lw=3.0)
    lines = []
    for name, (_, color, marker, style) in METHODS.items():
        lines += ax.semilogy(SAMPLING, error[name], color=color, marker=marker, lw=1.8)
        bx.plot(show['time'], show[name], style, color=color, lw=1.4)
    ax.set_xlabel('Grid points per S wavelength')
    ax.set_ylabel(f'Error after {WAVELENGTHS} S wavelengths (%)')
    ax.set_ylim(0.2, 200)
    ax.set_yticks([1, 10, 100], ['1', '10', '100'])
    ax.grid(color='0.85', lw=0.6)
    bx.set_xlabel('Time (periods)')
    bx.set_ylabel('Normalized horizontal velocity')
    bx.set_xlim(21.2, 25.0)
    bx.set_ylim(-0.85, 1.15)
    bx.set_yticks([-0.5, 0.0, 0.5, 1.0])
    bx.text(0.03, 0.96, f'{SHOW} points per\nS wavelength', transform=bx.transAxes, va='top')
    fig.tight_layout(rect=(0, 0.09, 1, 1), pad=0.3, w_pad=1.5)
    fig.legend([exact] + lines, ['Exact'] + list(METHODS), loc='lower center', ncol=4, frameon=False, columnspacing=1.5)
    fig.savefig(os.path.join(HERE, 'error_vs_sampling.png'), dpi=300)
