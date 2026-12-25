#
# Elastic modeling in 2D in a tilted transversely isotropic (TTI) medium with topography.
#
# Usage: python3 example_tti_2d.py
# The figure is output_tti_2d/tti_2d.png.
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import owl

# ==================================================================
# Topography: elevation at the grid points, shape (nx)

x = np.arange(301)*10.0
topo = 150*np.exp(-((x - 900)/350)**2) + 100*np.exp(-((x - 2200)/250)**2)

# ==================================================================
# Model: arrays of the shape (nz, nx). The first row is at the highest elevation. The layers dip
# to the right at 25 degrees, and the symmetry axis is perpendicular to the layers.

dip = np.radians(25)
z = np.arange(151)*10.0 - topo.max()
depth = z[:, None] - np.tan(dip)*(x - 1500)     # depth of the layers at x = 1500 m
shale = (depth > 400) & (depth < 800)

vp = np.where(depth < 400, 2400, np.where(shale, 2900, 3600))
vs = vp/1.8
rho = 310*vp**0.25
epsilon = np.where(shale, 0.25, 0.05)
delta = np.where(shale, 0.10, 0.02)

# ==================================================================
# Shot: a vertical force on the hill, and receivers along the surface

s = owl.tti2(vp=vp, vs=vs, rho=rho, dx=10, dz=10, tmax=1.6, data_dt=2e-3)
s.anisotropy_type = 'thomsen'
s.epsilon, s.delta, s.theta = epsilon, delta, dip       # a number is a constant model
s.yn_free_surface = True
s.topo = topo
s.measure_source_depth_from_surface = True
s.measure_receiver_depth_from_surface = True
s.snaps = [0.1, 0.1, 0.8]                               # begin, interval, and end
s.source(x=900, z=0, mechanism='force', f0=8, amp=1e6)
s.receivers(x=x[::2], z=0)
s.forward()

print('Time step: %g s' % s.dt_used)
print('Seismograms (nt, nr):', s.data_z.shape)
print('Snapshots (number, nz, nx):', s.snap_z.shape, 'at', s.snap_t, 's')

# ==================================================================
# Figure

plt.rcParams.update({'font.family': 'Arial', 'font.size': 13})
fig, axs = plt.subplots(2, 2, figsize=(10, 7), layout='constrained', height_ratios=[2, 3])


def gray(v, percent):
    clip = np.percentile(np.abs(v), percent)
    return dict(cmap='gray', vmin=-clip, vmax=clip)


def section(ax, v, title, **options):
    ax.set(title=title, xlabel='X (km)', ylabel='Z (km)')
    v = np.where(z[:, None] < -topo, np.nan, v)         # nothing above the surface
    im = ax.imshow(v, extent=[0, 3, z[-1]/1000, z[0]/1000], aspect='auto', **options)
    ax.plot(x/1000, -topo/1000, 'k', lw=1.5)
    return im


def seismograms(ax, v, title):
    ax.set(title=title, xlabel='X (km)', ylabel='Time (s)')
    ax.imshow(v, extent=[0, 3, 1.6, 0], aspect='auto', **gray(v, 96))


im = section(axs[0, 0], epsilon, 'Model', cmap='jet')
fig.colorbar(im, ax=axs[0, 0], label='Epsilon')
axs[0, 0].plot(0.9, -0.15, 'k*', ms=12, clip_on=False)
section(axs[0, 1], s.snap_z[4], 'Vz at %g s' % s.snap_t[4], **gray(s.snap_z[4], 97))
seismograms(axs[1, 0], s.data_x, 'Vx seismograms')
seismograms(axs[1, 1], s.data_z, 'Vz seismograms')

os.makedirs('output_tti_2d', exist_ok=True)
fig.savefig('output_tti_2d/tti_2d.png', dpi=150)
