#
# Acoustic modeling in 2D: a marine model with a salt body, built with numpy.
#
# Usage: python3 example_acoustic_2d.py
# The figure is output_acoustic_2d/acoustic_2d.png.
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import owl

# ==================================================================
# Model: arrays of the shape (nz, nx), with a grid spacing of 10 m

z, x = np.meshgrid(np.arange(201)*10.0, np.arange(401)*10.0, indexing='ij')
water = z < 300
salt = ((x - 2400)/900)**2 + ((z - 1200)/300)**2 < 1
vp = np.where(water, 1500, np.where(salt, 4500, 1700 + 0.6*z))
rho = np.where(water, 1000, np.where(salt, 2200, 310*vp**0.25))

# ==================================================================
# Shot: an explosion with a 10 Hz Ricker wavelet, and hydrophones and geophones 20 m below the sea surface

s = owl.acoustic2(vp=vp, rho=rho, dx=10, dz=10, tmax=2, data_dt=2e-3)
s.yn_free_surface = True
s.data_name = ['p', 'z']            # pressure and vertical particle velocity
s.snaps = [0.2, 0.2, 1.0]           # begin, interval, and end
s.source(x=1000, z=10, f0=10, amp=1e6)
s.receivers(x=np.arange(0, 4001, 20), z=20)
s.forward()

print('Time step: %g s' % s.dt_used)
print('Seismograms (nt, nr):', s.data_p.shape)
print('Snapshots (number, nz, nx):', s.snap_p.shape, 'at', s.snap_t, 's')

# ==================================================================
# Figure

plt.rcParams.update({'font.family': 'Arial', 'font.size': 13})
fig, axs = plt.subplots(2, 2, figsize=(10, 7), layout='constrained', height_ratios=[2, 3])


def panel(ax, v, title, ylabel, bottom, **options):
    ax.set(title=title, xlabel='X (km)', ylabel=ylabel)
    return ax.imshow(v, extent=[0, 4, bottom, 0], aspect='auto', **options)


def gray(v, percent=97):
    clip = np.percentile(np.abs(v), percent)
    return dict(cmap='gray', vmin=-clip, vmax=clip)


im = panel(axs[0, 0], vp/1000, 'Model', 'Z (km)', 2, cmap='jet')
fig.colorbar(im, ax=axs[0, 0], label='Vp (km/s)')
axs[0, 0].plot(1.0, 0.01, 'k*', ms=12, clip_on=False)
panel(axs[0, 1], s.snap_p[3], 'Pressure at %g s' % s.snap_t[3], 'Z (km)', 2, **gray(s.snap_p[3]))
panel(axs[1, 0], s.data_p, 'Pressure seismograms', 'Time (s)', 2, **gray(s.data_p))
panel(axs[1, 1], s.data_z, 'Vz seismograms', 'Time (s)', 2, **gray(s.data_z))

os.makedirs('output_acoustic_2d', exist_ok=True)
fig.savefig('output_acoustic_2d/acoustic_2d.png', dpi=150)
