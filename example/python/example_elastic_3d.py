#
# Elastic modeling in 3D: a small earthquake, given by a moment tensor and a source time function,
# below a basin.
#
# Usage: python3 example_elastic_3d.py
# The figure is output_elastic_3d/elastic_3d.png.
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import owl

# ==================================================================
# Model: arrays of the shape (nz, ny, nx), with a grid spacing of 20 m

z, y, x = np.meshgrid(np.arange(41)*20.0, np.arange(61)*20.0, np.arange(81)*20.0, indexing='ij')
basin = z < 450*np.exp(-((x - 1000)/350)**2 - ((y - 600)/300)**2) - 50
vp = np.where(basin, 2200, 3600)
vs = np.where(basin, 1200, 2100)
rho = np.where(basin, 2000, 2400)

# ==================================================================
# Shot: a double couple at a depth of 500 m, and receivers along a line on the free surface. The order
# of the moment tensor is Mxx, Myy, Mzz, Mxy, Mxz, Myz

t = np.arange(4001)*1e-4            # the source time function is a Gaussian pulse
pulse = np.exp(-((t - 0.2)/0.05)**2)

s = owl.elastic3(vp=vp, vs=vs, rho=rho, dx=20, dy=20, dz=20, tmax=0.9, data_dt=2e-3)
s.yn_free_surface = True
s.free_surface_method = 'energy-preserving'
s.snaps = [0.2, 0.1, 0.5]           # begin, interval, and end
s.source(x=500, y=600, z=500, mt=[1, -1, 0, 0, 0, 0], amp=1e6, stf=(t, pulse), f0=6)
s.receivers(x=np.arange(0, 1601, 20), y=600, z=0)
s.forward()

print('Time step: %g s' % s.dt_used)
print('Seismograms (nt, nr):', s.data_z.shape)
print('Snapshots (number, nz, ny, nx):', s.snap_z.shape, 'at', s.snap_t, 's')

# ==================================================================
# Figure

plt.rcParams.update({'font.family': 'Arial', 'font.size': 13})
fig, axs = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')


def gray(v, percent):
    clip = np.percentile(np.abs(v), percent)
    return dict(cmap='gray', vmin=-clip, vmax=clip, interpolation='bilinear')


def panel(ax, v, title, ylabel, bottom, **options):
    ax.set(title=title, xlabel='X (km)', ylabel=ylabel)
    return ax.imshow(v, extent=[0, 1.6, bottom, 0], aspect='auto', **options)


section = s.snap_z[2][:, 30]        # vertical section at y = 600 m
surface = s.snap_z[3][0]            # map of the free surface

im = panel(axs[0, 0], vp[:, 30]/1000, 'Model at Y = 0.6 km', 'Z (km)', 0.8, cmap='jet')
fig.colorbar(im, ax=axs[0, 0], label='Vp (km/s)')
axs[0, 0].plot(0.5, 0.5, 'k*', ms=12)
panel(axs[0, 1], section, 'Vz at Y = 0.6 km, %g s' % s.snap_t[2], 'Z (km)', 0.8, **gray(section, 98))
panel(axs[1, 0], surface, 'Vz on the surface, %g s' % s.snap_t[3], 'Y (km)', 1.2, **gray(surface, 99))
panel(axs[1, 1], s.data_z, 'Vz seismograms', 'Time (s)', 0.9, **gray(s.data_z, 98))

os.makedirs('output_elastic_3d', exist_ok=True)
fig.savefig('output_elastic_3d/elastic_3d.png', dpi=150)
