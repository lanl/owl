#
# One elastic shot in a 2D random geological model with a free surface. RGM generates
# the model, OWL models the shot, and pymplot plots the Vp model, a wavefield snapshot,
# and the seismograms into output_elastic_2d/elastic_2d.png.
#
# Usage: python3 example_elastic_2d.py
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import numpy as np
import owl
import rgm
from pymplot import showmatrix

os.makedirs('output_elastic_2d', exist_ok=True)

# ==================================================================
# Model: 2 km deep and 4 km wide

p = rgm.rgm2(n1=201, n2=401, nl=25, nf=4, seed=1, yn_elastic=True,
             refl_shape='random', refl_smooth=40, refl_height=[0.0, 15.0])
p.generate()

# ==================================================================
# Shot: an explosion at a depth of 60 m, and receivers on the free surface

s = owl.elastic2(vp=p.vp, vs=p.vs, rho=p.rho, dx=10, dz=10, tmax=2, data_dt=2e-3)
s.yn_free_surface = True
s.snaps = [0.1, 0.1, 1.0]
s.source(x=1400, z=60, f0=10, amp=1e6)
s.receivers(x=np.arange(0, 4001, 20), z=0)
s.forward()

print('Time step: %g s' % s.dt_used)
print('Shape of the seismograms:', s.data_z.shape)
print('Shape of the snapshots:', s.snap_z.shape)

# ==================================================================
# Figure: the positions and sizes of the panels are in inches

plt.rcParams.update({'font.family': 'Arial', 'font.size': 14})
fw, fh = 10.7, 7.2
fig = plt.figure(figsize=(fw, fh))


def panel(x, y, w, h):
    return fig.add_axes([x/fw, y/fh, w/fw, h/fh])


def clip(v, percent):
    return np.percentile(np.abs(v), percent)


size = dict(label1size=14, label2size=14, tick1size=14, tick2size=14)
axis2 = dict(label2='X (km)', tick2d=1, ticktop=False, tickbottom=True)

# Model and the snapshot at 0.7 s
axis1 = dict(d1=0.01, d2=0.01, label1='Z (km)', tick1d=1)
a, b = panel(0.8, 4.8, 4, 2), panel(6.55, 4.8, 4, 2)
showmatrix(p.vp/1000, ax=a, colormap='jet', cmin=2, cmax=4, **axis1, **axis2, **size)
fig.colorbar(ScalarMappable(norm=Normalize(2, 4), cmap='jet'), cax=panel(4.9, 4.8, 0.15, 2), ticks=[2, 3, 4], label='Vp (km/s)')
showmatrix(s.snap_z[6], ax=b, colormap='binary', clip=clip(s.snap_z[6], 98), **axis1, **axis2, **size)

# Seismograms
axis1 = dict(d1=2e-3, d2=0.02, label1='Time (s)', tick1d=0.5)
c, d = panel(0.8, 0.7, 4, 3), panel(6.55, 0.7, 4, 3)
showmatrix(s.data_x, ax=c, colormap='binary', clip=clip(s.data_x, 97), **axis1, **axis2, **size)
showmatrix(s.data_z, ax=d, colormap='binary', clip=clip(s.data_z, 97), **axis1, **axis2, **size)

for ax, title in (a, 'Vp model'), (b, 'Vz at %g s' % s.snap_t[6]), (c, 'Vx seismograms'), (d, 'Vz seismograms'):
    ax.set_title(title, loc='left', fontsize=14)
fig.savefig('output_elastic_2d/elastic_2d.png', dpi=150)
