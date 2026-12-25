#
# Types of sources: explosion, forces, moment tensor, custom source time function, and several
# point sources in one shot, in a homogeneous elastic medium.
#
# Usage: python3 example_source_types.py
# The figure is output_source_types/source_types.png.
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import owl

# ==================================================================
# Medium: models can be numbers if nx and nz are given

s = owl.elastic2(vp=3000, vs=1700, rho=2200, nx=201, nz=201, dx=5, dz=5, tmax=0.2, data_dt=1e-3)
s.snaps = [0.18, 1, 0.18]           # one snapshot
s.receivers(x=np.arange(0, 1001, 10), z=0)

# ==================================================================
# Sources: x, z, and f0 are always required. The other arguments have defaults. The order of the
# moment tensor is Mxx, Myy, Mzz, Mxy, Mxz, Myz

common = dict(x=500, z=500, f0=25)

t = np.arange(1201)*1e-4
burst = np.sin(2*np.pi*25*t)*np.hanning(1201)

sources = {
    'Explosion': dict(common),
    'Vertical force': dict(common, mechanism='force'),
    'Force at 45 degrees': dict(common, mechanism='force', polar=45),
    'Moment tensor, Mxz': dict(common, mt=[0, 0, 0, 0, 1, 0]),
    'Custom wavelet': dict(common, stf=(t, burst)),
    'Nine explosions with delays': dict(common, x=np.linspace(300, 700, 9), t0=np.linspace(0, 0.06, 9)),
}

# ==================================================================
# One shot for each source. Only the source changes, so one solver object is enough

plt.rcParams.update({'font.family': 'Arial', 'font.size': 13})
fig, axs = plt.subplots(2, 3, figsize=(10, 7), layout='constrained', sharex=True, sharey=True)

for ax, (name, source) in zip(axs.flat, sources.items()):
    s.source(**source)
    s.forward()
    v = s.snap_z[0]
    clip = np.percentile(np.abs(v), 99)
    ax.imshow(v, extent=[0, 1, 1, 0], cmap='gray', vmin=-clip, vmax=clip)
    ax.set_title(name)

fig.supxlabel('X (km)')
fig.supylabel('Z (km)')

os.makedirs('output_source_types', exist_ok=True)
fig.savefig('output_source_types/source_types.png', dpi=150)
