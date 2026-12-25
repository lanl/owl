#
# Several shots with MPI: each group of MPI ranks models its own shots.
#
# Usage: mpirun -np 4 python3 example_shots.py
#        or, for one shot after the other, python3 example_shots.py
# The seismograms are output_shots/shot_<number>.npy, and the figures output_shots/shot_<number>.png.
#

import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import owl

# ==================================================================
# Model: folded layers, an array of the shape (nz, nx)

z, x = np.meshgrid(np.arange(151)*10.0, np.arange(301)*10.0, indexing='ij')
depth = z + 80*np.sin(2*np.pi*x/2000)
vp = np.select([depth < 300, depth < 600, depth < 1000], [1800, 2300, 2800], 3400)

# ==================================================================
# Eight shots with the same receivers

s = owl.acoustic2(vp=vp, dx=10, dz=10, tmax=1.6, data_dt=2e-3)
s.receivers(x=np.arange(0, 3001, 20), z=20)
sx = np.linspace(100, 2900, 8)

os.makedirs('output_shots', exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 13})

# With n groups, each group models every n-th shot. A serial run has one group
for i in range(s.group, len(sx), s.ngroup):
    s.id = i + 1                                # number of the shot in messages and file names
    s.source(x=sx[i], z=20, f0=12)
    s.forward()
    np.save('output_shots/shot_%d.npy' % s.id, s.data_p)

    clip = np.percentile(np.abs(s.data_p), 95)
    fig, ax = plt.subplots(figsize=(5, 5), layout='constrained')
    ax.imshow(s.data_p, extent=[0, 3, 1.6, 0], aspect='auto', cmap='gray', vmin=-clip, vmax=clip)
    ax.set(title='Shot %d' % s.id, xlabel='X (km)', ylabel='Time (s)')
    fig.savefig('output_shots/shot_%d.png' % s.id, dpi=150)
    plt.close(fig)
