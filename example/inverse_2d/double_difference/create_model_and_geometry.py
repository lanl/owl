#
# Create the true and initial models and the source-receiver geometries of the events
#
import numpy as np
from pathlib import Path

nx, nz = 401, 201
d = 10.0

# Initial model: P-wave velocity increasing linearly from 2000 m/s at the surface to 3000 m/s at 2 km depth
x = np.arange(nx)*d
z = np.arange(nz)*d
X, Z = np.meshgrid(x, z)
vp_init = 2000.0 + 0.5*Z


# True model: the initial model plus two Gaussian anomalies between the events and the receivers
def gauss(xc, zc, sigma):
    return np.exp(-((X - xc)**2 + (Z - zc)**2)/(2.0*sigma**2))


vp = vp_init + 300.0*gauss(1300.0, 600.0, 120.0) - 300.0*gauss(2700.0, 900.0, 120.0)

# OWL reads raw float32 arrays with z as the fastest axis
Path('model').mkdir(exist_ok=True)
vp.T.astype(np.float32).tofile('model/vp.bin')
vp_init.T.astype(np.float32).tofile('model/vp_init.bin')

# Sixteen events between 1.3 and 1.8 km depth; each has its own origin-time error, Ricker
# center frequency and amplitude, which the inversions do not know
ns = 16
rng = np.random.default_rng(2026)
xs = np.round(np.linspace(400.0, 3600.0, ns) + rng.uniform(-80.0, 80.0, ns))
zs = np.round(rng.uniform(1300.0, 1800.0, ns))
t0_error = np.round(rng.uniform(-0.04, 0.04, ns), 3)
f0 = np.round(rng.uniform(6.0, 10.0, ns), 1)
amp = np.round(10.0**rng.uniform(-0.5, 0.5, ns), 2)*1.0e6

# In the second data set, each event is a force whose direction makes an angle between 50 and
# 130 degrees with the vertical; its P waves reverse their polarity across a nodal line
polar = np.round(rng.uniform(50.0, 130.0, ns))

# The catalog: origin time 0.1 s, 8 Hz Ricker wavelet, amplitude 1e6 and explosion for every event
t0_catalog = 0.1
f0_catalog = 8.0
amp_catalog = 1.0e6

# Receivers every 40 m at 20 m depth
xr = np.arange(0.0, 4000.0 + 1.0, 40.0)
zr = 20.0


# Each shot file lists the shot ID, the number of sources, the source (x, y, z, mechanism, wavelet
# with its center frequency, amplitude and delay, and no filtering) and the receivers (x, y, z, weight)
def write_geometry(folder, t0, f0, amp, mechanism):
    Path(folder).mkdir(exist_ok=True)
    with open(f'{folder}/geometry.txt', 'w') as f:
        for i in range(ns):
            f.write(f'shot_{i + 1}_geometry.txt\n')
            lines = [str(i + 1), '1', f'{xs[i]:.1f} 0 {zs[i]:.1f}', mechanism[i],
                     f'ricker {f0[i]:.1f} {amp[i]:.4e} {t0[i]:.3f}', '0 0', str(xr.size)]
            lines += [f'{p:.1f} 0 {zr:.1f} 1' for p in xr]
            Path(f'{folder}/shot_{i + 1}_geometry.txt').write_text('\n'.join(lines) + '\n')


# The true sources model the observed data, and the catalog sources model the synthetic data of the inversions
write_geometry('geometry_true', t0_catalog + t0_error, f0, amp, ['explosion']*ns)
write_geometry('geometry_force', t0_catalog + t0_error, f0, amp, [f'force {a:.0f} 0' for a in polar])
write_geometry('geometry', np.full(ns, t0_catalog), np.full(ns, f0_catalog), np.full(ns, amp_catalog),
               ['explosion']*ns)

with open('events.txt', 'w') as f:
    f.write('# Event, x (m), z (m), origin-time error (s), Ricker center frequency (Hz), amplitude, '
            'force angle from the vertical (degrees)\n')
    for i in range(ns):
        f.write(f'{i + 1:3d} {xs[i]:8.1f} {zs[i]:8.1f} {t0_error[i]:8.3f} {f0[i]:6.1f} {amp[i]:10.3e} {polar[i]:6.0f}\n')

print(f'{ns} events, {xr.size} receivers per event')
