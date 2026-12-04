#
# Plot the true and inverted velocity perturbations, the model errors and the seismograms of one event
#
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

plt.rcParams.update({'font.family': 'sans-serif',
                     'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
                     'font.size': 11, 'axes.titlesize': 11, 'axes.labelsize': 11,
                     'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 9})

nx, nz = 401, 201
dx = 0.01
niter = 20
extent = [-0.5*dx, (nx - 0.5)*dx, (nz - 0.5)*dx, -0.5*dx]


def load(path):
    """Read an OWL model file as an (nz, nx) array."""
    return np.fromfile(path, np.float32).reshape(nx, nz).T.astype(np.float64)


def load_su(path):
    """Read a SU file of OWL as an (nt, ntrace) array and its sampling interval (s).

    Each trace has a 240-byte header followed by float32 samples; the header stores the
    number of samples and the sampling interval (in microseconds) at bytes 114 and 116."""
    raw = np.fromfile(path, np.uint8)
    nt = int(raw[114:116].view(np.uint16)[0])
    dt = int(raw[116:118].view(np.uint16)[0])*1.0e-6
    return raw.reshape(-1, 240 + 4*nt)[:, 240:].copy().view(np.float32).T, dt


vp = load('model/vp.bin')
vp_init = load('model/vp_init.bin')
events = np.loadtxt('events.txt')
e0 = np.sqrt(np.mean((vp_init - vp)**2))


def model_error(run):
    """Root-mean-square difference from the true model, relative to that of the initial model,
    from the initial model (iteration 0) to the last iteration."""
    models = ['model/vp_init.bin'] + [f'{run}/iteration_{k}/model/updated_vp.bin' for k in range(1, niter + 1)]
    return np.array([np.sqrt(np.mean((load(m) - vp)**2))/e0 for m in models])


def show_model(ax, m, title):
    im = ax.imshow(m - vp_init, extent=extent, cmap='seismic', vmin=-300, vmax=300, interpolation='none')
    ax.plot(events[:, 1]/1e3, events[:, 2]/1e3, '*', color='#ffff00', mec='k', mew=0.5, ms=7)
    ax.set_title(title, loc='left')
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_yticks([0, 1, 2])
    return im


def show_error(ax, runs, title):
    for run, label, color, style in runs:
        ax.semilogy(range(0, niter + 1), error[run], color=color, ls=style, lw=1.6, label=label)
    ax.set_xlabel('Iteration')
    ax.set_ylabel('Relative model error')
    ax.set_title(title, loc='left')
    ax.set_xlim(0, niter)
    ax.set_ylim(0.3, 20)
    ax.set_yticks([0.5, 1, 2, 5, 10])
    ax.set_yticklabels(['0.5', '1', '2', '5', '10'])
    ax.minorticks_off()
    ax.legend(frameon=False, loc='upper center', ncol=2, columnspacing=1.0, handlelength=1.6)


runs_explosion = [('test_waveform_true_source', 'L2, true sources', '#000000', '--'),
                  ('test_waveform', 'L2', '#ff0000', '-'),
                  ('test_dd_traveltime', 'DD traveltime', '#0000ff', '-'),
                  ('test_dd_adaptive', 'DD adaptive', '#00a000', '-')]
runs_force = [('test_force_dd_traveltime', 'DD traveltime', '#0000ff', '-'),
              ('test_force_dd_adaptive', 'DD adaptive', '#00a000', '-')]

error = {run: model_error(run) for run, *_ in runs_explosion + runs_force}
print(f'{"Data":<11}{"Run":<20}{"Final error":>13}{"Minimum error":>15}{"Iteration":>11}')
for data, runs in (('Explosions', runs_explosion), ('Forces', runs_force)):
    for run, label, *_ in runs:
        e = error[run]
        print(f'{data:<11}{label:<20}{e[-1]:>13.3f}{e.min():>15.3f}{np.argmin(e):>11d}')

Path('figures').mkdir(exist_ok=True)

# Figure 1: data of the explosive events
fig, axes = plt.subplots(3, 2, figsize=(6.8, 5.6), constrained_layout=True)
im = show_model(axes[0, 0], vp, '(a) True model')
for ax, (run, label, *_), tag in zip(axes.ravel()[1:5], runs_explosion, 'bcde'):
    show_model(ax, load(f'{run}/iteration_{niter}/model/updated_vp.bin'), f'({tag}) {label}')
show_error(axes[2, 1], runs_explosion, '(f) Model error')
for ax in axes[:, 0]:
    ax.set_ylabel('Depth (km)')
axes[2, 0].set_xlabel('Distance (km)')
for ax in (axes[0, 1], axes[1, 1]):
    ax.tick_params(labelleft=False)
for ax in (axes[0, 0], axes[0, 1], axes[1, 1]):
    ax.tick_params(labelbottom=False)
cb = fig.colorbar(im, ax=axes[:2, 1].tolist(), shrink=0.8, aspect=20, pad=0.03)
cb.set_label('Velocity perturbation (m/s)')
fig.savefig('figures/double_difference_explosions.pdf')
fig.savefig('figures/double_difference_explosions.png', dpi=200)

# Figure 2: data of the force events
event = 9
fig, axes = plt.subplots(2, 2, figsize=(6.8, 3.9), constrained_layout=True)
ax = axes[0, 0]
d, dt = load_su(f'data_force/shot_{event}_seismogram_p.su')
nt = d.shape[0]
clip = 0.5*np.abs(d).max()
ax.imshow(d, extent=[-0.02, 4.02, (nt - 0.5)*dt, -0.5*dt], aspect='auto', cmap='seismic', vmin=-clip, vmax=clip,
          interpolation='none')
ax.set_ylim(1.7, 0.4)
ax.set_xticks([0, 1, 2, 3, 4])
ax.set_xlabel('Distance (km)')
ax.set_ylabel('Time (s)')
ax.set_title(f'(a) Event {event}', loc='left')
show_error(axes[0, 1], runs_force, '(b) Model error')
for ax, (run, label, *_), tag in zip(axes[1, :], runs_force, 'cd'):
    im = show_model(ax, load(f'{run}/iteration_{niter}/model/updated_vp.bin'), f'({tag}) {label}')
    ax.set_xlabel('Distance (km)')
axes[1, 0].set_ylabel('Depth (km)')
axes[1, 1].tick_params(labelleft=False)
cb = fig.colorbar(im, ax=axes[1, :].tolist(), shrink=0.8, aspect=12, pad=0.02, ticks=[-300, 0, 300])
cb.set_label('Velocity\nperturbation (m/s)')
fig.savefig('figures/double_difference_forces.pdf')
fig.savefig('figures/double_difference_forces.png', dpi=200)
