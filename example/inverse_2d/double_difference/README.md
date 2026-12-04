# FWI of passive data with double-difference misfits

This example compares the double-difference (DD) misfits `dd-traveltime` and `dd-adaptive` with the L2 misfit `waveform`. The data come from 16 buried events whose origin times, wavelets and amplitudes the inversions do not know.

## Files

| File or directory | Content |
|---|---|
| `create_model_and_geometry.py` | Creates the models, the geometries and `events.txt` |
| `model/vp_init.bin` | Initial model: 2000 m/s at the surface, increasing to 3000 m/s at 2 km depth |
| `model/vp.bin` | True model: the initial model plus a +300 m/s and a -300 m/s Gaussian anomaly |
| `events.txt` | True location, origin-time error, Ricker frequency, amplitude and force angle of each event |
| `geometry_true` | Explosions with the true source parameters |
| `geometry_force` | Forces with the true source parameters, whose P-wave polarity reverses across the array |
| `geometry` | Catalog sources for the inversions: explosions, origin time 0.1 s, 8 Hz Ricker wavelet, amplitude 1e6 |
| `param_modeling.rb` | Computes the observed data `data` with `geometry_true` |
| `param_modeling_force.rb` | Computes the observed data `data_force` with `geometry_force` |
| `param_fwi_*.rb` | The six inversions below |
| `run.sh` | Runs all the steps |
| `plot.py` | Prints the model error of each inversion |

## Inversions

| Parameter file | Data | Sources | Misfit |
|---|---|---|---|
| `param_fwi_waveform_true_source.rb` | `data` | `geometry_true` | `waveform` |
| `param_fwi_waveform.rb` | `data` | `geometry` | `waveform` |
| `param_fwi_dd_traveltime.rb` | `data` | `geometry` | `dd-traveltime` |
| `param_fwi_dd_adaptive.rb` | `data` | `geometry` | `dd-adaptive` |
| `param_fwi_force_dd_traveltime.rb` | `data_force` | `geometry` | `dd-traveltime` |
| `param_fwi_force_dd_adaptive.rb` | `data_force` | `geometry` | `dd-adaptive` |

The first inversion uses the true sources and serves as a reference. The two force inversions set `trace_discard_threshold = 0.1` to drop the weak traces near the nodal lines. Each inversion writes to `test_<name>`, where `<name>` is the parameter file name without `param_fwi_`.

The model error is the RMS difference between the inverted and true models, divided by that of the initial model.

## Running

`run.sh` needs `owl_modeling2` and `owl_fwi2` in the search path, and `numpy` and `matplotlib`.
