#!/bin/bash

set -e

export OMP_NUM_THREADS=1

# Create the models and the geometries
python3 create_model_and_geometry.py

# Compute the seismograms of the explosive events and of the force events with their true sources
mpirun -np 16 owl_modeling2 param_modeling.rb
mpirun -np 16 owl_modeling2 param_modeling_force.rb

# FWI of the data of the explosive events: L2 with the true sources, then L2 and the
# two double-difference misfits with the catalog sources
mpirun -np 16 owl_fwi2 param_fwi_waveform_true_source.rb
mpirun -np 16 owl_fwi2 param_fwi_waveform.rb
mpirun -np 16 owl_fwi2 param_fwi_dd_traveltime.rb
mpirun -np 16 owl_fwi2 param_fwi_dd_adaptive.rb

# FWI of the data of the force events with the catalog sources
mpirun -np 16 owl_fwi2 param_fwi_force_dd_traveltime.rb
mpirun -np 16 owl_fwi2 param_fwi_force_dd_adaptive.rb

# Plot the models, the model errors and the seismograms of one force event
python3 plot.py
