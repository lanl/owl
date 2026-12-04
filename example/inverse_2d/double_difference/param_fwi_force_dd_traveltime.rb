
nx = 401
nz = 201
dx = 10
dz = 10

dt = 1.0e-3
data_dt = 4.0e-3
tmax = 2.5
f0_factor = 1.5

ns = 16
file_geometry = geometry/geometry.txt

model_update = vp
file_vp = model/vp_init.bin

dir_record = data_force

process_grad = smooth
grad_smooth_x = 40
grad_smooth_z = 40

yn_energy_precond = y

niter_max = 20
min_vp = 1500
max_vp = 3600

misfit_type = dd-traveltime
trace_discard_threshold = 0.1
adj_nt = 626

dir_working = test_force_dd_traveltime
