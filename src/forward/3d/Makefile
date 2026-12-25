#
# © 2025-2026. Triad National Security, LLC. All rights reserved.
#
# This program was produced under U.S. Government contract 89233218CNA000001
# for Los Alamos National Laboratory (LANL), which is operated by
# Triad National Security, LLC for the U.S. Department of Energy/National Nuclear
# Security Administration. All rights in the program are reserved by
# Triad National Security, LLC, and the U.S. Department of Energy/National
# Nuclear Security Administration. The Government is granted for itself and
# others acting on its behalf a nonexclusive, paid-up, irrevocable worldwide
# license in this material to reproduce, prepare derivative works,
# distribute copies to the public, perform publicly and display publicly,
# and to permit others to do so.
#
# Author:
#    Kai Gao, kaigao@lanl.gov
#


# paths
bindir = $(HOME)/bin
objdir = $(bindir)/obj/owl_modeling3
moddir = $(bindir)/obj/owl_modeling3

# dependencies
common = \
	module_su.o \
	module_grid.o \
	module_fdcoef.o \
	module_parameters.o \
	module_model.o \
	module_source_receiver.o \
	module_free_surface.o \
	module_utility.o \
	module_data_processing.o \
	module_anisotropy.o

object1 = \
	interface.o \
	module_vars.o \
	module_cfspml.o \
	module_wavefield.o \
	module_boundary_saving.o \
	submodule_forward_modeling.o

object2 = \
	interface.o \
	module_vars.o \
	module_cfspml.o \
	module_wavefield.o \
	module_boundary_saving.o \
	submodule_forward_modeling.o

object3 = \
	interface.o \
	module_vars.o \
	module_cfspml.o \
	module_wavefield.o \
	module_boundary_saving.o \
	submodule_forward_modeling.o

objectf = \
	module_modeling.o \
	main_forward.o

objc = $(addprefix $(objdir)/c/, $(common))
obj1 = $(addprefix $(objdir)/1/, $(object1))
obj2 = $(addprefix $(objdir)/2/, $(object2))
obj3 = $(addprefix $(objdir)/3/, $(object3))
objf = $(addprefix $(objdir)/f/, $(objectf))

obj = $(objc) $(obj1) $(obj2) $(obj3) $(objf)

# targets
exec = $(bindir)/owl_modeling3

all: makedir $(exec)

# options, set by install.rb (ruby install.rb fdorder=8 hdf5io=yes) or on the make command line
#     fdorder: order of the finite-difference stencils, 2, 4, ..., 14, 16 (default 16)
#     hdf5io: yes for the HDF5 I/O of models, wavefield snapshots and inversion models (default no)
#     flitdir: the FLIT directory (default $(HOME)/src/flit)
#     python: yes for the shared library of the Python interface (default no)
fdorder ?= 16
hdf5io ?= no
python ?= no
flitdir ?= $(HOME)/src/flit

include $(flitdir)/src/Makefile.in
inc = $(base_inc) -I$(flitdir)/lib
lflags = $(flitdir)/lib/libflit.a $(base_lflags)
fflags = $(base_fflags) \
	-D_dim3_ -D_forward_ -D_fdorder$(fdorder)_ \
	# -O0 -g -check bounds -fpe:0 -init=snan

ifeq ($(hdf5io), yes)
fflags += -D_use_hdf5_io_
endif

# compile
$(objdir)/c/%.o : $(PWD)/../../lib/%.f90
	$(fc) -o $@ -c $(fflags) $(inc) $<

$(objdir)/1/%.o : $(PWD)/../../solver/acoustic_iso_3d/%.f90
	$(fc) -o $@ -c $(fflags) $(inc) $<

$(objdir)/2/%.o : $(PWD)/../../solver/elastic_vhtiort_3d/%.f90
	$(fc) -o $@ -c $(fflags) $(inc) $<

$(objdir)/3/%.o : $(PWD)/../../solver/elastic_tti_3d/%.f90
	$(fc) -o $@ -c $(fflags) $(inc) $<

$(objdir)/f/%.o : $(PWD)/%.f90
	$(fc) -o $@ -c $(fflags) $(inc) $<

$(objdir)/f/%.o : $(PWD)/../%.f90
	$(fc) -o $@ -c $(fflags) $(inc) $<

# link
$(exec) : $(obj)
	$(fc) -o $@ $^ $(lflags) $(inc)

# shared library of the Python interface: python=yes, or make so
#     rpath lets Python load the library without LD_LIBRARY_PATH. It covers only the libraries on the link line,
#     so libirng, which the HDF5 library needs, must be there
pydir = $(PWD)/../../../python
shim = $(objdir)/module_owl_c.f90
solib = $(pydir)/owl/libowl3.so
rpath = $(intelroot)/lib:$(mklroot)/lib:$(mpiroot)/lib:$(mpiroot)/lib/release:$(hdf5root)/lib

so: makedir $(solib)

ifeq ($(python), yes)
all: so
endif

$(shim) : $(pydir)/generate_shim.py $(pydir)/shim_template.f90 $(wildcard $(PWD)/../../solver/*_3d/interface.f90)
	python3 $(pydir)/generate_shim.py 3 $@

$(objdir)/module_owl_c.o : $(shim) $(objc) $(obj1) $(obj2) $(obj3)
	$(fc) -o $@ -c $(fflags) $(inc) $<

$(solib) : $(objc) $(obj1) $(obj2) $(obj3) $(objdir)/module_owl_c.o
	$(fc) -shared -o $@ $^ $(lflags) -Wl,--no-as-needed -lirng -Wl,-rpath,$(rpath)

# make directory
makedir:
	-@mkdir -p $(bindir)
	-@mkdir -p $(objdir)
	-@mkdir -p $(objdir)/c
	-@mkdir -p $(objdir)/f
	-@mkdir -p $(objdir)/1
	-@mkdir -p $(objdir)/2
	-@mkdir -p $(objdir)/3
	-@mkdir -p $(moddir)

# clean
clean:
	-@rm -rf $(objdir) $(moddir) $(solib)
