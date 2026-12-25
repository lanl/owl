# Description
**OWL: Open Wave Library for seismic wave modeling and full-waveform inversion**

`OWL` is an open-source package for seismic wave simulation and full-waveform inversion (FWI) in the following types of media:

- 2D/3D isotropic acoustic media, with or without a flat acoustic free surface at the top.
- 2D/3D isotropic or simple anisotropic elastic media (see below for the definition), with or without a flat elastic free surface at the top.
- 2D/3D isotropic or general anisotropic elastic media (see below for the definition), with or without a flat or topographic elastic free surface at the top.

Algorithm features:

- For seismic wave modeling and FWI in 2D/3D isotropic acoustic media, the solvers are based on a high-order standard staggered-grid finite-difference scheme (SSG-FD). The medium is parameterized with $(V_p, \rho)$.
- For seismic wave modeling and FWI in 2D/3D isotropic elastic media, or in simple anisotropic elastic media where $C_{ij} = 0$ ($ij=14,15,16,24,25,26,34,35,36,45,46,56$), the solvers are based on a high-order standard staggered-grid finite-difference scheme (SSG-FD).
    - In the isotropic case, the elastic medium is parameterized with $(V_p, V_s, \rho)$.
    - In the anisotropic case, the elastic medium can be parameterized with one of three methods:
        - Thomsen parameters: $(V_p, V_s, \rho, \varepsilon, \delta, \gamma, \theta, \phi)$, where $\theta$ and $\phi$ can only be $N\pi/2$ (where $N=0, 1, 2$); this can describe anisotropy up to VTI (transverse isotropy with a vertical symmetry axis) or HTI (TI with a horizontal axis).
        - Alkhalifah-Tsvankin parameters: $(V_p, V_s, \rho, \varepsilon, \eta, \gamma, \theta, \phi)$, where $\theta$ and $\phi$ can only be $N\pi/2$ (where $N=0, 1, 2$); this can describe anisotropy up to VTI or HTI.
        - Elasticity constants: $(C_{11}, C_{12}, C_{13}, C_{22}, C_{23}, C_{33}, C_{44}, C_{55}, C_{66})$; this can describe anisotropy up to VTI, HTI, or orthorhombic (ORT) anisotropy.
    - All of the above parameters can be spatially heterogeneous.
    - The model can have a flat elastic free surface. In this case, the mesh will be refined in the near-surface region to properly simulate surface waves.
- For seismic wave modeling and FWI in 2D/3D isotropic or general anisotropic elastic media, the solvers are based on a high-order fully staggered-grid finite-difference scheme (FSG-FD, a.k.a. the Lebedev scheme).
    - In the isotropic case, the elastic medium is parameterized with $(V_p, V_s, \rho)$.
    - In the anisotropic case, the elastic medium can be parameterized with one of three methods:
        - Thomsen parameters: $(V_p, V_s, \rho, \varepsilon, \delta, \gamma, \theta, \phi)$, where $\theta$ and $\phi$ can be arbitrary; this can describe anisotropy up to TI with a tilted axis (TTI).
        - Alkhalifah-Tsvankin parameters: $(V_p, V_s, \rho, \varepsilon, \eta, \gamma, \theta, \phi)$, where $\theta$ and $\phi$ can be arbitrary; this can describe anisotropy up to TTI.
        - Elasticity constants: $C_{ij}$ with $i,j=1,2,\cdots, 6$ and $j \geq i$; this can describe anisotropy up to general anisotropy, including TTI, rotated ORT, monoclinic, and triclinic anisotropies.
    - All of the above parameters can be spatially heterogeneous.
    - The model can have a flat or topographic elastic free surface.
        - In both cases, the mesh will be refined in the near-surface region to properly simulate surface waves.
        - In the topographic free-surface case, a curvilinear mesh with near-surface refinement and support for a high-resolution topography map (up to the grid resolution) will be automatically generated.
- For the elastic free surface, `OWL` also has an energy-preserving scheme on the regular mesh, as an alternative to near-surface mesh refinement in modeling and FWI.
    - The [paper](https://doi.org/10.1093/gji/ggag450) describes the mesh refinement, but not the energy-preserving scheme. With the same grid spacing and time step, the energy-preserving scheme simulates surface waves more accurately.
    - Mesh refinement is the default. Set `free_surface_method = energy-preserving` to use the energy-preserving scheme. See [doc/README.md](doc/README.md#free-surface-and-topography) for details.

- Various misfit functions, including:
    - $L_2$-norm waveform misfit
    - Envelope misfit
    - Zero-lag cross-correlation misfit
    - Weighted normalized deconvolution (a.k.a. AWI -- adaptive waveform inversion)
    - Local AWI
    - Phase/amplitude misfits based on generalized dynamic time warping (developed in this work)
- Various inversion schemes for FWI, including:
    - SD: steepest descent
    - NCG: nonlinear conjugate gradient
    - _l_-BFGS: limited-memory Broyden-Fletcher-Goldfarb-Shanno algorithm
- Various gradient preconditioning and regularization schemes for FWI.
- Built-in data processing and interpolation functions for automated modeling/FWI.
- User-friendly parameter input.

Currently, `OWL` does not support wave modeling or FWI in:
- Coupled acoustic-elastic media (i.e., coupled fluid and solid media)
- Visco-acoustic, visco-elastic media
- Poro-elastic, poro-visco-elastic media
- Thermoelastic media
- Unstructured meshes as used by FEM/SEM methods

These features may be included in future releases.

This work was supported by the Los Alamos National Laboratory (LANL) Laboratory Directed Research and Development (LDRD) program. LANL is operated by Triad National Security, LLC, for the National Nuclear Security Administration (NNSA) of the U.S. Department of Energy (DOE) under Contract No. 89233218CNA000001. The research used high-performance computing resources provided by LANL's Institutional Computing program.

The code is released under LANL open source approval reference O4921.

# Requirements
`OWL` depends on [FLIT](https://github.com/lanl/flit).

Some examples in [example](example) use [RGM](https://github.com/lanl/rgm) to generate random geological models and [pymplot](https://github.com/lanl/pymplot) for plotting.

The code is written in Fortran + MPI + OpenMP. Currently, it can be compiled only with Intel's compiler suite, which is freely available through the [Intel HPC Toolkit](https://www.intel.com/content/www/us/en/developer/tools/oneapi/hpc-toolkit.html).

# Usage
To install `OWL`:

```
cd src
ruby install.rb
```

The compiled `OWL` executables will be placed in `~/bin`.

To rebuild:

```
cd src
ruby install.rb clean
```

To build the Python interface for forward modeling:

```
cd src
ruby install.rb python=yes
pip install -e ../python
```

See [python/README.md](python/README.md) for its usage.

Several examples are included in the `example` directory. The `test` directory contains unit tests for `OWL`. See [test/README.md](test/README.md) for how to run them.

> **Caution on parameter names.** `OWL`'s parameter names are not interchangeable with those of [`LATTE`](https://github.com/lanl/latte_traveltime) or other packages from the same authors, even where the parameters play the same role. In particular, `OWL` spells directional smoothing, balancing, taper, and filter parameters with an underscore before the axis, e.g., `grad_smooth_x`, `grad_smooth_y`, `grad_smooth_z`, `reg_smooth_x`, `vpvsratio_smooth_x`, whereas `LATTE` uses `grad_smoothx`, `grad_smoothz`, etc. A parameter name that `OWL` does not recognize is silently ignored rather than reported as an error, so a `LATTE`-style name in an `OWL` parameter file has no effect. Please refer to [doc/README.md](doc/README.md) for the complete list of `OWL` parameter names and use caution when adapting parameter files from other packages.

# License
&copy; 2025-2026. Triad National Security, LLC. All rights reserved.

This program is open source under the BSD-3 License.

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

- Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
 
- Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
 
- Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

# Author
Kai Gao, <kaigao@lanl.gov>

We welcome feedback, bug reports, and ideas for improving `OWL`.

If you use this package in your research and find it useful, please cite it as:

* Kai Gao, 2025, OWL: Open Wave Library for seismic wave modeling and full-waveform inversion in acoustic and elastic media, _GitHub Repository_, URL: [github.com/lanl/owl](https://github.com/lanl/owl), DOI: [10.5281/zenodo.23307328](https://doi.org/10.5281/zenodo.23307328).
* Kai Gao, Jackson W. Saftner, Ting Chen, Ryan T. Modrak, 2026, OWL: Open Wave Library for seismic wave modeling and full-waveform inversion in acoustic and elastic media, _Geophysical Journal International_, DOI: [10.1093/gji/ggag450](https://doi.org/10.1093/gji/ggag450).

# Examples
Below are some of the examples included in the [paper](https://doi.org/10.1093/gji/ggag450) published in _Geophysical Journal International_.

<p align="center">
  <img src="doc/Figures/valles_caldera/wave.jpg" alt="Description" width="400">
</p>
<p align="center"><strong>Wavefield snapshot in a 3D elastic model with a topographic free surface.</strong></p>

<p align="center">
  <img src="doc/Figures/topo/vp_gt.jpg" alt="Description" width="200">
  <img src="doc/Figures/topo/vs_gt.jpg" alt="Description" width="200"><br>
  <img src="doc/Figures/topo/data.jpg" alt="Description" width="200"><br>
  <img src="doc/Figures/topo/vp_init.jpg" alt="Description" width="200">
  <img src="doc/Figures/topo/vs_init.jpg" alt="Description" width="200"><br>
  <img src="doc/Figures/topo/vp_l2.jpg" alt="Description" width="200">
  <img src="doc/Figures/topo/vs_l2.jpg" alt="Description" width="200"><br>
  <img src="doc/Figures/topo/vp_dtw.jpg" alt="Description" width="200">
  <img src="doc/Figures/topo/vs_dtw.jpg" alt="Description" width="200">
</p>
<p align="center"><strong>FWI in an elastic medium with a topographic free surface. From top to bottom: ground-truth Vp and Vs models, simulated data (vz component), initial models, models inverted by L2-norm FWI, and models inverted by GWI (FWI based on generalized dynamic time warping).</strong></p>
