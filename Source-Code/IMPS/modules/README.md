# IMPS modules

Each directory contains source, not a Git submodule. Build or run each provider in its own environment. There is no requirement to link all five into one executable. The [driver](../imps/) is optional and automates the forward VMEC–T3D pressure loop only. See the [workflow and module handoffs](../AGENTS.md).

| Directory | Input → process → output | Source and terms |
| --- | --- | --- |
| [VMEC/](VMEC/) | INDATA plus optional MGRID → fixed/free-boundary ideal-MHD equilibrium → WOUT | [VMEC-lyh](https://github.com/Yihui-L/VMEC-websites/tree/main/Source-Code/VMEC-lyh) a435182, base tree `41d5d323f6f56677feadb9448440d61369ad7e29`. [Notices](VMEC/LICENSE.txt) and [three external dependencies / build changes](VMEC/IMPS-BUILD.md). |
| [DESC/](DESC/) | Native input or Python script → fixed/free-boundary equilibrium or design optimization → HDF5 | [desc-opt 0.17.4](https://pypi.org/project/desc-opt/0.17.4/#files), source distribution SHA-256 `71038458d9d1521873e72f898a7525c775f7f4cfb35c5761e9739082553c47fc`. [License](DESC/LICENSE). |
| [T3D](T3D-lyh/) | Native input and geometry → forward evolution or inverse balance → profiles and diagnostics or required sources (NetCDF/CSV) | [T3D-lyh](https://github.com/Yihui-L/T3D-websites/tree/main/Source-Code/T3D-lyh) c87f222, tree `77e3ef3fe3a28056769c7c1f7e9daa42e6b1aced`. [License](T3D-lyh/LICENSE). |
| [SFINCS/](SFINCS/) | input.namelist, geometry, kinetic profiles and gradients → drift kinetics → sfincsOutput.h5 | [SFINCS-lyh](https://github.com/Yihui-L/SFINCS-websites/tree/main/Source-Code/SFINCS-lyh), Fortran v3, tree `8f31cac777fb347a414994877d57ee91f48ec370`. [License](SFINCS/LICENSE). |
| [IMPS-IO/](IMPS-IO/) | Selected native files → checked geometry, pressure or candidate transfer → new input or bundle | IMPS-specific utilities; share the pressure and state contract with the driver. |

Use the citations of each component you run; preserve all upstream notices and any file-level conditions. This collection does not relicense the programs. Example inputs retain the [SIMSOPT](../examples/SIMSOPT-LICENSE.txt) and [T3D](../examples/T3D-LICENSE.txt) terms. [SIMSOPT](https://simsopt.readthedocs.io/) is an optional external optimizer, not part of this source snapshot. The user supplies the design variables, constraints, tolerances and objective definitions.
