# t3d

[T3D-lyh input manual](https://yihui-l.github.io/T3D-websites/Source-Code/io.html#toml-modules)
· [Parameter index](https://yihui-l.github.io/T3D-websites/Source-Code/parameters.html)
· [Upstream documentation](https://t3d.readthedocs.io/en/latest/index.html)

## Modular TOML inputs

Use three top-level groups. `framework` defines the common transport
problem. `source` supplies volume sources and sinks. `flux` supplies
transport through radial faces.

| Framework table | Settings |
| --- | --- |
| `[framework.grid]`, `[framework.geometry]`, `[framework.rescale]` | Radial coordinates, equilibrium and optional size or field changes |
| `[[framework.species]]` | One entry per species with initial profiles, boundary values, evolution switches and gradient perturbations |
| `[framework.time]` | Time units, step control, integration method and end time |
| `[framework.solver]` | Newton convergence, acceptance and steady stopping criteria |
| `[framework.inverse]` | Infer steady particle sources and heating on fixed profiles |
| `[framework.feedback]` | Edge updates and density control |
| `[framework.acceleration]` | Pressure Jacobian, VMEC surface evaluation, Warp and DESC devices |
| `[framework.import]`, `[framework.output]` | Initial or shared data, output formats and checkpoints |

Run these examples from the T3D-lyh source directory. Relative paths in
the input refer to the working directory. Both `.in` and `.toml` files
use TOML syntax.

```sh
python -m t3d tests/regression/modular-w7x-relu.in
python -m t3d tests/regression/modular-file-balance.in
```

- [W7-X](tests/regression/modular-w7x-relu.in) evolves hydrogen temperature
  on the same VMEC equilibrium as `test-w7x-relu.in`. Electron temperature
  and both densities are fixed.
- [Power balance](tests/regression/modular-file-balance.in) reads
  [uniform heating](tests/regression/modular-heating.dat) in MW/m³ and
  [outward heat flow](tests/regression/modular-heat-flux.dat) in MW from
  separate files. Heating equals the change in heat flow across each shell.
  Hydrogen temperature stays constant. The initial state can satisfy the
  steady criterion before the first step.

| Input method | Volume source | Radial flux |
| --- | --- | --- |
| External program | `[source.program.BEAMS3D]` | `[flux.program.GX]`, `[flux.program.GS2-QL]`, `[flux.program.KNOSOS]`, `[flux.program.NEO]`, `[flux.program.SFINCS]` |
| Built-in model | `[source.builtin]`, `[source.builtin.aux.hydrogen]`, `[source.builtin.feedback]` | `[flux.builtin.ReLU]`, `[flux.builtin.ChangHinton]`, `[flux.builtin.RR]`, `[flux.builtin.PowerBalance]` |
| File | `[source.file]`, `[source.file.species.hydrogen]` | `[flux.file]`, `[flux.file.species.hydrogen]` |

Each table name selects its program or model. Place run controls in the
program's own table. To configure two GX runs, use two
`[[flux.program.GX]]` entries with distinct labels. A species name such as
`hydrogen` must match `type` in `[[framework.species]]`. A file block can reuse
`[framework.import]` by omitting its own reader settings.

Existing inputs remain supported. When migrating, replace all old
`[[model]]` entries together before adding any `flux` table. Keep each
setting in one location. See [Inputs](docs/Inputs.rst) for the mapping.

## Inverse source calculation

To find the heating needed to maintain a prescribed hydrogen temperature,
add this table to a copy of [the file balance example](tests/regression/modular-file-balance.in)
and run it with the usual `python -m t3d` command.

```toml
[framework.inverse]
enabled = true
particle_species = []
power_species = ["hydrogen"]
```

T3D holds the initialized geometry and profiles fixed, evaluates the
configured fluxes and sources, writes `<stem>.inverse.csv` and
`<stem>.inverse.nc` by default, and exits without taking a time step.
Omit the table or set `enabled = false` for forward transport.

For each active shell, T3D divides the change in outward flow by the
shell volume and subtracts the signed internal sources to obtain
`required_external`. Subtracting the heating or fueling already supplied
by auxiliary inputs and source programs gives `additional`. In this
example the imported heat flow requires 0.1 MW/m³ in every shell. The
imported heating already supplies it, so `additional` should be zero
to roundoff. A negative value calls for less input or a sink.

For a complete VMEC example, run
`python -m t3d tests/regression/inverse-w7x-relu.in` from this directory.
The prescribed hot electrons transfer more energy to the hydrogen than
the ions transport out. Holding the initial ion profile therefore requires
a net external sink of about 1.331 MW inside the last transport face.

Use a flux model or prescribed flows independent of the unknown source.
See [the inverse settings and balance equations](docs/Inputs.rst#frameworkinverse)
for channel selection, units and limits.

## Forward transport in T3D-lyh

The [maintained manual](https://yihui-l.github.io/T3D-websites/Source-Code/transport.html#warp)
describes fixed-geometry pressure evolution. Each call evolves a complete
transport problem. Supply a new equilibrium for the next outer iteration
and validate the last transport state on that equilibrium.

The default CPU path shares the VMEC angular basis across surfaces. For
fixed densities and independent temperatures with auxiliary heating and
optional collisional exchange, it batches the implicit pressure Jacobian.
Other source physics, linked temperatures, density evolution and density
feedback use the reference column probes in auto mode. The reference
algorithm remains available with `jacobian_backend = "reference"`.

### NVIDIA Warp

On a CUDA host use Python 3.11+ and install `python -m pip install '.[warp]'`
or add `warp-lang==1.20.1` to an existing T3D environment. Check the
[Warp installation requirements](https://nvidia.github.io/warp/installation.html)
for your device and driver. Configure the following keys in one
`[framework.acceleration]` table. The VMEC option requires `geo_option = "vmec"`
in `[framework.geometry]`. For DESC, `desc_device` in `[framework.acceleration]` selects
its JAX device independently.

```toml
[framework.acceleration]
jacobian_backend = "warp"
warp_device = "cuda:0"
vmec_area_backend = "warp"
```

These options are independent. One path evaluates the compact gradient
response, the heat-throughput derivatives and their conservative divergence
on the GPU. The other reconstructs VMEC surface elements there. Both use
FP64. Local source probes, the dense solve, time integration and I/O
remain on the host. Explicitly requesting an unavailable CUDA path raises
an error when that path is used. Small grids often run faster with NumPy.

### Verification

Run from the source tree on a CUDA machine with the T3D dependencies installed.

```sh
T3D_TEST_WARP=1 python -m unittest tests.unit.test_pressure_jacobian tests.unit.test_forward_vmec
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m tests.regression.benchmark_pressure --warp --sizes 9 65 257 513 --refined 513 --repeats 6
```

The benchmark interleaves backends and reports the first sample separately.
Matrix timings include host-device transfers and a completed host matrix.
Full runs include initialization and output. The extra refined run compares
the two batched paths with terminal output only. It disables ADIOS2 while
retaining NetCDF and NumPy. Kernel compilation and interpreter startup
must be counted separately when comparing independent CLI processes.
A finite-duration regression does not establish steady state. Check
the final diagnostic flag, spatial residual and shell power balance.
