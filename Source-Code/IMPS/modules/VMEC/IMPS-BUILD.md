# VMEC CPU build for IMPS

If you already have a compatible `xvmec2000`, use it directly. Otherwise,
use this build procedure instead of the upstream `build_all` instructions.

This snapshot omits three LIBSTELL files attributed to Numerical Recipes
because their redistribution rights have not been confirmed. Supply an
authorized copy of the matching VMEC-lyh sources (revision `a435182`).
Relative to `IMPS_LIBSTELL_SRC`, the required paths are:

- `Miscel/spline_cubic.f`
- `Miscel/spline_cubic_int.f`
- `Optimization/ran3.f`

On Linux, install Bash, GNU coreutils, GNU Make, GCC/gfortran, Open MPI,
OpenBLAS, ScaLAPACK for Open MPI, and NetCDF-Fortran (including `nf-config`).
From this module directory:

```bash
export IMPS_LIBSTELL_SRC=/path/to/VMEC-lyh/LIBSTELL/Sources
./build_cpu.sh /path/outside/the/repository/vmec-build release
```

Use a **new, non-existent** build directory for each attempt. The script
checks SHA-256 before and after copying the three files into that private
directory. It does not download files or change the solver equations.
Keep the build tree private and out of version control. The executables
are `bin/xvmec2000` and `bin/vmec_cpu_input` under the build directory.

The upstream debug-only link `VMEC2000/Debug/makeparvmec` pointed to a
missing file. It is omitted so that source archives can be unpacked and
published without dereferencing a dangling link. The active Makefiles
and the CPU build use `makevmec2000`.
