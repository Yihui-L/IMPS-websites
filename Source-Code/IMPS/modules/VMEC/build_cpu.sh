#!/usr/bin/env bash
set -euo pipefail
source_dir=$(dirname "$(realpath -- "$0")")
work=${1:?Usage: build_cpu.sh OUTSIDE_SOURCE_BUILD_DIRECTORY [debug|release]}
mode=${2:-release}
case "$mode" in debug|release) ;; *) exit 2;; esac
if [[ -e "$work" || -L "$work" ]]; then
    echo "Choose a NEW build directory outside the source tree; refusing to reuse: $work" >&2
    exit 2
fi

# IMPS does not redistribute these three LIBSTELL routines. Check the original
# sources before creating a build tree and verify the staged copies before make.
extra=${IMPS_LIBSTELL_SRC:-"$source_dir/LIBSTELL/Sources"}
checks=(
    '10f37920a48482e2f1246b658c6bb151212158b4be68debed7a07b0fa438ae2d  Miscel/spline_cubic.f'
    '65f16df1da443517adb693375fad2777e13b6f3b38e1eff9c3cfc451f73b1318  Miscel/spline_cubic_int.f'
    '7869b18fc45210962317648d47ecf4123e6611b6b8ce65da2730b6e8a35e205a  Optimization/ran3.f'
)
verify_sources() (
    cd -- "$1" || exit 1
    for entry in "${checks[@]}"; do
        file=${entry#*  }
        if [[ ! -f "$file" || ! -r "$file" ]]; then
            echo "Missing or unreadable LIBSTELL source: $1/$file" >&2
            exit 1
        fi
    done
    printf '%s\n' "${checks[@]}" | sha256sum -c -
)
if ! verify_sources "$extra"; then
    echo "Set IMPS_LIBSTELL_SRC to an authorized, matching VMEC-lyh LIBSTELL/Sources directory. See IMPS-BUILD.md." >&2
    exit 2
fi

# Check physical paths before creating or copying anything.
work=$(realpath -m -- "$work")
case "$work/" in "$source_dir/"*) echo "Build directory must be outside the source tree" >&2; exit 2;; esac
case "$source_dir/" in "${work%/}/"*) echo "Build directory must not contain the source tree" >&2; exit 2;; esac
mkdir -p -- "$(dirname -- "$work")"
mkdir -m 700 -- "$work"
cp -a "$source_dir/." "$work/"
for entry in "${checks[@]}"; do
    file=${entry#*  }
    cp -L --remove-destination -- "$extra/$file" "$work/LIBSTELL/Sources/$file"
done
verify_sources "$work/LIBSTELL/Sources"
mkdir -p "$work/bin" "$work/LIBSTELL/Debug" "$work/LIBSTELL/Release" "$work/VMEC2000/Debug" "$work/VMEC2000/Release"
export STELLOPT_PATH="$work" MACHINE=vmec_lyh MYHOME="$work/bin"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
jobs=${BUILD_JOBS:-4}
make -C "$work/LIBSTELL" "$mode" -j"$jobs"
case "$mode" in debug) obj=Debug;; release) obj=Release;; esac
while IFS= read -r src; do
    target="$work/LIBSTELL/$obj/$(basename "$src")"
    test -e "$target" || ln -s "$src" "$target"
done < <(find "$work/LIBSTELL/Sources" -type f \( -name '*.f' -o -name '*.f90' \))
archive="$work/LIBSTELL/$obj/libstell.a"
make -C "$work/VMEC2000" "$mode" -j"$jobs" LIB="$archive" \
    LIB_LINK="$archive -lopenblas -lscalapack-openmpi $(nf-config --flibs)"
mpifort -fopenmp -I"$work/LIBSTELL/$obj" -o "$work/bin/vmec_cpu_input" \
    "$work/VMEC2000/cpu_input.f90" "$archive"
cp "$work/VMEC2000/run_vmec.py" "$work/bin/run_vmec.py"
chmod +x "$work/bin/run_vmec.py"
sha256sum "$work/bin/xvmec2000"
