#!/usr/bin/env python3
"""File-level IMPS transfers. No optimizer or solver is launched here."""
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    geo = commands.add_parser("geometry", help="VMEC wout / DESC HDF5 + native T3D template -> frozen T3D input")
    geo.add_argument("--template", required=True, type=Path)
    geo.add_argument("--desc-index", type=int, help="DESC family index (default: template value or -1)")
    pressure = commands.add_parser("pressure", help="steady T3D profiles -> unrelaxed VMEC input")
    pressure.add_argument("--transport", required=True, type=Path)
    pressure.add_argument("--case", required=True, type=Path)
    handoff = commands.add_parser("handoff", help="verified equilibrium + transport pair -> optimizer candidate")
    handoff.add_argument("--run", required=True, type=Path)
    for cmd in (geo, pressure):
        cmd.add_argument("--equilibrium", required=True, type=Path)
    for cmd in (geo, pressure, handoff):
        cmd.add_argument("--out", required=True, type=Path, help="new path; never overwrite existing data")
    a = parser.parse_args()
    if a.command == "geometry":
        from geometry import prepare_geometry
        path = prepare_geometry(a.equilibrium, a.template, a.out, a.desc_index)
    elif a.command == "pressure":
        from pressure import prepare_pressure
        path = prepare_pressure(a.transport, a.equilibrium, a.case, a.out)
    else:
        from handoff import export_candidate
        path = export_candidate(a.run, a.out)
    print(path)


if __name__ == "__main__":
    main()
