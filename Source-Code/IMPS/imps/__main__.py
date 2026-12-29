import argparse
from .workflow import execute

def main():
    parser=argparse.ArgumentParser(description="IMPS | Integrated modeling program for stellarators")
    parser.add_argument("case",help="IMPS case TOML")
    parser.add_argument("--out",help="new run directory (must not already exist)")
    parser.add_argument("--fixed-geometry",action="store_true",help="run transport and diagnostics only; do not update the equilibrium")
    a=parser.parse_args()
    execute(a.case,a.out,a.fixed_geometry)

if __name__=="__main__":
    main()
