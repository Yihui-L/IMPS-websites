from pathlib import Path
from contextlib import closing
import argparse
from netCDF4 import Dataset
import adios2


def main():

    description = "Utility to create a T3D input file from an output NetCDF4 or ADIOS2 output file"
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("output_file",
                        help="Specify plot file ")
    parser.add_argument("-i", "--input-file",
                        help="Specify the name of the input file to create",
                        default=None)

    parser.add_argument("--overwrite", action="store_true",
                        help="Allow replacing an existing input file")
    args = parser.parse_args()
    source = Path(args.output_file)
    target = Path(args.input_file) if args.input_file else source.with_suffix('.in')
    if target.suffix not in ('.in', '.toml'):
        raise ValueError("The specified input must end with '.in' or '.toml'")
    if source.suffix == '.nc':
        with Dataset(source, "r") as data:
            contents = data.getncattr("inputs")
    elif source.suffix == '.bp':
        with closing(adios2.FileReader(str(source))) as data:
            contents = data.read_attribute("inputs")
    else:
        raise ValueError("The output file format must be .nc or .bp")
    if not isinstance(contents, str):
        raise ValueError("Missing or malformed stored input")
    if args.overwrite:
        from t3d.TrinityIO import _atomic_output
        with _atomic_output(target) as tmp:
            tmp.write_text(contents, encoding='utf-8')
    else:
        with target.open('x', encoding='utf-8') as f:
            f.write(contents)


if __name__ == '__main__':
    main()
