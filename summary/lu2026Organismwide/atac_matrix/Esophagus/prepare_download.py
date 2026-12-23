"""Download the published file and verify the recorded checksum."""

import argparse
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "tools"))
from download_inputs import acquire, records, verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--input-dir", type=Path, help="Optional directory of previously downloaded originals")
    args = parser.parse_args()
    record = records(ROOT)[0]
    output = (args.output or ROOT / record["filename"]).absolute()
    with TemporaryDirectory(prefix=".building.", dir=output.parent) as directory:
        origin = acquire(record, directory, args.input_dir)
        temp = Path(directory) / record["filename"]
        if origin != temp:
            shutil.copyfile(origin, temp)
            verify(temp, record)
        temp.chmod(0o644)
        temp.replace(output)
    print(output)


if __name__ == "__main__":
    main()
