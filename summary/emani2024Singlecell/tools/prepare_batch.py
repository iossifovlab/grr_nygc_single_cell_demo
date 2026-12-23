"""Rebuild selected Emani resources, downloading each release once per run."""

import argparse
from pathlib import Path
import runpy

import yaml

from prepare_sources import source_downloads


STUDY = Path(__file__).resolve().parents[1]


def main(argv=None, downloads=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("resources", nargs="+", type=Path,
                        help="Resource or resource-group directories relative to the study")
    parser.add_argument("--output-dir", type=Path,
                        help="Write results to a separate directory mirroring the study tree")
    args = parser.parse_args(argv)
    scripts = set()
    for resource in args.resources:
        directory = (STUDY / resource).resolve()
        if not directory.is_relative_to(STUDY) or not directory.is_dir():
            parser.error(f"Expected a directory within {STUDY}: {resource}")
        selected = set(directory.rglob("prepare.py"))
        if not selected:
            parser.error(f"No preparation scripts in {resource}")
        scripts.update(selected)

    with source_downloads(downloads) as sources:
        for script in sorted(scripts):
            resource = script.parent.relative_to(STUDY)
            arguments = []
            if args.output_dir is not None:
                config = yaml.safe_load((script.parent / "genomic_resource.yaml").read_text())
                output = args.output_dir / resource / config["file"]
                output.parent.mkdir(parents=True, exist_ok=True)
                arguments = ["--output", str(output)]
            print(f"Preparing {resource}", flush=True)
            runpy.run_path(str(script))["main"](arguments, downloads=sources)


if __name__ == "__main__":
    main()
