#!/usr/bin/env python3
"""Structural checks for studies under summary/.

    validate_study.py                      # all studies
    validate_study.py menon2026Massivescale clarence2025Multiomic
    validate_study.py --errors-only summary/menon2026Massivescale

The checks are read-only and cheap: no data file is opened and nothing
is hashed except the small genomic_resource.yaml files.  The script is
meant to run before `grr_manage resource-repair` (to catch config
mistakes early) and again after it (to confirm the generated artifacts
are present and current).

Checks: ERROR = must fix before committing, WARN = review.

Per resource:
  * genomic_resource.yaml parses, has `type` and `meta.summary`      ERROR
  * every data file the config names (file, filename, plot_function
    script) exists in the resource directory, either as a file or a
    symlink, or through a `.dvc` sidecar                              ERROR
  * each data file is tracked by exactly one of git or DVC, and files
    over 1 MB (GIT_MAX_BYTES) are tracked by DVC                      ERROR
  * a DVC-tracked file is not checked out in this working tree        WARN
  * statistics/*.json.gz (full histograms of categorical scores with
    many values) are DVC-tracked and not in git; all other statistics
    files belong in git whatever their size                          ERROR
  * labels.dataset equals the study directory name                    WARN
  * labels.cell_meta_resource_id / reference_genome / gene_models
    point to an existing resource                                     ERROR
  * .MANIFEST and index.html exist (resource-repair has been run)     ERROR
  * the .MANIFEST md5 of genomic_resource.yaml matches the file
    (it is stale when the config was edited after the last repair)    ERROR

Per study:
  * summary/<study>/dataset_summary exists and has type basic         ERROR
  * links in the dataset_summary description resolve                 ERROR
  * every top-level group of the study is mentioned in the
    dataset_summary description                                      WARN
  * about.md lists the study                                         WARN

The label *vocabulary* (allowed values, data_type vs data_types, ...)
is deliberately NOT checked here; that schema is being worked on
separately.
"""

import argparse
import hashlib
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
SUMMARY = REPO / "summary"
RESOURCE_YAML = "genomic_resource.yaml"
# Files the config names that are expected to be small and git-tracked.
SMALL_SUFFIXES = (".py", ".yaml", ".yml", ".md", ".txt", ".json")
# Data files at most this large may be committed to git directly
# (small sample tables, supplementary tables); larger ones go to DVC.
GIT_MAX_BYTES = 1 * 2**20
REF_LABELS =("cell_meta_resource_id", "reference_genome", "gene_models")
IGNORED_DIRS = {"statistics", ".dvc", ".git"}


class Report:
    def __init__(self):
        self.items = defaultdict(list)   # study -> [(level, where, msg)]

    def add(self, study, level, where, msg):
        self.items[study].append((level, where, msg))

    def counts(self):
        errs = sum(1 for v in self.items.values() for x in v
                   if x[0] == "ERROR")
        warns = sum(1 for v in self.items.values() for x in v
                    if x[0] == "WARN")
        return errs, warns


def git_tracked_files(paths):
    """Return the set of repo-relative paths git tracks under `paths`."""
    out = subprocess.run(
        ["git", "-C", str(REPO), "ls-files", "-z", "--", *map(str, paths)],
        capture_output=True, check=True).stdout
    return {p for p in out.decode().split("\0") if p}


def find_resources(root):
    """Yield every directory under root containing genomic_resource.yaml."""
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in IGNORED_DIRS]
        if RESOURCE_YAML in filenames:
            yield Path(dirpath)


def named_files(config):
    """Collect the file names a resource config refers to."""
    names = []

    def walk(node, key=None):
        if isinstance(node, dict):
            for k, v in node.items():
                if k == "meta":
                    continue
                walk(v, k)
        elif isinstance(node, list):
            for v in node:
                walk(v, key)
        elif isinstance(node, str):
            if key in ("file", "filename"):
                names.append(node)
            elif key == "plot_function" and ":" in node:
                names.append(node.split(":", 1)[0])

    walk(config)
    return names


def read_manifest(res_dir):
    path = res_dir / ".MANIFEST"
    if not path.exists():
        return None
    entries = yaml.safe_load(path.read_text()) or []
    return {e["name"]: e for e in entries}


def resource_exists(resource_id):
    return (REPO / resource_id / RESOURCE_YAML).is_file()


def check_resource(study, res_dir, tracked, report):
    rel = res_dir.relative_to(REPO)
    where = str(rel)
    yaml_path = res_dir / RESOURCE_YAML
    try:
        config = yaml.safe_load(yaml_path.read_text())
    except yaml.YAMLError as err:
        report.add(study, "ERROR", where, f"YAML parse error: {err}")
        return
    if not isinstance(config, dict) or "type" not in config:
        report.add(study, "ERROR", where, "missing `type`")
        return
    meta = config.get("meta") or {}
    if not meta.get("summary"):
        report.add(study, "ERROR", where, "missing meta.summary")

    # --- data files ---
    for name in named_files(config):
        fpath = res_dir / name
        sidecar = res_dir / (name + ".dvc")
        frel = str((rel / name))
        present = fpath.exists() or fpath.is_symlink()
        if not present and not sidecar.exists():
            report.add(study, "ERROR", where,
                       f"`{name}` named in config but neither the file "
                       f"nor `{name}.dvc` exists")
            continue
        if name.endswith(SMALL_SUFFIXES):
            continue
        in_git = frel in tracked
        if in_git:
            size = fpath.stat().st_size if fpath.exists() else 0
            if size > GIT_MAX_BYTES:
                report.add(study, "ERROR", where,
                           f"`{name}` ({size / 2**20:.1f} MB) is tracked by "
                           f"git; files over {GIT_MAX_BYTES // 2**20} MB "
                           f"must be tracked by DVC")
            if sidecar.exists():
                report.add(study, "ERROR", where,
                           f"`{name}` is tracked by both git and DVC")
        elif not sidecar.exists():
            report.add(study, "ERROR", where,
                       f"`{name}` is tracked by neither git nor DVC "
                       f"(run `dvc add`, or `git add` if under "
                       f"{GIT_MAX_BYTES // 2**20} MB)")
        if sidecar.exists() and not fpath.exists():
            report.add(study, "WARN", where,
                       f"`{name}` is DVC-tracked but not checked out here")

    # --- statistics: in git regardless of size, except the full
    # histograms of categorical scores with many values, which
    # resource-repair writes as statistics/histogram_<id>.json.gz (next
    # to statistics/truncated/histogram_<id>.json) and which must be
    # DVC-tracked; GAIn never runs `dvc add` itself.
    stats_dir = res_dir / "statistics"
    if stats_dir.is_dir():
        for gz in sorted(stats_dir.glob("*.json.gz")):
            gz_rel = str(gz.relative_to(REPO))
            name = f"statistics/{gz.name}"
            if not Path(str(gz) + ".dvc").exists():
                report.add(study, "ERROR", where,
                           f"`{name}` is not DVC-tracked (run `dvc add` "
                           f"on it, then resource-repair again)")
            if gz_rel in tracked:
                report.add(study, "ERROR", where,
                           f"`{name}` is tracked by git; it must be "
                           f"tracked by DVC")

    # --- structural labels ---
    labels = meta.get("labels") or {}
    if labels.get("dataset") != study:
        report.add(study, "WARN", where,
                   f"labels.dataset is {labels.get('dataset')!r}, "
                   f"expected {study!r}")
    for key in REF_LABELS:
        value = labels.get(key)
        if value and not resource_exists(value):
            report.add(study, "ERROR", where,
                       f"labels.{key} -> {value!r} is not a resource")

    # --- generated artifacts ---
    manifest = read_manifest(res_dir)
    if manifest is None:
        report.add(study, "ERROR", where,
                   "no .MANIFEST (run `grr_manage resource-repair`)")
    else:
        entry = manifest.get(RESOURCE_YAML)
        md5 = hashlib.md5(yaml_path.read_bytes()).hexdigest()
        if entry is None or entry.get("md5") != md5:
            report.add(study, "ERROR", where,
                       "genomic_resource.yaml changed since the last "
                       "resource-repair (stale .MANIFEST)")
    if not (res_dir / "index.html").exists():
        report.add(study, "ERROR", where,
                   "no index.html (run `grr_manage resource-repair`)")


HREF_RE = re.compile(r'href="([^"]+)"')


def check_dataset_summary(study, study_dir, report):
    ds_dir = study_dir / "dataset_summary"
    where = str(ds_dir.relative_to(REPO))
    yaml_path = ds_dir / RESOURCE_YAML
    if not yaml_path.is_file():
        report.add(study, "ERROR", where, "study has no dataset_summary")
        return
    config = yaml.safe_load(yaml_path.read_text()) or {}
    if config.get("type") != "basic":
        report.add(study, "ERROR", where,
                   "dataset_summary must be `type: basic`")
    meta = config.get("meta") or {}
    text = f"{meta.get('summary') or ''}\n{meta.get('description') or ''}"

    for href in HREF_RE.findall(text):
        if href.startswith(("http://", "https://", "mailto:")):
            continue
        if "#/" in href:
            target = REPO / href.split("#/", 1)[1].rstrip("/")
        else:
            target = (ds_dir / href).resolve()
            if target.name == "index.html":
                target = target.parent
        if not target.exists():
            report.add(study, "ERROR", where, f"broken link: {href}")

    groups = sorted(
        p.name for p in study_dir.iterdir()
        if p.is_dir() and p.name not in ("dataset_summary", "tools")
        and any(find_resources(p)))
    for group in groups:
        if group not in text:
            report.add(study, "WARN", where,
                       f"top-level group `{group}/` is not mentioned "
                       f"in the dataset_summary")


def check_study(study_dir, report, about_text):
    study = study_dir.name
    tracked = git_tracked_files([study_dir])
    for res_dir in sorted(find_resources(study_dir)):
        check_resource(study, res_dir, tracked, report)
    check_dataset_summary(study, study_dir, report)
    if f"[{study}]" not in about_text:
        report.add(study, "WARN", "about.md",
                   "study is not listed under 'Included studies'")


def resolve_study(arg):
    p = Path(arg)
    if not p.is_absolute():
        p = (Path.cwd() / p) if (Path.cwd() / p).exists() else SUMMARY / arg
    p = p.resolve()
    if p.parent != SUMMARY or not p.is_dir():
        sys.exit(f"not a study directory under summary/: {arg}")
    return p


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Structural checks for studies under summary/.")
    parser.add_argument("studies", nargs="*",
                        help="study names or summary/<study> paths "
                             "(default: all)")
    parser.add_argument("-e", "--errors-only", action="store_true",
                        help="do not print warnings")
    parser.add_argument("-m", "--max-per-study", type=int, default=30,
                        help="max issues printed per study and kind of "
                             "message (default 30; 0 = all)")
    args = parser.parse_args(argv)

    if args.studies:
        studies = [resolve_study(s) for s in args.studies]
    else:
        studies = sorted(p for p in SUMMARY.iterdir() if p.is_dir())
    about_path = REPO / "about.md"
    about_text = about_path.read_text() if about_path.exists() else ""

    report = Report()
    for study_dir in studies:
        check_study(study_dir, report, about_text)

    for study_dir in studies:
        study = study_dir.name
        items = [x for x in report.items[study]
                 if not (args.errors_only and x[0] == "WARN")]
        n_err = sum(1 for x in items if x[0] == "ERROR")
        n_warn = sum(1 for x in items if x[0] == "WARN")
        print(f"== {study}: {n_err} errors, {n_warn} warnings")
        # Group identical messages (e.g. the same problem in 500 fragment
        # resources) so the output stays readable.
        by_msg = defaultdict(list)
        for level, where, msg in items:
            generic = re.sub(r"`[^`]*`", "`…`", msg)
            by_msg[(level, generic)].append((where, msg))
        for (level, _), hits in sorted(by_msg.items()):
            shown = hits if args.max_per_study == 0 else \
                hits[:args.max_per_study]
            for where, msg in shown:
                print(f"  {level:5s} {where}: {msg}")
            if len(hits) > len(shown):
                print(f"  {level:5s} ... and {len(hits) - len(shown)} "
                      f"more like this")

    errs, warns = report.counts()
    print(f"\nTOTAL: {errs} errors, {warns} warnings "
          f"in {len(studies)} studies")
    return 1 if errs else 0


if __name__ == "__main__":
    sys.exit(main())
