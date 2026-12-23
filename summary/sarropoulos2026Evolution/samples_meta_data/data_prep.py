#!/usr/bin/env python3
"""Rebuild the study's samples metadata."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from prepare_metadata import main


if __name__ == "__main__":
    main("samples")
