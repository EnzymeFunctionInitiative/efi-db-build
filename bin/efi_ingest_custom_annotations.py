#!/usr/bin/env python3
"""Nextflow bin entrypoint for efi_db_build.ingest_custom_annotations."""

import sys
from pathlib import Path

_SRC = Path(__file__).resolve().parent.parent / "python" / "src"
if _SRC.is_dir() and str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from efi_db_build.ingest_custom_annotations import main


if __name__ == "__main__":
    raise SystemExit(main())
