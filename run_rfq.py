#!/usr/bin/env python3
"""Run a unified case from a checkout or an editable installation."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from rfq_pipeline.workflow import main

if __name__ == "__main__":
    main(ROOT)
