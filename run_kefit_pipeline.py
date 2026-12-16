#!/usr/bin/env python
"""Backward-compatible entry point: the same as the `kefit-run` command (kefit/cli.py)."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kefit.cli import main

if __name__ == '__main__':
    main()
