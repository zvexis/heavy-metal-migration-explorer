"""Minimal pytest configuration for the in-repo test suite.

Puts ``src/`` on ``sys.path`` so the tests import the package as ``e1`` exactly
as the scripts do, and resolves once the paths every test file needs:
``tests/`` sits directly under the sm-migration project root.
"""

from __future__ import annotations

import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC = PROJECT_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
