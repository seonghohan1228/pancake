"""Starts the pancake GUI from a source checkout: ``python run_gui.py [options]``.

Same options as ``python -m pancake_gui`` (see pancake_gui/__main__.py):
--open case.txt, --run, --fluids dir, --screenshots dir, --size WxH, --solver path.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from pancake_gui.__main__ import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
