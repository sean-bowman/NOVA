# -- NOVA Experimental: Test Session Configuration -- #

'''

The tests of the plume studies in `experimental/`: the TN D-2327 free-jet net (`tnd2327.py`) and
the characteristic plume march (`plumeMarch.py`). They import those modules from the directory
above this one, and draw nothing to a window.

Run them from the repository root:

    python -m pytest experimental/tests

Neither the Tests workflow nor a bare `pytest` runs them: the suite collects `tests/` only.

Author: Sean Bowman

'''

import os
import sys

import matplotlib

matplotlib.use('Agg', force = True)

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
