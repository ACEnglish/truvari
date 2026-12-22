"""
One off unittests
"""
import os
import sys
import unittest

# Use the current truvari, not any installed libraries
# Assume we're running in truvari root directory
sys.path.insert(0, os.getcwd())
import truvari

# Add tests into the `repo_utils/unitests/` folder
# and import the test class inside `repo_utils/unittests/__init__.py`
from repo_utils.unittests import *

if __name__ == "__main__":
    unittest.main()
