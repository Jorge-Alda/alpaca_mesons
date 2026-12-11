"""Check imports when the plotting script is run from its file path."""

import os
from pathlib import Path
import subprocess
import sys
import unittest


class MurayamaImportTest(unittest.TestCase):
    def test_direct_script_imports_three_body_calculator(self):
        root = Path(__file__).resolve().parents[1]
        script = root / "scripts" / "implementation" / "murayama.py"
        code = """
import runpy, sys
sys.path.insert(0, sys.argv[1])
module = runpy.run_path(sys.argv[2])
inputs = module['only_up_inputs'](0.001)
assert module['three_pseudoscalar_width'](inputs, ['pi0', 'pi0', 'pi0'], 1.0) == 0.0
"""
        result = subprocess.run(
            [sys.executable, "-I", "-c", code, str(script.parent), str(script)],
            cwd=root, env={**os.environ, "MPLBACKEND": "Agg"},
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
