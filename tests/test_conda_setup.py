"""Installer routing and failure handling; no network or package installation."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow_code/setup_conda.py'

class CondaSetupTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.fake = self.root / 'conda'
        self.fake.write_text('#!' + sys.executable + '\nimport sys\nprint(" ".join(sys.argv))\n')
        self.fake.chmod(0o755)
        self.prefix = self.root / 'envs'

    def run_setup(self, *extra):
        return subprocess.run([sys.executable, str(SCRIPT), '--conda', str(self.fake),
                               '--prefix', str(self.prefix), *extra], capture_output=True, text=True)

    def test_linux_uses_469_recipe(self):
        result = self.run_setup('--only', 'ucsc', '--platform', 'linux-64')
        self.assertEqual(result.returncode, 0, result.stderr)
        log = (self.prefix / 'setup-logs/ucsc.log').read_text()
        self.assertIn('/envs/ucsc.yml', log)
        self.assertNotIn('/macos/', log)

    def test_macos_uses_native_recipe(self):
        result = self.run_setup('--only', 'ucsc', '--platform', 'osx-arm64')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('/macos/ucsc.yml', (self.prefix / 'setup-logs/ucsc.log').read_text())

    def test_existing_environment_is_not_modified(self):
        history = self.prefix / 'core/conda-meta/history'
        history.parent.mkdir(parents=True)
        history.write_text('original')
        result = self.run_setup('--only', 'core')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(history.read_text(), 'original')
        self.assertFalse((self.prefix / 'setup-logs/core.log').exists())

    def test_failed_install_is_not_reported_as_existing_success(self):
        history = self.prefix / 'core/conda-meta/history'
        history.parent.mkdir(parents=True)
        history.write_text('partial')
        logs = self.prefix / 'setup-logs'
        logs.mkdir()
        (logs / 'status.json').write_text(json.dumps({'core': 'failed; pip error'}))
        result = self.run_setup('--only', 'core')
        self.assertEqual(result.returncode, 1)
        self.assertEqual(self.run_setup('--only', 'core').returncode, 1)
        self.assertTrue(json.loads((logs / 'status.json').read_text())['core'].startswith('blocked'))

    def test_unknown_environment_fails_before_creation(self):
        self.assertNotEqual(self.run_setup('--only', 'typo').returncode, 0)
        self.assertFalse(self.prefix.exists())

if __name__ == '__main__':
    unittest.main()
