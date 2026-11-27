import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

class SmokeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run([sys.executable, 'examples/generate_demo.py'], cwd=ROOT, check=True)

    def test_both_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            for label, args in [('gb', ['--genbank','examples/synthetic.gb','--fasta','examples/synthetic.fasta']), ('tsv',['--fasta','examples/synthetic.fasta','--table','examples/synthetic.tsv'])]:
                run = subprocess.run([sys.executable, 'mitogenome_map.py', *args, '--out-dir', tmp, '--prefix', label, '--dpi','60'], cwd=ROOT, check=True, capture_output=True, text=True)
                self.assertIn("'CDS': 13", run.stdout)
                self.assertIn('42.54%', run.stdout)
                for ext in ('pdf','svg','png'):
                    self.assertGreater((Path(tmp)/f'{label}.{ext}').stat().st_size, 1000)
    def test_missing_annotation(self):
        run = subprocess.run([sys.executable,'mitogenome_map.py','--fasta','examples/synthetic.fasta'],cwd=ROOT,capture_output=True,text=True)
        self.assertNotEqual(run.returncode,0)
        self.assertIn('Provide --genbank or both --fasta and --table',run.stderr)

if __name__ == '__main__':
    unittest.main()
