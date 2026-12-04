import csv
import shutil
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

    def test_getorganelle(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            fasta = folder / 'animal_mt.K85.complete.graph1.1.path_sequence.fasta'
            shutil.copyfile(ROOT / 'examples/synthetic.fasta', fasta)
            gff = folder / 'annotation.gff3'
            with (ROOT / 'examples/synthetic.tsv').open() as h:
                rows = list(csv.DictReader(h, delimiter='\t'))
            seqid = fasta.read_text().splitlines()[0][1:].split()[0]
            lines = ['##gff-version 3']
            for i, row in enumerate(rows):
                typ = 'control_region' if row['type'] == 'D-loop' else row['type']
                lines.append('\t'.join([seqid, 'synthetic', typ, row['start'], row['end'],
                    '.', row['strand'], '0' if typ == 'CDS' else '.', f"ID=f{i};Name={row['name'].replace(' ', '%20')}"]))
            gff.write_text('\n'.join(lines) + '\n')
            def run(*args):
                return subprocess.run([sys.executable, 'mitogenome_map.py', *map(str, args),
                    '--out-dir', tmp, '--dpi', '60'], cwd=ROOT, capture_output=True, text=True)
            for prefix, opts in [
                ('go_gff', ['--getorganelle', folder, '--gff3', gff]),
                ('go_gb', ['--getorganelle', fasta, '--genbank', ROOT / 'examples/synthetic.gb']),
                ('go_tsv', ['--getorganelle', fasta, '--table', ROOT / 'examples/synthetic.tsv']),
                ('plain_gff', ['--fasta', fasta, '--gff3', gff]),
            ]:
                result = run(*opts, '--prefix', prefix)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("'CDS': 13", result.stdout)
                self.assertIn("'tRNA': 22", result.stdout)
                self.assertIn('42.54%', result.stdout)
                for ext in ('pdf', 'svg', 'png'):
                    self.assertGreater((folder / f'{prefix}.{ext}').stat().st_size, 1000)
            self.assertIn('not gene coordinates', run('--getorganelle', fasta).stderr)
            gff.write_text(gff.read_text().replace(seqid, 'wrong_id'))
            result = run('--getorganelle', fasta, '--gff3', gff)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('does not match FASTA ID', result.stderr)
            gff.write_text('\n'.join(lines + [lines[1]]) + '\n')
            self.assertIn('multipart feature', run('--getorganelle', fasta, '--gff3', gff).stderr)
            fasta2 = folder / 'animal_mt.K85.complete.graph1.2.path_sequence.fasta'
            shutil.copyfile(fasta, fasta2)
            self.assertIn('Found 2', run('--getorganelle', folder, '--gff3', gff).stderr)
            fasta2.write_text(fasta.read_text() + '>extra\nACGT\n')
            self.assertIn('exactly one FASTA record', run('--getorganelle', fasta2, '--gff3', gff).stderr)
            self.assertIn('Choose exactly one annotation', run('--getorganelle', fasta, '--gff3', gff, '--table', ROOT / 'examples/synthetic.tsv').stderr)


if __name__ == '__main__':
    unittest.main()
