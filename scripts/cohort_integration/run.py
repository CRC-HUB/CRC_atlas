"""Run offline from any directory. Fail fast and write a manifest only on success."""
import argparse
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys

import h5py
import numpy
import yaml

from common import ROOT, digest

HERE = Path(__file__).resolve().parent
STEPS = ['01_select_samples.py', '02_check_duplicates.py', '03_merge_counts.py',
         '04_quality_control.R', '05_normalization.R', '06_batch_effects.R',
         '07_differential_expression.R']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ROOT/'config/pilot_cohort.yaml')
    parser.add_argument('--rscript', default='Rscript')
    args = parser.parse_args()
    rscript = shutil.which(args.rscript)
    if not rscript:
        parser.error('Rscript is required. Set PATH or --rscript.')
    config = args.config.resolve()
    cfg = yaml.safe_load(config.read_text(encoding='utf-8'))
    out = ROOT / cfg['output']
    if out.resolve() == ROOT or not out.resolve().is_relative_to((ROOT / 'output').resolve()):
        parser.error('Set output to a dedicated subdirectory of output/')
    manifest = out/'manifest.json'
    manifest.unlink(missing_ok=True)
    for step in STEPS:
        exe = sys.executable if step.endswith('.py') else rscript
        print('Running', step, flush=True)
        subprocess.run([exe, str(HERE/step), str(config)], check=True, cwd=ROOT)
    inputs = [config, ROOT / cfg['snapshot'], *sorted((ROOT / cfg['sra']).glob('batch_*.json'))]
    scripts = [HERE/name for name in STEPS + ['common.py', 'common.R', 'run.py']]
    manifest.write_text(json.dumps({
        'python': platform.python_version(), 'numpy': numpy.__version__, 'h5py': h5py.__version__,
        'pyyaml': yaml.__version__, 'input_sha256': {f.name: digest(f) for f in inputs},
        'script_sha256': {f.name: digest(f) for f in scripts},
        'output_sha256': {str(f.relative_to(out)): digest(f) for f in sorted(out.rglob('*')) if f.is_file()}
    }, indent=2), encoding='utf-8')
    print('Complete:', manifest)


if __name__ == '__main__':
    main()
