"""Run CoSR up to a reproducibility checkpoint in a fresh data workspace."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

repo = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('dataset', choices=['mob', 'lung'])
parser.add_argument('work', type=Path, help='Directory containing the original input folders')
args = parser.parse_args()
work = args.work.resolve()
name = '10x_mOB' if args.dataset == 'mob' else 'lung_fibrosis_Franzen'
data = work / ('data_' + name)
for prefix in ['processed_data_', 'newresults_']:
    if (work / (prefix + name)).exists():
        parser.error('Use a new workspace. An output directory already exists: ' + str(work / (prefix + name)))
if not data.is_dir() or not list(data.rglob('*.h5')):
    parser.error('Missing input H5 in ' + str(data))
if not shutil.which('Rscript'):
    parser.error('Install R and add Rscript to PATH')
if args.dataset == 'lung':
    import csv
    meta = data / 'hs_visium_metadata.tsv'
    if not meta.exists():
        shutil.copy2(repo / 'data_lung_fibrosis_Franzen' / meta.name, meta)
    with meta.open(encoding='utf-8-sig') as f:
        samples = {row['sample_id'] for row in csv.DictReader(f, delimiter='\t')}
    inputs = list((data / 'hs_visium_spaceranger_output').rglob('filtered_feature_bc_matrix.h5'))
    if len(samples) != 25 or len(inputs) != 25 or any(sum(s in p.parts for p in inputs) != 1 for s in samples):
        parser.error('Expected one filtered matrix for each of the 25 metadata IDs')
folder = repo / 'analysis' / (args.dataset + '_workflow')
env = dict(os.environ, COSR_CODE_ROOT=str(repo), COSR_WORK_ROOT=str(work))
for step in (['01','02','03','04','05'] if args.dataset == 'mob' else ['01','02','03']):
    script, = folder.glob(step + '_*.R')
    subprocess.run(['Rscript', str(script)], cwd=work, env=env, check=True)
subprocess.run(['Rscript','-e','writeLines(capture.output(sessionInfo()), "runtime_session.txt")'],cwd=work,check=True)
import sys
target = 'marker_module_CoSR_v2_full.csv' if args.dataset == 'mob' else 'biological_unit_CoSR_remodeling_metrics_primary.csv'
matches = list((work / ('newresults_' + name)).rglob(target))
if len(matches) != 1:
    raise RuntimeError(f'Expected one new {target}, found {matches}')
subprocess.run([sys.executable, str(repo / 'compare_checkpoint.py'), args.dataset, str(matches[0])], check=True)
