"""Fetch the inputs of protocol AU into the cache folder (AU_CACHE, default .cache in the repo root).

SRBench ground-truth results (cavalab/srbench, results/ground-truth_results.feather, Git LFS) and, for each
of its 130 problems, the PMLB metadata (formula, variable ranges) and, for the 14 Strogatz problems, the data.
Prints sha256 of every file; protocol AU lists the SRBench hash.
"""
import os
import sys
import hashlib
import urllib.request
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
CACHE = os.environ.get('AU_CACHE', os.path.join(ROOT, '.cache'))
SRB = 'https://media.githubusercontent.com/media/cavalab/srbench/master/results/ground-truth_results.feather'
RAW = 'https://raw.githubusercontent.com/EpistasisLab/pmlb/master/datasets/{d}/{f}'
MEDIA = 'https://media.githubusercontent.com/media/EpistasisLab/pmlb/master/datasets/{d}/{f}'


def get(url, out):
    if not os.path.exists(out):
        urllib.request.urlretrieve(url, out)
    return hashlib.sha256(open(out, 'rb').read()).hexdigest()


def main():
    os.makedirs(os.path.join(CACHE, 'pmlb'), exist_ok=True)
    fp = os.path.join(CACHE, 'srbench_ground-truth_results.feather')
    print('srbench', get(SRB, fp))
    names = sorted(pd.read_feather(fp, columns=['dataset']).dataset.unique())
    for d in names:
        h = get(RAW.format(d=d, f='metadata.yaml'), os.path.join(CACHE, 'pmlb', d + '.metadata.yaml'))
        line = f'{d} metadata {h[:16]}'
        if d.startswith('strogatz'):
            h2 = get(MEDIA.format(d=d, f=d + '.tsv.gz'), os.path.join(CACHE, 'pmlb', d + '.tsv.gz'))
            line += f' data {h2[:16]}'
        print(line)


if __name__ == '__main__':
    sys.exit(main())
