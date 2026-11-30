"""Reproducible integration check on a locally supplied raw cube and calibration.

This is not a comparison against an independent observatory reduction.
Run from a checkout with PastraStack installed; no data are downloaded.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from pastrastack import stack, StackResult, AlignmentConfig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('science', type=Path)
    parser.add_argument('calibration', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--frames', type=int, default=100)
    args = parser.parse_args()
    if args.frames < 1:
        parser.error('--frames must be positive')
    args.output.mkdir(parents=True, exist_ok=False)
    with fits.open(args.science, memmap=False) as hdus:
        shape = hdus[0].data.shape
        header = hdus[0].header
    if len(shape) != 3:
        parser.error('Choose a 3-D exposure cube')
    indices = np.unique(np.linspace(0, shape[0]-1, min(args.frames, shape[0])).astype(int))
    hasher = hashlib.sha256()
    with args.science.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            hasher.update(chunk)
    digest = hasher.hexdigest()
    report = dict(scope='Real-observation integration check, without an independent reduction or Strehl truth',
                  source=args.science.name, sha256=digest, target=header.get('OBJECT'),
                  frame_indices=indices.tolist(), methods={})
    for method in ('mean', ('drizzle', .8, .5)):
        name = method if isinstance(method, str) else method[0]
        with stack(args.science, output_dir=args.output/name, method=method,
                   calibration=args.calibration, frame_indices=indices, config=AlignmentConfig(model='core'), verbose=False) as result:
            images = [result.group[key] for key in ('5', '30', '100')]
            report['methods'][name] = dict(accepted=len(result.ranked_indices),
                quality_method=result.quality_method, psf_info=result.psf_info,
                calibration_components=[key for key in ('bias', 'dark', 'flat') if key in result.calibration],
                group_frame_counts=[len(im.frame_indices) for im in images],
                finite_output_pixels=[int(np.isfinite(im.data).sum()) for im in images])
        with StackResult.open(args.output/name, verbose=False) as saved:
            extra = saved.group['43']
            report['methods'][name]['reopened_43_percent_frames'] = len(extra.frame_indices)
            report['methods'][name]['passed'] = bool(len(saved.ranked_indices)>0 and
                all(np.isfinite(im.data).any() for im in images) and np.isfinite(extra.data).any() and
                'bias' in saved.calibration)
    report['passed'] = all(m['passed'] for m in report['methods'].values())
    (args.output/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))
    raise SystemExit(0 if report['passed'] else 1)


if __name__ == '__main__':
    main()
