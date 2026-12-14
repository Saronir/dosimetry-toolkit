#!/usr/bin/env python3
"""Re-export photon-number spectra above the v0.3 DOSXYZnrc PCUT.
Run with the dosimetry-toolkit v0.3 installed. Research only.
"""
import argparse
import json
from dataclasses import asdict
from pathlib import Path
import numpy as np
from dosimetry.phase_space import Diagnostics, read_projected
from dosimetry.spectrum import histogram


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('file', type=Path)
    p.add_argument('--out', type=Path, default=Path('results/6X/spectrum_pcut.csv'))
    p.add_argument('--z', type=float, default=100.)
    p.add_argument('--strip', type=float, default=.5)
    p.add_argument('--center', type=float, default=1.)
    p.add_argument('--off-axis', type=float, nargs=2, default=[12.,18.])
    p.add_argument('--chunk', type=int, default=1_000_000)
    a = p.parse_args()
    cutoff = .01
    if not np.isfinite([a.z,a.strip,a.center,*a.off_axis]).all() or min(a.strip,a.center,a.chunk)<=0 or not 0<=a.off_axis[0]<a.off_axis[1]:
        p.error('Invalid spatial selection or chunk size')
    # Same upper edges as v0.3; split its original 0–50 keV bin at PCUT.
    edges = np.r_[cutoff, np.linspace(0.,20.,401)[1:]]
    counts = np.zeros((3,len(edges)-1),dtype=np.int64)
    excluded = np.zeros(3,dtype=np.int64)
    diag = Diagnostics()
    for r in read_projected(a.file,a.z,diag,a.chunk):
        strip = np.abs(r.y)<a.strip
        masks = (slice(None), strip & (np.abs(r.x)<a.center),
                 strip & (np.abs(r.x)>=a.off_axis[0]) & (np.abs(r.x)<a.off_axis[1]))
        for j,mask in enumerate(masks):
            energies = r.E[mask]
            excluded[j] += np.count_nonzero(energies<cutoff)
            counts[j] += np.histogram(energies,edges)[0]
    data = [edges[:-1],edges[1:]]
    names = ['E_low_MeV','E_high_MeV']
    stats = {}
    for j,region in enumerate(('all','central','offaxis')):
        n = int(counts[j].sum()); below = int(excluded[j]); total = n+below
        density = counts[j]/(n*np.diff(edges)) if n else np.full(len(edges)-1,np.nan)
        data.extend((counts[j],density)); names.extend((region+'_counts',region+'_density_per_MeV'))
        stats[region] = dict(retained=n,below_pcut=below,excluded_fraction=below/total if total else None)
    if not counts[0].sum():
        raise ValueError('No photons above PCUT in selected source')
    # Check compatibility for each nonempty spectrum before writing.
    if a.out.exists() or a.out.with_suffix('.json').exists():
        raise FileExistsError('Output exists; choose another --out path')
    a.out.parent.mkdir(parents=True,exist_ok=True)
    np.savetxt(a.out,np.column_stack(data),delimiter=',',header=','.join(names),comments='',fmt='%.12g')
    meta=dict(input=str(a.file.resolve()),pcut_MeV=cutoff,regions=stats,diagnostics=asdict(diag),projection_cm=a.z,strip_half_cm=a.strip,center_half_cm=a.center,offaxis_cm=a.off_axis,description='Forward photon number spectrum conditioned on E >= PCUT; original phase space unchanged; unit statistical weights assumed. Not a commissioned source.')
    a.out.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
    for region,s in stats.items():
        fraction=s['excluded_fraction']
        print(f"{region}: retained {s['retained']:,}; below PCUT {s['below_pcut']:,}" + (f" ({100*fraction:.6f}%)" if fraction is not None else ' (empty region)'))
        if s['retained']:
            histogram(a.out,region)  # same validation as benchmark command
    print('Spectrum:',a.out)
    print('Diagnostics:',a.out.with_suffix('.json'))

if __name__=='__main__':
    main()
