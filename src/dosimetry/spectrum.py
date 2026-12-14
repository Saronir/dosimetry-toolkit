"""Photon-number histogram conversion for DOSXYZnrc's fixed-format reader."""
from pathlib import Path
import numpy as np


def histogram(path, region='central'):
    data = np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))
    lo, hi, counts = (np.asarray(data[k], float) for k in
                      ('E_low_MeV', 'E_high_MeV', region+'_counts'))
    if not len(lo) or not np.isfinite([lo,hi,counts]).all() or np.any(lo<0) or np.any(hi<=lo) or np.any(counts<0) or not np.allclose(lo[1:], hi[:-1], rtol=0, atol=1e-8):
        raise ValueError('Invalid contiguous photon-number histogram')
    active=np.flatnonzero(counts>0)
    if not active.size: raise ValueError('Empty spectrum')
    i,j=active[0],active[-1]+1
    if hi[j-1]>20: raise ValueError('Spectrum exceeds 20 MeV; check source and PEGS')
    if lo[i]<.01: raise ValueError('Occupied bin below PCUT=0.01 MeV. Rebin from original energies or explicitly remove that bin and document the change.')
    if j-i>200: raise ValueError('Too many occupied-range bins; rebin and check DOSXYZnrc compiled limits')
    return np.r_[lo[i],hi[i:j]], counts[i:j]/counts[i:j].sum()


def write_spectrum(path, edges, probabilities):
    """Current srcxyznrc reads I10,F15.0,I5 then two F20.0 fields."""
    e,p=np.asarray(edges,float),np.asarray(probabilities,float)
    if e.ndim!=1 or p.ndim!=1 or len(e)!=len(p)+1 or not len(p) or not np.isfinite(e).all() or not np.isfinite(p).all() or np.any(np.diff(e)<=0) or e[0]<.01 or e[-1]>20 or np.any(p<0) or p.sum()<=0: raise ValueError('Invalid spectrum')
    p=p/p.sum()
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text('Research-only photon number histogram\n'+f'{len(p):10d}{e[0]:15.9f}{0:5d}\n'+''.join(f'{upper:20.12f}{prob:20.12f}\n' for upper,prob in zip(e[1:],p)))
    return path


def illustrative():
    # deliberately broad histogram, not a fitted 6X distribution
    return np.array([.05,.5,1,2,3,4,5,6]), np.array([.12,.25,.32,.16,.08,.05,.02])
