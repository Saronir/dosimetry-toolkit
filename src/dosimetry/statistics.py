"""Uncertainty summaries and homogeneous-water virtual scoring regions."""
import numpy as np


def summary(g, threshold=.5):
    if not 0<threshold<=1: raise ValueError('Threshold must be in (0,1]')
    mask=(g.dose>0)&(g.dose>=threshold*g.dose.max())
    u=100*g.rel_unc[mask]
    if not len(u): raise ValueError('No positive high-dose voxels')
    return dict(threshold_fraction_of_grid_max=threshold,voxel_count=int(len(u)),mean_percent=float(u.mean()),median_percent=float(np.median(u)),p95_percent=float(np.percentile(u,95)),max_percent=float(u.max()),fraction_under_2_percent=float(np.mean(u<2)))


def overlap(edges, center, width):
    if not np.isfinite(center+width) or width<=0 or center-width/2<edges[0]-1e-9 or center+width/2>edges[-1]+1e-9: raise ValueError('Detector must be fully within grid')
    return np.maximum(0,np.minimum(edges[1:],center+width/2)-np.maximum(edges[:-1],center-width/2))


def detector(g,x=0.,y=0.,width=1.):
    """Area-weighted depth curve; each depth voxel retains its thickness.

    Uncertainty upper bound assumes perfect positive correlation. Actual covariance
    unavailable from 3ddose. Not a chamber response or heterogeneous mass average.
    """
    a=overlap(g.y,y,width)[:,None]*overlap(g.x,x,width)[None,:]
    a/=a.sum()
    d=np.sum(g.dose*a,axis=(1,2))
    s=np.sum(g.dose*g.rel_unc*a,axis=(1,2))
    return g.centers[2]-g.z[0],d,np.divide(s,d,out=np.full_like(d,np.nan),where=d>0)
