"""Compare equal geometry, equal normalization independent benchmark runs."""
import numpy as np
from .dose import read_3ddose
from .statistics import detector


def convergence(a):
    import matplotlib.pyplot as plt
    if len(a.files)!=len(a.histories) or len(a.files)<2 or min(a.histories)<=0 or not 0<a.threshold<=1:
        raise ValueError('Supply two or more matched files and positive history counts')
    pairs=sorted(zip(a.histories,a.files),key=lambda v:v[0]); ref=read_3ddose(pairs[-1][1]); mask=(ref.dose>0)&(ref.dose>=a.threshold*ref.dose.max())
    if not mask.any(): raise ValueError('No high-dose voxels in reference')
    a.out.mkdir(parents=True,exist_ok=True); rows=[]
    fig,ax=plt.subplots()
    for n,f in pairs:
        g=read_3ddose(f)
        if any(not np.array_equal(getattr(g,k),getattr(ref,k)) for k in ('x','y','z')): raise ValueError('Grids differ')
        d,v,_=detector(g,width=a.detector_width)
        if not v.max()>0: raise ValueError('No positive detector dose')
        ax.plot(d,100*v/v.max(),label=f'{n:,} histories')
        diff=(g.dose[mask]-ref.dose[mask])/ref.dose[mask]
        rows.append([n,100*np.median(g.rel_unc[mask]),100*np.sqrt(np.mean(diff**2))])
    ax.set(xlabel='Depth (cm)',ylabel='Dose (% of own sampled maximum)',title='Volume-averaged depth-dose convergence'); ax.legend(); fig.tight_layout(); fig.savefig(a.out/'convergence_pdd.png',dpi=160); plt.close(fig)
    r=np.array(rows); np.savetxt(a.out/'convergence.csv',r,delimiter=',',header='histories,median_unc_percent,relative_rms_difference_percent_vs_largest_run',comments='')
    fig,ax=plt.subplots(); ax.loglog(r[:,0],r[:,1],'o-',label='Median voxel uncertainty'); ax.loglog(r[:,0],r[-1,1]*np.sqrt(r[-1,0]/r[:,0]),'--',label='1/sqrt(N) reference'); ax.set(xlabel='Histories',ylabel='Relative uncertainty (%)',title='Fixed high-dose mask from largest run'); ax.legend(); fig.tight_layout(); fig.savefig(a.out/'convergence_uncertainty.png',dpi=160); plt.close(fig)
    print('Assumes same physics, source normalization and geometry; largest run is a noisy reference, not ground truth.')
