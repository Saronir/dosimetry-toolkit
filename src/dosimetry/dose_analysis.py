"""Plot voxel dose, profiles and comparison with primary water kerma."""
import json
from pathlib import Path
import numpy as np
from .dose import read_3ddose
from .depth import analytical
from .statistics import summary, detector
from .spectrum import histogram


def analyze_dose(a):
    import matplotlib.pyplot as plt
    g=read_3ddose(a.file); out=a.out; out.mkdir(parents=True,exist_ok=True)
    d,D,u=g.depth_curve(a.x,a.y); xc,yc,zc=g.centers
    i,j=g.voxel('x',a.x),g.voxel('y',a.y)
    if D.max()<=0: raise ValueError('No positive dose in requested depth curve')
    peak=int(np.argmax(D)); scale=D[peak]; pdd=100*D/scale
    def save(fig,name):
        fig.tight_layout(); fig.savefig(out/name,dpi=160); plt.close(fig)
    def csv(name,header,cols): np.savetxt(out/name,np.column_stack(cols),delimiter=',',header=header,comments='')
    csv('depth_dose.csv','depth_cm,dose_as_stored,relative_uncertainty,pdd_percent',[d,D,u,pdd])
    label='FABRICATED DEMO — not Monte Carlo' if a.demo else 'DOSXYZnrc voxel dose'
    fig,ax=plt.subplots(); ax.plot(d,pdd,label='Depth dose'); ax.set(xlabel='Depth (cm)',ylabel='Dose (% of sampled maximum)',title=label); ax.grid(alpha=.25); ax.legend(); save(fig,'pdd.png')
    fig,ax=plt.subplots(); ax.plot(d,100*u); ax.set(xlabel='Depth (cm)',ylabel='Relative voxel uncertainty (%)',title=label); ax.grid(alpha=.25); save(fig,'depth_uncertainty.png')
    fig,ax=plt.subplots()
    for dep in a.depths:
        k=g.voxel('z',g.z[0]+dep); actual=d[k]
        for axis in ('x','y'):
            c,p,s=g.profile(dep,axis,a.y if axis=='x' else a.x)
            csv(f'profile_{axis}_{dep:g}cm.csv','coordinate_cm,dose_as_stored,relative_uncertainty',[c,p,s])
            ax.plot(c,100*p/scale,label=f'{axis}, {actual:g} cm',linestyle='-' if axis=='x' else '--')
    ax.set(xlabel='Lateral position (cm)',ylabel='Dose (% of depth-curve maximum)',title=label); ax.legend(fontsize=8); ax.grid(alpha=.25); save(fig,'profiles.png')
    fig,ax=plt.subplots(); im=ax.pcolormesh(g.x,g.z-g.z[0],100*g.dose[:,j,:]/scale,shading='flat'); ax.invert_yaxis(); ax.set(xlabel='X (cm)',ylabel='Depth (cm)',title=f'{label}\nX–Z slice at y={yc[j]:g} cm'); fig.colorbar(im,ax=ax,label='Relative dose (%)'); save(fig,'isodose_map.png')
    fig,ax=plt.subplots(); vals=100*g.rel_unc[:,j,:]; vals=np.ma.masked_where(g.dose[:,j,:]<=0,vals); im=ax.pcolormesh(g.x,g.z-g.z[0],vals,shading='flat'); ax.invert_yaxis(); ax.set(xlabel='X (cm)',ylabel='Depth (cm)',title=f'{label}\nRelative uncertainty'); fig.colorbar(im,ax=ax,label='Uncertainty (%)'); save(fig,'uncertainty_map.png')
    meta=dict(file=str(a.file),shape_zyx=list(g.dose.shape),requested_xy_cm=[a.x,a.y],sampled_xy_cm=[float(xc[i]),float(yc[j])],sampled_dmax_cm=float(d[peak]),relative_unc_at_dmax=float(u[peak]),demo=a.demo,normalization='central depth-curve sampled maximum; no propagated normalized uncertainties',dose_units='as stored; confirm source normalization in egslst')
    meta['high_dose_statistics']=summary(g,getattr(a,'high_dose_threshold',.5))
    width=getattr(a,'detector_width',None)
    if width is not None:
        dd,vd,vu=detector(g,a.x,a.y,width)
        csv('virtual_detector.csv','depth_cm,mean_dose_as_stored,relative_uncertainty_upper_bound',[dd,vd,vu])
        fig,ax=plt.subplots(); ax.plot(d,100*D/scale,alpha=.5,label='Single voxel'); ax.plot(dd,100*vd/vd.max(),label=f'{width:g} cm square average'); ax.set(xlabel='Depth (cm)',ylabel='Dose (% of each curve maximum)',title=label); ax.legend(); ax.grid(alpha=.25); save(fig,'virtual_detector.png')
        meta['virtual_detector']=dict(width_cm=width,uncertainty='Conservative perfect-positive-correlation bound, not an estimated standard error; no normalized-dose uncertainty propagated')
    fig,ax=plt.subplots(); ax.errorbar(d,D,yerr=D*u,fmt='-',elinewidth=.65,alpha=.8); ax.set(xlabel='Depth (cm)',ylabel='Dose as stored',title=label+' — voxel standard uncertainties'); ax.grid(alpha=.25); save(fig,'depth_dose_errorbars.png')
    sm=getattr(a,'spectrum_meta',{}) or {}
    sc=getattr(a,'spectrum_csv',None)
    poly=None
    if sc: poly=histogram(sc,a.spectrum_region)
    elif 'spectrum_edges_MeV' in sm: poly=(np.asarray(sm['spectrum_edges_MeV']),np.asarray(sm['spectrum_probabilities']))
    if poly is not None and a.energy is not None: raise ValueError('Use monoenergetic or spectrum comparison, not both')
    if a.energy is not None or poly is not None:
        if abs(xc[i])>max(np.diff(g.x))/2+1e-8 or abs(yc[j])>max(np.diff(g.y))/2+1e-8: raise ValueError('Analytical comparison requires central-axis sampling')
        k=g.voxel('z',g.z[0]+a.reference_depth); ref=d[k]
        if D[k]<=0: raise ValueError('Zero dose at reference depth')
        if poly is None: energies,weights=[a.energy],[1]
        else:
            # Gauss-Legendre integration within each uniform-in-energy histogram bin.
            edges,probs=poly; nodes,gw=np.polynomial.legendre.leggauss(8)
            energies=((edges[1:]+edges[:-1])[:,None]/2+np.diff(edges)[:,None]/2*nodes).ravel()
            weights=(probs[:,None]*gw/2).ravel()
        kerma=analytical(d,energies,weights,ssd=a.ssd)['kerma_Gy']
        dr=D/D[k]; kr=kerma/kerma[k]
        csv('kerma_comparison.csv','depth_cm,relative_dose,relative_primary_kerma,difference_percentage_points',[d,dr,kr,100*(dr-kr)])
        fig,ax=plt.subplots(); ax.plot(d,100*dr,label='Voxel dose' if not a.demo else 'Fabricated dose'); ax.plot(d,100*kr,'--',label='Analytical primary kerma'); ax.axvline(ref,alpha=.4,linestyle=':'); ax.set(xlabel='Depth (cm)',ylabel=f'Relative to {ref:g} cm (%)',title=label); ax.legend(); ax.grid(alpha=.25); save(fig,'kerma_comparison.png')
        meta.update(comparison_energy_MeV=a.energy,comparison_spectrum=poly is not None,comparison_ssd_cm=a.ssd,comparison_reference_cm=float(ref),comparison_note='Relative shapes only; no scatter or electron transport in kerma; normalized uncertainties not propagated')
    (out/'dose_metadata.json').write_text(json.dumps(meta,indent=2)+'\n'); print(json.dumps(meta,indent=2))
