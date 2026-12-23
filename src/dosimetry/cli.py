"""Command line interface and exports."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import warnings
import numpy as np
from .phase_space import Diagnostics, read_projected
from .profiles import Profiles
from .depth import DepthKerma, analytical


def csv(path, data):
    np.savetxt(path,np.column_stack(list(data.values())),delimiter=',',comments='',header=','.join(data))


def save_depth(out, curves, label):
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(8,5))
    for name,q in curves.items():
        ax.plot(q['depth_cm'],100*q['relative_kerma'],label=name)
    ax.set(xlabel='Depth in water (cm)',ylabel='Collision kerma (% of entrance)',title=label)
    ax.grid(alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(out/'depth_kerma.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5))
    for name,q in curves.items(): ax.plot(q['depth_cm'],q['mean_energy_MeV'],label=name)
    ax.set(xlabel='Depth in water (cm)',ylabel='Scalar-fluence-weighted mean energy (MeV)',title='Primary photon spectral hardening')
    ax.grid(alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(out/'depth_mean_energy.png',dpi=180); plt.close(fig)


def save_profiles(out,p,q,z):
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(9,5))
    center=np.abs(q['x_cm'])<=p.center
    for key,label in [('scalar_fluence_cm2','Scalar photon fluence'),('energy_fluence_MeV_cm2','Scalar energy fluence'),('kerma_Gy','Water collision kerma')]:
        values=q[key]; norm=values[center].mean() if center.any() else 0
        if norm>0: ax.plot(q['x_cm'],values/norm,label=label)
    ax.set(xlabel='X (cm)',ylabel='Relative to central bins',title=f'Vacuum-projected profiles at z = {z:g} cm')
    ax.grid(alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(out/'relative_profiles.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,5))
    ax.plot(q['x_cm'],q['mean_energy_MeV'],alpha=.35,label='All bins (particle mean)')
    ax.plot(q['x_cm'],np.where(q['gate'],q['mean_energy_MeV'],np.nan),label='Gated particle mean')
    ax.plot(q['x_cm'],np.where(q['gate'],q['scalar_mean_energy_MeV'],np.nan),'--',label='Gated scalar-fluence mean')
    ax.set(xlabel='X (cm)',ylabel='Mean energy (MeV)',title='Photon energy profile (gate is display-only)'); ax.grid(alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(out/'mean_energy.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,5))
    data={'E_low_MeV':p.ebins[:-1],'E_high_MeV':p.ebins[1:]}
    for name,counts in zip(('all','central','offaxis'),p.spectra):
        data[name+'_counts']=counts
        density=counts/(counts.sum()*np.diff(p.ebins)) if counts.sum() else np.full(counts.shape,np.nan)
        data[name+'_density_per_MeV']=density
        if counts.sum(): ax.stairs(density,p.ebins,label=name)
    occupied=np.flatnonzero(p.spectra[0]); xmax=p.ebins[occupied[-1]+1] if occupied.size else 20
    ax.set(xlim=(0,max(1,xmax)),xlabel='Photon energy (MeV)',ylabel='Number probability density (1/MeV)',title='Photon energy spectra'); ax.grid(alpha=.25); ax.legend(); fig.tight_layout(); fig.savefig(out/'spectrum.png',dpi=180); plt.close(fig)
    csv(out/'spectrum.csv',data)


def depths(a):
    return np.linspace(0,a.max_depth,max(2,round(a.max_depth/a.depth_step)+1))


def analysis(a):
    out=a.out; out.mkdir(parents=True,exist_ok=True)
    if a.histories is not None and a.histories<=0: raise ValueError('Histories must be positive')
    if min(a.extent,a.bin_width,a.strip,a.center,a.score_half,a.density,a.chunk)<=0 or not 0<=a.off_axis[0]<a.off_axis[1] or not 0<=a.gate<=1 or a.min_counts<1: raise ValueError('Invalid analysis settings')
    edges=np.linspace(-a.extent,a.extent,max(2,round(2*a.extent/a.bin_width)+1))
    p=Profiles(edges,a.strip,a.center,a.off_axis)
    depth=DepthKerma(depths(a),a.score_half,a.density,a.field)
    diag=Diagnostics()
    for rays in read_projected(a.file,a.z,diag,a.chunk):
        p.add(rays); depth.add(rays)
    if not p.spectra[0].sum(): raise ValueError('No valid forward photons reached entrance plane')
    q=p.result(a.histories,a.min_counts,a.gate); d=depth.result(a.histories)
    if not diag.new_history_flags: warnings.warn('No negative-energy history markers: descriptive use only; history-based uncertainties unavailable')
    if diag.invalid_forward or any(k not in (1,2,3) for k in diag.type_counts): warnings.warn('Unexpected particle types or invalid forward records; inspect diagnostics')
    if not np.isfinite(d['relative_kerma'][0]): warnings.warn('Empty entrance depth scoring region; relative depth curve undefined')
    csv(out/'profiles.csv',q); csv(out/'depth.csv',d)
    save_profiles(out,p,q,a.z); save_depth(out,{'Phase-space primary photons':d},'Uncollided water collision kerma — not PDD')
    meta=dict(diagnostics=asdict(diag),arguments={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items() if k!='func'},normalization='per original primary history (user supplied)' if a.histories else 'sum of stored forward photon contributions (not delivered dose)',field_scope='ideal square aperture at water entrance, depth only; source profiles ungated geometrically',weight_assumption=1,layout='25-byte little-endian type,E,x,y,z,u,v')
    (out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta['diagnostics'],indent=2)); print('Results:',out.resolve())


def synthetic(a):
    a.out.mkdir(parents=True,exist_ok=True); d=depths(a)
    if a.energies is None:
        spectra={'mono_2MeV':([2],[1]),'illustrative_poly':([.5,1,2,4,6],[.25,.30,.25,.15,.05])}
    else: spectra={'custom':(a.energies,a.weights if a.weights is not None else np.ones(len(a.energies)))}
    curves={}
    for name,(e,p) in spectra.items():
        curves[name]=analytical(d,e,p,a.density,a.ssd,a.entrance_fluence)
        csv(a.out/(name+'_depth.csv'),curves[name])
    save_depth(a.out,curves,'Uncollided water collision kerma — synthetic sources')
    (a.out/'metadata.json').write_text(json.dumps(dict(spectra={k:[list(map(float,v[0])),list(map(float,v[1]))] for k,v in spectra.items()},ssd_cm=a.ssd,density_g_cm3=a.density,entrance_fluence_cm2=a.entrance_fluence,description='Illustrative photon-number spectra, not commissioned TrueBeam'),indent=2))
    print('Results:',a.out.resolve())


def main():
    p=argparse.ArgumentParser(description=__doc__); sub=p.add_subparsers(dest='command',required=True)
    def common(s):
        s.add_argument('--max-depth',type=float,default=30); s.add_argument('--depth-step',type=float,default=.5)
        s.add_argument('--density',type=float,default=1.); s.add_argument('--out',type=Path,default=Path('results'))
    s=sub.add_parser('analyze',help='Analyze known 25-byte IAEA format and calculate depth kerma'); common(s)
    s.add_argument('file',type=Path); s.add_argument('--z',type=float,default=100,help='Water entrance / projection plane z (cm)')
    s.add_argument('--histories',type=int); s.add_argument('--chunk',type=int,default=1_000_000)
    s.add_argument('--extent',type=float,default=35); s.add_argument('--bin-width',type=float,default=.5)
    s.add_argument('--strip',type=float,default=.5); s.add_argument('--center',type=float,default=1)
    s.add_argument('--off-axis',nargs=2,type=float,default=[12,18]); s.add_argument('--gate',type=float,default=.05); s.add_argument('--min-counts',type=int,default=100)
    s.add_argument('--score-half',type=float,default=.5,help='Central depth scoring square half-width (cm)')
    s.add_argument('--field',type=float,help='Ideal square entrance aperture width in cm; depth only')
    s.set_defaults(func=analysis)
    s=sub.add_parser('synthetic',help='Analytical depth kerma without phase-space file'); common(s)
    s.add_argument('--ssd',type=float,help='Point source SSD (cm); omit for parallel beam')
    s.add_argument('--energies',nargs='+',type=float); s.add_argument('--weights',nargs='+',type=float)
    s.add_argument('--entrance-fluence',type=float,default=1.); s.set_defaults(func=synthetic)
    from .benchmark import generate, make_demo
    from .dose_analysis import analyze_dose
    b=sub.add_parser('benchmark',help='Generate DOSXYZnrc water benchmark input')
    b.add_argument('--source',choices=['parallel','point'],default='parallel'); b.add_argument('--histories',type=int,default=1_000_000)
    b.add_argument('--energy',type=float,default=2); b.add_argument('--field',type=float,default=10); b.add_argument('--ssd',type=float,default=100)
    b.add_argument('--lateral',type=float,default=.5); b.add_argument('--dz',type=float,default=.25); b.add_argument('--width',type=float,default=30.5); b.add_argument('--depth',type=float,default=30)
    b.add_argument('--seed1',type=int,default=97); b.add_argument('--seed2',type=int,default=33); b.add_argument('--out',type=Path,default=Path('simulations'))
    b.add_argument('--spectrum-csv',type=Path); b.add_argument('--spectrum-region',choices=['all','central','offaxis'],default='central'); b.add_argument('--illustrative-spectrum',action='store_true'); b.add_argument('--split',type=int,default=1); b.add_argument('--howfarless',action='store_true')
    b.set_defaults(func=lambda a: print(generate(**{k:v for k,v in vars(a).items() if k not in ('command','func')})))
    b=sub.add_parser('dose',help='Read and analyze ASCII .3ddose output'); b.add_argument('file',type=Path)
    b.add_argument('--out',type=Path,default=Path('results/dose')); b.add_argument('--depths',type=float,nargs='+',default=[1.5,5,10,20]); b.add_argument('--x',type=float,default=0); b.add_argument('--y',type=float,default=0)
    b.add_argument('--energy',type=float,help='Monoenergetic kerma comparison energy (MeV)'); b.add_argument('--ssd',type=float,help='Point source SSD; omit for parallel'); b.add_argument('--reference-depth',type=float,default=5); b.add_argument('--demo',action='store_true',help='Label fabricated data explicitly'); b.set_defaults(func=analyze_dose)
    b.add_argument('--detector-width',type=float,help='Square volume-averaged depth scoring width (cm)'); b.add_argument('--high-dose-threshold',type=float,default=.5); b.add_argument('--spectrum-csv',type=Path); b.add_argument('--spectrum-region',choices=['all','central','offaxis'],default='central')
    b=sub.add_parser('demo-dose',help='Generate fabricated .3ddose for parser testing, NOT Monte Carlo'); b.add_argument('--out',type=Path,default=Path('results/FABRICATED_demo.3ddose')); b.set_defaults(func=lambda a: print(make_demo(a.out)))
    from .runner import run_deck, performance
    b=sub.add_parser('run',help='Run a generated water benchmark using EGSnrc')
    b.add_argument('file',type=Path); b.add_argument('--out',type=Path,required=True); b.add_argument('--workers',type=int,default=8); b.add_argument('--pegs',default='700icru'); b.add_argument('--analyze',action='store_true'); b.add_argument('--detector-width',type=float)
    b.set_defaults(func=lambda a: print(json.dumps(run_deck(a.file,a.out,a.workers,a.pegs,a.analyze,a.detector_width),indent=2)))
    b=sub.add_parser('performance',help='Run same deck with different worker counts (sequential benchmarks)')
    b.add_argument('file',type=Path); b.add_argument('--workers',type=int,nargs='+',default=[1,4,8,12,16]); b.add_argument('--pegs',default='700icru'); b.add_argument('--out',type=Path,required=True); b.add_argument('--repeats',type=int,default=1); b.set_defaults(func=performance)
    from .convergence import convergence
    b=sub.add_parser('convergence',help='Compare matching dose grids from different history counts')
    b.add_argument('files',type=Path,nargs='+'); b.add_argument('--histories',type=int,nargs='+',required=True); b.add_argument('--out',type=Path,required=True); b.add_argument('--threshold',type=float,default=.5); b.add_argument('--detector-width',type=float,default=1.5); b.set_defaults(func=convergence)
    from .beam.cli import register as register_beam
    register_beam(sub)
    from .beam.matched_cli import register_matched
    register_matched(sub)
    from .beam.water_cli import register_water
    register_water(sub)
    from .head.cli import register
    register(sub)
    from .head.motion_cli import register_motion
    register_motion(sub)
    from .head.study_cli import register_study
    register_study(sub)
    from .head.sampling_cli import register_sampling
    register_sampling(sub)
    from .head.arc_cli import register_arc
    register_arc(sub)
    from .head.ct_cli import register_ct
    register_ct(sub)
    a=p.parse_args()
    if a.command not in ("analyze", "synthetic"):
        a.func(a)
        return
    if not np.isfinite(a.max_depth+a.depth_step+a.density) or min(a.max_depth,a.depth_step,a.density)<=0: p.error('Depth and density settings must be positive')
    if a.command=='synthetic' and a.weights is not None and a.energies is None: p.error('--weights requires --energies')
    a.func(a)

if __name__=='__main__': main()
