"""Generate minimal homogeneous-water DOSXYZnrc benchmark inputs (PIRS-794)."""
from pathlib import Path
import json
import numpy as np


def generate(out, source='parallel', histories=1_000_000, energy=2., field=10., ssd=100., lateral=.5, dz=.25, width=30.5, depth=30., seed1=97, seed2=33, spectrum_csv=None, spectrum_region="central", illustrative_spectrum=False, split=1, howfarless=False):
    if source not in ('parallel','point') or not np.isfinite([energy,field,ssd,lateral,dz,width,depth]).all() or min(energy,field,ssd,lateral,dz,width,depth)<=0 or field>width or not 0<histories<=2_000_000_000:
        raise ValueError('Invalid benchmark parameters')
    if energy<=.01 or energy>20: raise ValueError('Energy must be >0.01 and <=20 MeV; verify PEGS upper limit')
    if not (1<=seed1<=31328 and 1<=seed2<=30081): raise ValueError('Seeds outside RANMAR bounds')
    nx,nz=round(width/lateral),round(depth/dz)
    if min(nx,nz)<1 or not np.isclose(nx*lateral,width) or not np.isclose(nz*dz,depth): raise ValueError('Width and depth must be integer multiples of voxel sizes')
    if split<1 or split>100: raise ValueError("Photon splitting must be 1–100")
    if spectrum_csv and illustrative_spectrum: raise ValueError("Choose only one spectrum")
    poly=bool(spectrum_csv or illustrative_spectrum)
    h=field/2
    src=f'0, 0, {-h:g}, {h:g}, {-h:g}, {h:g}, 90, 90, 0' if source=='parallel' else f'0, 3, {-h:g}, {h:g}, {-h:g}, {h:g}, {ssd:g}'
    # Three empty records terminate medium overrides, cutoff overrides, and printed regions.
    lines=[f'Water benchmark: {energy:g} MeV photons, {source} source', '1','H2O700ICRU','0.700, 0.010, 0, 0','-1, -1, -1, 1',f'{-width/2:g}',f'{lateral:g}, {nx}',f'{-width/2:g}',f'{lateral:g}, {nx}','0',f'{dz:g}, {nz}','','','',src,'0, 0, 0, 0, 0, 0, 0, 0',f'{energy:g}',f'{histories}, 0, 0, {seed1}, {seed2}, 100, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0','',':start mc transport parameter:','Global ECUT= 0.700','Global PCUT= 0.010','Boundary crossing algorithm= EXACT','Electron-step algorithm= PRESTA-II',':stop mc transport parameter:','']
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    name=f'water_{source}_{energy:g}MeV'.replace('.','p')
    if poly:
        from .spectrum import histogram, illustrative, write_spectrum
        edges, probabilities = histogram(spectrum_csv,spectrum_region) if spectrum_csv else illustrative()
        name=f'water_{source}_poly'
        sp=write_spectrum(out/(name+'.spectrum'),edges,probabilities).resolve()
        if len(str(sp))>256: raise ValueError('Spectrum path exceeds DOSXYZnrc A256 limit')
        lines[0]=f'Water benchmark: polyenergetic photons, {source} source'
        lines[15]='1, 0, 0, 0, 0, 0, 0, 0'
        lines[16]=str(sp)
    run=lines[17].split(', '); run[14]=str(split); run[15]=str(int(howfarless)); lines[17]=', '.join(run)
    path=out/(name+'.egsinp'); path.write_text('\n'.join(lines))
    meta=dict(source=source,energy_MeV=energy,histories=histories,field_cm=field,ssd_cm=ssd if source=='point' else None,shape_xyz=[nx,nx,nz],voxel_cm=[lateral,lateral,dz],width_cm=width,depth_cm=depth,medium='H2O700ICRU',pegs='700icru',ecut_total_MeV=.7,pcut_MeV=.01,seed1=seed1,seed2=seed2,description='Synthetic photon source; not TrueBeam or clinically commissioned. Input not runtime-verified against EGSnrc.')
    meta.update(photon_split=split,howfarless=howfarless)
    if poly:
        meta.update(energy_MeV=None,spectrum_file=sp.name,spectrum_region=spectrum_region if spectrum_csv else 'illustrative',spectrum_edges_MeV=edges.tolist(),spectrum_probabilities=probabilities.tolist(),spectrum_input=str(spectrum_csv) if spectrum_csv else None)
    path.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
    return path


def make_demo(path):
    """Fabricated array solely to exercise file reader/plotting; NOT MC data."""
    x=y=np.linspace(-10,10,41); z=np.linspace(0,30,121)
    xc=(x[:-1]+x[1:])/2; zc=(z[:-1]+z[1:])/2
    X,Y=np.meshgrid(xc,xc)
    aperture=1/(1+np.exp((np.abs(X)-5)/.25))/(1+np.exp((np.abs(Y)-5)/.25))
    d=(1-np.exp(-zc/.45))*np.exp(-zc*.045)
    dose=1e-13*d[:,None,None]*aperture[None,:,:]
    uncertainty=np.broadcast_to(np.where(aperture>.5,.02,.2),dose.shape)
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w') as f:
        f.write(f'{len(x)-1} {len(y)-1} {len(z)-1}\n')
        for a in (x,y,z,dose,uncertainty):
            np.savetxt(f,a.ravel().reshape(1,-1),fmt='%.8g')
    return path
