"""Primary-photon transport in homogeneous water, no scatter or electron transport."""
import numpy as np
from .materials import mu, mu_en, MEV_PER_G_TO_GY

class DepthKerma:
    def __init__(self, depths, half_width, density=1., field=None):
        self.depths=np.asarray(depths,dtype=float)
        if self.depths.ndim!=1 or not self.depths.size or np.any(~np.isfinite(self.depths) | (self.depths<0)):
            raise ValueError('Invalid depths')
        if half_width<=0 or density<=0 or (field is not None and field<=0):
            raise ValueError('Invalid depth scoring geometry')
        self.half=half_width; self.density=density; self.field=field
        self.phi=np.zeros(len(depths)); self.psi=np.zeros(len(depths)); self.kerma=np.zeros(len(depths))
        self.count=np.zeros(len(depths),dtype=np.int64)

    def add(self,r):
        # Optional ideal square aperture at water surface, NOT physical jaws.
        if self.field is not None:
            r=r.select((np.abs(r.x)<self.field/2)&(np.abs(r.y)<self.field/2))
        # Conservative bounding-box prefilter: a straight ray cannot enter the square
        # unless its x and y ranges both overlap the square over the depth interval.
        x0,y0=r.at_depth(self.depths.min()); x1,y1=r.at_depth(self.depths.max())
        h=self.half
        candidate=(np.minimum(x0,x1)<h)&(np.maximum(x0,x1)>-h)&(np.minimum(y0,y1)<h)&(np.maximum(y0,y1)>-h)
        r=r.select(candidate)
        invw=1/r.w; atten=mu(r.E,self.density)*invw; k=r.E*mu_en(r.E)
        for i,d in enumerate(self.depths):
            x,y=r.at_depth(d)
            inside=(np.abs(x)<h)&(np.abs(y)<h)
            # Path length in water = d/w; oblique planar crossings carry scalar 1/w.
            f=np.exp(-atten[inside]*d)*invw[inside]
            self.count[i]+=np.count_nonzero(inside)
            self.phi[i]+=f.sum(); self.psi[i]+=np.dot(f,r.E[inside]); self.kerma[i]+=np.dot(f,k[inside])

    def result(self,histories=None):
        norm=(2*self.half)**2*(histories or 1)
        return result(self.depths,self.phi/norm,self.psi/norm,self.kerma/norm*MEV_PER_G_TO_GY,self.count)


def result(depths,phi,psi,kerma,counts=None):
    mean=np.divide(psi,phi,out=np.full_like(phi,np.nan),where=phi>0)
    relative=np.divide(kerma,kerma[0],out=np.full_like(kerma,np.nan),where=kerma[0]>0)
    d=dict(depth_cm=depths,scalar_fluence_cm2=phi,energy_fluence_MeV_cm2=psi,
           mean_energy_MeV=mean,kerma_Gy=kerma,relative_kerma=relative)
    if counts is not None: d['geometric_ray_count']=counts
    return d


def analytical(depths, energies, weights, density=1., ssd=None, entrance_fluence=1.):
    """Central-axis ideal pencil-direction spectrum, normalized entrance number fluence.
    ssd=None gives parallel geometry; positive SSD adds point-source inverse square.
    weights are photon number probabilities (renormalized).
    """
    d=np.asarray(depths,float); E=np.atleast_1d(np.asarray(energies,float)); p=np.atleast_1d(np.asarray(weights,float))
    if d.ndim!=1 or not d.size or np.any(~np.isfinite(d)|(d<0)) or E.ndim!=1 or E.shape!=p.shape or np.any(~np.isfinite(p)|(p<0)) or p.sum()<=0 or not np.isfinite(entrance_fluence) or entrance_fluence<=0:
        raise ValueError('Invalid spectrum/depth/fluence')
    if ssd is not None and (not np.isfinite(ssd) or ssd<=0): raise ValueError('SSD must be positive')
    f=(p/p.sum())[None,:]*entrance_fluence*np.exp(-d[:,None]*mu(E,density)[None,:])
    if ssd is not None: f*= (ssd/(ssd+d))[:,None]**2
    return result(d,f.sum(axis=1),f@E,f@(E*mu_en(E))*MEV_PER_G_TO_GY)
