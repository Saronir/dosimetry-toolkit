"""Read dense ASCII EGSnrc .3ddose files. Arrays are indexed [z,y,x]."""
from dataclasses import dataclass
from pathlib import Path
import numpy as np

@dataclass
class DoseGrid:
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    dose: np.ndarray
    rel_unc: np.ndarray

    @property
    def centers(self):
        return tuple((a[:-1]+a[1:])/2 for a in (self.x,self.y,self.z))

    def voxel(self, axis, coord):
        edges = getattr(self, axis)
        if not np.isfinite(coord) or not edges[0] <= coord <= edges[-1]:
            raise ValueError(f'{axis} coordinate outside grid: {coord}')
        return min(np.searchsorted(edges, coord, side='right')-1, len(edges)-2)

    def depth_curve(self, x=0., y=0.):
        i,j=self.voxel('x',x),self.voxel('y',y)
        return self.centers[2]-self.z[0],self.dose[:,j,i],self.rel_unc[:,j,i]

    def profile(self, depth, axis='x', transverse=0.):
        k=self.voxel('z',self.z[0]+depth)
        if axis=='x':
            j=self.voxel('y',transverse)
            return self.centers[0],self.dose[k,j,:],self.rel_unc[k,j,:]
        if axis=='y':
            i=self.voxel('x',transverse)
            return self.centers[1],self.dose[k,:,i],self.rel_unc[k,:,i]
        raise ValueError('axis must be x or y')


def read_3ddose(path):
    """Strict token counts, finite values, monotonic edges; x changes fastest."""
    with Path(path).open() as f:
        tokens=(t for line in f for t in line.split())
        try:
            nx,ny,nz=(int(next(tokens)) for _ in range(3))
        except (StopIteration,ValueError,RuntimeError) as exc:
            raise ValueError('Invalid .3ddose dimensions') from exc
        if min(nx,ny,nz)<1: raise ValueError('Invalid .3ddose dimensions')
        def take(n):
            try:
                a=np.fromiter((float(next(tokens).replace('D','E').replace('d','e')) for _ in range(n)),float,count=n)
            except (StopIteration,ValueError,RuntimeError) as exc:
                raise ValueError('Truncated or malformed .3ddose') from exc
            if not np.isfinite(a).all(): raise ValueError('Non-finite .3ddose value')
            return a
        x,y,z=(take(n+1) for n in (nx,ny,nz))
        if any(np.any(np.diff(a)<=0) for a in (x,y,z)): raise ValueError('Voxel edges must strictly increase')
        n=nx*ny*nz
        dose=take(n).reshape(nz,ny,nx)
        unc=take(n).reshape(nz,ny,nx)
        if next(tokens,None) is not None: raise ValueError('Unexpected trailing .3ddose data')
        if np.any(dose<0) or np.any(unc<0): raise ValueError('Negative dose or uncertainty')
    return DoseGrid(x,y,z,dose,unc)
