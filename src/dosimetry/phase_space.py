"""Reader for the specific little-endian 25-byte IAEA layout, not general IAEA."""
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np
from .materials import ENERGY

DTYPE = np.dtype([('type','i1'), ('E','<f4'), ('x','<f4'), ('y','<f4'),
                  ('z','<f4'), ('u','<f4'), ('v','<f4')])

@dataclass
class Diagnostics:
    records: int = 0
    new_history_flags: int = 0
    forward_photons: int = 0
    invalid_forward: int = 0
    records_beyond_plane: int = 0
    outside_energy_table: int = 0
    type_counts: dict = field(default_factory=dict)

@dataclass
class Rays:
    E: np.ndarray
    x: np.ndarray
    y: np.ndarray
    tx: np.ndarray
    ty: np.ndarray
    w: np.ndarray

    def select(self, mask):
        return Rays(*(v[mask] for v in (self.E,self.x,self.y,self.tx,self.ty,self.w)))

    def at_depth(self, d):
        return self.x+d*self.tx, self.y+d*self.ty


def read_projected(path, z_plane, diagnostics, chunk=1_000_000):
    """Yield forward photons projected in vacuum; weight=1 by assumption.
    All energies must be within the NIST range for downstream analysis.
    """
    size = Path(path).stat().st_size
    if not size or size % DTYPE.itemsize:
        raise ValueError('File is not a nonempty multiple of 25 bytes')
    if chunk <= 0 or not np.isfinite(z_plane):
        raise ValueError('Invalid chunk or plane')
    records = np.memmap(path, dtype=DTYPE, mode='r')
    for start in range(0,len(records),chunk):
        r = records[start:start+chunk]
        diagnostics.records += len(r)
        diagnostics.new_history_flags += int(np.count_nonzero(r['E'] < 0))
        kinds, counts = np.unique(np.abs(r['type'].astype(np.int16)), return_counts=True)
        for k,n in zip(kinds,counts):
            diagnostics.type_counts[int(k)] = diagnostics.type_counts.get(int(k),0)+int(n)
        r = r[r['type']==1]
        diagnostics.forward_photons += len(r)
        E,x,y,z,u,v = (r[k].astype(float) for k in ('E','x','y','z','u','v'))
        E = np.abs(E)
        w2 = 1-u*u-v*v
        good = np.isfinite(E+x+y+z+w2) & (E>0) & (w2>0)
        diagnostics.invalid_forward += int(np.count_nonzero(~good))
        E,x,y,z,u,v,w2 = (q[good] for q in (E,x,y,z,u,v,w2))
        downstream = z<=z_plane
        diagnostics.records_beyond_plane += int(np.count_nonzero(~downstream))
        E,x,y,z,u,v,w2 = (q[downstream] for q in (E,x,y,z,u,v,w2))
        in_range = (E>=ENERGY[0]) & (E<=ENERGY[-1])
        diagnostics.outside_energy_table += int(np.count_nonzero(~in_range))
        # Do not discard out-of-table photons silently; fail rather than return partial kerma.
        if not np.all(in_range):
            raise ValueError('Forward photon outside NIST range; inspect file/energy before continuing')
        w=np.sqrt(w2); tx=u/w; ty=v/w
        yield Rays(E,x+(z_plane-z)*tx,y+(z_plane-z)*ty,tx,ty,w)
