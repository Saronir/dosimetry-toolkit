#!/usr/bin/env python3
"""Compare two aligned fractional-aperture grids from the SAME trajectory."""
import argparse
import json
from pathlib import Path
import numpy as np


def compare(coarse, fine):
    cx,cy=coarse["x_edges_mm"],coarse["y_edges_mm"]
    fx,fy=fine["x_edges_mm"],fine["y_edges_mm"]
    nx,ny=len(cx)-1,len(cy)-1
    rx,ry=(len(fx)-1)//nx,(len(fy)-1)//ny
    if rx<1 or ry<1 or len(fx)-1!=rx*nx or len(fy)-1!=ry*ny:
        raise ValueError("Fine grid must be an integer subdivision of the coarse grid")
    if not (np.allclose(cx,fx[::rx],atol=1e-10,rtol=0) and np.allclose(cy,fy[::ry],atol=1e-10,rtol=0)):
        raise ValueError("Grid boundaries do not align")
    if not np.array_equal(coarse["leaf_pair_edges_mm"],fine["leaf_pair_edges_mm"]):
        raise ValueError("MLC geometries differ")
    result={"subdivision_x":rx,"subdivision_y":ry,"comparison":"fine area-weighted onto coarse grid"}
    # Generated grids are uniform in each direction; equal-area cell average is exact.
    for ed in (cx,cy,fx,fy):
        if not np.allclose(np.diff(ed),np.diff(ed)[0]):
            raise ValueError("Only uniform grids supported")
    for kind in ("actual","expected","difference"):
        c=coarse[kind]; f=fine[kind]
        if c.shape!=(ny,nx) or f.shape!=(ny*ry,nx*rx) or not (np.isfinite(c).all() and np.isfinite(f).all()):
            raise ValueError("Invalid grid arrays")
        reduced=f.reshape(ny,ry,nx,rx).mean(axis=(1,3))
        d=reduced-c
        result[kind]={"max_abs_pixel_change_mu":float(np.max(np.abs(d))),
                      "rms_pixel_change_mu":float(np.sqrt(np.mean(d*d))),
                      "signed_area_integral_change_mu_mm2":float(np.diff(cy) @ d @ np.diff(cx))}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--coarse",type=Path,required=True)
    p.add_argument("--fine",type=Path,required=True)
    a=p.parse_args()
    try:
        with np.load(a.coarse,allow_pickle=False) as c,np.load(a.fine,allow_pickle=False) as f:
            print(json.dumps(compare(c,f),indent=2,allow_nan=False))
    except (ValueError,KeyError,OSError) as exc:
        p.exit(1,f"Comparison failed: {exc}\n")

if __name__=="__main__":
    main()
