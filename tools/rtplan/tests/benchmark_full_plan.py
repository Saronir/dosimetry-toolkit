"""Synthetic size-matched four-beam noncoplanar round trip; no real clinical inputs."""
from reconstruct_rtplan import save_research_dicom
import argparse
import gc
import json
from pathlib import Path
import tempfile
import time
import pydicom

from test_full_plan import multi_fixture, PROFILE
from reconstruct_full_plan import prepare_full, compose_full
from coordinate_transform import read_profile
from validate_full_rtplan import validate_full

def run():
    counts=[5651,2850,2874,2998]
    cps=[178,98,98,98]
    start=time.perf_counter()
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        source,paths,_,_=multi_fixture(root,counts,cps)
        order,plans,metadata,mapped,reports,diagnostics,joint=prepare_full(source,1,paths,read_profile(PROFILE))
        result={"synthetic":True,"beam_count":4,"source_cp_counts":cps,"snapshot_counts":counts,
                "total_snapshots":sum(counts),"joint_distinct_winners":all(x["distinct_winner"] for x in joint["best_candidates"].values()),"roundtrip":{}}
        for k in ("expected","actual"):
            print(f"Generating synthetic {k} ({sum(counts)} CPs)...",flush=True)
            d=compose_full(source,1,order,plans,metadata,mapped,k)
            dest=root/(k+".dcm")
            save_research_dicom(d, dest)
            del d
            gc.collect()
            result["roundtrip"][k]=validate_full(pydicom.dcmread(dest),mapped,k,1,source)
            result["roundtrip"][k]["file_bytes"]=dest.stat().st_size
            gc.collect()
            print(f"{k}: roundtrip passed; {dest.stat().st_size:,} bytes",flush=True)
        result["runtime_seconds"]=time.perf_counter()-start
        return result

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--report",type=Path)
    a=p.parse_args()
    t=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if a.report:a.report.write_text(t)
    print(t)
