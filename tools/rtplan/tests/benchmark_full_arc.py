"""Synthetic size-matched 178-CP -> 5651-snapshot round trip. No clinical data."""
from reconstruct_rtplan import save_research_dicom
import argparse
import json
from pathlib import Path
import tempfile
import time
import numpy as np
import pydicom
from pydicom.sequence import Sequence

from test_reconstruction import make_fixture, PROFILE
from test_rtplan import item
from parse_rtplan import read_beam
from coordinate_transform import read_profile, prepare
from reconstruct_rtplan import create_plan
from validate_rtplan import validate

def run():
    source,_,_,_,_=make_fixture()
    b=source.BeamSequence[0]
    u=np.linspace(0,1,178)
    bounds=np.array(b.BeamLimitingDeviceSequence[2].LeafPositionBoundaries,float)
    x=(bounds[:-1]+bounds[1:])/2
    def positions(kind,v):
        return item(RTBeamLimitingDeviceType=kind,LeafJawPositions=[format(float(q),".9g") for q in v])
    cps=[]
    for i,w in enumerate(u):
        mlc=np.r_[-30+3*np.sin(8*w+x/50),30+4*np.cos(9*w+x/40)]
        cp=item(ControlPointIndex=i,CumulativeMetersetWeight=format(w,".12g"),GantryAngle=format((350+358*w)%360,".12g"),
            GantryRotationDirection="NONE" if i==177 else "CW",
            BeamLimitingDeviceAngle=45.,BeamLimitingDeviceRotationDirection="NONE",
            PatientSupportAngle=0.,PatientSupportRotationDirection="NONE",IsocenterPosition=[10.,20.,30.],
            NominalBeamEnergy=6.,DoseRateSet=1400.,TableTopVerticalPosition=12.,
            BeamLimitingDevicePositionSequence=Sequence([positions("ASYMX",[-45,60]),positions("ASYMY",[-50,55]),positions("MLCX",mlc)]))
        cps.append(cp)
    b.ControlPointSequence=Sequence(cps)
    b.NumberOfControlPoints=len(cps)
    b.FinalCumulativeMetersetWeight=1
    source.FractionGroupSequence[0].ReferencedBeamSequence[0].BeamMeterset=2624.618
    plan,pm=read_beam(source,7,2)
    n=5651
    t=np.linspace(0,1,n)
    t[200]=t[199] # non-CP plateau
    p=plan["normalized_meterset"]
    def intp(v):
        v=np.asarray(v)
        if v.ndim==1:return np.interp(t,p,v)
        return np.array([np.interp(t,p,arr) for arr in v.T]).T
    mlc=intp(plan["device_MLCX_positions_mm"])
    gantry=np.interp(t,p,np.rad2deg(np.unwrap(np.deg2rad(plan["gantry_deg"]))))%360
    log={"snapshot":np.arange(n),"time_s":np.arange(n)*.02,"leaf_ids":np.arange(1,121)}
    for k,total in (("actual",2624.592041015625),("expected",2624.610107421875)):
        delta=0.02*np.sin(np.arange(n)*0.1) if k=="actual" else np.zeros(n)
        log["mu_"+k]=t*total
        log["gantry_deg_"+k]=(180-gantry-delta/5)%360
        log["collimator_deg_"+k]=np.full(n,135.)
        log["couch_rotation_deg_"+k]=np.full(n,180.)
        log["mlc_"+k+"_mm"]=np.column_stack((mlc[:,60:]+delta[:,None],-mlc[:,:60]-delta[:,None]))
        for axis in ("x","y"):
            j=intp(plan["device_ASYM"+axis.upper()+"_positions_mm"])
            log[f"jaw_{axis}1_mm_{k}"]=-j[:,0]
            log[f"jaw_{axis}2_mm_{k}"]=j[:,1]
        for axis in ("couch_vertical_mm","couch_longitudinal_mm","couch_lateral_mm"):
            log[axis+"_"+k]=np.zeros(n)
        log["beam_hold_"+k]=np.zeros(n)
        log["control_point_"+k]=177*t
    lm=dict(schema="dosimetry.trajectory.v1",truncated=False,log_version=5.0,axis_scale_code=3,
              mlc_model_code=3,snapshot_count=n,mlc_leaf_count=120)
    start=time.perf_counter()
    mapped,r=prepare(plan,pm,log,lm,read_profile(PROFILE))
    with tempfile.TemporaryDirectory() as tmp:
        report={"synthetic":True,"source_control_points":178,"snapshot_count":n,"expected_match":r["expected_match"],"roundtrip":{}}
        for k in ("actual","expected"):
            f=Path(tmp)/f"{k}.dcm"
            obj=create_plan(source,7,2,plan,pm,mapped,k)
            save_research_dicom(obj, f)
            report["roundtrip"][k]=validate(pydicom.dcmread(f),mapped,k,7,2,source)
            report["roundtrip"][k]["file_bytes"]=f.stat().st_size
        report["runtime_seconds"]=time.perf_counter()-start
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--report",type=Path)
    a=p.parse_args()
    s=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if a.report:a.report.write_text(s)
    print(s)
