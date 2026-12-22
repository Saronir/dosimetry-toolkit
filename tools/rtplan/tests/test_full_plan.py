from reconstruct_rtplan import save_research_dicom
import json
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest
import numpy as np
import pydicom
from pydicom.sequence import Sequence

from test_reconstruction import make_fixture
from test_rtplan import item
from parse_rtplan import read_beam
from compare_plan_log import compare
from compare_joint_mappings import combine
from coordinate_transform import read_profile
from reconstruct_full_plan import prepare_full, compose_full, read_manifest, beam_order, main
from validate_full_rtplan import validate_full

ROOT=Path(__file__).resolve().parents[1]
PROFILE=ROOT/"profiles/scale3_v5_hd120_joint_experimental.json"


def multi_fixture(tmp, counts=None, cp_counts=None, modulated=False):
    """Generate four synthetic beams with distinct couch/collimator and per-beam MU."""
    tmp=Path(tmp)
    source,a,pm,log,lm=make_fixture()
    prototype=source.BeamSequence[0]
    source.BeamSequence=Sequence([])
    source.FractionGroupSequence=Sequence([])
    angles=(0,45,315,270)
    cols=(17,45,90,135)
    mus=(2624.618,1318.006,1329.401,1388.165)
    counts=counts or [6]*4
    cp_counts=cp_counts or [4]*4
    setup=item(PatientSetupNumber=1,PatientPosition="HFS")
    setup2=item(PatientSetupNumber=2,PatientPosition="HFS")
    source.PatientSetupSequence=Sequence([setup,setup2])
    refs=[]
    paths={}
    for i,(angle,col,total,n,ncp) in enumerate(zip(angles,cols,mus,counts,cp_counts),1):
        b=deepcopy(prototype)
        b.BeamNumber=i
        b.ReferencedPatientSetupNumber=1 if i<3 else 2
        b.FinalCumulativeMetersetWeight="1"
        cp_u=np.linspace(0,1,ncp)
        bounds=np.asarray(b.BeamLimitingDeviceSequence[2].LeafPositionBoundaries,float)
        x=(bounds[:-1]+bounds[1:])/2
        def pos(k,v):
            return item(RTBeamLimitingDeviceType=k,LeafJawPositions=[format(float(z),".9g") for z in v])
        cps=[]
        for cp,w in enumerate(cp_u):
            mlc=np.r_[-30+3*np.sin(8*w+x/50),30+4*np.cos(9*w+x/40)]
            if modulated:
                # An asymmetric travelling opening on physical, nonuniform HD120 rows.
                centre = 8*np.sin(6*w + i) + 3*np.sin(x/7 + w*4)
                radius = 27 + 4*np.cos(w*5 + i) + 3*np.sin(x/9 + w*2)
                half = np.sqrt(np.maximum(0., radius**2 - (x-4*np.cos(w*4))**2))
                mlc = np.r_[centre-half, centre+half]
            cps.append(item(ControlPointIndex=cp,CumulativeMetersetWeight=format(w,".12g"),
                GantryAngle=format((350+176*w)%360,".12g"),GantryRotationDirection="CW" if cp<ncp-1 else "NONE",
                BeamLimitingDeviceAngle=col,BeamLimitingDeviceRotationDirection="NONE",
                PatientSupportAngle=angle,PatientSupportRotationDirection="NONE",NominalBeamEnergy=6.,
                DoseRateSet=1400.,IsocenterPosition=[10.,20.,30.],TableTopVerticalPosition=12.,
                TableTopPitchAngle=0.125, TableTopRollAngle=-0.125, GantryPitchAngle=0.25,
                TableTopPitchRotationDirection="NONE", TableTopRollRotationDirection="NONE", GantryPitchRotationDirection="NONE",
                BeamLimitingDevicePositionSequence=Sequence([pos("ASYMX",[-40-i,50]),pos("ASYMY",[-30,35+i]),pos("MLCX",mlc)])))
        b.ControlPointSequence=Sequence(cps)
        b.NumberOfControlPoints=ncp
        source.BeamSequence.append(b)
        refs.append(item(ReferencedBeamNumber=i,BeamMeterset=total,BeamDose=2.))
        bd=tmp/f"log_{i}"
        bd.mkdir(parents=True)
        paths[i]=bd/"trajectory.npz"
    source.FractionGroupSequence=Sequence([item(FractionGroupNumber=1,NumberOfFractionsPlanned=10,
        NumberOfBeams=4,NumberOfBrachyApplicationSetups=0,ReferencedBeamSequence=Sequence(refs))])
    for i,(angle,col,total,n) in enumerate(zip(angles,cols,mus,counts),1):
        plan,pm=read_beam(source,i,1)
        if n==6:
            # Explicit unique target CPs plus an off-target repeated MU interval.
            u=np.array([0.,.1,.1,1/3,2/3,1.])
        else:
            u=np.linspace(0,1,n);u[100]=u[99]
        p=plan["normalized_meterset"]
        def intp(v):
            v=np.asarray(v)
            if v.ndim==1:return np.interp(u,p,v)
            return np.array([np.interp(u,p,y) for y in v.T]).T
        mlc=intp(plan["device_MLCX_positions_mm"])
        g=np.interp(u,p,np.rad2deg(np.unwrap(np.deg2rad(plan["gantry_deg"]))))%360
        l={"snapshot":np.arange(n),"time_s":np.arange(n)*.02,"leaf_ids":np.arange(1,121)}
        for k in ("expected","actual"):
            delta=np.zeros(n) if k=="expected" else .02*np.sin(np.arange(n)*.1)
            l["mu_"+k]=u*(total-(.006 if k=="expected" else .012))
            l["gantry_deg_"+k]=(180-g-delta/5)%360
            l["collimator_deg_"+k]=np.full(n,(180-col)%360)
            l["couch_rotation_deg_"+k]=np.full(n,(180-angle)%360)
            l["mlc_"+k+"_mm"]=np.column_stack((mlc[:,60:]+delta[:,None],-mlc[:,:60]-delta[:,None]))
            for axis in ("x","y"):
                j=intp(plan["device_ASYM"+axis.upper()+"_positions_mm"])
                l[f"jaw_{axis}1_mm_{k}"]=-j[:,0];l[f"jaw_{axis}2_mm_{k}"]=j[:,1]
            for axis in ("couch_vertical_mm","couch_longitudinal_mm","couch_lateral_mm"):
                l[axis+"_"+k]=np.zeros(n)
            l["beam_hold_"+k]=np.zeros(n)
            l["control_point_"+k]=(len(p)-1)*u
        meta=dict(schema="dosimetry.trajectory.v1",truncated=False,log_version=5.0,axis_scale_code=3,
            mlc_model_code=3,snapshot_count=n,mlc_leaf_count=120)
        np.savez_compressed(paths[i],**l)
        paths[i].with_name("summary.json").write_text(json.dumps(meta))
    plan_path=tmp/"source.dcm"
    save_research_dicom(source, plan_path)
    manifest=tmp/"manifest.json"
    manifest.write_text(json.dumps({"schema":"dosimetry.full_plan_manifest.v1","fraction_group_number":1,
                                     "beams":[{"beam_number":n,"trajectory":str(path)} for n,path in paths.items()]}))
    return source,paths,plan_path,manifest


class TestFullPlan(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.source,self.paths,self.planfile,self.manifest=multi_fixture(self.root)
        self.profile=read_profile(PROFILE)

    def prep(self):
        return prepare_full(self.source,1,self.paths,self.profile)

    def test_joint_all_six_distinct(self):
        *_,joint=self.prep()
        self.assertEqual(joint["beam_numbers"],[1,2,3,4])
        for axis, v in joint["best_candidates"].items():
            self.assertTrue(v["distinct_winner"],axis)
            self.assertEqual(v["best"]["mapping"],self.profile["mappings"][axis])

    def test_joint_duplicate_rejected(self):
        *_,diagnostics,joint=self.prep()
        with self.assertRaisesRegex(ValueError,"Duplicate"):
            combine([diagnostics[0],diagnostics[0]])

    def test_joint_incomplete_candidates_rejected(self):
        *_,diagnostics,joint=self.prep()
        broken=deepcopy(diagnostics)
        broken[1]["candidate_rankings"]["X"].pop()
        with self.assertRaisesRegex(ValueError,"incomplete"):
            combine(broken)

    def test_manifest_duplicate_path_rejected(self):
        x=json.loads(self.manifest.read_text())
        x["beams"][1]["trajectory"]=x["beams"][0]["trajectory"]
        self.manifest.write_text(json.dumps(x))
        with self.assertRaisesRegex(ValueError,"Same trajectory"):
            read_manifest(self.manifest,self.root)

    def test_manifest_missing_beam_rejected(self):
        p=dict(self.paths);p.pop(2)
        with self.assertRaisesRegex(ValueError,"cover"):
            beam_order(self.source,1,p)

    def test_wrong_assignment_rejected(self):
        self.paths[1],self.paths[2]=self.paths[2],self.paths[1]
        with self.assertRaisesRegex(ValueError,"Beam 1.*total MU"):
            self.prep()

    def test_new_full_dicom(self):
        order,plans,pms,mapped,*_=self.prep()
        d=compose_full(self.source,1,order,plans,pms,mapped,"actual")
        e=compose_full(self.source,1,order,plans,pms,mapped,"expected")
        self.assertNotEqual(d.SOPInstanceUID,e.SOPInstanceUID)
        self.assertNotEqual(d.SeriesInstanceUID,e.SeriesInstanceUID)
        self.assertEqual(len(d.PatientSetupSequence),2)
        self.assertEqual(len(d.BeamSequence),4)
        self.assertEqual(len(self.source.FractionGroupSequence[0].ReferencedBeamSequence),4)
        self.assertEqual(self.source.FractionGroupSequence[0].NumberOfFractionsPlanned,10)
        self.assertEqual(d.FractionGroupSequence[0].NumberOfFractionsPlanned,1)
        for b,couch in zip(d.BeamSequence,(0.,45.,315.,270.)):
            self.assertAlmostEqual(float(b.ControlPointSequence[0].PatientSupportAngle),couch)
        f=self.root/"full.dcm";save_research_dicom(d, f)
        r=validate_full(pydicom.dcmread(f),mapped,"actual",1,self.source)
        self.assertTrue(r["numeric_roundtrip_passed"])
        self.assertEqual(r["total_control_points"],24)
        loaded=pydicom.dcmread(f)
        cp=loaded.BeamSequence[0].ControlPointSequence[0]
        self.assertEqual(cp["TableTopPitchAngle"].VR,"FL")
        self.assertEqual(cp.TableTopPitchAngle,0.125)
        self.assertEqual(cp.TableTopRollAngle,-0.125)
        self.assertEqual(cp.GantryPitchAngle,0.25)
        self.assertAlmostEqual(r["total_mu"],6660.19-.048,places=7)

    def test_full_validator_wrong_ref(self):
        order,plans,pms,mapped,*_=self.prep()
        d=compose_full(self.source,1,order,plans,pms,mapped,"actual")
        d.FractionGroupSequence[0].ReferencedBeamSequence.pop()
        with self.assertRaisesRegex(ValueError,"beam sets differ"):
            validate_full(d,mapped,"actual",1,self.source)

    def test_full_validator_couch_error(self):
        order,plans,pms,mapped,*_=self.prep()
        d=compose_full(self.source,1,order,plans,pms,mapped,"actual")
        d.BeamSequence[2].ControlPointSequence[0].PatientSupportAngle=180
        with self.assertRaisesRegex(ValueError,"couch_rotation_deg"):
            validate_full(d,mapped,"actual",1,self.source)

    def test_cli_preview_export(self):
        args=["--plan",str(self.planfile),"--manifest",str(self.manifest),"--mapping",str(PROFILE),
              "--accept-experimental-mapping"]
        preview=self.root/"preview"
        self.assertEqual(main(args+["--out",str(preview)]),0)
        r=json.loads((preview/"full_reconstruction_summary.json").read_text())
        self.assertFalse(r["dicom_written"])
        self.assertEqual(r["beam_count"],4)
        with self.assertRaises(SystemExit):
            main(args+["--out",str(self.root/"blocked"),"--write-dicom"])
        out=self.root/"export"
        self.assertEqual(main(args+["--out",str(out),"--write-dicom","--confirm-phantom"]),0)
        r=json.loads((out/"full_reconstruction_summary.json").read_text())
        self.assertTrue(r["dicom_written"])
        self.assertEqual(set(r["roundtrip"]),{"actual","expected"})
        self.assertEqual(r["roundtrip"]["actual"]["beam_count"],4)


if __name__=="__main__":
    unittest.main()
