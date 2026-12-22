from reconstruct_rtplan import save_research_dicom
import unittest
from pathlib import Path
import tempfile
import numpy as np
import pydicom
from pydicom.dataset import Dataset, FileDataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import RTPlanStorage, ExplicitVRLittleEndian, generate_uid
from parse_rtplan import read_beam,inventory,main
from compare_plan_log import align,compare,mlc_rank,angle_rank,interp

def item(**kwargs):
    d=Dataset()
    for k,v in kwargs.items():setattr(d,k,v)
    return d

def fixture():
    rng=np.random.default_rng(12)
    bounds=np.r_[0,np.cumsum([5]*14+[2.5]*32+[5]*14)]-110
    m0=np.r_[rng.uniform(-30,-10,60),rng.uniform(5,35,60)]
    m1=m0+np.r_[rng.uniform(-2,2,60),rng.uniform(-2,2,60)]
    m2=m1+np.r_[rng.uniform(-2,2,60),rng.uniform(-2,2,60)]
    def pos(kind,v):return item(RTBeamLimitingDeviceType=kind,LeafJawPositions=[float(round(x,6)) for x in v])
    def cp(i,w,**kwargs):
        return item(ControlPointIndex=i,CumulativeMetersetWeight=w,**kwargs)
    p0=cp(0,0.,GantryAngle=350.,GantryRotationDirection="CW",BeamLimitingDeviceAngle=17.,
          BeamLimitingDeviceRotationDirection="NONE",PatientSupportAngle=0.,
          PatientSupportRotationDirection="NONE",IsocenterPosition=[10.,20.,30.],
          NominalBeamEnergy=6.,DoseRateSet=600.,TableTopVerticalPosition=12.,
          BeamLimitingDevicePositionSequence=Sequence([pos("ASYMX",[-40,50]),pos("ASYMY",[-30,35]),pos("MLCX",m0)]))
    p1=cp(1,20.,GantryAngle=0.,BeamLimitingDevicePositionSequence=Sequence([pos("MLCX",m1)]))
    p2=cp(2,50.,GantryAngle=25.,BeamLimitingDevicePositionSequence=Sequence([pos("ASYMX",[-42,51]),pos("MLCX",m2)]))
    p3=cp(3,50.,GantryAngle=25.,GantryRotationDirection="NONE")
    beam=item(BeamNumber=7,BeamType="DYNAMIC",RadiationType="PHOTON",TreatmentDeliveryType="TREATMENT",
        PrimaryDosimeterUnit="MU",NumberOfControlPoints=4,FinalCumulativeMetersetWeight=50.,SourceAxisDistance=1000.,
        BeamLimitingDeviceSequence=Sequence([item(RTBeamLimitingDeviceType="ASYMX",NumberOfLeafJawPairs=1),
          item(RTBeamLimitingDeviceType="ASYMY",NumberOfLeafJawPairs=1),
          item(RTBeamLimitingDeviceType="MLCX",NumberOfLeafJawPairs=60,LeafPositionBoundaries=bounds.tolist())]),
        ControlPointSequence=Sequence([p0,p1,p2,p3]))
    fg=item(FractionGroupNumber=2,NumberOfFractionsPlanned=5,ReferencedBeamSequence=Sequence([item(ReferencedBeamNumber=7,BeamMeterset=200.)]))
    fg2=item(FractionGroupNumber=3,NumberOfFractionsPlanned=1,ReferencedBeamSequence=Sequence([item(ReferencedBeamNumber=7,BeamMeterset=100.)]))
    d=item(SOPClassUID=RTPlanStorage,Modality="RTPLAN",BeamSequence=Sequence([beam]),FractionGroupSequence=Sequence([fg,fg2]),PatientID="SYNTHETIC_NOT_EXPORTED")
    return d

class TestPlan(unittest.TestCase):
    def test_mu_fraction_group(self):
        a,s=read_beam(fixture(),7,2)
        np.testing.assert_allclose(a["cumulative_mu"],[0,80,200,200])
        np.testing.assert_allclose(a["interval_mu"],[80,120,0])
        self.assertEqual(s["zero_mu_intervals"],1)
        b,_=read_beam(fixture(),7,3)
        np.testing.assert_allclose(b["cumulative_mu"],[0,40,100,100])
    def test_inherited_geometry(self):
        a,s=read_beam(fixture(),7,2)
        np.testing.assert_equal(a["device_ASYMX_explicit"],[True,False,True,False])
        np.testing.assert_allclose(a["device_ASYMX_positions_mm"],[[-40,50],[-40,50],[-42,51],[-42,51]])
        np.testing.assert_allclose(a["device_MLCX_positions_mm"][2],a["device_MLCX_positions_mm"][3])
        np.testing.assert_allclose(a["collimator_deg"],17)
        np.testing.assert_equal(a["gantry_direction"],["CW","CW","CW","NONE"])
        np.testing.assert_equal(a["couch_pitch_deg"],np.full(4,np.nan))
        np.testing.assert_allclose(a["isocenter_patient_mm"],np.tile([10,20,30],(4,1)))
    def test_explicit_empty_unknown(self):
        d=fixture();d.BeamSequence[0].ControlPointSequence[1].TableTopVerticalPosition=""
        a,s=read_beam(d,7,2)
        self.assertEqual(a["couch_vertical_mm"][0],12)
        self.assertTrue(np.isnan(a["couch_vertical_mm"][1:]).all())
    def test_duplicate_index(self):
        d=fixture();d.BeamSequence[0].ControlPointSequence[1].ControlPointIndex=0
        with self.assertRaises(ValueError):read_beam(d,7,2)
    def test_invalid_meterset(self):
        d=fixture();d.BeamSequence[0].ControlPointSequence[3].CumulativeMetersetWeight=49
        with self.assertRaises(ValueError):read_beam(d,7,2)
    def test_missing_first_device(self):
        d=fixture();d.BeamSequence[0].ControlPointSequence[0].BeamLimitingDevicePositionSequence.pop()
        with self.assertRaises(ValueError):read_beam(d,7,2)
    def test_invalid_leaf_boundaries(self):
        d=fixture();d.BeamSequence[0].BeamLimitingDeviceSequence[2].LeafPositionBoundaries=[-110,110]
        with self.assertRaises(ValueError):read_beam(d,7,2)
    def test_enhanced_rejected(self):
        d=fixture();d.BeamSequence[0].EnhancedRTBeamLimitingDeviceDefinitionFlag="YES"
        with self.assertRaises(ValueError):read_beam(d,7,2)
    def test_missing_mu_unit(self):
        d=fixture();del d.BeamSequence[0].PrimaryDosimeterUnit
        with self.assertRaises(ValueError):read_beam(d,7,2)
    def test_inventory_numeric_and_no_id(self):
        self.assertNotIn("SYNTHETIC_NOT_EXPORTED",str(inventory(fixture())))
    def test_dicom_roundtrip_cli(self):
        d=fixture();d.SOPInstanceUID=generate_uid()
        fm=FileMetaDataset();fm.MediaStorageSOPClassUID=RTPlanStorage;fm.MediaStorageSOPInstanceUID=d.SOPInstanceUID
        fm.TransferSyntaxUID=ExplicitVRLittleEndian
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"fixture.dcm";out=Path(tmp)/"out"
            file=FileDataset(str(path),d,file_meta=fm,preamble=b"\0"*128)
            save_research_dicom(file, path)
            self.assertEqual(main(["--plan",str(path),"--fraction-group","2","--out",str(out),"--no-plots"]),0)
            with np.load(out/"beam_0007"/"plan.npz",allow_pickle=False) as a:
                np.testing.assert_allclose(a["cumulative_mu"],[0,80,200,200])
            self.assertNotIn("SYNTHETIC_NOT_EXPORTED",(out/"rtplan_summary.json").read_text())
    def test_alignment_plateaus(self):
        i,l,r,f,s=align([0,1,1,2,3],[0,.5,1,2,2,3])
        np.testing.assert_array_equal(i,[0,4]);self.assertEqual(s["repeated_plan_weight"],2)
        self.assertEqual(s["log_plateau_at_target"],1)
    def test_alignment_interpolation(self):
        i,l,r,f,s=align([0,5,10],[0,2,8,10])
        np.testing.assert_allclose(f,[0,.5,0])
        np.testing.assert_allclose(interp(np.array([350,355,5,10]),l,r,f,True),[350,0,10])
    def test_mlc_mapping(self):
        rng=np.random.default_rng(99);v=rng.normal(size=(4,120))
        target=np.column_stack((-v[:,60:][:,::-1],v[:,:60][:,::-1]))
        row=mlc_rank(v,target)[0]
        self.assertEqual(row["rms"],0)
        self.assertEqual(row["mapping"]["dicom_bank1_log_bank"],2)
        self.assertTrue(row["mapping"]["reverse_pairs_in_both_banks"])
    def test_comparison_end_to_end(self):
        d=fixture()
        b=d.BeamSequence[0]
        b.FinalCumulativeMetersetWeight=100
        b.ControlPointSequence[-1].CumulativeMetersetWeight=100
        plan,pm=read_beam(d,7,2)
        n=len(plan["cumulative_mu"])
        mlc=plan["device_MLCX_positions_mm"]
        log=dict(snapshot=np.arange(n),leaf_ids=np.arange(1,121),mu_expected=plan["cumulative_mu"].copy(),
                 mlc_expected_mm=np.column_stack((mlc[:,60:][:,::-1],-mlc[:,:60][:,::-1])))
        for axis in ("gantry_deg","collimator_deg","couch_rotation_deg"):
            log[axis+"_expected"]=(180-plan[axis])%360
        for axis in ("X","Y"):
            j=plan[f"device_ASYM{axis}_positions_mm"]
            log[f"jaw_{axis.lower()}1_mm_expected"]=-j[:,0]
            log[f"jaw_{axis.lower()}2_mm_expected"]=j[:,1]
        lm=dict(schema="dosimetry.trajectory.v1",truncated=False,log_version=5.0,axis_scale_code=3,mlc_model_code=3)
        report,alignments=compare(plan,log,pm,lm)
        self.assertEqual(report["matched_control_points"],n)
        self.assertFalse(report["coordinate_mapping_verified"])
        self.assertEqual(report["best_candidates"]["MLCX"]["best"]["rms"],0)
        self.assertEqual(report["geometry_width_check"]["max_abs_width_difference_from_nominal_log_model_mm"],0)
        self.assertEqual(report["best_candidates"]["gantry_deg"]["best"]["rms"],0)

    def test_angle_mapping(self):
        v=np.array([20,80,150])
        self.assertEqual(angle_rank(v,(-v+180)%360,"gantry")[0]["rms"],0)

if __name__=="__main__":unittest.main()
