from reconstruct_rtplan import save_research_dicom
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
import pydicom
from pydicom.dataset import FileDataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import ExplicitVRLittleEndian, RTPlanStorage, generate_uid

from test_rtplan import fixture, item
from parse_rtplan import read_beam
from coordinate_transform import read_profile, prepare, mlc_map, jaw_map
from reconstruct_rtplan import create_plan, main, rotation_directions
from validate_rtplan import validate

PROFILE = Path(__file__).resolve().parents[1] / "profiles/scale3_v5_hd120_experimental.json"

def make_fixture():
    d = fixture()
    b = d.BeamSequence[0]
    b.TreatmentMachineName = "SYNTHETIC_LINAC"
    b.FinalCumulativeMetersetWeight = 100
    b.ControlPointSequence[-1].CumulativeMetersetWeight = 100
    b.ControlPointSequence[-1].GantryAngle = 40.
    d.SOPInstanceUID = generate_uid()
    d.SeriesInstanceUID = generate_uid()
    d.StudyInstanceUID = generate_uid()
    d.FrameOfReferenceUID = generate_uid()
    d.RTPlanGeometry = "PATIENT"
    d.ReferencedStructureSetSequence = Sequence([item(ReferencedSOPClassUID="1.2.840.10008.5.1.4.1.1.481.3",
        ReferencedSOPInstanceUID=generate_uid())])
    d.ApprovalStatus = "APPROVED"
    d.DoseReferenceSequence = Sequence([item(DoseReferenceNumber=1)])
    d.FractionGroupSequence[0].ReferencedBeamSequence[0].BeamDose = 2.
    d.add_new((0x7777, 0x0010), "LO", "SYNTHETIC_PRIVATE")
    fm = FileMetaDataset()
    fm.MediaStorageSOPClassUID = RTPlanStorage
    fm.MediaStorageSOPInstanceUID = d.SOPInstanceUID
    fm.TransferSyntaxUID = ExplicitVRLittleEndian
    source = FileDataset(None, d, file_meta=fm, preamble=b"\0"*128)
    a, pm = read_beam(source, 7, 2)
    # Extra repeated MU plateau away from plan CPs, preserves a zero-MU moving interval.
    mu = np.array([0., 10., 10., 40., 100., 200.])
    n = len(mu)
    source_mu = a["cumulative_mu"]
    def intp(v):
        v = np.asarray(v)
        if v.ndim == 1:
            return np.interp(mu, source_mu, v)
        return np.array([np.interp(mu, source_mu, x) for x in v.T]).T
    log = {"snapshot": np.arange(n), "time_s": np.arange(n)*.02, "leaf_ids": np.arange(1, 121)}
    mlc = intp(a["device_MLCX_positions_mm"])
    gantry = np.interp(mu, source_mu, np.rad2deg(np.unwrap(np.deg2rad(a["gantry_deg"]))))%360
    for kind in ("actual", "expected"):
        delta = 0.01 if kind == "actual" else 0.
        log["mu_"+kind] = mu * (0.99999 if kind=="actual" else 1)
        log["gantry_deg_"+kind] = (180-gantry-delta)%360
        log["collimator_deg_"+kind] = (180-intp(a["collimator_deg"])-delta)%360
        log["couch_rotation_deg_"+kind] = (180-intp(a["couch_rotation_deg"])-delta)%360
        log["mlc_"+kind+"_mm"] = np.column_stack((mlc[:,60:]+delta,-mlc[:,:60]-delta))
        for axis in ("x", "y"):
            j = intp(a["device_ASYM"+axis.upper()+"_positions_mm"])
            log[f"jaw_{axis}1_mm_{kind}"]=-j[:,0]
            log[f"jaw_{axis}2_mm_{kind}"]=j[:,1]
        for axis in ("couch_vertical_mm", "couch_longitudinal_mm", "couch_lateral_mm"):
            log[axis+"_"+kind] = np.ones(n)*12
        log["beam_hold_"+kind] = np.zeros(n)
        log["control_point_"+kind] = np.linspace(0,3,n)
    lm = dict(schema="dosimetry.trajectory.v1", truncated=False, log_version=5.0, axis_scale_code=3,
              mlc_model_code=3, snapshot_count=n, mlc_leaf_count=120)
    return source, a, pm, log, lm


class TestReconstruction(unittest.TestCase):
    def setUp(self):
        self.source, self.plan, self.pm, self.log, self.lm = make_fixture()
        self.profile = read_profile(PROFILE)

    def prepare(self):
        return prepare(self.plan, self.pm, self.log, self.lm, self.profile)

    def test_profile(self):
        m=self.profile["mappings"]["MLCX"]
        a=np.array([[1,2,3,4]])
        np.testing.assert_array_equal(mlc_map(a,m),[[-3,-4,1,2]])
        np.testing.assert_array_equal(jaw_map(np.array([[10.,20.]]),self.profile["mappings"]["X"]),[[-10,20]])

    def test_mapping_and_mu(self):
        a,s=self.prepare()
        self.assertFalse(s["coordinate_mapping_verified"])
        self.assertEqual(s["expected_match"]["matched_control_points"],4)
        self.assertAlmostEqual(s["expected_match"]["MLCX"]["rms"],0.)
        self.assertAlmostEqual(s["mu"]["actual"]["total"],199.998)
        self.assertEqual(s["mu"]["actual"]["zero_intervals"],1)
        np.testing.assert_allclose(a["collimator_deg_actual"],17)
        np.testing.assert_allclose(a["couch_rotation_deg_actual"],0)
        self.assertTrue(s["static_template_policy"]["collimator_deg"]["candidate_not_applied"])

    def test_legacy_writer_api(self):
        store = {}
        def legacy_writer(path, dataset, write_like_original=True):
            store.update(path=path, original=write_like_original,
                         little=dataset.is_little_endian, implicit=dataset.is_implicit_VR)
        # Test dispatch/encoding without claiming a real pydicom 2.x execution.
        fake = SimpleNamespace(file_meta=SimpleNamespace(TransferSyntaxUID=ExplicitVRLittleEndian))
        with patch("pydicom.dcmwrite", legacy_writer):
            save_research_dicom(fake, "research.dcm")
        self.assertEqual(store, dict(path="research.dcm", original=False, little=True, implicit=False))

    def test_wrong_scale(self):
        self.lm["axis_scale_code"]=2
        with self.assertRaisesRegex(ValueError,"profile mismatch"): self.prepare()

    def test_wrong_beam(self):
        self.log["mlc_expected_mm"]+=3
        with self.assertRaisesRegex(ValueError,"MLCX.*RMS"): self.prepare()

    def test_wrong_total_mu(self):
        self.log["mu_expected"] *= 1.1
        with self.assertRaisesRegex(ValueError,"total MU"): self.prepare()

    def test_reset_rejected(self):
        self.log["mu_actual"][-2]=300
        with self.assertRaisesRegex(ValueError,"nondecreasing"): self.prepare()

    def test_static_angle_guard(self):
        self.log["collimator_deg_actual"][2]+=2
        with self.assertRaisesRegex(ValueError,"collimator_deg"): self.prepare()

    def test_static_couch_guard(self):
        self.log["couch_vertical_mm_actual"][2]+=2
        with self.assertRaisesRegex(ValueError,"couch_vertical_mm"): self.prepare()

    def test_truncated_rejected(self):
        self.lm["truncated"]=True
        with self.assertRaisesRegex(ValueError,"Truncated"): self.prepare()

    def test_boundary_guard(self):
        self.plan["device_MLCX_boundaries_mm"][1]+=1
        with self.assertRaisesRegex(ValueError,"widths"): self.prepare()

    def test_rotation_wrap(self):
        a,d=rotation_directions([359.,0.,.5,.5,.3],1)
        np.testing.assert_array_equal(d,["CW","CW","NONE","CC","NONE"])
        with self.assertRaisesRegex(ValueError,"Ambiguous"):
            rotation_directions([0,180],1)

    def test_roundtrip(self):
        mapped,_=self.prepare()
        out=create_plan(self.source,7,2,self.plan,self.pm,mapped,"actual")
        self.assertEqual(self.source.ApprovalStatus,"APPROVED")
        self.assertEqual(len(self.source.FractionGroupSequence),2)
        self.assertNotEqual(out.SOPInstanceUID,self.source.SOPInstanceUID)
        self.assertEqual(out.ApprovalStatus,"UNAPPROVED")
        self.assertNotIn("DoseReferenceSequence",out)
        with tempfile.TemporaryDirectory() as tmp:
            file=Path(tmp)/"r.dcm"
            save_research_dicom(out, file)
            loaded=pydicom.dcmread(file)
            r=validate(loaded,mapped,"actual",7,2,self.source)
            self.assertTrue(r["numeric_roundtrip_passed"])
            self.assertEqual(r["zero_mu_intervals"],1)
            self.assertAlmostEqual(r["final_mu"],199.998)

    def test_moving_couch_source_rejected(self):
        self.plan["couch_rotation_deg"][-1]=10
        with self.assertRaisesRegex(ValueError,"nonstatic"): self.prepare()

    def test_source_modifiers_rejected(self):
        mapped,_=self.prepare()
        self.source.BeamSequence[0].NumberOfWedges=1
        with self.assertRaisesRegex(ValueError,"modifier"):
            create_plan(self.source,7,2,self.plan,self.pm,mapped,"actual")

    def test_validator_detects_edited_geometry(self):
        mapped,_=self.prepare()
        out=create_plan(self.source,7,2,self.plan,self.pm,mapped,"actual")
        out.BeamSequence[0].ControlPointSequence[2].GantryAngle = 57
        with self.assertRaisesRegex(ValueError,"gantry_deg"):
            validate(out,mapped,"actual",7,2,self.source)

    def test_cli_preview_export_guard_and_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            plan=root/"plan.dcm"
            save_research_dicom(self.source, plan)
            np.savez_compressed(root/"trajectory.npz",**self.log)
            (root/"summary.json").write_text(json.dumps(self.lm))
            args=["--plan",str(plan),"--trajectory",str(root/"trajectory.npz"),
                "--mapping",str(PROFILE),"--beam-number","7","--fraction-group","2","--accept-experimental-mapping"]
            self.assertEqual(main(args+["--out",str(root/"preview")]),0)
            self.assertFalse(any((root/"preview").glob("*.dcm")))
            with self.assertRaises(SystemExit):
                main(args+["--out",str(root/"blocked"),"--write-dicom"])
            self.assertFalse((root/"blocked").exists())
            self.assertEqual(main(args+["--out",str(root/"dicom"),"--write-dicom","--confirm-phantom"]),0)
            result=json.loads((root/"dicom/reconstruction_summary.json").read_text())
            self.assertEqual(set(result["roundtrip"]),{"actual","expected"})
            self.assertTrue(result["dicom_written"])
            self.assertFalse(result["clinical_use"])

    def test_positive_hold_requires_ack(self):
        self.log["beam_hold_actual"][3]=1
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            save_research_dicom(self.source, root/"plan.dcm")
            np.savez_compressed(root/"trajectory.npz",**self.log)
            (root/"summary.json").write_text(json.dumps(self.lm))
            args=["--plan",str(root/"plan.dcm"),"--trajectory",str(root/"trajectory.npz"),
                "--mapping",str(PROFILE),"--beam-number","7","--fraction-group","2","--accept-experimental-mapping",
                "--write-dicom","--confirm-phantom"]
            with self.assertRaises(SystemExit): main(args+["--out",str(root/"blocked")])
            self.assertFalse((root/"blocked").exists())
            self.assertEqual(main(args+["--out",str(root/"ack"),"--allow-positive-mu-at-hold"]),0)


if __name__=="__main__":
    unittest.main()
