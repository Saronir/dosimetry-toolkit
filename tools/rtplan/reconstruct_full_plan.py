#!/usr/bin/env python3
"""Numeric preview and optional isolated research reconstruction of all beams in a fraction."""
from __future__ import annotations
import argparse
from copy import deepcopy
import gc
import json
import math
from pathlib import Path
import shutil
import tempfile
import numpy as np
import pydicom
from pydicom.sequence import Sequence
from pydicom.uid import generate_uid

from parse_rtplan import validate_plan, read_beam, indexed
from compare_plan_log import compare
from compare_joint_mappings import combine, candidate_id
from coordinate_transform import read_profile, prepare, KINDS
from reconstruct_rtplan import create_plan, template_parameters, check_source_identity, digest, read_trajectory, save_research_dicom
from validate_full_rtplan import validate_full

MANIFEST_SCHEMA="dosimetry.full_plan_manifest.v1"


def read_manifest(path, root):
    m=json.loads(Path(path).read_text())
    if m.get("schema")!=MANIFEST_SCHEMA:
        raise ValueError("Unknown full-plan manifest schema")
    fg=m["fraction_group_number"]
    if type(fg) is not int or fg<1:
        raise ValueError("Invalid fraction group number")
    paths={}
    for row in m["beams"]:
        n=row["beam_number"]
        if type(n) is not int or n<1 or n in paths:
            raise ValueError("Invalid or duplicate manifest beam number")
        path=(Path(root)/Path(row["trajectory"]).expanduser()).resolve()
        if path in paths.values():
            raise ValueError("Same trajectory path assigned to multiple beams")
        paths[n]=path
    if len(paths)<2:
        raise ValueError("Full plan must reference at least two beams")
    return fg,paths


def beam_order(source, fg, paths):
    beams,groups=validate_plan(source)
    if fg not in groups:
        raise ValueError("Requested fraction group not in source")
    group=groups[fg]
    refs=indexed(group.ReferencedBeamSequence,"ReferencedBeamNumber")
    if set(refs)!=set(paths):
        raise ValueError(f"Manifest must cover selected group exactly: expected {sorted(refs)}, received {sorted(paths)}")
    if not set(refs)<=set(beams):
        raise ValueError("Source fraction contains missing beam references")
    if "NumberOfBeams" in group and int(group.NumberOfBeams)!=len(refs):
        raise ValueError("Source NumberOfBeams disagrees with references")
    if int(group.get("NumberOfBrachyApplicationSetups",0) or 0):
        raise ValueError("Mixed brachy/beam group unsupported")
    return list(refs)


def compose_full(source, fg, order, plans, metadata, mapped, kind):
    """Reuse the single-beam writer, then assemble all selected beam sequences and references."""
    pieces=[]
    for n in order:
        piece=create_plan(source,n,fg,plans[n],metadata[n],mapped[n],kind)
        rb=piece.BeamSequence[0]
        rb.BeamName=f"LOG_{kind[0].upper()}_{n}"
        if len(rb.BeamName)>16: raise ValueError("Beam label exceeds DICOM SH limit")
        pieces.append(piece)
    plan=pieces[0]
    all_beams=[p.BeamSequence[0] for p in pieces]
    all_refs=[p.FractionGroupSequence[0].ReferencedBeamSequence[0] for p in pieces]
    setups={}
    for piece in pieces:
        for st in piece.get("PatientSetupSequence",[]):
            num=int(st.PatientSetupNumber)
            if num in setups and st!=setups[num]:
                raise ValueError("Conflicting copied patient setup records")
            setups[num]=st
    plan.BeamSequence=Sequence(all_beams)
    plan.FractionGroupSequence[0].ReferencedBeamSequence=Sequence(all_refs)
    plan.FractionGroupSequence[0].NumberOfBeams=len(all_beams)
    if setups:
        plan.PatientSetupSequence=Sequence(list(setups.values()))
    plan.SOPInstanceUID=generate_uid()
    plan.file_meta.MediaStorageSOPInstanceUID=plan.SOPInstanceUID
    plan.SeriesInstanceUID=generate_uid()
    plan.SeriesNumber=901 if kind=="actual" else 902
    plan.SoftwareVersions="0.4.0"
    plan.RTPlanLabel=f"LOG_{kind[0].upper()}_FULL_MC"
    plan.RTPlanName=f"Experimental full log-{kind} research plan"
    return plan


def prepare_full(source, fg, paths, profile):
    order=beam_order(source,fg,paths)
    plans, metadata, mappings, reports, diagnostics = {},{},{},{},[]
    hashes=set()
    for n in order:
        lp=paths[n]
        try:
            h=digest(lp)
            if h in hashes:
                raise ValueError("Duplicate trajectory bytes assigned to multiple beams")
            hashes.add(h)
            log,lm=read_trajectory(lp)
            plan,pm=read_beam(source,n,fg)
            mapped,report=prepare(plan,pm,log,lm,profile)
            d,_=compare(plan,log,pm,lm,"normalized")
            diagnostics.append(d)
            report["trajectory_sha256"]=h
            report["trajectory_format"]=lp.suffix.lower()[1:]
            if report["trajectory_format"]=="npz":
                report["trajectory_metadata_sha256"]=digest(lp.with_name("summary.json"))
            report["planned_mu"]=pm["beam_mu_per_fraction"]
            report["planned_control_points"]=pm["control_point_count"]
            try:
                check_source_identity(source)
                template_parameters(source,n,fg,plan,pm)
                report["writer_preflight"]={"passed":True,"note":"Template subset only, not IOD/backend validation"}
            except (ValueError,KeyError,TypeError) as e:
                report["writer_preflight"]={"passed":False,"reason":str(e)}
            plans[n],metadata[n],mappings[n],reports[n]=plan,pm,mapped,report
        except (OSError,KeyError,ValueError,TypeError,IndexError) as e:
            raise ValueError(f"Beam {n}: {e}") from e
    joint=combine(diagnostics)
    for axis,row in joint["best_candidates"].items():
        if not row["distinct_winner"]:
            raise ValueError(f"Joint candidate remains ambiguous for {axis}")
        if candidate_id(row["best"]["mapping"])!=candidate_id(profile["mappings"][axis]):
            raise ValueError(f"Profile disagrees with recomputed joint winner for {axis}")
    return order,plans,metadata,mappings,reports,diagnostics,joint


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",required=True,type=Path)
    p.add_argument("--manifest",required=True,type=Path)
    p.add_argument("--mapping",required=True,type=Path)
    p.add_argument("--path-root",type=Path,default=Path.cwd(),help="Root for relative trajectory paths in manifest (default working directory)")
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--kind",choices=("actual","expected","both"),default="both")
    p.add_argument("--accept-experimental-mapping",action="store_true")
    p.add_argument("--write-dicom",action="store_true",help="Otherwise numeric preview only")
    p.add_argument("--confirm-phantom",action="store_true")
    p.add_argument("--allow-positive-mu-at-hold",action="store_true")
    args=p.parse_args(argv)
    stage=None
    try:
        if not args.accept_experimental_mapping:
            raise ValueError("Explicit --accept-experimental-mapping required")
        if args.write_dicom and not args.confirm_phantom:
            raise ValueError("DICOM export requires --confirm-phantom for authorized matched phantom data")
        out=args.out.expanduser().absolute()
        if out.exists():raise ValueError("Output directory exists; will not overwrite")
        source_path=args.plan.expanduser()
        profile=read_profile(args.mapping.expanduser())
        fg,paths=read_manifest(args.manifest.expanduser(),args.path_root.expanduser())
        source=pydicom.dcmread(source_path,stop_before_pixels=True)
        order,plans,pms,mapped,reports,diagnostics,joint=prepare_full(source,fg,paths,profile)
        _,groups=validate_plan(source)
        kinds=KINDS if args.kind=="both" else (args.kind,)
        aggregate={"schema":"dosimetry.full_plan_reconstruction.v1","coordinate_mapping_verified":False,
            "clinical_use":False,"dicom_written":False,"mapped_hashes_required":True,"profile":profile,"fraction_group_number":fg,
            "original_fractions_planned":int(groups[fg].NumberOfFractionsPlanned),
            "reconstructed_fractions":1,"beam_order":order,"beam_count":len(order),
            "total_snapshots":sum(len(mapped[n]["snapshot"]) for n in order),
            "planned_total_mu":math.fsum(reports[n]["planned_mu"] for n in order),
            "mu":{k:{"total":math.fsum(reports[n]["mu"][k]["total"] for n in order),
                      "zero_intervals":sum(reports[n]["mu"][k]["zero_intervals"] for n in order),
                      "positive_mu_touching_nonzero_hold":math.fsum(reports[n]["mu"][k]["positive_mu_touching_nonzero_hold"] for n in order)}
                      for k in KINDS},
            "beams":{str(n):reports[n] for n in order},"joint_best_candidates":joint["best_candidates"],
            "input_sha256":{"source_plan":digest(source_path),"profile":digest(args.mapping.expanduser()),
                            "manifest":digest(args.manifest.expanduser())},
            "kind":args.kind,"positive_hold_acknowledged":args.allow_positive_mu_at_hold,
            "phantom_confirmed_by_operator":args.confirm_phantom,
            "static_angle_policy":"Per-beam original static couch and collimator retained; mapped candidates preserved separately.",
            "validation_scope":"Numeric readback only; not clinical, independent physical, full IOD or backend validation."}
        if args.write_dicom:
            for n in order:
                if not reports[n]["writer_preflight"]["passed"]:
                    raise ValueError(f"Beam {n} writer preflight: {reports[n]['writer_preflight']['reason']}")
                for k in kinds:
                    if reports[n]["mu"][k]["positive_mu_touching_nonzero_hold"]>0 and not args.allow_positive_mu_at_hold:
                        raise ValueError(f"Beam {n} {k}: positive MU adjoining nonzero hold; inspect preview and explicitly acknowledge")
        out.parent.mkdir(parents=True,exist_ok=True)
        stage=Path(tempfile.mkdtemp(prefix=".full-research-",dir=out.parent))
        for n,d in zip(order,diagnostics):
            bd=stage/f"beam_{n:04d}"
            bd.mkdir()
            np.savez_compressed(bd/"mapped_trajectory.npz",**mapped[n])
            reports[n]["mapped_trajectory_sha256"]=digest(bd/"mapped_trajectory.npz")
            (bd/"reconstruction_summary.json").write_text(json.dumps(reports[n],indent=2,allow_nan=False)+"\n")
            (bd/"mapping_summary.json").write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
        (stage/"joint_mapping_summary.json").write_text(json.dumps(joint,indent=2,allow_nan=False)+"\n")
        if args.write_dicom:
            aggregate["roundtrip"]={}
            seen_uids=set()
            for k in kinds:
                derived=compose_full(source,fg,order,plans,pms,mapped,k)
                if derived.SOPInstanceUID in seen_uids or derived.SeriesInstanceUID in seen_uids:
                    raise ValueError("Duplicate derived UIDs")
                seen_uids.update((derived.SOPInstanceUID,derived.SeriesInstanceUID))
                dest=stage/f"RP_RESEARCH_FULL_{k}.dcm"
                save_research_dicom(derived,dest)
                del derived
                gc.collect()
                aggregate["roundtrip"][k]=validate_full(pydicom.dcmread(dest),mapped,k,fg,source)
                gc.collect()
            aggregate["dicom_written"]=True
        (stage/"full_reconstruction_summary.json").write_text(json.dumps(aggregate,indent=2,allow_nan=False)+"\n")
        if out.exists():raise FileExistsError(out)
        stage.rename(out)
        stage=None
        print(f"Experimental full plan output: {out}")
        print(f"Beams: {len(order)} | snapshots: {aggregate['total_snapshots']} | original fractions: {aggregate['original_fractions_planned']} | reconstructed fractions: 1")
        for n in order:
            r=reports[n]
            print(f"Beam {n}: {r['source_snapshot_count']} snapshots | expected {r['mu']['expected']['total']:.6f} MU | actual {r['mu']['actual']['total']:.6f} MU | writer preflight={r['writer_preflight']['passed']}")
        for k in KINDS:print(f"Total {k}: {aggregate['mu'][k]['total']:.9f} MU")
        print("DICOM written:",aggregate["dicom_written"],"| Coordinate mapping verified: False")
    except (OSError,ValueError,KeyError,TypeError,IndexError) as e:
        p.exit(1,f"Full reconstruction failed: {e}\n")
    finally:
        if stage is not None:shutil.rmtree(stage,ignore_errors=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
