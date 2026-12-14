"""Run generated DOSXYZnrc decks via native EGSnrc tools; never merge dose arrays manually."""
import json, os, re, shutil, subprocess, time, uuid, signal
from pathlib import Path
from argparse import Namespace
from .dose import read_3ddose
from .statistics import summary


def run_deck(file, out, workers=8, pegs='700icru', analyze=False, detector_width=None):
    file=Path(file).resolve(); out=Path(out).resolve()
    if file.suffix!='.egsinp' or not file.is_file(): raise ValueError('Existing .egsinp required')
    if not 1<=workers<=(os.cpu_count() or 1): raise ValueError('Workers outside available CPU count')
    if not re.fullmatch(r'[A-Za-z0-9_-]+',pegs): raise ValueError('Use PEGS dataset stem')
    home=os.environ.get('EGS_HOME')
    if not home: raise RuntimeError('Source activate_egs.sh first: EGS_HOME is missing')
    work=Path(home).expanduser().resolve()/'dosxyznrc'
    if not work.is_dir(): raise RuntimeError(f'Missing user-code directory: {work}')
    for exe in ['dosxyznrc']+(['egs-parallel'] if workers>1 else []):
        if not shutil.which(exe): raise RuntimeError(f'{exe} not on PATH')
    meta_path=file.with_suffix('.json')
    meta=json.loads(meta_path.read_text()) if meta_path.exists() else {}
    # This is an orchestrator for our generated homogeneous-water decks, not a generic dependency resolver.
    if meta.get('medium')!='H2O700ICRU': raise ValueError('Expected toolkit benchmark .json sidecar next to input')
    lines=file.read_text().splitlines()
    if len(lines)<19 or lines[1]!='1' or lines[2]!='H2O700ICRU': raise ValueError('Not a supported generated water benchmark deck')
    requested=int(lines[17].split(',')[0])
    if requested!=meta.get('histories'): raise ValueError('Input and sidecar history counts disagree; regenerate deck')
    stem=re.sub('[^A-Za-z0-9_-]','_',file.stem)[:55]+'_'+uuid.uuid4().hex[:12]
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()): raise ValueError(f'Output directory must be empty: {out}')
    if meta.get('spectrum_file'):
        sp=file.parent/meta['spectrum_file']
        staged=work/(stem+'.spectrum'); shutil.copy2(sp,staged)
        if len(str(staged))>256: raise ValueError('Spectrum path too long')
        lines[16]=str(staged)
        shutil.copy2(sp,out/staged.name)
    deck=work/(stem+'.egsinp'); deck.write_text('\n'.join(lines)+'\n'); shutil.copy2(deck,out/deck.name)
    base=['dosxyznrc','-i',stem,'-p',pegs]
    command=base if workers==1 else ['egs-parallel','--batch','cpu','-n',str(workers),'-v','-c',' '.join(base)]
    info=dict(command=command,workers=workers,requested_histories=requested,work_directory=str(work),stem=stem,settings=meta,status='running')
    report=out/'run.json'
    def save(): report.write_text(json.dumps(info,indent=2)+'\n')
    save(); start=time.perf_counter()
    try:
        with (out/'console.log').open('w') as log:
            proc=subprocess.Popen(command,cwd=work,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,errors='replace',stdin=subprocess.DEVNULL,start_new_session=True)
            try:
                for line in proc.stdout:
                    print(line,end='',flush=True); log.write(line); log.flush()
                code=proc.wait()
            except KeyboardInterrupt:
                try: os.killpg(proc.pid,signal.SIGTERM)
                except ProcessLookupError: pass
                proc.wait(); raise
            finally:
                proc.stdout.close()
        info.update(returncode=code,elapsed_seconds=time.perf_counter()-start)
        for f in work.glob(stem+'*'):
            if f.is_file() and f.suffix in ('.egslst','.egslog','.egsparallel','.errors','.3ddose'):
                shutil.copy2(f,out/f.name)
        dose=out/(stem+'.3ddose')
        if code or not dose.is_file(): raise RuntimeError('EGSnrc failed or no combined .3ddose; inspect console.log and worker logs')
        g=read_3ddose(dose)
        if list(g.dose.shape[::-1])!=meta['shape_xyz']: raise ValueError('Output grid does not match input sidecar')
        info.update(status='output_parsed_review_logs',requested_histories_per_second=requested/info['elapsed_seconds'],dose_file=dose.name,uncertainty=summary(g)); save()
        if analyze:
            from .dose_analysis import analyze_dose
            analyze_dose(Namespace(file=dose,out=out/'analysis',depths=[v for v in [1.5,5,10,20] if v<g.z[-1]-g.z[0]] or [float(g.centers[2][0]-g.z[0])],x=0.,y=0.,energy=meta.get('energy_MeV'),ssd=meta.get('ssd_cm'),reference_depth=min(5.,float(g.centers[2][-1]-g.z[0])),demo=False,detector_width=detector_width,high_dose_threshold=.5,spectrum_csv=None,spectrum_region='central',spectrum_meta=meta))
        return info
    except BaseException as exc:
        info.update(status='failed_or_interrupted',error=str(exc),elapsed_seconds=time.perf_counter()-start); save(); raise


def performance(a):
    import csv
    out=a.out; out.mkdir(parents=True,exist_ok=True)
    if a.repeats<1 or len(set(a.workers))!=len(a.workers): raise ValueError("Positive repeats and unique worker counts required")
    rows=[]
    for repeat in range(1,a.repeats+1):
        for n in a.workers:
            r=run_deck(a.file,out/f'rep{repeat}_workers{n}',n,a.pegs)
            rows.append([repeat,n,r['elapsed_seconds'],r['requested_histories_per_second'],r['uncertainty']['median_percent']])
            with (out/'performance.csv').open('w') as f:
                w=csv.writer(f); w.writerow(['repeat','workers','wall_seconds','requested_histories_per_second','median_high_dose_unc_percent']); w.writerows(rows)
