"""Installed-package benchmark with CPU pinning and a process-tree RSS watchdog.

One core is the default. A separate native bonus run can request two workers
with --native-workers 2 --extra-cpus B C D, granting four CPUs so the runtime's
half-allowance policy permits two. R/BLAS still uses one thread.
"""
import argparse, hashlib, json, os, pathlib, signal, subprocess, time
parser=argparse.ArgumentParser()
parser.add_argument('--root',type=pathlib.Path,required=True)
parser.add_argument('--library',type=pathlib.Path,required=True)
parser.add_argument('--scratch-root',type=pathlib.Path)
parser.add_argument('--owners',type=int,choices=range(2,11),required=True)
parser.add_argument('--cpu',type=int,required=True)
parser.add_argument('--native-workers',type=int,choices=(1,2),default=1)
parser.add_argument('--extra-cpus',nargs='*',type=int,default=[])
parser.add_argument('--models',nargs='+',choices=('gram','lmer','mi','poisson','binomial'),default=['gram'])
parser.add_argument('--rows',nargs='+',type=int,default=[1000,10000,100000])
parser.add_argument('--predictors',nargs='+',type=int,default=[5,20])
a=parser.parse_args();source=pathlib.Path(__file__).resolve().parent
affinity=sorted(set([a.cpu]+a.extra_cpus))
if (a.native_workers==1 and len(affinity)!=1) or (a.native_workers==2 and len(affinity)!=4):
 parser.error('Use exactly one CPU for the baseline, or four allowed CPUs for the two-worker native bonus')
root=a.root.resolve();library=a.library.resolve();root.mkdir(parents=True,exist_ok=True)
env=os.environ.copy();env['R_LIBS_USER']=str(library)+':'+env.get('R_LIBS_USER','')
env['GOMAXPROCS']=str(a.native_workers)
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):env[key]='1'
for model in a.models:
 for n in a.rows:
  for p in a.predictors:
   case=root/f'{model}-{n}-{p}-{a.owners}'
   case.mkdir(exist_ok=False)
   iterative=model in ('poisson','binomial')
   main='step2c-iterative-benchmark.R' if iterative else ('step2d-benchmark.R' if model=='gram' else 'step2d-grouped-benchmark.R')
   files=[]
   dependencies=('step1-fixture.R','step2d-reference.R','step2f-accounting.R','step2k-logistic-fixture.R')
   for name in (*dependencies,main):
    target=case/name;text=(source/name).read_text()
    for dependency in dependencies:
     for quote in ('"', "'"):
      text=text.replace(f'source({quote}tests/{dependency}{quote})',f'source({json.dumps(str(case/dependency))})')
    target.write_text(text);files.append(target)
   files.append(pathlib.Path(__file__).resolve())
   files += [library/'dsVert/R/dsVert.rdb',library/'dsVertClient/R/dsVertClient.rdb',
     library/'dsVert/bin/linux-amd64/dsvert-mpc',library/'dsVert/libs/dsVert.so']
   client_native=library/'dsVertClient/libs/dsVertClient.so'
   if client_native.exists():files.append(client_native)
   (case/'manifest.json').write_text(json.dumps({str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},indent=2))
   command=['taskset','-c',','.join(map(str,affinity)),'Rscript',str(case/main)]
   if model!='gram':command.append(model)
   command += [str(n),str(p)]
   command += [str(case),str(a.owners)] if iterative else [str(a.owners),str(case)]
   started=time.monotonic();peak=0;peak_processes=[];limit=2*1024**3;stopped=False
   scratch_peak=0;scratch_next=0;stop_reason=None
   with (case/'run.log').open('w') as log:
    proc=subprocess.Popen(command,env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
    while proc.poll() is None:
     snapshots={};process_names={}
     for path in pathlib.Path('/proc').glob('[0-9]*/status'):
      try:
       d=dict(line.split(':',1) for line in path.read_text().splitlines() if ':' in line)
       snapshots[int(path.parent.name)]=(int(d['PPid']),int(d.get('VmRSS','0 kB').split()[0]))
       process_names[int(path.parent.name)]=d.get('Name','').strip()
      except (OSError,ValueError,KeyError):pass
     processes={proc.pid}
     while True:
      before=len(processes);processes.update(pid for pid,(parent,rss) in snapshots.items() if parent in processes)
      if len(processes)==before:break
     rss=sum(snapshots.get(pid,(0,0))[1] for pid in processes)*1024
     if rss>peak:
      peak=rss;peak_processes=[dict(pid=pid,name=process_names.get(pid,''),rss_bytes=snapshots.get(pid,(0,0))[1]*1024) for pid in sorted(processes)]
     if a.scratch_root and time.monotonic()>=scratch_next:
      scratch_bytes=0;scratch_next=time.monotonic()+1
      for item in a.scratch_root.rglob('*'):
       try:
        if item.is_file():scratch_bytes+=item.stat().st_size
       except FileNotFoundError:pass
      scratch_peak=max(scratch_peak,scratch_bytes)
      if scratch_bytes>1800000000:stopped=True;stop_reason='scratch headroom'
     if rss>limit:stopped=True;stop_reason='process memory'
     if stopped:
      try:os.killpg(proc.pid,signal.SIGKILL)
      except ProcessLookupError:pass
     time.sleep(.1)
    result=dict(n=n,p=p,owners=a.owners,model=model,cpu=a.cpu,cpu_affinity=affinity,
      requested_native_workers=a.native_workers,peak_rss_bytes=peak,peak_processes=peak_processes,
      limit_bytes=limit,stopped=stopped,stop_reason=stop_reason,scratch_peak_bytes=scratch_peak,exit_code=proc.returncode,
      process_seconds=time.monotonic()-started,command=command,library=env['R_LIBS_USER'])
    (case/'resources.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
