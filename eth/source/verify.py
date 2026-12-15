"""Check this snapshot, then rerun the finite tests in a disposable directory."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib,json,math,shutil,subprocess,sys

ROOT=Path(__file__).resolve().parent.parent
SUITES=[
 ('check_attain.py','attain.json','stdout'),
 ('check_rotation.py','rotation.json','stdout'),
 ('check_actual.py', 'actual.json', 'stdout'),
 ('check_intervals.py', 'intervals.json', 'stdout'),
 ('check_locality.py', 'locality.json', 'stdout'),
 ('check_newton.py', 'newton.json', 'stdout'),
 ('check_orbits.py', 'orbits.json', 'stdout'),
 ('check_cluster.py', 'cluster.json', 'stdout'),
 ('check_rates.py', 'rates.json', 'stdout'),
 ('check_recovery.py', 'check_recovery_results.json', 'file'),
 ('check_grouped_recovery.py', 'grouped_recovery_results.json', 'file'),
 ('check_refinements.py', 'refinements.json', 'stdout'),
 ('check_sparse.py', 'sparse.json', 'stdout')]


def equivalent(a,b):
    if isinstance(a,dict) and isinstance(b,dict):
        return a.keys()==b.keys() and all(equivalent(a[k],b[k]) for k in a)
    if isinstance(a,list) and isinstance(b,list):
        return len(a)==len(b) and all(equivalent(x,y) for x,y in zip(a,b))
    if isinstance(a,float) and isinstance(b,float):
        return math.isclose(a,b,rel_tol=2e-13,abs_tol=0)
    return a==b


def run():
    files=json.loads((ROOT/'source/source_manifest.json').read_text())['files']
    for name,digest in files.items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
            raise SystemExit('File differs from snapshot: '+name)
    print('SHA-256 passed for',len(files),'files.',flush=True)
    with TemporaryDirectory() as scratch:
        work=Path(scratch)
        for name in files:
            dest=work/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(ROOT/name,dest)
        for script,output,mode in SUITES:
            print('Checking',script,flush=True)
            path=work/'data'/output
            path.unlink()
            args=[sys.executable,'-ESB',str(work/'source'/script)]
            if mode=='file':
                args+=['--output',str(path)]
            result=subprocess.run(args,cwd=work,stdout=subprocess.PIPE,check=True)
            got=json.loads(result.stdout if mode=='stdout' else path.read_bytes())
            expected=json.loads((ROOT/'data'/output).read_bytes())
            for data in (got,expected):
                data.pop('python_version',None)
            if not equivalent(got,expected):
                raise SystemExit('Output differs: '+output)
    print('All finite checks match the archived results.')


if __name__=='__main__':
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit('Use Python 3.10 or later with assertions enabled.')
    run()
