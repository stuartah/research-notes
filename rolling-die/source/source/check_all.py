"""Run the 22 reproducible checks in a disposable directory with assertions enabled."""
import difflib

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

NAMES="""opening examples tiles check_uljaj cycles_2012 cycle_counts switch_check verify frontier identities
strand_check squares whole_count mesh check_mesh mesh_labels illustration
build_board layout_check multiplicity boundary_check end_to_end""".split()

def main():
    if sys.version_info<(3,10) or not __debug__:
        raise SystemExit("Use Python 3.10 or newer without -O.")
    parent=Path(__file__).resolve().parent
    data=parent.parent/'data'
    assert set(NAMES)=={p.stem for p in data.glob('*.txt')}
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/'source'
        shutil.copytree(parent,src,ignore=shutil.ignore_patterns('__pycache__'))
        for name in NAMES:
            command=[sys.executable,'-B','-X','utf8',str(src/(name+'.py'))]
            if name in ('examples','tiles','multiplicity'):command.append('--tex')
            actual=subprocess.run(command,cwd=tmp,check=True,
                                  stdout=subprocess.PIPE,text=True,encoding='utf-8').stdout
            expected=(data/(name+'.txt')).read_text(encoding='utf-8')
            if actual!=expected:
                print(''.join(difflib.unified_diff(expected.splitlines(True),
                        actual.splitlines(True),fromfile='expected',tofile=name)))
                raise SystemExit('Transcript mismatch: '+name)
            print('PASS',name,flush=True)
        for name in ('opening','cycles','tiles','perimeters'):
            item=name+'.tex'
            assert (parent/item).read_bytes()==(src/item).read_bytes(),item
        print('All',len(NAMES),'transcripts and four generated TikZ files match.')
if __name__=='__main__':main()

