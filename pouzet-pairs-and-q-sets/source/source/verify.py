"""Run the finite checks and compare their output to data/ from the project root."""
from pathlib import Path
import re, subprocess, sys
if not __debug__:
    raise SystemExit("Run Python with assertions enabled")
root=Path(__file__).resolve().parents[1]
cases=re.findall(r'\| python3 (source/check_\w+\.py) \| (data/\w+\.txt) \|',
                 (root/'source/README.md').read_text(encoding='utf-8'))
assert len(cases)==12 and set(root.glob('source/check_*.py'))=={root/f for f,_ in cases}
assert set(root.glob('data/*.txt'))=={root/f for _,f in cases}
for script,expected in cases:
    result=subprocess.run([sys.executable,'-B',script],cwd=root,capture_output=True,
                          text=True,encoding='utf-8')
    if result.returncode or result.stdout!=(root/expected).read_text(encoding='utf-8'):
        print(result.stdout)
        print(result.stderr,file=sys.stderr)
        raise SystemExit('Check failed or output differs for '+script)
    print('PASS',script,flush=True)
