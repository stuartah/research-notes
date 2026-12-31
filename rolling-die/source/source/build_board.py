"""Stream the puzzle labels for a finite oriented induced grid of degree <= 3.
Default: run the worked two-by-two example and show the size, not the full square.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

import argparse,json
from pathlib import Path
from mesh import plan,side,DIR
from mesh_labels import row,rows
def read(path):
    data=json.loads(Path(path).read_text())
    V={tuple(p) for p in data['vertices']}
    E={(tuple(a),tuple(b)) for a,b in data['arcs']}
    if len(V)!=len(data['vertices']) or len(E)!=len(data['arcs']):raise ValueError('duplicate entry')
    for p in V:
        if len(p)!=2 or any(type(z)!=int for z in p):raise ValueError('coordinates must be integer pairs')
    for a,b in E:
        if a not in V or b not in V or (b,a)in E:raise ValueError('arc endpoints or direction')
        side(a,b)
    for a in V:
        near={(a[0]+y,a[1]+x)for y,x in DIR}&V
        if len(near)>3 or any(((a,b)in E)+((b,a)in E)!=1 for b in near):
            raise ValueError('expected one direction per induced grid edge, degree at most three')
    return V,E
def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('graph',nargs='?',type=Path,default=Path(__file__).with_name('square.json'))
    cli.add_argument('--path',action='store_true',help='use the path frame (default is cycle)')
    out=cli.add_mutually_exclusive_group()
    out.add_argument('--row',type=int,help='one zero-based row of labels')
    out.add_argument('--stream',action='store_true',help='emit ALL rows of labels to stdout')
    args=cli.parse_args()
    V,E=read(args.graph);n,b=plan(V,E)
    if args.stream:
        for t in rows(n,b,args.path):print(t)
    elif args.row is not None:
        if not 0<=args.row<n:cli.error('row out of range')
        print(row(n,b,args.row,args.path))
    else:
        print('path' if args.path else 'cycle','side',n,'bands',len(b)+8,'padding',n-176-20*len(b))
        print('row 12, first 100 digits',row(n,b,12,args.path)[:100])
if __name__=='__main__':main()

