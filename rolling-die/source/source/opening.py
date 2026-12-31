"""Check both square witnesses and write the TikZ source of Figure 1."""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from pathlib import Path
from itertools import pairwise
from verify import A,roll,step
words = ['EEEEESWSESSSWNNWNNWWWSSSSEEENWWNNES',
         'EEEEESWSESSSWNNWSSWWWNNNNEEESWWSSEN']
rows = '156215 562114 432424 266656 342333 562121'.split()
R,C=[1,4,4,2,2,4],[2,2,1,4,4,4]
def route(word):
    poses={}
    u,p=(0,0),A
    path=[u]
    turns=[]
    for i,letter in enumerate(word):
        assert u not in poses
        poses[u]=p
        if i and letter!=word[i-1]: turns.append(u)
        d='NESW'.index(letter)
        u,p=step(u,d),roll(p,d)
        path.append(u)
    assert u==(3,2) and u not in poses
    poses[u]=p
    assert len(poses)==36==len(path)
    assert all(poses[i,j][0]==int(a) for i,r in enumerate(rows) for j,a in enumerate(r))
    assert [sum(y==i for y,x in turns) for i in range(6)]==R
    assert [sum(x==i for y,x in turns) for i in range(6)]==C
    print('end pose',p,'turns',len(turns),'rows',R,'columns',C)
    return poses,{tuple(sorted(e)) for e in pairwise(path)}
P,Q=map(route,words)
assert P[1]!=Q[1] and [x for x in P[0] if P[0][x]!=Q[0][x]]==[(3,2)]
print('Only the final poses differ. Symmetric difference',len(P[1]^Q[1]))
out=[r"""\documentclass[11pt,border=1pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern,tikz}
\definecolor{ink}{HTML}{153B57}
\definecolor{route}{HTML}{AE4209}
\begin{document}
\begin{tikzpicture}[x=6.65mm,y=-6.65mm,font=\sffamily, line cap=round]"""]
for shift,(_,edges) in zip((0,8.55),(P,Q)):
    out.append(r'\begin{scope}[shift={(%s,0)}]'%shift)
    for a in range(7):
        out.append(r'\draw[black!20,line width=.36pt] (%s,-.5)--(%s,5.5) (-.5,%s)--(5.5,%s);'%((a-.5,)*4))
    for edge in sorted(edges):
        (r,c),(y,x)=edge
        style='ink!83,line width=1.65pt' if edge in P[1]&Q[1] else 'route,line width=2.55pt'
        out.append(r'\draw[%s] (%s,%s)--(%s,%s);'%(style,c,r,x,y))
    for r in range(6):
        for c in range(6):
            style='fill=ink,text=white' if (r,c) in [(0,0),(3,2)] else 'fill=white,text=black'
            out.append(r'\node[circle,%s,inner sep=0pt,minimum size=12.05pt] at (%d,%d) {\small %s};'%(style,c,r,rows[r][c]))
        out.append(r'\node[ink] at (5.97,%d) {\small\bfseries %s};'%(r,R[r]))
        out.append(r'\node[ink] at (%d,5.97) {\small\bfseries %s};'%(r,C[r]))
    out.append(r'\end{scope}')
out+= [r'\end{tikzpicture}',r'\end{document}']
Path(__file__).with_suffix('.tex').write_text('\n'.join(out)+'\n')
