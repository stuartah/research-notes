"""Draw the three traversals of the older join, and replay the one-reset example.

Run with --tex to regenerate the editable TikZ file. Rows increase downwards.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

import sys
from pathlib import Path

def roll(p,d):
    t,e,s=p
    return dict(E=(7-e,t,s),W=(e,7-t,s),N=(s,e,7-t),S=(7-s,e,t))[d]

def neighbors(i,rows):
    y,x=divmod(i,3)
    for d,v,w in [('N',-1,0),('S',1,0),('W',0,-1),('E',0,1)]:
        if 0<=x+w<3 and 0<=y+v<rows:
            yield d,i+3*v+w

def pathlabels(board,start,word,p,spin_at=None):
    v=start
    out=[p[0]]
    ids=[v]
    for k,d in enumerate(word,1):
        if k==spin_at:
            t,e,s=p
            assert p==(5,3,6)
            p=(t,7-e,7-s)
        v=dict(neighbors(v,len(board)//3))[d]
        p=roll(p,d)
        ids.append(v)
        out.append(p[0])
    assert len(ids)==len(set(ids))
    return ids,out

def small():
    board=list(map(int,'156454651'))
    for word,reset,order in [('EESSWWNE',None,'123894765'),('EESWWSEE',5,'123654789')]:
        seq,top=pathlabels(board,0,word,(1,2,3),reset)
        assert top==[board[i] for i in seq]
        assert ''.join(str(seq.index(v)+1) for v in range(9))==order
    # Check both directions and every initial pose of this handedness.
    seen={(1,2,3)}
    for _ in range(8):
        seen.update({roll(p,d) for p in seen for d in 'NESW'})
    assert len(seen)==24
    for word,start in [('EESWWSEE',0),('WWNEENWW',8)]:
        for pose in seen:
            seq,top=pathlabels(board,start,word,pose)
            assert top!=[board[i] for i in seq]
    print('3 by 3 visit orders verified. The second path works with a half-turn at visit 5 and fails without resets in either direction.')

def three():
    board=list(map(int,"156644551115244422113331622136551633156"))
    # Enumerate a simple path with fixed short horizontal pairs at the ends.
    def explore(i,left,w):
        if i==38:
            if not left:yield w
            return
        for d,j in neighbors(i,13):
            if j in left and board[i] not in (board[j],7-board[j]):
                yield from explore(j,left-{j},w+d)
    words=['SSWNWSSSENESSSWNWSSSENESSWWSSENESS',
           'SSSSSSWNNNNNWSSSSSSSENESSWWSSENESS',
           'SSWNWSSSSSSSENNNNNESSSSSSWWSSENESS']
    assert sorted(explore(2,set(range(3,36))|{38},''))==sorted(words)
    print('3 by 13 join. All three paths account for 35 cells. The two fixed pairs account for the rest.')
    pairs=[]
    for title,w in zip('ABC',words):
        seq,top=pathlabels(board,2,w,(6,5,3))
        assert set(seq)==set(range(39))-{0,1,36,37}
        ordinary=top==[board[i] for i in seq]
        assert ordinary==(title=='A')
        pairs.append({tuple(sorted(edge)) for edge in zip(seq,seq[1:])})
        print(title,w,'ordinary at port pose',ordinary)
    return board,pairs

def picture(board,pairs):
    lines=[r"""\documentclass[11pt,border=2pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern,tikz}
\definecolor{navy}{HTML}{153B57}
\definecolor{rust}{HTML}{AE4209}
\begin{document}
\begin{tikzpicture}[x=8.1mm,y=-5.7mm,line cap=round,font=\sffamily]"""]
    add=lines.append
    def at(i):
        return '(%d,%d)'%(i%3,i//3)
    for j,edges in enumerate(pairs):
        add(r'\begin{scope}[shift={(%s,0)}]'%(j*5.2))
        add(r'\node[font=\sffamily\small] at (1,-1.11) {%s};'%(['A. Ordinary rolls','B. With resets','C. With resets'][j]))
        for i in range(4):
            add(r'\draw[black!18] (%s,-.5)--(%s,12.5);'%(i-.5,i-.5))
        for i in range(14):
            add(r'\draw[black!18] (-.5,%s)--(2.5,%s);'%(i-.5,i-.5))
        for a,b in [(0,1),(36,37)]:
            add(r'\draw[black!55,line width=1.4pt] %s--%s;'%(at(a),at(b)))
        for a,b in sorted(edges):
            spec='navy,line width=1.45pt' if (a,b) in pairs[0] else 'rust,line width=2.6pt'
            add(r'\draw[%s] %s--%s;'%(spec,at(a),at(b)))
        for i,d in enumerate(board):
            spec='fill=navy,text=white' if i in [2,38] else 'fill=white,text=black'
            add(r'\node[circle,%s,inner sep=.65pt,font=\sffamily\small] at %s {%d};'%(spec,at(i),d))
        add(r'\end{scope}')
    add(r'\end{tikzpicture}')
    add(r'\end{document}')
    Path(__file__).with_suffix('.tex').write_text('\n'.join(lines)+'\n',encoding='utf-8')

if __name__=='__main__':
    small()
    board,pairs=three()
    if '--tex' in sys.argv:picture(board,pairs)

