"""A reader's check of Figures 8 and 9. Standard Python with assertions on.

The first check takes the drawn matching in the cut-open annulus as input.
It tests adjacency at each removal, the terminal order, and the induced
connections after physically composing all join templates for both settings.
The second check rebuilds all eight directed cycles in the three-block chain.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product
from mesh import K, DIR, cell, local, compile_list, chain
from check_mesh import trace

def outer_site():
    north = ['n'+str(i) for i in range(4)]
    east = ['e'+str(i) for i in range(4)]
    out = ['d'+str(i) for i in range(4)]
    exterior = north + east + out[::-1]
    pins = [3,2,1,0,9,8,7,6,5,4]
    red = [('d0',3),('n2','n3'),('d1',2),('d2',1),('d3',0),
           ('e3',9),('e2',8),('e1',7),('e0',6),('n1',5),('n0',4)]
    names = dict(zip(exterior,range(12)))
    names.update({i:16+i for i in pins})
    drawn = {names[a]:names[b] for x,y in red for a,b in ((x,y),(y,x))}
    assert local('ioo.') == drawn
    t,seq,d = cell('ioo.')
    assert (t,d) == (8,4)
    assert seq[:10] == [('b',j) for j in range(8,18)]
    assert seq[10:12] == [('s',18,'S'),('d',12)]
    word = exterior + pins
    print('Boundary and pins:',*word)
    for a,b in red:
        j = word.index(a)
        assert word[j:j+2] == [a,b]
        assert seq.pop(12) == ('d',j)
        del word[j:j+2]
    assert word == [] and len(seq) == 12
    print('Adjacent removals:',*['(%s,%s)'%(i,j) for i,j in red])
    t,seq,d = cell('ioo.')
    end,ops,peak = compile_list(t,seq)
    assert (end,peak) == (4,28)
    print('Reserved suffix:',*out,'  Peak active ends:',peak)
    left = [(0,5),(1,2),(3,4),(6,7),(8,9)]
    right = [(4,9),(0,1),(2,3),(5,6),(7,8)]
    for setting,pairs in enumerate([left,right]):
        # Link terminal names via the fixed drawing and each switch matching.
        fixed = {x:y for i,j in red for x,y in ((i,j),(j,i))}
        goal = [(fixed[i],fixed[j]) for i,j in pairs] + [('n2','n3')]
        inp = {i: -i-1 for i in range(t)}
        g,loops = trace(K,ops,{'S':setting},inp)
        val = dict(zip(north+east,inp.values()))
        val.update(dict(zip(out,range(4))))
        assert loops == 0 and all(g[val[a]] == val[b] for a,b in goal)
        assert all(g[i] == (i^1) for i in range(4,K))
        print(('Left','Right')[setting],*['%s-%s'%(a,b) for a,b in goal])

def three_blocks():
    # Reconstruct the path words in source coordinates (row, column).
    V,E = chain(3)
    assert len(V) == 64 and len(E) == 76
    assert {i for i,j in V} == set(range(-2,4))
    assert {j for i,j in V} == set(range(16))
    seen = set()
    for choices in product(['SSSWWWNNEENWW','WWSEESSWWWNNN'],repeat=3):
        p = [(0,15)]
        for c in 'WWW'.join(choices) + 'NN' + 'E'*15 + 'SS':
            y,x = p[-1]
            i,j = DIR['NESW'.index(c)]
            p.append((y+i,x+j))
        assert p[0] == p[-1] and len(p) == len(V)+1 and set(p) == V
        arcs = frozenset(zip(p,p[1:]))
        assert arcs <= E
        seen.add(arcs)
    assert len(seen) == 8 and set.union(set(),*seen) == E
    print('Three blocks: 6 by 16, 64 vertices, 76 arcs, eight distinct tours displayed by the choices.')
if __name__=='__main__':
    outer_site()
    three_blocks()
