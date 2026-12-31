"""Cross-check Appendix A without using the compiler's matching or trace routines.

The compiler supplies only the objects under test. We recover the open ends
of each local program by disjoint sets. Expected pairs come from the disks
of the *chosen* graph. For a whole diagram we count missing predecessors
and directed cycles avoiding the cut, without forming the split graph.
"""

if __name__ == "__main__" and not __debug__:
    raise SystemExit("Run without -O or -OO.")

from itertools import product
from math import isqrt
import mesh

class Strands:
    """Nodes are distinct ends. A redundant union closes one circle."""
    def __init__(self, width, free=()):
        self.parent = list(range(width))
        self.lane = list(range(width))
        self.circles = 0
        for j in range(0, width, 2):
            assert (j in free) == (j+1 in free)
            if j not in free:
                self.link(j, j+1)

    def root(self, v):
        p = self.parent
        while v != p[v]:
            p[v] = p[p[v]]
            v = p[v]
        return v

    def link(self, x, y):
        a, b = self.root(x), self.root(y)
        if a == b:
            self.circles += 1
        else:
            self.parent[a] = b

    def apply(self, operations, bits):
        for j, g in operations:
            switch = g in bits
            size = 5 if switch else 6
            top = self.lane[j:j+size]
            assert len(top) == size
            first = len(self.parent)
            bot = list(range(first, first+size))
            self.parent.extend(bot)
            self.lane[j:j+size] = bot
            if switch:
                # Four alternating rungs. Track the one through strand
                # and two adjacent pairs at each end of the switch.
                rung = 0 if bits[g] == 0 else 4
                other = 4-rung
                self.link(top[rung], bot[other])
                for a,k in ((top,rung), (bot,other)):
                    rem = a[:k] + a[k+1:]
                    self.link(rem[0],rem[1])
                    self.link(rem[2],rem[3])
            else:
                assert g in 'ABCD'
                if g in 'BD':
                    top,bot = top[::-1],bot[::-1]
                if g in 'CD':
                    top,bot = bot,top
                self.link(top[0],top[1])
                self.link(top[4],top[5])
                self.link(bot[0],bot[3])
                self.link(bot[1],bot[2])
                self.link(top[2],bot[4])
                self.link(top[3],bot[5])

    def check(self, pairs):
        used = set()
        for u,v in pairs:
            r = self.root(u)
            assert r == self.root(v) and r not in used
            used.add(r)
        assert self.circles == 0
        assert len(used) == sum(u == v for u,v in enumerate(self.parent))

def disk_pairs(shape, cut, setting):
    """Contract the selected Y into the departure disk. Ignore the switch pins."""
    dirs = [i for i,t in enumerate(shape) if t != '.']
    if not dirs:
        return []
    if '*' in shape:
        a,b = dirs
        return [((a,i),(b,3-i)) for i in range(4)]
    # Number contacts clockwise around the site, two contacts per bundle.
    outs = [i for i in dirs if shape[i]=='o']
    ins = [i for i in dirs if shape[i]=='i']
    ins.sort(key=lambda i:(i-outs[0])%4)
    outs.sort(key=lambda i:(i-ins[0])%4)
    choice = outs[-1] if setting==0 else outs[0]
    disks = {}
    for i in dirs:
        for j in (0,1):
            if i in ins:
                d = 'main' if ins.index(i)==j else 'copy'
            elif i==choice:
                d = 'departure' if cut else 'main'
            else:
                d = ('stub',i,j)
            disks.setdefault(d,[]).append(((i,2*j),(i,2*j+1)))
    return [(right, contacts[(k+1)%len(contacts)][0])
            for contacts in disks.values() for k,(_,right) in enumerate(contacts)]

def programs():
    cases = 0
    for s in map(''.join,product('.io*',repeat=4)):
        if s!='....' and not (s.count('*')==2 and s.count('.')==2) and not (
            '*' not in s and 'i' in s and 'o' in s and s.count('.') in (1,2)):
            continue
        for cut in ([False,True] if 'i' in s else [False]):
            t,seq,d = mesh.cell(s,cut)
            _,ops,_ = mesh.compile_list(t,seq)
            for bit in range(2 if s.count('o')==2 else 1):
                a = Strands(40, range(t))
                a.apply(ops,{'S':bit})
                order = [(i,k) for i in (3,0,1) if s[i]!='.' for k in range(4)]
                assert t==len(order)
                labels = dict(zip(order,range(t)))
                if d:
                    labels.update({(2,k):a.lane[3-k] for k in range(4)})
                want = [(labels[u],labels[v]) for u,v in disk_pairs(s,cut,bit)]
                a.check(want+[(a.lane[j],a.lane[j+1]) for j in range(d,40,2)])
                cases += 1
    assert cases == 103
    for x,y in product((0,4,8),repeat=2):
        a = Strands(80,set(range(x)) | set(range(40,40+y)))
        a.apply(mesh.seam(x,y),{})
        q = a.lane
        want = [(j,q[j]) for j in range(x)] + [(40+j,q[44+j]) for j in range(y)]
        want += [(q[x+j],q[43-j]) for j in range(4)]
        want += [(q[j],q[j+1]) for j in (*range(x+4,40,2),*range(44+y,80,2))]
        a.check(want)
    count = 0
    for width in range(16,257,8):
        for j in range(0,width,8):
            a = Strands(width,(j,j+1))
            for band in mesh.final_bands(width):
                a.apply(band,{})
            for i in range(0,width,2):
                a.link(a.lane[i],a.lane[i+1])
            a.check([(j,j+1)])
            count += 1
    print("Disk and strand tests:",cases,"site settings, 9 seams,",count,"closing positions")

D = ((-1,0),(0,1),(1,0),(0,-1))
def direction(v,u):
    return D.index((u[0]-v[0],u[1]-v[1]))

def geometry():
    # Overload the fold with every grid edge. Degree four is deliberate
    # here, where we check geometry only, without using a site program.
    count = edges = 0
    for h,w in product(range(1,13),range(1,41)):
        if h>w:
            continue
        for height,width in sorted({(h,w),(w,h)}):
            V = set(product(range(height),range(width)))
            A = set()
            for y,x in V:
                for u in ((y,x+1),(y+1,x)):
                    if u in V:
                        A.add((u,(y,x)) if (x+y)%2 else ((y,x),u))
            cells,labels,(r,c) = mesh.fold(V,A)
            L = isqrt(h*w-1)+1
            assert r<=L and c<=4*L
            assert set(labels.values())==V and len(labels)==len(V)
            assert all(0<=i<r and 0<=j<c for i,j in cells)
            used = set(labels)
            seen = set()
            rotation = {p: ((height>width)+2*((p[0]//h)%2))%4 for p in labels}
            for p,v in labels.items():
                for d,ch in enumerate(cells[p]):
                    if ch != 'o':
                        continue
                    start = d
                    u = p
                    while True:
                        delta = D[d]
                        u = (u[0]+delta[0],u[1]+delta[1])
                        incoming = (d+2)%4
                        if u in labels:
                            assert cells[u][incoming]=='i'
                            break
                        assert u not in used and cells[u][incoming]=='*'
                        used.add(u)
                        d, = [i for i,t in enumerate(cells[u]) if t=='*' and i!=incoming]
                    target = labels[u]
                    assert start==(direction(v,target)+rotation[p])%4
                    assert incoming==(direction(target,v)+rotation[u])%4
                    seen.add((v,target))
            assert seen==A and used==set(cells)
            count += 1
            edges += len(A)
    print("Dense folds:",count,"rectangles,",edges,"edges traced")

def prediction(V,A,cut,bits):
    # For the original successor function, count missing images and
    # cycles that persist after the cut vertex loses its outgoing edge.
    f = {}
    for v in V:
        targets = [u for x,u in A if x==v]
        if len(targets)==2:
            u, = [x for x,q in A if q==v]
            first = direction(v,u)
            targets.sort(key=lambda q:(direction(v,q)-first)%4)
            f[v] = targets[0 if bits[v] else 1]
        else:
            f[v], = targets
    missing = len(V-set(f.values()))
    done = {cut}
    cycles = 0
    for v in V:
        path = set()
        while v not in done and v not in path:
            path.add(v)
            v = f[v]
        cycles += (v in path)
        done.update(path)
    return 1+2*(missing+cycles)

def global_tests():
    V,A = mesh.chain(1)
    binary = sorted(v for v in V if sum(x==v for x,u in A)==2)
    counts = []
    for cut in (min(V),binary[-1]):
        for span in (None,2):
            w,ops = mesh.compile_mesh(V,A,cut,span)
            flat = [item for band in ops+mesh.final_bands(w) for item in band]
            assert sorted(g for _,g in flat if isinstance(g,tuple))==binary
            for b in product((0,1),repeat=len(binary)):
                bits = dict(zip(binary,b))
                a = Strands(w)
                a.apply(flat,bits)
                for j in range(0,w,2):
                    a.link(a.lane[j],a.lane[j+1])
                assert a.circles==prediction(V,A,cut,bits)
                counts.append(a.circles)
    assert len(counts)==64 and counts.count(1)==8
    print("Successor prediction:",len(counts),"settings across four layouts,",
          {v:counts.count(v) for v in sorted(set(counts))})

if __name__=='__main__':
    programs()
    geometry()
    global_tests()
