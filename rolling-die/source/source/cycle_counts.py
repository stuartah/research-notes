"""Count ordinary cycles of either die and grid cycles with allowed edges.

Only the input arrays and the directions used to reconstruct the corrected
array come from the example files. Both counting routines are separate.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import product
from cycles_2012 import BOARD, PALVOLGYI, POSTED, trace
from examples import labels12


def ordinary(board, south):
    """Count from the northwest corner, going east. No reset at the end."""
    h, w = len(board), len(board[0])
    assert h >= 2 and w >= 2 and all(len(row) == w for row in board)
    labels = list(map(int, ''.join(board)))
    # E, S, W, N in this order, using (top, east, south) as coordinates.
    def moves(t, e, s):
        return ((7-e, t, s), (7-s, e, t), (e, 7-t, s), (s, e, 7-t))

    orbit = {(1, 2, south)}
    while True:
        more = {q for p in orbit for q in moves(*p)} - orbit
        if not more:
            break
        orbit.update(more)
    assert len(orbit) == 24
    edges = {}
    for i, t in enumerate(labels):
        y, x = divmod(i, w)
        possible = (x+1 < w, y+1 < h, x > 0, y > 0)
        for p in orbit:
            if p[0] == t:
                edges[i, p] = [(j, q) for ok, j, q in
                               zip(possible, (i+1, i+w, i-1, i-w), moves(*p))
                               if ok and q[0] == labels[j]]
    # A cycle can never visit a state with fewer than two live neighbors.
    while True:
        live = {v for v in edges if len(edges[v]) >= 2}
        if len(live) == len(edges):
            break
        edges = {v: [z for z in edges[v] if z in live] for v in live}

    # Project to cells. Every incident edge at a degree-two cell is
    # mandatory. Propagate these choices before searching the state graph.
    nbr = [set() for _ in labels]
    must = [set() for _ in labels]
    for (i, _), adj in edges.items():
        nbr[i].update(v[0] for v in adj)
    while True:
        changed = False
        for i, adj in enumerate(nbr):
            if len(adj) < 2 or len(must[i]) > 2:
                return 0
            if len(adj) == 2 and adj != must[i]:
                for j in adj:
                    must[i].add(j)
                    must[j].add(i)
                changed = True
            if len(must[i]) == 2 and adj != must[i]:
                for j in adj - must[i]:
                    adj.remove(j)
                    nbr[j].remove(i)
                changed = True
        if not changed:
            break

    def visit(start, prev, v, used):
        i = v[0]
        if i == w:
            return int(used == (1 << (h*w))-1 and start in edges[v]
                       and must[i] <= {prev, 0})
        return sum(visit(start, i, u, used | (1 << u[0])) for u in edges[v]
                   if u[0] in nbr[i] and not used & (1 << u[0])
                   and must[i] <= {prev, u[0]})

    return sum(visit(start, 0, v, 3) for start in edges if start[0] == 0
               for v in edges[start] if v[0] == 1)


def grid(h, w, colors=None):
    """Count unoriented cycles once by pairing ends across a moving cut.

    Each pair consists of two frontier edges joined by a path on the
    processed side. Slots 0,...,w-1 point down, slot w points right.
    A stored value of -1 means that no edge crosses at that slot.
    """
    def allowed(i, j):
        return colors is None or colors[i] != colors[j]

    empty = (-1,) * (w+1)
    ways = {empty: 1}
    for y, x in product(range(h), range(w)):
        i = y*w+x
        down = y+1 < h and allowed(i, i+w)
        right = x+1 < w and allowed(i, i+1)
        new = defaultdict(int)
        for state, count in ways.items():
            a, b = state[x], state[w]
            p = list(state)
            p[x] = p[w] = -1
            if a < 0 and b < 0:
                if down and right:
                    p[x], p[w] = w, x
                    new[tuple(p)] += count
            elif min(a, b) < 0:
                # One end moves through the cell to either available exit.
                z = max(a, b)
                for ok, u in ((down, x), (right, w)):
                    if ok:
                        p[u], p[z] = z, u
                        new[tuple(p)] += count
                        p[u] = -1
            elif a == w:
                if i == h*w-1:
                    assert tuple(p) == empty
                    new[empty] += count
            else:
                p[a], p[b] = b, a
                new[tuple(p)] += count
        ways = new
    return ways.get(empty, 0)


def main():
    fixed = trace(18, 13, (3, 5, 6), PALVOLGYI[0])[0]
    k = 15*13+2
    assert fixed[k] == '5'
    posted = fixed[:k] + '4' + fixed[k+1:]
    assert sha256(posted.encode('ascii')).hexdigest() == POSTED
    def rows(s):
        return [s[j:j+13] for j in range(0, len(s), 13)]

    print('Ordinary cycles | (top, east, south) = (1,2,3) / (1,2,4)')
    for name, board, expected in [('Figure 2', labels12, (2, 0)),
                                  ('De Biasi', BOARD, (0, 2)),
                                  ('Pálvölgyi posted', rows(posted), (0, 0)),
                                  ('Pálvölgyi corrected', rows(fixed), (0, 2))]:
        pair = tuple(ordinary(board, s) for s in (3, 4))
        swapped = [r.translate(str.maketrans('34', '43')) for r in board]
        assert pair == expected, (name, pair)
        assert tuple(ordinary(swapped, s) for s in (3, 4)) == pair[::-1]
        print(name, *pair)
    colors = [min(t, 7-t) for t in map(int, ''.join(labels12))]
    free = grid(12, 12, colors)
    print('Figure 2, arbitrary spins:', free)
    assert free == 317
    for n, expected in enumerate((1, 6, 1072, 4638576, 467260456608), 1):
        answer = grid(2*n, 2*n)
        print('Grid of side', 2*n, 'unrestricted:', answer)
        assert answer == expected


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    main()
