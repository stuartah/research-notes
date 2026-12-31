"""Verify the two historical examples discussed in Section 1.

M. De Biasi, Rolling a Cube can be Tricky, v0.03 (May 2012), p. 4,
Proposition 3.1, Figure 4 (upper, then lower drawing).
https://www.nearly42.org/vdisk/cstheory/rollingcubenpc3.pdf#page=4

D. Pálvölgyi (domotorp), MathOverflow answer 89493, February 2012.
https://mathoverflow.net/a/89493
The row 16, column 3 correction is also recorded by gavenren.
https://github.com/We-Solve/research/issues/60

The move lists are our transcriptions, starting east from the upper
left and including the closing move. A letter gives a compass direction
and a following number gives its run length (default one). The 96-turn
count is our observation. No image files or network access are needed.
Use Python 3.10 or later with assertions enabled.
"""
from collections import Counter
from hashlib import sha256
import re


PALVOLGYI = (
    (
        'ES3EN3E3SW2SE3N2E6SW5SE5S13W5SE5SW6N2W3SE2SW3N3WS3WN8ES4E2SE8N5WS4WNWSW2'
        'NENW2S2WNW2N3ES2ENE4SEN2W5NE5N2WSW4NWS2WN3E2NES2E2NWNE2SENES4EN5W8SW2S4W'
        'N8'
    ),
    (
        'ES3EN3E3SW2SE3N2E6SW5SE5S6WN5W8SW2S4EN3E2NES2E2NWNE2SENES4WN2WSW4NWS2E5S'
        'W5S2ENE4SEN2ES4WNWSW2NENW2S2WNW2N3WS4E2SE8N5ES6W5SE5SW6N2W3SE2SW3N3WS3WN'
        '17'
    ),
)
DE_BIASI = (
    (
        'E29S8WN7WS7WN7W2SES2WNWS2E2SWSESW10NE8NWN4ENW8SE6S4W6NENESE3N2WSWNW3SWNW'
        '3SWNWS2E3NESESW6N4E6NW8SES4WSE8SW10NENWNE2N2WSWN2ENW2S7WN7WS7WN8'
    ),
    (
        'E14SW8SES4WSE8NW6N4E6SW3SWNWS2E3NESENESENESE3N2WSWNW3NE6S4W6SE8NWN4ENW8N'
        'E14S8WN7WS7WN7W2SES2WNWS2E2SWSESW21NENWNE2N2WSWN2ENW2S7WN7WS7WN8'
    ),
)

# SHA-256 of the 234 top digits in the MathOverflow array, in reading order
# (no spaces or newlines). This compares the lettering independently of
# the two walks. It does not incorporate our reading of row 16, column 3.
POSTED = "c0dd6e257ef780857084a06980676aaddf429a3c2038b2775d30c009469080c9"
STEP = {"N": (-1, 0), "E": (0, 1), "S": (1, 0), "W": (0, -1)}


def move(pose, direction):
    top, east, south = pose
    return {
        "N": (south, east, 7 - top),
        "E": (7 - east, top, south),
        "S": (7 - south, east, top),
        "W": (east, 7 - top, south),
    }[direction]



# Digits read across the nine rows of Figure 4.
BOARD = (
    "413641364136413641364136413641",
    "223364265126512245324532136622",
    "366262463146314146314631232336",
    "554433655466215542331553661155",
    "411512214553533665655142245441",
    "223363122364112244136224636622",
    "366253463146314146314631652336",
    "554451562156215542354235451155",
    "411541364136413641364136415441",
)


def trace(height, width, start, code):
    """Reconstruct the labeling, the edges and the directions in visit order."""
    assert re.fullmatch(r"(?:[NESW][1-9]?[0-9]?)+", code)
    word = "".join(c * int(k or 1) for c, k in re.findall(r"([NESW])([0-9]*)", code))
    assert len(word) == height * width
    cell, pose = (0, 0), start  # pose lists top, east, south
    labels, edges = {}, set()
    for direction in word:
        y, x = cell
        assert 0 <= y < height and 0 <= x < width and cell not in labels
        labels[cell] = pose[0]
        dy, dx = STEP[direction]
        dest = y + dy, x + dx
        edges.add(tuple(sorted((cell, dest))))
        cell, pose = dest, move(pose, direction)
    assert cell == (0, 0) and pose == start
    assert len(edges) == len(labels) == height * width
    return "".join(str(labels[v]) for v in sorted(labels)), edges, word


def horizontal_runs(edges, h, w):
    """Count the left endpoints of nonempty horizontal runs, row by row."""
    return [sum(((y, x), (y, x + 1)) in edges and
                ((y, x - 1), (y, x)) not in edges
                for x in range(w - 1)) for y in range(h)]


def direction_changes(word):
    """Classify the change at every vertex, starting with last move to first."""
    compass = "NESW"
    return Counter((compass.index(b) - compass.index(a)) % 4
                   for a, b in zip(word[-1:] + word[:-1], word))


def de_biasi():
    expected = [[1, 6, 6, 6, 7, 6, 6, 4, 6], [2, 6, 6, 6, 7, 6, 6, 4, 5]]
    cycles = []
    for name, code, row in zip(("upper", "lower"), DE_BIASI, expected):
        labels, edges, word = trace(9, 30, (4, 6, 5), code)
        assert labels == "".join(BOARD)
        cycles.append(edges)
        counts = horizontal_runs(edges, 9, 30)
        assert counts == row
        change = direction_changes(word)
        assert change == {0: 174, 1: 50, 3: 46}
        turns = 2 * sum(counts)
        assert turns == change[1] + change[3] == 96
        print("De Biasi,", name, "| all 270 labels match, full pose restored")
        print("  Horizontal runs by row:", *counts, "| total", sum(counts))
        print("  Right:", change[1], "| left:", change[3], "| turns:", turns)
    delta = len(cycles[0] ^ cycles[1])
    assert delta == 18
    print("  Symmetric difference:", delta, "edges")


def palvolgyi():
    first, second = (trace(18, 13, (3, 5, 6), code) for code in PALVOLGYI)
    labels = first[0]
    assert labels == second[0] and len(first[1] ^ second[1]) == 20
    i = (16 - 1) * 13 + (3 - 1)
    assert (labels[i + 26], labels[i + 13], labels[i]) == ("2", "1", "5")
    # Both cycles use this vertical segment, possibly in reverse order.
    for _, edges, _ in (first, second):
        assert {((15, 2), (16, 2)), ((16, 2), (17, 2))} <= edges
    printed = labels[:i] + "4" + labels[i + 1:]
    assert sha256(printed.encode("ascii")).hexdigest() == POSTED
    print("Pálvölgyi | 234 cells, full pose restored, two distinct cycles")
    print("  Row 16, column 3 from the upper left: both give 5, printed 4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are checked.")
    de_biasi()
    palvolgyi()
