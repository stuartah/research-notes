"""Finite row restrictions and split-count checks retained from the earlier edition."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import exp


def character(q, u):
    return -1 if (q & u).bit_count() % 2 else 1


def restriction_fibers():
    answers = []
    for s in range(2, 5):
        # Larger affine row space has dimension 2 and constant vector (1,0).
        # Restriction retains first dual coordinate; kernel is the second bit.
        # Target Q is an arbitrary unsplit index with q(1)=1.
        target = tuple((1, 0)[b] for _ in range(s) for b in (0, 1))
        lifts = []
        common_count = Counter()
        for kernel_bits in product((0, 1), repeat=2 * s):
            lifted = tuple(target[i] | (kernel_bits[i] << 1)
                           for i in range(2 * s))
            pair_sums = [lifted[2 * a] ^ lifted[2 * a + 1]
                         for a in range(s)]
            if len(set(pair_sums)) == 1:
                lifts.append(lifted)
                common_count[pair_sums[0]] += 1
        assert len(lifts) == 2 ** (s + 1)
        assert set(common_count) == {1, 3}
        assert set(common_count.values()) == {2 ** s}
        # Equal Fourier coefficients on this fiber attain Cauchy--Schwarz.
        # Coefficients normalized to 1/number_of_lifts make the larger
        # bounded function a product of (1+character)/2; restricted norm is 1.
        larger_mass = F(1, len(lifts))
        restricted_mass = F(1)
        assert restricted_mass / larger_mass == 2 ** (s + 1)
        # Direct Fourier inversion additionally verifies range and restriction.
        # Enumerate all free-shift arrays when s <= 3.
        if s <= 3:
            for shifts in product(range(4), repeat=2 * s):
                val = F(sum(product_char(index, shifts) for index in lifts), len(lifts))
                assert abs(val) <= 1
            for shifts in product(range(2), repeat=2 * s):
                val = F(sum(product_char(index, shifts) for index in lifts), len(lifts))
                assert val == product_char(target, shifts)
        answers.append({"s": s, "lift_count": len(lifts),
                        "lifts_per_label": 2 ** s, "sharp_factor": str(restricted_mass / larger_mass)})
    return answers




def product_char(index, shifts):
    result = 1
    for q, u in zip(index, shifts):
        result *= character(q, u)
    return result



def odd_split_telescoping():
    # All 2^16 leaf Fourier assignments on the (2s)-ary depth-two tree.
    # H has dimension one and q_root(1)=1, exactly the odd root condition.
    s, m, d = 2, 2, 4
    valid = 0
    max_exact = F(0)
    mu = F(1, 4)
    retention = 1 - mu / d
    for leaves in product((0, 1), repeat=16):
        levels = [None, None, leaves]
        good = True
        for depth in (1, 0):
            children = levels[depth + 1]
            nodes = []
            for offset in range(0, len(children), 2 * s):
                sums = [children[offset + 2 * g] ^ children[offset + 2 * g + 1]
                        for g in range(s)]
                if len(set(sums)) != 1:
                    good = False
                    break
                nodes.append(sums[0])
            if not good:
                break
            levels[depth] = nodes
        if not good or levels[0][0] != 1:
            continue
        valid += 1
        nonzero = [sum(level) for level in levels]
        weight = nonzero[-1]
        assert weight >= d
        failures = []
        for depth in (0, 1):
            count = 0
            children = levels[depth + 1]
            for node_index, common in enumerate(levels[depth]):
                offset = 2 * s * node_index
                for g in range(s):
                    pair = tuple(children[offset + 2 * g:offset + 2 * g + 2])
                    if pair not in ((common, 0), (0, common)):
                        count += 1
                        break
            failures.append(count)
            assert count <= nonzero[depth + 1] - s * nonzero[depth]
        average_split_count = sum(F(failures[j], s ** j) for j in range(m)) / m
        telescoped = F(s, m) * (F(weight, d) - 1)
        assert average_split_count <= telescoped
        exact = retention ** (2 * weight) * average_split_count
        max_exact = max(max_exact, exact)
        # Here exp is reported solely as an illustrative decimal. The finite
        # assertion uses the stronger exact rational retention/telescoping bound.
        assert exact <= retention ** (2 * weight) * telescoped
    assert valid == 1024
    return {"valid_odd_indices": valid,
            "maximum_exact_average_projection_loss": str(max_exact),
            "maximum_exact_average_projection_loss_decimal": float(max_exact),
            "analytic_upper_bound_decimal": s * exp(-2 * float(mu)) / (2 * exp(1) * m * float(mu))}

