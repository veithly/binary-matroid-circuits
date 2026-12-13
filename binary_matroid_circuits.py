"""Exact circuits and dependencies for bit-packed columns over GF(2)."""

from operator import index


def _columns(columns):
    xs = tuple(map(index, columns))
    if any(x < 0 for x in xs):
        raise ValueError("columns must be nonnegative bit masks")
    return xs


def _reduce_with_witness(xs):
    pivots = {}
    kernel = []
    for j, x in enumerate(xs):
        witness = 1 << j
        while x:
            p = x.bit_length() - 1
            if p not in pivots:
                pivots[p] = (x, witness)
                break
            imm, used = pivots[p]
            x ^= imm
            witness ^= used
        else:
            kernel.append(witness)
    return pivots, kernel


def kernel_basis(columns):
    """Return independent index masks spanning the zero-XOR subsets."""
    return tuple(_reduce_with_witness(_columns(columns))[1])


def fundamental_circuits(columns):
    """Relative to the greedily chosen basis, return each nonbasis circuit."""
    # Each output consists of one rejected column and its unique expression
    # in the independent accepted columns. The expression persists at exit.
    return kernel_basis(columns)


def _positions(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def _minimal_dependency(xs, mask):
    pivots = {}
    remaining_defects = 1
    for j in _positions(mask):
        x = xs[j]
        while x:
            p = x.bit_length() - 1
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
        else:
            remaining_defects -= 1
            if remaining_defects < 0:
                return False
    # When mask is a nonzero dependency, rank is at most |mask|-1.
    # Rank defect one makes that dependency uniquely nonzero on its support.
    return remaining_defects == 0


def circuits(columns, *, max_nullity=22):
    """Yield masks for all nonempty inclusion-minimal zero-XOR subsets.

    Enumeration uses 2**nullity - 1 kernel words, irrespective of rank.
    Set max_nullity=None to explicitly disable the exponential-work limit.
    """
    xs = _columns(columns)
    basis = _reduce_with_witness(xs)[1]
    if max_nullity is not None:
        limit = index(max_nullity)
        if limit < 0:
            raise ValueError("max_nullity must be nonnegative")
        if len(basis) > limit:
            raise ValueError("nullity exceeds the enumeration limit")
    word = 0
    for i in range(1, 1 << len(basis)):
        # Consecutive reflected Gray indices differ at the least set bit of i.
        word ^= basis[(i & -i).bit_length() - 1]
        if _minimal_dependency(xs, word):
            yield word
