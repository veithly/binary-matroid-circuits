import random
import unittest
from functools import reduce
from operator import xor

from binary_matroid_circuits import circuits, fundamental_circuits, kernel_basis


def brute(columns):
    minimal = []
    for w in range(1, 1 << len(columns)):
        if reduce(xor, (v for i, v in enumerate(columns) if w >> i & 1), 0) == 0:
            if not any((w & m) == m for m in minimal):
                minimal.append(w)
    return set(minimal)


class TestCircuits(unittest.TestCase):
    def test_empty_and_independent(self):
        self.assertEqual(list(circuits([])), [])
        self.assertEqual(list(circuits(1 << i for i in range(100))), [])

    def test_loops_and_parallel_columns(self):
        self.assertEqual(set(circuits([0, 7, 7, 7, 0])), {1, 16, 6, 10, 12})

    def test_nonfundamental_circuit(self):
        values = [1, 2, 4, 3, 5]
        self.assertEqual(set(fundamental_circuits(values)), {11, 21})
        self.assertEqual(set(circuits(values)), {11, 21, 30})

    def test_kernel_masks_span_all_dependencies(self):
        values = [3, 5, 6, 7, 1, 2, 0, 3]
        b = kernel_basis(values)
        span = {0}
        for x in b:
            old = len(span)
            span |= {y ^ x for y in span}
            self.assertEqual(len(span), old*2)
        self.assertEqual(span, {k for k in range(1 << len(values))
            if reduce(xor, (v for i, v in enumerate(values) if k >> i & 1), 0) == 0})

    def test_random_against_exhaustive(self):
        rng = random.Random(192037)
        for n in range(10):
            for _ in range(80):
                xs = [rng.getrandbits(rng.randrange(0, 10)) for _ in range(n)]
                out = list(circuits(xs))
                self.assertEqual(len(out), len(set(out)))
                self.assertEqual(set(out), brute(xs))
                self.assertTrue(set(fundamental_circuits(xs)) <= set(out))

    def test_validation_and_work_limit(self):
        with self.assertRaises(ValueError):
            kernel_basis([2, -1])
        with self.assertRaises(TypeError):
            kernel_basis([1.0])
        with self.assertRaises(ValueError):
            list(circuits([0] * 9, max_nullity=8))
        self.assertEqual(set(circuits([0] * 4, max_nullity=None)), {1, 2, 4, 8})

    def test_high_bit_indices(self):
        xs = [1 << i for i in range(200)] + [1 << 199 | 1 << 71]
        self.assertEqual(list(circuits(xs)), [(1 << 200) | (1 << 199) | (1 << 71)])


if __name__ == "__main__":
    unittest.main()
