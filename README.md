# Binary matroid circuits

Dependency-free Python for finding the inclusion-minimal nonempty subsets
of binary columns whose XOR is zero. Columns are arbitrary-size Python
integers, with one bit per row. Returned masks use one bit per column.

```python
from binary_matroid_circuits import circuits, kernel_basis

columns = [0b001, 0b010, 0b011]
assert kernel_basis(columns) == (0b111,)
assert list(circuits(columns)) == [0b111]
```

- `kernel_basis` uses Gaussian elimination with exact witness masks.
- `fundamental_circuits` returns the circuits of the greedy basis.
- `circuits` visits kernel words in Gray-code order and tests whether the
  columns in each support have rank defect exactly one. This handles
  zero and repeated columns. It is exponential in the nullity, not the
  rank; the default nullity limit is 22. Increase it only deliberately.

Run `python3 -m unittest -v`. MIT licensed.
