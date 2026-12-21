# Partition Closure

A dependency-free Python 3.9+ tool for finite partition lattices. It answers atom coverage, full generation, and membership in a generated lattice without listing all its elements.

```python
from partition_closure import atom_coverage, generates_partition_lattice

generators = [
    ((0, 2), (1,), (3,)),
    ((1, 2), (0,), (3,)),
    ((0, 3), (1,), (2,)),
    ((1, 3), (0,), (2,)),
]
assert (0, 1) in atom_coverage(4, generators)
assert generates_partition_lattice(4, generators)
```

A partition is an iterable of nonempty blocks; its points must be precisely the distinct integers `0, …, n-1`. Block and point order are insignificant. Inputs may be one-shot iterables. Invalid inputs raise `ValueError`.

- `atom_coverage(n, generators)` returns a frozenset of pairs whose pair-only merge is generated.
- `generates_partition_lattice(n, generators)` tests full generation.
- `in_generated_closure(n, generators, query)` tests if a specific partition is generated.
- `pair_requirements(n, generators)` reports the smallest equivalence containing each pair in the **bounded** closure, where both extreme partitions are adjoined.

The first three functions use the ordinary closure under binary meet and join, with no constants adjoined. An empty generator family therefore generates nothing, even on zero or one point.

## How it works

For each pair `(a,b)`, start with the meet of the generators that already join it (the indiscrete partition if none do). Repeatedly intersect this requirement with the join of the requirements for `(a,c)` and `(c,b)`. This suffices for paths of any length. The resulting table describes all bounded generated partitions: whenever a partition joins a pair, it must contain that pair's entire requirement. Conversely, a partition passing this test is the join of its own pair requirements. The table only loses pair memberships, so for `m = n(n-1)/2` there are at most `m(m-1)` strict changes. No claim is made that very large instances are cheap.

Run the independent enumerative tests with:

```sh
python -m unittest -v
```

MIT licensed.
