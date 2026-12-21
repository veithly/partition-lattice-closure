"""Exact finite partition-lattice generation via pair requirements."""
from functools import lru_cache
from itertools import combinations

__all__ = [
    "atom_coverage", "generates_partition_lattice",
    "in_generated_closure", "pair_requirements",
]


class _Engine:
    def __init__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("n must be a nonnegative integer")
        self.n = n
        self.pairs = tuple(combinations(range(n), 2))
        self.index = {pair: i for i, pair in enumerate(self.pairs)}
        self.full = (1 << len(self.pairs)) - 1

        @lru_cache(maxsize=4096)
        def connected(edges):
            parent = list(range(n))

            def find(i):
                while parent[i] != i:
                    parent[i] = parent[parent[i]]
                    i = parent[i]
                return i

            pending = edges
            while pending:
                low = pending & -pending
                i, j = self.pairs[low.bit_length() - 1]
                parent[find(i)] = find(j)
                pending ^= low
            return sum(1 << k for k, (i, j) in enumerate(self.pairs)
                       if find(i) == find(j))

        self.connected = connected

    def encode(self, partition):
        groups = [-1] * self.n
        try:
            it = iter(partition)
        except TypeError as exc:
            raise ValueError("a partition must be an iterable of blocks") from exc
        for label, block in enumerate(it):
            try:
                seq = iter(block)
            except TypeError as exc:
                raise ValueError("each block must be iterable") from exc
            nonempty = False
            for point in seq:
                nonempty = True
                if type(point) is not int or not 0 <= point < self.n:
                    raise ValueError("point must be an integer in range(n)")
                if groups[point] != -1:
                    raise ValueError("point occurs more than once")
                groups[point] = label
            if not nonempty:
                raise ValueError("blocks must be nonempty")
        if -1 in groups:
            raise ValueError("partition omits a point")
        return sum(1 << k for k, (i, j) in enumerate(self.pairs)
                   if groups[i] == groups[j])

    def encode_all(self, partitions):
        try:
            parts = iter(partitions)
        except TypeError as exc:
            raise ValueError("generators must be an iterable of partitions") from exc
        return tuple(self.encode(partition) for partition in parts)

    def as_partition(self, edges):
        result = []
        represented = set()
        for i in range(self.n):
            if i in represented:
                continue
            block = (i,) + tuple(j for j in range(i + 1, self.n)
                                 if edges & (1 << self.index[i, j]))
            represented.update(block)
            result.append(block)
        return tuple(result)

    def requirements(self, rows):
        req = [self.full] * len(self.pairs)
        for row in rows:
            bits = row
            while bits:
                bit = bits & -bits
                req[bit.bit_length() - 1] &= row
                bits ^= bit
        trip = [(self.index[a, b], self.index[a, c], self.index[b, c])
                for a, b, c in combinations(range(self.n), 3)]
        changed = True
        while changed:
            changed = False
            for a, b, c in trip:
                for i, j, k in ((a, b, c), (b, a, c), (c, a, b)):
                    new = req[i] & self.connected(req[j] | req[k])
                    if new != req[i]:
                        req[i] = new
                        changed = True
        return req


def pair_requirements(n, partitions):
    """Map each pair to the smallest relation joining it in the bounded closure.

    The bounded closure includes the discrete and indiscrete partitions.
    Values are canonical tuples of ordered blocks (each block is an ordered tuple).
    """
    eng = _Engine(n)
    req = eng.requirements(eng.encode_all(partitions))
    return {pair: eng.as_partition(req[k]) for k, pair in enumerate(eng.pairs)}


def atom_coverage(n, partitions):
    """Return pairs whose pair-only partition belongs to the binary closure."""
    eng = _Engine(n)
    rows = eng.encode_all(partitions)
    if n < 2:
        return frozenset()
    if n == 2:
        return frozenset(eng.pairs) if eng.full in rows else frozenset()
    req = eng.requirements(rows)
    return frozenset(pair for k, pair in enumerate(eng.pairs) if req[k] == 1 << k)


def generates_partition_lattice(n, partitions):
    """Whether the actual binary meet-and-join closure is the entire lattice."""
    eng = _Engine(n)
    rows = eng.encode_all(partitions)
    if n < 2:
        return bool(rows)
    if n == 2:
        return 0 in rows and eng.full in rows
    return all(requirement == 1 << k
               for k, requirement in enumerate(eng.requirements(rows)))


def in_generated_closure(n, partitions, query):
    """Test membership without enumerating the generated lattice."""
    eng = _Engine(n)
    rows = eng.encode_all(partitions)
    target = eng.encode(query)
    if not rows:
        return False
    if target == 0:
        lower = eng.full
        for row in rows:
            lower &= row
        return lower == 0
    if target == eng.full:
        upper = 0
        for row in rows:
            upper |= row
        return eng.connected(upper) == eng.full
    req = eng.requirements(rows)
    return all((not target & (1 << k)) or (not v & ~target)
               for k, v in enumerate(req))
