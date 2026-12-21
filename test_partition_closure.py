"""Independent small-lattice oracle and public input behavior."""
import itertools
import random
import unittest

from partition_closure import (
    atom_coverage, generates_partition_lattice, in_generated_closure,
    pair_requirements,
)


def partitions(n):
    if n == 0:
        yield ()
        return
    for p in partitions(n - 1):
        yield p + ((n - 1,),)
        for i, b in enumerate(p):
            yield p[:i] + (b + (n - 1,),) + p[i + 1:]


def canonical(groups):
    return tuple(sorted(tuple(sorted(g)) for g in groups))


def meet(a, b):
    intersections = (set(x).intersection(y) for x in a for y in b)
    return canonical(x for x in intersections if x)


def join(a, b):
    groups = [set(x) for x in a]
    for block in b:
        s = set(block)
        hit = [g for g in groups if g & s]
        groups = [g for g in groups if not g & s]
        for g in hit:
            s |= g
        groups.append(s)
    return canonical(groups)


def closure(family):
    done = set(family)
    work = list(done)
    while work:
        current = work.pop()
        for x in tuple(done):
            for y in (meet(x, current), join(x, current)):
                if y not in done:
                    done.add(y)
                    work.append(y)
    return done


def atom(n, a, b):
    return canonical([(a, b)] + [(x,) for x in range(n) if x not in (a, b)])


class TestPartitionClosure(unittest.TestCase):
    def compare(self, n, family, full, membership=True):
        answer = closure(family)
        want = frozenset((a,b) for a,b in itertools.combinations(range(n), 2)
                         if atom(n,a,b) in answer)
        self.assertEqual(atom_coverage(n, family), want)
        self.assertEqual(generates_partition_lattice(n, family), answer == full)
        if membership:
            for p in full:
                self.assertEqual(in_generated_closure(n, family, p), p in answer)
        top = (tuple(range(n)),) if n else ()
        bottom = tuple((i,) for i in range(n))
        bounded = answer | {top, bottom}
        for (a,b), result in pair_requirements(n, family).items():
            theory = top
            for p in bounded:
                if any(a in block and b in block for block in p):
                    theory = meet(theory, p)
            self.assertEqual(result, theory)

    def test_exhaustive_all_families_through_three(self):
        for n in range(4):
            ps = tuple(partitions(n))
            for size in range(len(ps) + 1):
                for family in itertools.combinations(ps, size):
                    self.compare(n, family, set(ps))

    def test_exhaustive_four_up_to_three_generators(self):
        ps = tuple(partitions(4))
        for s in range(4):
            for family in itertools.combinations(ps, s):
                self.compare(4, family, set(ps))

    def test_seeded_random_four_and_five(self):
        rng = random.Random(82531)
        for n, count in ((4, 160), (5, 240)):
            ps = tuple(partitions(n))
            full = set(ps)
            for _ in range(count):
                family = rng.sample(ps, rng.randrange(0, 9))
                self.compare(n, family, full)

    def test_joins_really_required(self):
        family = [atom(4,0,2), atom(4,1,2), atom(4,0,3), atom(4,1,3)]
        self.assertIn((0,1), atom_coverage(4, family))
        self.assertNotIn(atom(4,0,1), family)
        self.assertTrue(generates_partition_lattice(4, family))

    def test_invalid_and_one_shot_inputs(self):
        invalid = [
            (3, ((0,1),)), (3, ((0,1),(1,2))),
            (3, ((0,1,2),())), (3, ((0,1,3),)), (3, ((False,1,2),)),
            (3, ((0,1,2.0),)), (3, (0,)), (0, ((),)),
        ]
        for n,p in invalid:
            with self.assertRaises(ValueError):
                generates_partition_lattice(n, [p])
        for n in (-1, True, 2.0):
            with self.assertRaises(ValueError):
                atom_coverage(n, [])
        with self.assertRaises(ValueError):
            in_generated_closure(2, [], ((0,),))
        with self.assertRaises(ValueError):
            generates_partition_lattice(2, None)
        self.assertEqual(atom_coverage(2, iter([iter([iter([1,0])])])),
                         frozenset({(0,1)}))

    def test_limits(self):
        self.assertFalse(generates_partition_lattice(0, []))
        self.assertTrue(generates_partition_lattice(0, [()]))
        self.assertFalse(generates_partition_lattice(1, []))
        self.assertTrue(generates_partition_lattice(1, [((0,),)]))
        self.assertFalse(generates_partition_lattice(2, [((0,1),)]))
        self.assertTrue(generates_partition_lattice(2, [((0,1),), ((0,), (1,))]))


if __name__ == "__main__":
    unittest.main()
