"""Complete two-slot repair over F2 with a suffix dictionary or rank filters."""
import itertools
import json
import platform
import statistics
import time
from functools import reduce
from operator import xor


def outer(a, b, c):
    return sum(1 << (16*i + 4*j + k) for i, j, k in itertools.product(range(4), repeat=3)
               if (a >> i) & (b >> j) & (c >> k) & 1)


def matrix_rank(rows):
    pivots = {}
    for r in rows:
        while r:
            i = r.bit_length()
            if i not in pivots:
                pivots[i] = r
                break
            r ^= pivots[i]
    return len(pivots)


def cut_rank(t, axis):
    rows = [0]*4
    while t:
        bit = t & -t
        i, rem = divmod(bit.bit_length()-1, 16)
        j, k = divmod(rem, 4)
        row, col = ((i, 4*j+k), (j, 4*i+k), (k, 4*i+j))[axis]
        rows[row] |= 1 << col
        t ^= bit
    return matrix_rank(rows)


def main():
    setup_start = time.perf_counter()
    atoms = {outer(*f) for f in itertools.product(range(1,16), repeat=3)}
    target = sum(1 << (16*(2*i+j)+4*(2*j+k)+2*i+k)
                 for i,j,k in itertools.product(range(2),repeat=3))
    # Strassen's seven products, with subtraction and addition equal in F2.
    terms = [outer(*f) for f in [(9,9,9),(12,1,12),(1,10,10),(8,5,5),
                                  (3,8,3),(5,3,8),(10,12,1)]]
    assert reduce(xor,terms)==target and len(atoms)==3375
    cases = [target ^ reduce(xor, (t for j,t in enumerate(terms) if j not in erased))
             for erased in itertools.combinations(range(7),2)]
    setup_seconds = time.perf_counter() - setup_start
    # A one-dimensional placement isolates each party in turn. For one
    # remaining GHZ bit budget of rank 1, any flattening rank >1 excludes it.
    def run(filters):
        found, killed = [], 0
        for case in cases:
            count = 0
            for atom in atoms:
                suffix = case ^ atom
                if any(cut_rank(suffix,axis)>1 for axis in filters):
                    killed += 1
                    continue
                count += suffix in atoms
            found.append(count)
        return found, killed
    results = {}
    for label, filters in [('dictionary',()),('one_cut',(0,)),('all_cuts',(0,1,2))]:
        durations = []
        for _ in range(3):
            start = time.perf_counter()
            found, killed = run(filters)
            durations.append(time.perf_counter()-start)
        assert found==[2]*21
        results[label] = dict(including_setup_seconds=setup_seconds+statistics.median(durations), seconds=durations, median_seconds=statistics.median(durations),
                              filter_rejections=killed, dictionary_lookups=21*3375-killed,
                              ordered_completions=sum(found))
    print(json.dumps(dict(python=platform.python_version(),common_setup_seconds=setup_seconds,cases=21, candidates=21*3375,
                          variants=results),indent=2))


if __name__=='__main__':
    main()
