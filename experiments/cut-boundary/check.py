"""Exact rectangular-placement and cut tests on compressed wire products."""
from itertools import combinations
from math import isqrt
from random import Random

WEIGHTS = [1,1,2,1,0,1,1]
SITES = [(0,0),(3,0),(3,4),(0,4)]


def crosses(edge, cut):
    return bool(edge & cut) and bool(edge & (15 ^ cut))


def width_numerator(edge):
    pts = [p for i,p in enumerate(SITES) if edge & (1<<i)]
    perimeter = sum(isqrt((x-a)**2+(y-b)**2) for (x,y),(a,b) in zip(pts, pts[1:]+pts[:1]))
    return perimeter


def source_ranks(block):
    return [128**sum(crosses(edge,cut) for edge in block) for cut in range(1,8)]


def value(block):
    # W(edge)/W(all) = perimeter(edge)/14
    # A wire has q=128; use the cut decomposition for exactly integral powers.
    return 2**sum(weight for edge in block for cut,weight in enumerate(WEIGHTS,1) if crosses(edge,cut))


def main():
    for edge in range(1,16):
        assert width_numerator(edge)==2*sum(weight for cut,weight in enumerate(WEIGHTS,1) if crosses(edge,cut))
    rng=Random(1673)
    passed=0
    for _ in range(5000):
        block=lambda: rng.choices(range(2,16),k=rng.randint(1,6))
        source=block()
        target=[block() for _ in range(rng.randint(1,3))]
        target_ranks=[source_ranks(b) for b in target]
        if all(sum(values)<=s for values,s in zip(zip(*target_ranks),source_ranks(source))):
            passed+=1
            assert sum(value(b) for b in target)<=value(source)
    print(f"{passed}/5000 passed every cut; all passed the rectangle price")

if __name__=='__main__':
    main()
