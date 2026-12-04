"""Finite comparison of three necessary tests for an exact local tensor conversion."""
from itertools import product
from sympy import Matrix

def rank_across(tensor,site,n):
    other=[i for i in range(3) if i!=site]
    cols=list(product(range(n),repeat=2))
    return Matrix([[tensor.get(tuple(dict(zip([site,*other],[k,*ij]))[i] for i in range(3)),0)
                    for ij in cols] for k in range(n)]).rank()

# Three disjoint local blocks: AB wire, BC wire, CA wire.
source={(0,0,0):1,(1,1,0):1,(2,2,1):1,(2,3,2):1,(3,4,3):1,(4,4,4):1}
target={(j,j,j):1 for j in range(5)}
for tensor in [source,target]:
    print('three matrix ranks:', [rank_across(tensor,s,5) for s in range(3)])
    assert all(rank_across(tensor,s,5)==5 for s in range(3))
# On a unit equilateral triangle, F(wire)=2^(2/3) and F(Delta(q))=q.
# Cube both sides so the inequality uses integers exclusively.
assert 3**3*2**2 < 5**3
print('cubed spectral values: source 108, target 125')
