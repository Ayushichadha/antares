"""Replay the frozen 3-term completion screen on two pinned source files."""
import ast
import gzip
import hashlib
import json
from pathlib import Path
from time import process_time_ns

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
P = 101
assert 10 * 10 % P == P - 1


def factors(name):
    if name == 'development':
        raw = (ROOT / 'data/factors.json').read_bytes()
        assert hashlib.sha256(raw).hexdigest() == '853dd704ed24891ba1ade75b806acbf766ba4797edcdc21e7bea315b89360dd2'
        return [(a[..., 0] + 10*a[..., 1]) % P for a in map(np.array, json.loads(raw))]
    raw = gzip.decompress((ROOT / 'data/source.ipynb.gz').read_bytes())
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest() == 'aede9fc1d9a0d0446168fd27ade9cbcc90eeae94'
    assign, = ast.parse(''.join(json.loads(raw)['cells'][24]['source'])).body
    assert assign.targets[0].id == 'decomposition_347'
    result = []
    for call in assign.value.elts:
        a = 2*np.array(ast.literal_eval(call.args[0]))
        assert np.all(a.real == a.real.astype(int)) and np.all(a.imag == a.imag.astype(int))
        result.append((a.real.astype(int) + 10*a.imag.astype(int)) % P)
    return result


def rank(matrix):
    a = matrix.copy() % P
    r = 0
    for j in range(a.shape[1]):
        candidates = np.flatnonzero(a[r:, j])
        if not candidates.size:
            continue
        i = r + candidates[0]
        a[[r, i]] = a[[i, r]]
        mult = (a[r+1:, j] * pow(int(a[r, j]), -1, P)) % P
        a[r+1:, j:] = (a[r+1:, j:] - mult[:, None]*a[r, j:]) % P
        r += 1
        if r == len(a):
            break
    return r


def flatten(t):
    return max(rank(np.moveaxis(t, i, 0).reshape(d, -1)) for i, d in enumerate(t.shape))


def koszul(t, projection):
    x, y, z = np.einsum('ij,jkl->ikl', projection, t) % P
    zero = np.zeros_like(x)
    m = np.block([[zero, z, -y], [-z, zero, x], [y, -x, zero]])
    return (rank(m) + 1)//2


def run(name):
    a,b,c = factors(name)
    terms = np.einsum('ir,jr,kr->rijk', a,b,c) % P
    m,n,k = (4,4,4) if name == 'development' else (3,4,7)
    i,j,h = np.indices(terms.shape[1:])
    assert np.array_equal(terms.sum(axis=0)%P, 8*((i%n==j//k)&(j%k==h//m)&(h%m==i//n)))
    rng = np.random.default_rng(19417)
    proj = np.random.default_rng(751).integers(P, size=(3,len(a)))
    rows = []
    for trial in range(20):
        ids = rng.choice(len(terms), 4, replace=False)
        triple, fourth = ids[:3], terms[ids[3]]
        clean = terms[triple].sum(axis=0)
        extra = np.einsum('i,j,k->ijk', *(v[:, triple].sum(axis=1) for v in (a,b,c)))
        for kind,t in [('positive',clean), ('underbudget',clean+fourth),
                       ('doubled',clean-fourth), ('within',clean-extra)]:
            t = t % P
            row = dict(trial=trial, ids=ids.tolist(), kind=kind)
            for key, fn in [('flat',flatten), ('koszul',lambda x: koszul(x,proj))]:
                start = process_time_ns()
                row[key] = fn(t)
                row[key+'_ns'] = process_time_ns()-start
            rows.append(row)
    return rows


if __name__ == '__main__':
    results = {name:run(name) for name in ['development','transfer']}
    (HERE/'results.json').write_text(json.dumps(results,indent=1)+'\n')
    for name,rows in results.items():
        print(name)
        for kind in ['positive','underbudget','doubled','within']:
            group = [r for r in rows if r['kind']==kind]
            print(kind,*[sum(r[key]>3 for r in group) for key in ('flat','koszul')])
        cap = min(sum(r[key+'_ns'] for r in rows) for key in ('flat','koszul'))
        for key in ('flat','koszul'):
            elapsed = np.cumsum([r[key+'_ns'] for r in rows])
            seen = [r for r,t in zip(rows,elapsed) if t<=cap]
            print(key,elapsed[-1]/1e6,len(seen),sum(r[key]>3 for r in seen))
