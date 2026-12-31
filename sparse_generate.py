"""Discover a certificate. Redirect stdout to a file and run sparse_verify.py on it."""
from sparse_cases import cases
from drift_sparse import attempt, xy


def emit(labels,samples):
    assert len(labels) in (5,6)
    row = [len(labels),*labels]
    for t,b,w in samples:
        row.extend([*xy(t),*xy(b),w])
    print(*row)


for n in [5,6]:
    for v in cases(n):
        bound,k = attempt(v,emit)
        if bound is None:
            raise ValueError(v)
