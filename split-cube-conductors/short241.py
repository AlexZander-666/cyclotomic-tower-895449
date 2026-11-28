"""Verify the explicit integral unit with relative norm epsilon, without GP."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent

def load_period():
    path=HERE/"checks.py"
    spec=spec_from_file_location("integer_cubic_period",path)
    run=module_from_spec(spec)
    spec.loader.exec_module(run)
    return run.cubic_period

def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))

def mul(a,b):
    x,y=a
    u,v=b
    return x*u+2*y*v,x*v+y*u

ZERO=(0,0)
ONE=(1,0)
EPS=(1,1)

def times_poly(a,b,mod):
    v=[ZERO]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j]=add(v[i+j],mul(x,y))
    for i in range(len(v)-1,2,-1):
        for j,x in enumerate(mod[:-1]):
            v[i-3+j]=add(v[i-3+j],mul((-x,0),v[i]))
    return v[:3]+[ZERO]*max(0,3-len(v))

def det(m):
    total=ZERO
    for perm in permutations(range(len(m))):
        term=ONE
        inv=sum(a>b for j,a in enumerate(perm) for b in perm[j+1:])
        for i,j in enumerate(perm):
            term=mul(term,m[i][j])
        total=add(total,mul(((-1)**inv,0),term))
    return total

def verify():
    cubic,gen,_=load_period()(241)
    assert cubic==[125,-80,1,1]
    numerators=[(-40,5),(16,-6),(1,-1)]
    u=[tuple(Fraction(a,5) for a in coeff) for coeff in numerators]
    basis=[[ONE if i==j else ZERO for j in range(3)] for i in range(3)]
    matrix=list(zip(*(times_poly(u,v,cubic) for v in basis),strict=True))
    trace=tuple(sum(matrix[i][i][j] for i in range(3)) for j in range(2))
    second=ZERO
    for i,j in ((0,1),(0,2),(1,2)):
        second=add(second,det([[matrix[i][i],matrix[i][j]],[matrix[j][i],matrix[j][j]]]))
    norm=det(matrix)
    assert trace==(5,-28) and second==(-192,228) and norm==EPS
    characteristic=[mul((-1,0),norm),second,mul((-1,0),trace),ONE]
    assert all(Fraction(x).denominator==1 for v in characteristic for x in v)
    assert mul(norm,(-1,1))==ONE
    return {"status":"EXPLICIT_SHORT_UNIT_NORM_VERIFIED_WITHOUT_PARI","exit_code":0,"conductor":241,
            "coordinate_basis":"t^i, entries a+b*sqrt(2) for increasing i",
            "period_polynomial":cubic,"period_coset_generator":gen,
            "unit_numerators":numerators,"unit_denominator":5,
            "relative_characteristic_polynomial":[[int(v) for v in coeff] for coeff in characteristic],
            "relative_norm":[int(x) for x in norm],"relative_norm_is_unit":True,
            "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest()}

if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    with args.output.open("x") as fp:
        json.dump(verify(),fp,indent=2,sort_keys=True)
        fp.write("\n")
