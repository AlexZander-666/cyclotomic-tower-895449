"""Compute height/pole-count Pareto spectra in a two-orbit finite class model."""
from argparse import ArgumentParser
from dataclasses import dataclass
from itertools import product
import json
from math import gcd, isqrt, lcm
from pathlib import Path

def need(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


@dataclass(frozen=True)
class Model:
    p: int
    orders: tuple
    sigma: tuple
    tau: tuple
    c: tuple

    @classmethod
    def from_data(cls, p, orders, sigma, tau, c):
        moduli = tuple(orders)
        model = cls(p, moduli, tuple(map(tuple,sigma)), tuple(map(tuple,tau)), tuple(c))
        need(p >= 3 and p % 2 and all(p % i for i in range(2,isqrt(p)+1)), "p must be an odd prime")
        n = len(moduli)
        need(n and all(m > 1 for m in moduli) and len(model.c) == n
             and model.c == model.reduce(model.c) and model.c != model.zero, "invalid orders or target")
        for matrix in (model.sigma,model.tau):
            need(len(matrix) == n and all(len(v) == n for v in matrix), "wrong action dimensions")
            for m,col in zip(moduli,matrix,strict=True):
                need(model.scale(m,col)==model.zero, "matrix does not preserve a cyclic-factor relation")
        for i in range(n):
            unit = tuple(int(i==j) for j in range(n))
            orbit = model.orbit(unit)
            need(model.act(model.sigma,orbit[-1])==unit and model.sum(orbit)==model.zero,
                 "sigma^p needs to be identity and the orbit sum needs to vanish")
            conjugate = model.act(model.tau,unit)
            need(model.act(model.tau,conjugate)==unit
                 and model.act(model.sigma,conjugate)==model.act(model.tau,orbit[1]),
                 "tau needs to be an involution commuting with sigma")
        need(model.act(model.sigma,model.c)==model.c, "target is not fixed by sigma")
        return model

    @property
    def zero(self):
        return (0,)*len(self.orders)

    def reduce(self, a):
        return tuple(x % m for x,m in zip(a,self.orders,strict=True))

    def add(self, a, b):
        return self.reduce(x+y for x,y in zip(a,b,strict=True))

    def subtract(self, a, b):
        return self.reduce(x-y for x,y in zip(a,b,strict=True))

    def scale(self, d, a):
        return self.reduce(d*x for x in a)

    def sum(self, a):
        result = self.zero
        for value in a:
            result = self.add(result,value)
        return result

    def act(self, matrix, a):
        return self.sum(self.scale(x,col) for x,col in zip(a,matrix,strict=True))

    def orbit(self, a):
        vectors = [a]
        for _ in range(1,self.p):
            vectors.append(self.act(self.sigma,vectors[-1]))
        return tuple(vectors)

    def order(self, a):
        return lcm(*(m//gcd(m,x) for x,m in zip(a,self.orders,strict=True)))

    def vectors(self):
        return product(*(range(m) for m in self.orders))


def valuation_preimage(model, orbit, values):
    """Use n_(p-1)=0 and the convention v_i=n_i-n_(i-1)."""
    need(len(values)==model.p and sum(values)==0, "invalid valuation cycle")
    preimage = []
    balance = 0
    for v in values:
        balance += v
        preimage.append(balance)
    cls = model.sum(model.scale(n,a) for n,a in zip(preimage,orbit,strict=True))
    return tuple(preimage), cls


def compositions(total, count):
    if count == 1:
        yield (total,)
        return
    for first in range(total+1):
        for rest in compositions(total-first,count-1):
            yield (first,) + rest


class Spectrum:
    def __init__(self, model, cross_check=False):
        self.model = model
        self.cache = {}
        self.cross_check = cross_check
        self.brute_patterns = 0

    def local(self, orbit, e):
        key = orbit,e
        if key not in self.cache:
            self.cache[key] = self.dynamic_states(orbit,e)
            if self.cross_check:
                expected = self.brute_states(orbit,e)
                need({c:r[0] for c,r in self.cache[key].items()} == expected,
                     "independent weak-composition orbit check failed")
        return self.cache[key]

    def dynamic_states(self, orbit, e):
        m = self.model
        upper = (m.p-1)*e
        coeff = [m.sum(orbit[i:-1]) for i in range(m.p-1)]
        states = {(0,m.zero):(0,())}
        for i,b in enumerate(coeff):
            remaining = m.p-1-i
            next_states = {}
            contribution = {v:m.scale(v,b) for v in range(-e,upper+1)}
            for (balance,c),(k,vals) in states.items():
                low = max(-e,-balance-remaining*upper)
                high = min(upper,-balance+remaining*e)
                for v in range(low,high+1):
                    state = (balance+v,m.add(c,contribution[v]))
                    candidate = (k+int(v<0),vals+(v,))
                    if state not in next_states or candidate < next_states[state]:
                        next_states[state] = candidate
            states = next_states
        result = {}
        for (balance,c),(k,vals) in states.items():
            last = -balance
            candidate = (k+int(last<0),vals+(last,))
            if c not in result or candidate < result[c]:
                result[c] = candidate
        return result

    def brute_states(self, orbit, e):
        counts = {}
        for shifted in compositions(self.model.p*e,self.model.p):
            v = tuple(w-e for w in shifted)
            _,c = valuation_preimage(self.model,orbit,v)
            k = sum(x<0 for x in v)
            counts[c] = min(counts.get(c,k),k)
            self.brute_patterns += 1
        return counts

    def pair(self, a, e):
        m = self.model
        orbit = m.orbit(a)
        conjugate = m.orbit(m.act(m.tau,a))
        left,right = self.local(orbit,e),self.local(conjugate,e)
        feasible = []
        for cls,(k,v) in left.items():
            comp = m.subtract(m.c,cls)
            other = right.get(comp)
            if other is not None:
                j,w = other
                feasible.append((k+j,v,w))
        if not feasible:
            return None
        k,v,w = min(feasible)
        preimage_a,cl_a = valuation_preimage(m,orbit,v)
        preimage_tau,cl_tau = valuation_preimage(m,conjugate,w)
        actual_e = -min((*v,*w))
        need(k == sum(t<0 for t in (*v,*w)) and 1 <= actual_e <= e
             and m.add(cl_a,cl_tau) == m.c, "constructed witness does not match the requested class")
        return dict(e=actual_e,k=k,v=v,v_tau=w,n=preimage_a,n_tau=preimage_tau,
                    class_on_orbit=cl_a,class_on_tau_orbit=cl_tau)

    def for_class(self, a):
        m = self.model
        order = m.order(a)
        bound = (m.p-1)*(order-1)
        frontier = []
        k_by_e = []
        current = 2*m.p
        for e in range(bound+1):
            witness = self.pair(a,e)
            k_by_e.append(None if witness is None else witness["k"])
            if witness is not None and witness["k"] < current:
                need(witness["e"]==e, "improved count could have been attained at a lower cap")
                frontier.append(witness)
                current = witness["k"]
            if current==1:
                break
        return dict(a=a,tau_a=m.act(m.tau,a),order=order,bound=bound,computed_through=len(k_by_e)-1,
                    minimum_k_at_cap=k_by_e,pareto=frontier)


def points(row):
    return tuple((x["e"],x["k"]) for x in row["pareto"])


def model_result(model, scope, classes=None, cross_check=False):
    s = Spectrum(model,cross_check=cross_check)
    rows = [s.for_class(tuple(a)) for a in (model.vectors() if classes is None else classes)]
    hist = {}
    for row in rows:
        tag = ",".join(f"{e}:{k}" for e,k in points(row)) or "empty"
        hist[tag] = hist.get(tag,0)+1
    return dict(scope=scope,p=model.p,orders=model.orders,sigma_columns=model.sigma,tau_columns=model.tau,
                target=model.c,rows=rows,pareto_class_counts=hist,cache_entries=len(s.cache),
                brute_control_patterns=s.brute_patterns)


def solve(data, cross_check=False):
    model = Model.from_data(data["p"],data["orders"],data["sigma_columns"],
                            data["tau_columns"],data["c"])
    classes = data.get("classes")
    if classes is not None:
        need(all(tuple(a)==model.reduce(a) for a in classes), "classes must be normalized coordinates")
    return model_result(model,data.get("scope","input finite model"),classes,cross_check)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="JSON class model")
    parser.add_argument("--case",type=int,help="zero-based index if the JSON contains a list of models")
    parser.add_argument("--cross-check", action="store_true", help="compare all local weak compositions")
    args = parser.parse_args()
    data = json.loads(args.model.read_bytes())
    if isinstance(data,list):
        if args.case is None or not 0 <= args.case < len(data):
            parser.error("a model list requires a valid --case index")
        data = data[args.case]
    elif args.case is not None:
        parser.error("--case applies to model lists")
    print(json.dumps(solve(data,args.cross_check),indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
