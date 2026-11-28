"""Enumerate all dual C2 × C3 orbits on the two sextic unit modules over F3."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod

P = 3
D = 5
MAX_PRIMES = 8
MODULES = {
    "surjective_vertical_norm": ((1, 2), (-1, 3)),
    "index_three_vertical_norm": ((1, 2), (-1, 2), (-1, 1)),
}


def basis(rows):
    """A hashable RREF basis of a subspace in the fixed five coordinates."""
    rows = [list(row) for row in rows if any(row)]
    k = 0
    for c in range(D):
        i = next((i for i in range(k,len(rows)) if rows[i][c]),None)
        if i is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        rows[k] = [(x*rows[k][c])%P for x in rows[k]]
        for i in range(len(rows)):
            if i != k and (coefficient:=rows[i][c]):
                rows[i] = [(x-coefficient*y)%P for x,y in zip(rows[i],rows[k],strict=True)]
        k += 1
    return tuple(tuple(row) for row in rows[:k])


def dual_step(form, module):
    """The forward dual action composes with the inverse of I+N in each Jordan block."""
    answer = []
    start = 0
    for _,length in module:
        values = form[start:start+length]
        answer.extend(sum((-1)**j*values[i-j] for j in range(i+1))%P
                      for i in range(length))
        start += length
    return tuple(answer)


def reflect(form, module):
    signs = [sign for sign,length in module for _ in range(length)]
    return tuple(sign*x%P for sign,x in zip(signs,form,strict=True))


def orbit(form, module):
    sigma = dual_step(form,module)
    sigma2 = dual_step(sigma,module)
    assert dual_step(sigma2,module)==form
    reflected = reflect(form,module)
    assert reflect(reflected,module)==form and dual_step(reflected,module)==reflect(sigma,module)
    return (form,sigma,sigma2,reflected,reflect(sigma,module),reflect(sigma2,module))


def ordinary_rank_counts(columns, rows):
    """Count matrices of each rank by factoring through an ordered rank basis."""
    counts = [0]*(columns+1)
    for rank in range(min(columns,rows)+1):
        numerator = prod((P**columns-P**j)*(P**rows-P**j) for j in range(rank))
        denominator = prod(P**rank-P**j for j in range(rank))
        counts[rank], remainder = divmod(numerator,denominator)
        assert not remainder
    return counts


def cyclic_counts(size, probes):
    cumulative = [P**(probes*rank) for rank in range(size+1)]
    return [cumulative[0]]+[b-a for a,b in zip(cumulative,cumulative[1:])]


def mixed_counts(probes):
    """J2 + J1. If any length-two top is nonzero, quotient by the forced socle line."""
    two = ordinary_rank_counts(2,probes)
    one = ordinary_rank_counts(1,probes)+[0]
    zero_top = two+[0]
    nonzero_top = [0]+[P**probes*(a-b) for a,b in zip(two,one,strict=True)]
    assert all(x>=0 for x in nonzero_top)
    return [a+b for a,b in zip(zero_top,nonzero_top,strict=True)]


def count_formula(module_name, probes):
    plus = cyclic_counts(2,probes)
    minus = (cyclic_counts(3,probes) if module_name=="surjective_vertical_norm"
             else mixed_counts(probes))
    ranks = [0]*(D+1)
    for i,a in enumerate(plus):
        for j,b in enumerate(minus):
            ranks[i+j] += a*b
    assert sum(ranks)==P**(D*probes)
    return ranks


def success_formula(module_name, probes):
    if probes == 0:
        return Fraction(0)
    a = Fraction(1)-Fraction(1,P**probes)
    if module_name=="surjective_vertical_norm":
        return a*a
    return a*a*(Fraction(1)-Fraction(P,P**probes))


def check_model(module_name,module):
    forms = tuple(product(range(P),repeat=D))
    spans = {}
    witnesses = {}
    orbit_lengths = Counter()
    for form in forms:
        orbit_rows = orbit(form,module)
        span = basis(orbit_rows)
        spans[span] = spans.get(span,0)+1
        witnesses.setdefault(span,form)
        orbit_lengths[len(set(orbit_rows))] += 1
    assert len(forms)==243 and sum(spans.values())==243
    states = {():1}
    examples = {():()}
    pair_cache = {}
    all_ranks = []
    for probes in range(MAX_PRIMES+1):
        ranks = [0]*(D+1)
        for span,count in states.items():
            ranks[len(span)] += count
        assert ranks==count_formula(module_name,probes)
        fraction = Fraction(ranks[D],sum(ranks))
        assert fraction==success_formula(module_name,probes)
        best_rank = max(i for i,count in enumerate(ranks) if count)
        winner = next(span for span in states if len(span)==best_rank)
        chosen = examples[winner]
        assert len(chosen)==probes and len(basis(row for x in chosen for row in orbit(x,module)))==best_rank
        all_ranks.append({"r":probes,"rank_counts":ranks,"success_fraction":[fraction.numerator,fraction.denominator],
                          "best_rank":best_rank,"best_rank_witness":chosen,"reachable_subspace_count":len(states)})
        if probes==MAX_PRIMES:
            break
        following = {}
        next_examples = {}
        for old,weight in states.items():
            for new,multiplicity in spans.items():
                key = (old,new)
                if key not in pair_cache:
                    pair_cache[key] = basis(old+new)
                union = pair_cache[key]
                following[union] = following.get(union,0)+weight*multiplicity
                next_examples.setdefault(union,examples[old]+(witnesses[new],))
        states,examples = following,next_examples

    minimum = next(entry["r"] for entry in all_ranks if entry["rank_counts"][D])
    assert minimum==(1 if module_name=="surjective_vertical_norm" else 2)
    return {"module_blocks":module,
            "one_functional_distinct_orbit_spans":len(spans),
            "one_functional_orbit_length_counts":dict(sorted(orbit_lengths.items())),
            "minimum_successful_r":minimum,"rank_counts_by_r":all_ranks}
