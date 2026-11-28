#!/usr/bin/env python3
"""Rebuild both original split-prime unit products using Python integers."""
import argparse
import hashlib
import json
from math import isqrt
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_prime(n):
    return n == 2 or n > 2 and n % 2 and all(n % k for k in range(3,isqrt(n)+1,2))


def partition(q,z,p,squares):
    z_power = 1
    parts = ([],[])
    for a in range(1,q):
        z_power = z_power*z % p
        parts[int(a not in squares)].append(z_power)
    assert len(parts[0]) == len(parts[1]) == (q-1)//2
    return parts


def original_factors(p,x,parts,root_order,degree):
    distinct = [pow(4,i,root_order) for i in range(degree)]
    assert len(set(distinct)) == degree
    output = []
    for k in distinct:
        xk = pow(x,k,p)
        component = []
        for powers in parts:
            product = 1
            for value in powers:
                product = product*(1-xk*value) % p
            assert product
            component.append(product)
        output.append(component)
    return output


def logarithms(h,p,mu):
    result, current = {}, 1
    for i in range(3**h):
        assert current not in result
        result[current] = i
        current = current*mu % p
    assert current == 1
    return result


def process(batches,q,f,basis):
    squares = {a*a%q for a in range(1,(q+1)//2)}
    assert 3 not in squares
    products = {}
    output = []
    for batch in batches:
        h = batch["h"]
        M = 3**h
        rows = []
        for row in batch["primes"]:
            p = row["p"]
            two,three = [row["levels"][str(n)] for n in (2,3)]
            x,z,mu = three["x"],three["z"],three["mu"]
            assert is_prime(p) and (p-1) % (q*M) == 0
            assert pow(x,81,p)==1 and pow(x,27,p)!=1
            assert three["z"] == two["z"] and three["mu"] == two["mu"]
            assert pow(x,3,p) == two["x"] and pow(z,q,p) == 1 and z != 1
            cache_key=(p,x,z)
            if cache_key not in products:
                parts = partition(q,z,p,squares)
                products[cache_key] = (
                    (sum(parts[0])-sum(parts[1]))%p,
                    [original_factors(p,level["x"],parts,3**(n+1),3**n)
                     for n,level in zip((2,3),(two,three))],
                )
            gauss, both = products[cache_key]
            assert gauss == row["gauss"] and gauss**2 % p == -q % p
            root = (-gauss*(pow(x,27,p)-pow(x,-27,p))) % p
            assert root**2 % p == f and root == (-gauss*(pow(two["x"],9,p)-pow(two["x"],-9,p)))%p
            w = (root - 1)*pow(2,-1,p) % p
            lookup = logarithms(h,p,mu)
            residue_exponent = (p-1)//M
            delta_logs, delta_values, alpha_values = [], [], []
            for I in basis:
                a,b = I["alpha"]
                a_val,tau_val = (a+b*w)%p, (a-b-b*w)%p
                assert a_val != 0 and tau_val != 0
                delta = a_val*pow(tau_val,-1,p)%p
                delta_values.append(delta)
                delta_logs.append(lookup[pow(delta,residue_exponent,p)])
                alpha_values.append([a_val,tau_val])
            logs = []
            for level, exact in zip((two,three),both):
                assert exact == level["legendre_products_as_plus_minus"]
                logs.append([lookup[pow(a*pow(b,-1,p)%p,residue_exponent,p)] for a,b in exact])
                assert logs[-1] == level["discrete_logs"]
            assert all((sum(logs[1][j::9])+logs[0][j])%M==0 for j in range(9))
            rows.append({"p":p,"x2":two["x"],"x3":x,"z":z,"mu":mu,"gauss":gauss,"sqrt_f":root,
                         "alpha_values":alpha_values,"delta_values":delta_values,"delta_logs":delta_logs,
                         "n2":logs[0],"n3":logs[1]})
            print(f"h={h} p={p} verified both original directed Legendre orbits",flush=True)
        output.append({"h":h,"modulus":M,"rows":rows})
    return output,len(products)*(9+27)*(q-1)


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("inputs",type=Path)
    cli.add_argument("output",type=Path)
    args = cli.parse_args()
    data = json.loads(args.inputs.read_text())
    q,f = data["q"],data["f"]
    assert is_prime(q) and q % 8 == 3 and f == 3*q
    batches, count = process(data["batches"],q,f,data["basis"])
    packet = {"schema":1,"status":"ORIGINAL_PRODUCTS_VERIFIED","exit_code":0,
              "input_sha256":sha(args.inputs),"factor_count":count,"batches":batches}
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(packet,indent=2)+"\n")
    temporary.replace(args.output)
    print(f"Verified {count} original factors.",flush=True)


if __name__ == "__main__":
    main()
