"""Compute both cyclic Tate groups on the frozen finite unit-quotient module."""
from itertools import product
from math import prod

ORDERS = (9,27,243)
M = 19683
ZERO = (0,0,0)
ID = ((1,0,0),(0,1,0),(0,0,1))
POWERS = (1,3,9,27,81,243)


def add(v,w,sign=1):
    x,y,z = v
    a,b,c = w
    return (x+sign*a)%9,(y+sign*b)%27,(z+sign*c)%243


def scale(v,k):
    x,y,z = v
    return x*k%9,y*k%27,z*k%243


def op(columns):
    (a,b,c),(d,e,f),(g,h,i) = columns
    def apply(v):
        x,y,z=v
        return (a*x+d*y+g*z)%9,(b*x+e*y+h*z)%27,(c*x+f*y+i*z)%243
    return apply


def compose(A,B):
    return tuple(map(op(A),B))


def matrix_power(A,d):
    current = ID
    while d:
        if d&1:
            current=compose(A,current)
        d>>=1
        if d:
            A=compose(A,A)
    return current


def geometric(A,d):
    S = (ZERO,)*3
    power = ID
    for _ in range(d):
        S=tuple(add(x,y) for x,y in zip(S,power,strict=True))
        power=compose(A,power)
    return S


def log3(n):
    v=0
    while n>1 and n%3==0:
        v+=1
        n//=3
    assert n==1
    return v


def quotient(upper,lower):
    assert ZERO in lower and lower<=upper
    counts=[]
    for power in POWERS:
        lifts=sum(scale(v,power) in lower for v in upper)
        count,remainder=divmod(lifts,len(lower))
        assert remainder==0
        counts.append(count)
    ranks=list(map(log3,counts))
    increments=[b-a for a,b in zip(ranks,ranks[1:])]+[0]
    assert all(a>=b>=0 for a,b in zip(increments,increments[1:]))
    factors=[3**i for i,(a,b) in enumerate(zip(increments,increments[1:]),1) for _ in range(a-b)]
    order=len(upper)//len(lower)
    assert prod(factors)==counts[-1]==order
    hist={"1":1}
    for power,a,b in zip(POWERS[1:],counts,counts[1:],strict=False):
        if b>a:
            hist[str(power)]=b-a
    exponent=max(factors,default=1)
    witness=min(v for v in upper if scale(v,exponent) in lower and
                (exponent==1 or scale(v,exponent//3) not in lower))
    return {"invariant_factors":factors,"order":order,"torsion_counts":counts,
            "counts_by_element_order":hist,"exponent":exponent,
            "max_order_witness_B3_coordinates":witness}


def bind_source(s,t,a,rows):
    # The same saturated lattice at precision 729 has the projected basis.
    mod=729
    ratio=M//mod
    raw=s["kernel_basis"]
    assert all(x%ratio==0 for v in raw for x in v)
    basis=[[x//ratio for x in v] for v in raw]
    points={tuple(sum(c*v[i] for c,v in zip(coordinates,basis,strict=True))%mod for i in range(27))
            for coordinates in product(*(range(order) for order in ORDERS))}
    assert len(points)==prod(ORDERS)
    for row in rows:
        suffix=row["n3"]
        assert len(suffix)==27
        for j in range(27):
            rotation=suffix[j:]+suffix[:j]
            assert all(sum(x*y for x,y in zip(v,rotation,strict=True))%mod==0 for v in basis)
    G=tuple(map(tuple,s["gamma_right_shift_columns"]))
    assert s["n"]==3 and s["h"]==9 and s["modulus"]==M and s["width"]==27
    assert ORDERS==tuple(3**d for d in s["kernel_exponents"])
    for v,col in zip(s["kernel_basis"],G,strict=True):
        want=v[-1:]+v[:-1]
        got=[sum(x*y for x,y in zip(row,col,strict=True))%M for row in zip(*s["kernel_basis"],strict=True)]
        assert got==want
    assert t["status"]=="PORTABLE_CERTIFICATE_CHECKED" and t["exit_code"]==0
    assert t["stability"]["first_layer"]==3 and t["ideal"]["group_order"]==prod(ORDERS)
    assert matrix_power(G,27)==ID and matrix_power(G,9)!=ID
    inverse=matrix_power(G,26)
    assert all(inverse[j][i]*ORDERS[j]%ORDERS[i]==0 for i in range(3) for j in range(3))
    C=tuple(tuple(inverse[j][i]*ORDERS[j]//ORDERS[i]%ORDERS[j] for j in range(3)) for i in range(3))
    assert C==tuple(map(tuple,t["ideal"]["raw_gamma_columns"]))
    assert a["exit_code"]==0
    return G,t,a


def analyze(k,n,G,layers,capitulation):
    lower,upper=layers[min(k,3)],layers[min(n,3)]
    sigma=matrix_power(G,3**min(k,3))
    delta=tuple(add(x,y,-1) for x,y in zip(sigma,ID,strict=True))
    N=geometric(sigma,3**(n-k))
    assert compose(delta,N)==compose(N,delta)==tuple(add(x,y,-1) for x,y in zip(
        matrix_power(G,3**n),ID,strict=True))
    norm=op(N)
    diff=op(delta)
    norm_image=set()
    norm_kernel=set()
    diff_image=set()
    diff_kernel=set()
    for x in upper:
        y=norm(x)
        dy=diff(x)
        norm_image.add(y)
        diff_image.add(dy)
        if y==ZERO:
            norm_kernel.add(x)
        if dy==ZERO:
            diff_kernel.add(x)
    assert norm_image<=diff_kernel==lower and diff_image<=norm_kernel
    assert len(upper)==len(norm_image)*len(norm_kernel)==len(diff_image)*len(diff_kernel)
    h0=quotient(diff_kernel,norm_image)
    h1=quotient(norm_kernel,diff_image)
    assert h0["order"]==h1["order"] and 3**(n-k)%h0["exponent"]==3**(n-k)%h1["exponent"]==0
    assert (k,n) in capitulation
    previous=capitulation[k,n]["kernel"]
    assert all(previous[key]==h1[key] for key in ("order","invariant_factors","counts_by_element_order"))
    if n>=3 and k<=2:
        old_N=geometric(sigma,3**(3-k))
        assert N==tuple(scale(v,3**(n-3)) for v in old_N)
    if k>=3:
        expected=[3**min(n-k,e) for e in (2,3,5)]
        assert h0["invariant_factors"]==h1["invariant_factors"]==expected

    return {
        "k":k,"n":n,"d":n-k,"extension_degree":3**(n-k),"absolute_top_degree":2*3**n,
        "B_k_order":len(lower),"B_n_order":len(upper),
        "sigma_columns_on_B3":sigma,"delta_columns_on_B3":delta,"norm_columns_on_B3":N,
        "norm_image":quotient(norm_image,{ZERO}),
        "norm_kernel":quotient(norm_kernel,{ZERO}),
        "delta_image":quotient(diff_image,{ZERO}),
        "H0":h0,"H1":h1,"same_order":True,"same_group_type":h0["invariant_factors"]==h1["invariant_factors"],
        "H1_matches_archived_ideal_extension_kernel":True,
    }


def controls(G,layers,base_groups,rows,old):
    N10=geometric(G,3)
    wrong_ambient=next(v for v in sorted(layers[3]) if op(N10)(v) not in layers[0])
    assert wrong_ambient not in layers[1]
    assert rows[0,1]["H0"]["order"]==1
    actual=rows[0,5]["H0"]["invariant_factors"]
    wrong=old["class_groups"]["0"]["invariant_factors"]
    assert actual==base_groups[0]["invariant_factors"]!=wrong
    assert rows[0,3]["norm_image"]["order"]!=rows[0,4]["norm_image"]["order"]
    true_first=rows[0,4]
    assert true_first["H0"]["order"]==true_first["H1"]["order"]==9
    assert true_first["H0"]["torsion_counts"][1]==3 and true_first["H1"]["torsion_counts"][1]==9
    return {
        "use_full_B3_in_early_pair_rejected":{"k":0,"n":1,"B3_point":wrong_ambient,
              "three_term_norm_outside_B0":op(N10)(wrong_ambient)},
        "replace_B0_with_ordinary_A0_rejected":{"wrong_invariant_factors":wrong,"correct_invariant_factors":actual},
        "drop_repeated_period_weight_in_geometric_sum_rejected":{"k":0,"n":4,
               "incorrect_image_order":rows[0,3]["norm_image"]["order"],
               "correct_image_order":rows[0,4]["norm_image"]["order"]},
        "infer_isomorphism_from_equal_order_rejected":{"k":0,"n":4,"same_order":9,
            "H0_order_3_torsion_size":3,"H1_order_3_torsion_size":9},
    }


def calculate(smith,tower,extensions,rows):
    G,t,a=bind_source(smith,tower,extensions,rows)
    old={(x["i"],x["m"]):x for x in a["rows"]}
    stable=set(product(*(range(m) for m in ORDERS)))
    layers={}
    base_groups=[]
    for k in range(4):
        op_k=op(matrix_power(G,3**k))
        layers[k]={v for v in stable if op_k(v)==v}
        if k:
            assert layers[k-1]<layers[k]
        base_groups.append(quotient(layers[k],{ZERO}))
    del stable
    assert [x["order"] for x in base_groups]==[27,729,19683,59049]
    assert [x["invariant_factors"] for x in base_groups]==[[27],[3,3,81],[9,9,243],[9,27,243]]

    rows={}
    thresholds={}
    for k in range(4):
        for n in range(k+1,9):
            row=analyze(k,n,G,layers,old)
            rows[k,n]=row
            if row["norm_image"]["order"]==1:
                thresholds[k]=n
                break
        assert thresholds[k]==k+5
    first_by_k={}
    for k in range(3):
        first=next(row for (i,_),row in rows.items() if i==k and not row["same_group_type"])
        assert first["n"]==k+4
        first_by_k[k]={key:first[key] for key in ("k","n","d","extension_degree","absolute_top_degree","H0","H1")}
        assert all(row["same_group_type"]==(n<k+4) for (i,n),row in rows.items() if i==k)
    assert all(row["same_group_type"] for (i,n),row in rows.items() if i>=3)
    first_global=min(first_by_k.values(),key=lambda r:(r["n"],r["k"]))
    assert {r["d"] for r in first_by_k.values()}=={4}
    return {
        "schema":1,"status":"EXACT_TATE_DESCENT_COMPUTED","exit_code":0,"f":895449,"ell":3,
        "stable_coordinate_orders":ORDERS,"gamma_columns":G,"B_layers":base_groups,
        "coordinate_convention":"columns are generator images; rows are reduced by (9,27,243), and subgroup witnesses are in B3",
        "pairs":list(rows.values()),"finite_pair_count":len(rows),"first_different_by_k":first_by_k,
        "first_different_by_top_layer":first_global,"smallest_extension_degree_with_difference":81,
        "minimal_top_field":"F_4 = Q(sqrt(895449), zeta_243+zeta_243^-1)",
        "nonisomorphic_support":"Exactly k in {0,1,2} and n >= k+4.",
        "equal_order_everywhere":True,
        "normalization":{"sigma":"gamma^(3^k)","delta":"sigma-1","norm":"sum_{r=0}^{3^(n-k)-1} sigma^r",
                         "H0":"ker(delta on B_n)/im(norm on B_n)","H1":"ker(norm on B_n)/im(delta on B_n)",
                         "torsion_counts_indices_r_for_3_pow_r":[0,1,2,3,4,5]},
        "tail":{"finite_base_layers_first_zero_norm_top":{k:thresholds[k] for k in range(3)},
                "fixed_base_k_le_2":"For n>=3 use (3^(n-3))*N_(3,k); after threshold N is identically zero, with the same fixed Delta.",
                "stable_k_ge_3":"Delta=0 and N=3^(n-k) on B3; both groups have factors 3^min(n-k,e) for e=2,3,5.",
                "first_saturation_gap_in_stable_base":5},
        "negative_controls":controls(G,layers,base_groups,rows,t),
        "scope":"Exact finite-group certificate in the previously certified oriented tower. Arithmetic interpretation as Tate groups of the negative unit lattice uses the regular cyclotomic unit lattice."
    }
