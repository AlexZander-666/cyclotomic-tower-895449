"""Verify full universal-norm lattices and the identified integral two-quotients."""

from itertools import product
from math import lcm, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "universal-norms"
sys.path.insert(0, str(PREVIOUS / "independent"))
from exponents import exact_exponents, rebuild
from field import RealTowerRing, add, extract_bases, power, require, scale, solve
from lattice import identity, integer_coordinates, kernel, norm_one_lattice, smith, span
from verify import active_basis

F=895449


def apply(columns, coordinates):
    return tuple(sum(c*x for c,x in zip(coordinates,row,strict=True)) for row in zip(*columns))


def solve_coordinates(basis, vector):
    if not basis:
        require(not any(vector),"nonzero vector in the trivial lattice")
        return ()
    return integer_coordinates(basis,vector)


def same_lattice(left,right):
    require(len(left)==len(right),"unequal basis ranks")
    for source,target in ((left,right),(right,left)):
        for column in source:
            solve_coordinates(target,column)


def kind(numerator, denominator):
    expressed=[integer_coordinates(numerator,column) for column in denominator]
    factors,divisors=smith(expressed,len(numerator))
    return [x for x in factors if x!=1],divisors


def signed_unit(field, units, inverses, vector, sign):
    return scale(rebuild(field,units,inverses,vector),(-1)**sign)


def ratio_and_product(field,value):
    reflected=field.tau(value)
    return field.mul(value,field.inverse(reflected)),field.mul(value,reflected)


def serialize(value):
    return [str(x) for x in value]


def parity_sum(a,b):
    return tuple((x+y)%2 for x,y in zip(a,b,strict=True))


def mod2_labeler(basis, rank):
    subgroup={(0,)*rank}
    for column in basis:
        subgroup |= {parity_sum(a,column) for a in subgroup}

    def label(vector):
        return min(parity_sum(vector,a) for a in subgroup)

    return label


def class_map(w,pl,pv):
    """Test the actual inclusion on every binary representative of the two quotients."""
    r=len(w)
    pl_label=mod2_labeler(pl,r)
    pv_coordinates_in_w=[integer_coordinates(w,v) for v in pv]
    pv_label=mod2_labeler(pv_coordinates_in_w,r)
    for identity_vector in identity(r):
        integer_coordinates(pl,scale(identity_vector,2))
        inverse_image=apply(w,scale(identity_vector,2))
        integer_coordinates(pv,inverse_image)
    image={}
    all_binary=list(product(range(2),repeat=r))
    for vector in all_binary:
        key=pv_label(vector)
        answer=pl_label(apply(w,vector))
        require(image.setdefault(key,answer)==answer,"inclusion on two-cosets is not well defined")
    require(len(set(image.values()))==len(image) and
            set(image.values())=={pl_label(v) for v in all_binary},
            "inclusion of the two quotient lattices is not bijective")
    return pl_label,pv_label,image


def positive_circular_check(k,field,units,inverses,p):
    if not k:
        require(not p,"quadratic base has nontrivial positive free rank")
        return {"positive_free_rank":0,"rho_is_one":True,"quotient_by_squared_orbit":[]}
    pi=(2,-1,0,0,0,0)
    rho=field.mul(field.gamma(pi),field.inverse(pi))
    shifted=field.gamma(rho)
    require(field.tau(rho)==rho and field.tau(shifted)==shifted and
            field.mul(field.mul(rho,shifted),field.gamma(shifted))==field.one,
            "circular square orbit is not a positive norm-one cocycle")
    powers,_=exact_exponents(field,units,inverses,[rho,shifted],0)
    expressed=[integer_coordinates(p,exponents) for exponents,_ in powers]
    factors,_=smith(expressed,len(p))
    require(factors==[2,2],"positive squared orbit has wrong integral lattice index")
    return {"positive_free_rank":len(p),"rho_is_one":False,"quotient_by_squared_orbit":factors,
            "rho_exponents_and_sign":powers[0][0]+[powers[0][1]],
            "gamma_rho_exponents_and_sign":powers[1][0]+[powers[1][1]],
            "rho_in_real_basis":serialize(rho)}


def representatives(field, units, inverses, w, p, v, d, d_sign, tau, tau_sign,
                    pl_label, pv_label, quotient_bijection):
    r=len(units)
    standard=identity(r)
    # Choose classes by row reduction over F2. Then multiply the original unit
    # by the order of its anti-part modulo V; this preserves its two-coset.
    generators=[]
    visited={pl_label((0,)*r)}
    for i in range(r-1,-1,-1):
        exponent=standard[i]
        if pl_label(exponent) in visited:
            continue
        delta=add(exponent,scale(tau[i],-1))
        order=lcm(*(entry.denominator for entry in solve(v,delta)))
        require(order%2==1,"a representative needs an even multiple")
        in_w=scale(exponent,order)
        integer_coordinates(w,in_w)
        generators.append((i+1,order,in_w))
        previous=list(visited)
        visited|={pl_label(add(vector,exponent)) for vector in previous}
    require(len(visited)==len(quotient_bijection),"chosen independent representatives do not span")
    generators.sort()
    expected_gens=[] if field.k==0 else [(4,81),(5,81)]
    require([(i,order) for i,order,_ in generators]==expected_gens,
            "the canonical low-layer basis representatives differ")

    answer=[]
    for bits in product(range(2),repeat=len(generators)):
        x=apply([item[2] for item in generators],bits) if generators else (0,)*r
        in_w=integer_coordinates(w,x)
        original_class=pl_label(x)
        w_class=pv_label(in_w)
        require(quotient_bijection[w_class]==original_class,
                "representative passes a computed lattice but fails the natural map")
        value=signed_unit(field,units,inverses,x,0)
        sign=sum(a*b for a,b in zip(tau_sign,x))%2
        x_tau=apply(tau,x)
        ratio=add(x,scale(x_tau,-1))
        norm=add(x,x_tau)
        exact_ratio,exact_norm=ratio_and_product(field,value)
        ratio_in_v=integer_coordinates(v,ratio)
        ratio_in_d=integer_coordinates(d,ratio)
        norm_in_p=solve_coordinates(p,norm)
        circle_sign_correction=(sign-sum(a*b for a,b in zip(d_sign,ratio_in_d)))%2
        require(exact_ratio==signed_unit(field,units,inverses,ratio,sign) and
                exact_norm==signed_unit(field,units,inverses,norm,sign) and
                field.tau(exact_norm)==exact_norm and field.mul(exact_norm,exact_ratio)==field.mul(value,value),
                "the representative unit, signed ratio or square decomposition differs")
        d_fundamental=apply(d,ratio_in_d)
        v_fundamental=apply(v,ratio_in_v)
        require(exact_ratio==signed_unit(field,units,inverses,d_fundamental,sign) and
                exact_ratio==signed_unit(field,units,inverses,v_fundamental,sign),
                "both explicit Gauss and universal norm basis expressions must reproduce the exact ratio")
        original=apply([standard[i-1] for i,_,_ in generators],bits) if generators else (0,)*r
        original_value=signed_unit(field,units,inverses,original,0)
        original_ratio,original_norm=ratio_and_product(field,original_value)
        exponent=(generators[0][1]-1)//2 if generators else 0
        preserving=add(original,scale(add(original,scale(apply(tau,original),-1)),exponent))
        preserving_unit=signed_unit(field,units,inverses,preserving,0)
        require(preserving_unit==field.mul(original_value,power(field,original_ratio,exponent)) and
                field.mul(preserving_unit,field.tau(preserving_unit))==original_norm and
                value==field.mul(preserving_unit,power(field,original_norm,exponent)),
                "mixed representative correcting power failed to preserve the original norm")
        integer_coordinates(w,preserving)
        answer.append({"bits":bits,"exponents_with_sign":x+(0,),"real_coordinates":serialize(value),
                       "norm_preserving_exponents_with_sign":preserving+(0,),
                       "comparison_cosets_mod2":{"E_over_PL":original_class,"W_over_PV":w_class},
                       "ratio_in_v_columns":ratio_in_v,"ratio_in_ordered_gauss_units":ratio_in_d,
                       "ratio_extra_minus_one_power":circle_sign_correction,
                       "ratio_fundamental_exponents_with_sign":ratio+(sign,),
                       "norm_to_positive_coordinates":norm_in_p,"norm_to_positive_sign":sign,
                       "exact_square_factorization_verified":True})
    require(len({row["comparison_cosets_mod2"]["E_over_PL"] for row in answer})==len(answer),
            "duplicate proposed representatives")
    return answer,[(i,order) for i,order,_ in generators]


def one_layer(old,fields):
    k=old["k"]
    raw,raw_record=active_basis(fields,k)
    field=RealTowerRing(k,F)
    units,integer_basis=extract_bases(raw,field)
    inverses=[field.inverse(u) for u in units]
    require(all(unit==field.one for unit in (field.mul(u,v) for u,v in zip(units,inverses))),
            "fundamental unit inversion failed in real coordinates")
    rank=len(units)
    e=identity(rank)
    tau=old["tau_free_columns"]
    tau_sign=old["tau_sign_row"]
    for j,u in enumerate(units):
        require(field.tau(u)==signed_unit(field,units,inverses,tau[j],tau_sign[j]),
                "the frozen signed tau does not reconstruct in the actual ring")
    require(field.tau(scale(field.one,-1))==scale(field.one,-1),"minus one is not fixed")

    delta=[add(ej,scale(tj,-1)) for ej,tj in zip(e,tau,strict=True)]
    parity=tuple(tau_sign)+(-2,)
    p=[x[:-1] for x in kernel([row+(0,) for row in zip(*delta)]+[parity],rank+1)]
    l,_=norm_one_lattice(tau,tau_sign)
    same_lattice(l,old["l_free_columns"])
    v=old["v_free_columns"]
    gauss=old["d_unit_exponents_and_sign"]
    d,d_sign=[row[:-1] for row in gauss],[row[-1] for row in gauss]
    same_lattice(v,d)
    for z in delta:
        integer_coordinates(l,z)
    for basis,sign,test in ((p,0,lambda x:field.tau(x)==x),
                            (l,0,lambda x:field.mul(x,field.tau(x))==field.one)):
        for vector in basis:
            unit=signed_unit(field,units,inverses,vector,sign)
            integer_coordinates(integer_basis,unit)
            require(test(unit),"basis vectors do not obey the exact signed field condition")

    # Solve delta*x = v*y in the full integral lattice, then project to x.
    # y is determined by x since the V columns are independent.
    equations=[tuple(row)+tuple(-a for a in rhs) for row,rhs in zip(zip(*delta),zip(*v),strict=True)]
    w=[column[:rank] for column in kernel(equations,rank+len(v))]
    require(len(w)==rank,"full norm lattice has incorrect rank")
    for z in w:
        integer_coordinates(v,apply(delta,z))
    pl=span(p+l,rank)
    pv=span(p+[tuple(row) for row in v],rank)
    e_pl,e_pl_minors=kind(e,pl)
    w_pv,w_pv_minors=kind(w,pv)
    e_w,e_w_minors=kind(e,w)
    require(e_pl==w_pv==([] if k==0 else [2,2]) and e_w==old["l_mod_v_smith"],
            "full-unit quotient, norm index or two-gluing differs")

    norm_mod_squares=[]
    for j,u in enumerate(units):
        exponents=add(e[j],tau[j])
        target=solve_coordinates(p,exponents)
        sign=tau_sign[j]
        require(field.mul(u,field.tau(u))==signed_unit(field,units,inverses,exponents,sign),
                "exact quadratic norm fails")
        norm_mod_squares.append(tuple(i%2 for i in target)+(sign,))
    norm_images={(0,)*(len(p)+1)}
    for vector in norm_mod_squares:
        norm_images|={parity_sum(value,vector) for value in norm_images}
    require(len(norm_images)==prod(e_pl),"quadratic norm mod squares misses an integral class")
    pl_label,pv_label,bijection=class_map(w,pl,pv)
    rows,generators=representatives(field,units,inverses,w,p,v,d,d_sign,tau,tau_sign,
                                   pl_label,pv_label,bijection)
    return {
        "k":k,"pari_log":raw_record,"free_unit_rank":rank,"p_free_columns":p,"l_free_columns":l,
        "v_free_columns":v,"w_free_columns":w,"pl_free_columns":pl,"pv_free_columns":pv,
        "e_mod_p_l_smith":e_pl,"w_mod_p_v_smith":w_pv,"e_mod_w_smith":e_w,
        "indices":{"E:PL":prod(e_pl),"W:PV":prod(w_pv),"E:W":prod(e_w)},
        "determinantal_divisors":{"E/PL":e_pl_minors,"W/PV":w_pv_minors,"E/W":e_w_minors},
        "natural_inclusion_bijection":[{"W_over_PV":x,"E_over_PL":y} for x,y in bijection.items()],
        "mixed_generators_by_fundamental_index_and_power":generators,"mixed_representatives":rows,
        "positive_circular_squares":positive_circular_check(k,field,units,inverses,p),
        "norm_mod_positive_squares":{"columns_in_P_free_then_sign":norm_mod_squares,
                                     "image_order":len(norm_images)},
        "torsion_fixed_in_all_groups":2,"full_norm_criterion":"delta E lies in V, including actual sign"
    }


def verify(fields,signed,direct):
    require(signed["status"]=="INDEPENDENT_INTEGRAL_UNIVERSAL_NORMS_VERIFIED" and signed["exit_code"]==0 and
            direct["status"]=="EXACT_INTEGRAL_UNIVERSAL_NORMS_VERIFIED" and direct["exit_code"]==0,
            "frozen low-layer source is not certified")
    layers=[one_layer(old,fields) for old in signed["layers"]]
    require([row["k"] for row in layers]==[0,1],"incorrect covered source layers")
    return {"status":"INDEPENDENT_FULL_UNIT_NORMS_VERIFIED","exit_code":0,"f":F,"layers":layers,
            "signed_tau_independently_reconstructed":True,
            "scope":"integral unit exponents in the two previously certified fields, including the 2-quotient",
            "general_arithmetic_map":"inclusion induces W/PV ≅ E/PL; injective because L/V has odd order, surjective because E/W has odd order and E/PL is 2-torsion",
            "first_stable_full_norm_top_by_layer":signed["first_stable_norm_top"]}
