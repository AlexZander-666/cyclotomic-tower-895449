"""Integer arithmetic and rational isolating intervals for the candidate."""

from fractions import Fraction
from math import gcd, isqrt, lcm


F = 895449
POLY = (1,9,0,-30,0,27,0,-9,0,1)
ORBIT = [pow(4,i,27) for i in range(9)]
SCALE = 1 << 20


def require(condition,message):
    if not condition:
        raise ValueError(message)


def poly_mul(a,b):
    coefficients = [0]*17
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            coefficients[i+j] += x*y
    for i in range(16,8,-1):
        for j,c in enumerate(POLY[:-1]):
            coefficients[i-9+j] -= coefficients[i]*c
    return coefficients[:9]


def characteristic(A,B):
    columns = []
    for j in range(9):
        e = [int(i==j) for i in range(9)]
        x,y = poly_mul(A,e),poly_mul(B,e)
        columns.append(x+y)
    for j in range(9):
        e = [int(i==j) for i in range(9)]
        x,y = poly_mul(A,e),poly_mul(B,e)
        columns.append([F*a for a in y]+x)
    matrix = list(zip(*columns))
    size = 18
    # In the integer Faddeev–LeVerrier recurrence, P_k=A(P_(k-1)+c_(k-1)I).
    previous = matrix
    result = [1]
    for j in range(1,size+1):
        coeff,remainder = divmod(-sum(previous[i][i] for i in range(size)),j)
        require(remainder==0,"nonintegral characteristic recurrence")
        result.append(coeff)
        if j != size:
            updated = list(zip(*(tuple(x+coeff*int(i==k) for k,x in enumerate(row))
                                 for i,row in enumerate(previous))))
            previous = [tuple(sum(x*y for x,y in zip(row,col,strict=True)) for col in updated)
                        for row in matrix]
    return result


def exact_candidate(a,b,denominator):
    A2,B2 = poly_mul(a,a),poly_mul(b,b)
    norm = [x-F*y for x,y in zip(A2,B2,strict=True)]
    if norm != [denominator**2]+[0]*8:
        return {"norm_tau_one":False,"normalized_norm_coefficients_numerator":norm}
    char = characteristic(a,b)
    require(char[-1]==denominator**18,"multiplication norm disagrees with tau")
    normalized = [divmod(c,denominator**j) for j,c in enumerate(char)]
    return {"norm_tau_one":True,"integral":all(r==0 for _,r in normalized),
            "normalized_norm_coefficients_numerator":norm,
            "multiplication_characteristic_polynomial_descending":[c for c,_ in normalized],
            "characteristic_integrality_remainders":[r for _,r in normalized]}


def fraction(value):
    if isinstance(value,dict):
        return Fraction(int(value["numerator"]),int(value["denominator"]))
    if isinstance(value,list):
        return Fraction(*map(int,value))
    return Fraction(value)


def coordinates(candidate):
    require(candidate.get("f",F)==F,"candidate is over the wrong real field")
    if "a_numerators" in candidate and "b_numerators" in candidate:
        a,b = candidate["a_numerators"],candidate["b_numerators"]
        d = int(candidate["denominator"])
        require(d>0,"candidate denominator must be positive")
        a,b = ([int(x) for x in values] for values in (a,b))
    else:
        coord = candidate.get("coordinates",candidate)
        a,b = ([fraction(x) for x in coord[name]] for name in ("a","b"))
        d = lcm(*(x.denominator for x in a+b))
        a,b = ([int(d*x) for x in values] for values in (a,b))
    require(len(a)==len(b)==9,"expected nine ascending coefficients for each quadratic component")
    divisor = gcd(d,*a,*b)
    return [x//divisor for x in a],[x//divisor for x in b],d//divisor


def sign_t(numerator,bits):
    x,v = numerator**2,1 << (2*bits)
    value = ((((x-9*v)*x+27*v**2)*x-30*v**3)*x+9*v**4)*numerator+(1 << (9*bits))
    return (value>0)-(value<0)


def isolate_t(bits):
    start = 5
    signs = [sign_t(i,start) for i in range(-64,65)]
    require(0 not in signs,"unexpected rational root of the cyclotomic polynomial")
    intervals = [(i,i+1,s) for i,s,t in zip(range(-64,64),signs,signs[1:])
                 if s!=t]
    require(len(intervals)==9,"initial intervals do not isolate all nine real roots")
    refined = []
    for lo,hi,sgn in intervals:
        for k in range(start+1,bits+1):
            middle = lo+hi
            sign = sign_t(middle,k)
            require(sign!=0,"unexpected dyadic root")
            lo,hi = (middle,2*hi) if sign==sgn else (2*lo,middle)
        require(sign_t(lo,bits)*sign_t(hi,bits)==-1 and hi==lo+1,"bad isolated real root")
        refined.append((lo,hi))
    # The exact ordering of 2 cos(2π k/27) is reverse to the folded index k.
    ordering = sorted(range(9),key=lambda j:min(ORBIT[j],27-ORBIT[j]),reverse=True)
    by_embedding = {j:interval for j,interval in zip(ordering,refined,strict=True)}
    return [by_embedding[j] for j in range(9)]


def multiply_interval(x,y,scale):
    products = [a*b for a in x for b in y]
    return min(products)//scale,-(-max(products)//scale)


def poly_interval(coefficients,t,scale):
    lo=hi=0
    for c in reversed(coefficients):
        lo,hi = multiply_interval((lo,hi),t,scale)
        lo += c*scale
        hi += c*scale
    return lo,hi


def log_combination(bounds,exponents):
    output = []
    for j in range(9):
        lo=hi=0
        for i,e in enumerate(exponents):
            a,b = bounds[(i+j)%9]
            lo += e*(a if e>=0 else b)
            hi += e*(b if e>=0 else a)
        require(lo<hi and (lo>0 or hi<0),"no definite larger embedding in reciprocal pair")
        output.append([lo,hi])
    return output


def compare_power_of_two(value,exponent):
    # The base is an integer. Negative exponents are strictly below any positive integer.
    if exponent < 0:
        return int(value>0)*2-1
    rhs = 1 << exponent
    return (value>rhs)-(value<rhs)


def trace_bounds(a,b,denominator,logs,order):
    coefficient_bits = max(abs(x).bit_length() for x in a+b)
    initial = max(192,coefficient_bits+96)
    for bits in (initial,initial+128,initial+384):
        S = 1 << bits
        s = isqrt(F*S*S)
        require(s*s < F*S*S < (s+1)**2,"not a strict square-root enclosure")
        output = []
        for j,(t,log) in enumerate(zip(isolate_t(bits),logs,strict=True)):
            sign = 1 if log[0]>0 else -1
            v_lo,v_hi = log if sign==1 else (-log[1],-log[0])
            A = poly_interval(a,t,S)
            B = multiply_interval(poly_interval(b,t,S),(s,s+1),S)
            if sign == -1:
                B = -B[1],-B[0]
            lo = (A[0]+B[0])//denominator
            hi = -(-(A[1]+B[1])//denominator)
            if lo <= 0:
                break
            # Compress the outward dyadic interval before exponentiation.
            removed = max(0,hi.bit_length()-64)
            quantum = 1 << removed
            low,high = lo//quantum,-(-hi//quantum)
            lower_v64 = 128*v_lo//SCALE
            upper_v64 = -(-128*v_hi//SCALE)
            power = order*64
            effective_bits = bits-removed
            # These integer checks sandwich log2(R^m/V^2) strictly between -1/4 and 1/4.
            lower = compare_power_of_two(low**power,power*effective_bits+upper_v64-16)
            upper = compare_power_of_two(high**power,power*effective_bits+lower_v64+16)
            if not (lower==1 and upper==-1):
                break
            output.append({"j":j,"cyclotomic_exponent":ORBIT[j],"quadratic_sign":sign,
                           "t_interval_dyadic_numerators":t,"t_interval_dyadic_bits":bits,
                           "R_interval_dyadic_numerators":[low,high],"R_interval_dyadic_bits":effective_bits,
                           "log2_unit_squared_bounds_in_1_over_64":[lower_v64,upper_v64],
                           "strict_ratio_log2_inside":[[-1,4],[1,4]],
                           "both_integer_inequalities_verified":True})
        if len(output)==9:
            require(2*4**4<5**4 and 9*(5**2+4**2)<19*20,"trace comparison constants are wrong")
            return {"complete_inverse_pairs":output,"trace_lower":18,"trace_strict_upper_fraction":[369,20],
                    "integer_trace_forced":18,"each_positive_pair_forced_to_two":True}
    return None
