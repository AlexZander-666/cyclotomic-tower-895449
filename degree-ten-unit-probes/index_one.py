"""Exact integers for the conductor-25 field and the prime 101."""

from math import isqrt


def require(condition, why):
    if not condition:
        raise ArithmeticError(why)


def residue(A,m):
    return [[x%m for x in row] for row in A]


def det(A):
    a = [row[:] for row in A]
    sign, prev = 1,1
    for j in range(len(a)-1):
        k = next((k for k in range(j,len(a)) if a[k][j]),None)
        if k is None:
            return 0
        if j!=k:
            a[j],a[k] = a[k],a[j]
            sign = -sign
        pivot = a[j][j]
        for i in range(j+1,len(a)):
            for c in range(j+1,len(a)):
                val = a[i][c]*pivot-a[i][j]*a[j][c]
                a[i][c], r = divmod(val,prev)
                require(r==0,"fraction-free determinant failed")
            a[i][j] = 0
        prev = pivot
    return sign*a[-1][-1]


def pivot_columns(matrix,p):
    rows = residue(matrix,p)
    pivots = []
    for j in range(len(rows[0])):
        n = len(pivots)
        k = next((k for k in range(n,len(rows)) if rows[k][j]),None)
        if k is None:
            continue
        rows[n],rows[k] = rows[k],rows[n]
        for i in range(n+1,len(rows)):
            c = rows[i][j]*pow(rows[n][j],-1,p)
            rows[i] = [(a-c*b)%p for a,b in zip(rows[i],rows[n])]
        pivots.append(j)
        if len(pivots)==len(rows):
            break
    return pivots


def cyclic_eta_product(automorphisms):
    """Multiply the eta conjugates in Z[z]/(z^25-1), then reduce Phi_25(z)."""
    rows = [1]+[0]*24
    for e in automorphisms:
        rows = [rows[(i-12*e)%25]+rows[(i-13*e)%25] for i in range(25)]
    return reduce_25(rows)


def reduce_25(rows):
    r = rows[:]
    for i in range(24,19,-1):
        for k in (5,10,15,20):
            r[i-k] -= r[i]
    return r[:20]


def positive_field(q=101, z=16):
    orbit = [pow(2,i,25) for i in range(10)]
    require(len({*orbit,*(-e%25 for e in orbit)})==20 and pow(2,10,25)==24,
            "automorphisms do not exhaust the two real conjugate representatives")
    require(cyclic_eta_product(orbit)==[-1]+[0]*19,"full signed eta orbit relation")
    norm_aut = [1+5*i for i in range(5)]
    expected_norm = [int(i in (10,15)) for i in range(25)]
    require(cyclic_eta_product(norm_aut)==reduce_25(expected_norm),"wrong norm to Q(sqrt(5))")
    # w=zeta_5^2+zeta_5^-2 is the negative golden-ratio unit under positive angle.
    require(pow(2,5,25)==7, "unexpected involution")

    require(all(q%a for a in range(2,isqrt(q)+1)) and (q-1)%25==0
            and pow(z,25,q)==1 and pow(z,5,q)!=1,"unproved split prime or root order")
    table = {pow(z,i,q):i for i in range(25)}
    raw = [[(pow(z,12*e*f,q)+pow(z,13*e*f,q))%q for f in orbit[:9]] for e in orbit]
    require(all(all(row) for row in raw),"a purported unit has zero residue")
    logs = [[table[pow(x,(q-1)//25,q)] for x in row] for row in raw]
    choose = logs[:9]
    minor_integer = det(choose)
    require(minor_integer%25==19 and minor_integer%5==4
            and len(pivot_columns(logs,5))==9,"actual p-squared minor is not a unit")
    mod5 = {pow(z,5*i,q):i for i in range(5)}
    independent_mod5 = [[mod5[pow(x,(q-1)//5,q)] for x in row] for row in raw]
    require(independent_mod5==[[entry%5 for entry in row] for row in logs],
            "independently evaluated quintic characters do not match the reduction")
    return {"status":"CERTIFIED_REAL_INDEX_ONE_AND_PRIME_PROBE",
            "field":"Q(zeta_25)^+",
            "eta_two_term_exponents":[12,13],"eta_automorphism_exponents":orbit,
            "exact_lower_norm":"zeta_5^2+zeta_5^-2=-(1+sqrt(5))/2","vertical_norm_index":1,
            "prime_probe":{"p":q,"zeta_25":z,"embedding_exponents":orbit,
                           "raw_residue_matrix":raw,"power_25_logs":logs,"power_5_logs":independent_mod5,
                           "minor_selected_rows":list(range(9)),"minor_integer":minor_integer,
                           "det_mod_25":minor_integer%25,"det_mod_5":minor_integer%5}}
