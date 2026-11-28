"""Recover small unit exponents using real logarithms, then check exact products."""

from decimal import Decimal, localcontext

from field import power, require, scale


def decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def roots(k, precision):
    if not k:
        return [Decimal(-1)]

    def cubic(t):
        return t*t*t - 3*t + 1

    values = []
    for bounds in [(-2,-1),(0,1),(1,2)]:
        low, high = map(Decimal,bounds)
        positive = cubic(low)>0
        for _ in range(4*precision + 8):
            mid = (low+high)/2
            if mid in (low,high) or not cubic(mid):
                break
            if (cubic(mid)>0)==positive:
                low=mid
            else:
                high=mid
        values.append(mid)
    return values


def real_logs(k, f, values, precision, norm_one_count):
    d=3**k
    with localcontext(prec=precision):
        su=Decimal(f).sqrt()
        result=[]
        for t in roots(k, precision):
            embeddings=([],[])
            for index,value in enumerate(values):
                a,b=value[:d],value[d:]
                z0=sum(decimal(c)*t**i for i,c in enumerate(a))
                zs=su*sum(decimal(c)*t**i for i,c in enumerate(b))
                conjugates=(z0+zs,z0-zs)
                # The Gauss targets passed an exact relative norm-one test.
                # Evaluating the larger embedding avoids losing the tiny reciprocal.
                if index>=len(values)-norm_one_count:
                    chosen=max((0,1),key=lambda j:abs(conjugates[j]))
                    if not conjugates[chosen]:
                        return None
                    logarithm=abs(conjugates[chosen]).ln()
                    embeddings[chosen].append(logarithm)
                    embeddings[1-chosen].append(-logarithm)
                else:
                    if not all(conjugates):
                        return None
                    for j,z in enumerate(conjugates):
                        embeddings[j].append(abs(z).ln())
            result.extend(embeddings)
        return result


def rounded_solution(rows, n, precision):
    with localcontext(prec=precision):
        for k in range(n):
            pivot=max(range(k,len(rows)),key=lambda i:abs(rows[i][k]))
            if abs(rows[pivot][k]) < Decimal(10)**(-precision//2):
                return None
            rows[k],rows[pivot]=rows[pivot],rows[k]
            leading=rows[k][k]
            rows[k]=[x/leading for x in rows[k]]
            for j,row in enumerate(rows):
                if j!=k and row[k]:
                    rows[j]=[x-row[k]*y for x,y in zip(row,rows[k])]
        transposed=zip(*(row[n:] for row in rows[:n]))
        answers=[]
        for vector in transposed:
            rounded=[int(c.to_integral_value()) for c in vector]
            if any(abs(c-x)>Decimal(1)/10**6 for c,x in zip(vector,rounded)):
                return None
            answers.append(rounded)
        return answers


def rebuild(real, units, inverses, exponents):
    value=real.one
    for k,positive,negative in zip(exponents,units,inverses,strict=True):
        value=real.mul(value,power(real,positive if k>=0 else negative,abs(k)))
    return value


def exact_exponents(real, units, inverses, targets, norm_one_count):
    count=len(units)
    for precision in (96,256,768,1536,3072,6144):
        logs=real_logs(real.k,real.f,units+targets,precision,norm_one_count)
        guessed=rounded_solution(logs,count,precision) if logs else None
        if guessed is None:
            continue
        answers=[]
        for exponents,target in zip(guessed,targets,strict=True):
            rebuilt=rebuild(real,units,inverses,exponents)
            if target==rebuilt:
                answers.append((exponents,0))
            elif target==scale(rebuilt,-1):
                answers.append((exponents,1))
            else:
                break
        if len(answers)==len(targets):
            return answers,precision
    require(False,"no integer exponent proposal passed exact field reconstruction")
