"""Independently verify p=3 spectra by Cayley paths and weak compositions."""
from collections import Counter,deque
from fractions import Fraction
from itertools import product
from math import gcd,lcm


class Classes:
    def __init__(self,moduli,sigma,tau,target):
        self.moduli=tuple(moduli)
        self.sigma_matrix=tuple(map(tuple,sigma))
        self.tau_matrix=tuple(map(tuple,tau))
        self.zero=(0,)*len(moduli)
        self.elements=tuple(product(*(range(m) for m in moduli)))
        self.target=tuple(target)
        assert self.target!=self.zero and self.scale(3,self.target)==self.zero
        assert set(self.elements)==set(map(self.sigma,self.elements))==set(map(self.tau,self.elements))
        for a in self.elements:
            assert self.sigma(self.tau(a))==self.tau(self.sigma(a))
            assert self.tau(self.tau(a))==a and self.sigma(self.sigma(self.sigma(a)))==a
            assert self.linear((1,1,1),self.orbit(a))==self.zero
        assert [a for a in self.elements if self.sigma(a)==a]==sorted(
            self.scale(k,self.target) for k in range(3))
        assert self.tau(self.target)==self.scale(-1,self.target)

    def normalize(self,coords):
        return tuple(c%m for c,m in zip(coords,self.moduli,strict=True))

    def add(self,a,b):
        return self.normalize([x+y for x,y in zip(a,b,strict=True)])

    def scale(self,k,a):
        return self.normalize([k*x for x in a])

    def linear(self,v,cols):
        return self.normalize([sum(k*c[i] for c,k in zip(cols,v,strict=True)) for i in range(len(self.moduli))])

    def sigma(self,a):
        return self.linear(a,self.sigma_matrix)

    def tau(self,a):
        return self.linear(a,self.tau_matrix)

    def orbit(self,a):
        return (a,self.sigma(a),self.sigma(self.sigma(a)))

    def order(self,a):
        return lcm(*(m//gcd(m,x) for x,m in zip(a,self.moduli,strict=True)))

    def divisor_to_class(self,a,v):
        # Integrate v_i=n_i-n_{i-1}, anchoring n_2=0.
        assert len(v)==3 and sum(v)==0
        return self.linear((v[0],v[0]+v[1],0),self.orbit(a))

    def one_pole(self,a):
        """Directed Cayley distances from 0 for a pole at the chosen slot."""
        steps=[self.divisor_to_class(a,[-1,1,0]),self.divisor_to_class(a,[-1,0,1])]
        assert steps==[self.scale(-1,a),self.scale(-1,self.add(a,self.sigma(a)))]
        queue=deque([self.zero])
        path={self.zero:(0,0)}
        while queue:
            b=queue.popleft()
            for j,u in enumerate(steps):
                point=self.add(b,u)
                if point in path:
                    continue
                coords=list(path[b])
                coords[j]+=1
                path[point]=tuple(coords)
                queue.append(point)
        if self.target not in path:
            return None
        r,s=path[self.target]
        v=(-r-s,r,s)
        assert self.divisor_to_class(a,v)==self.target and 0<r+s<=2*(self.order(a)-1)
        return {"height":r+s,"valuations":v,"cayley_step_classes":steps}

    def modular_construction(self,a,slot):
        order=self.order(a)
        cyc=self.orbit(a)
        n=next(n for n in product(range(order),repeat=3) if self.linear(n,cyc)==self.target)
        v=tuple(n[i]-n[i-1] for i in range(3))
        adjusted=[x%order for x in v]
        adjusted[slot]=-sum(adjusted[i] for i in range(3) if i!=slot)
        assert all((x-y)%order==0 for x,y in zip(v,adjusted,strict=True))
        assert adjusted[slot]<0 and all(adjusted[i]>=0 for i in range(3) if i!=slot)
        assert sum(adjusted)==0 and self.divisor_to_class(a,adjusted)==self.target
        assert -adjusted[slot]<=2*(order-1)
        return {"slot":slot,"order":order,"original_integration_coeffs":n,
                "original_valuations":v,"adjusted_valuations":adjusted}

    def supported_one_pair_any_height(self,a):
        # Orders modulo ord(a) suffice for any common pole/zero multiplicity,
        # because the transfer class of the divisor only uses those residues.
        result=[]
        for offset in (1,2):
            for k in range(1,self.order(a)+1):
                v=[0,0,0]
                v[0]=-k
                v[offset]=k
                if self.divisor_to_class(a,v)==self.target:
                    result.append((offset,k))
        return result

    def best_at(self,a,H):
        # All possible zero-sum triples are generated as weak compositions
        # of 3H after adding H. Sum two cycle contributions and minimize poles.
        def candidates(slot):
            result={}
            for x in range(3*H+1):
                for y in range(3*H-x+1):
                    v=(x-H,y-H,2*H-x-y)
                    item=self.divisor_to_class(slot,v)
                    poles=sum(i<0 for i in v)
                    if item not in result or poles<result[item][0]:
                        result[item]=(poles,v)
            return result
        left,right=candidates(a),candidates(self.tau(a))
        options=[]
        for cls,(cost,v) in left.items():
            rest=self.add(self.target,self.scale(-1,cls))
            if rest in right:
                cost2,w=right[rest]
                options.append((cost+cost2,v,w))
        if not options:
            return None
        poles,v,w=min(options)
        assert self.add(self.divisor_to_class(a,v),self.divisor_to_class(self.tau(a),w))==self.target
        return {"poles":poles,"orbit_valuations":[v,w]}

    def audit(self):
        rows=[]
        bounded={}
        for a in self.elements:
            order=self.order(a)
            a1=self.one_pole(a)
            a2=self.one_pole(self.tau(a))
            assert (a1 is None)==(a2 is None)==(order%3!=0)
            minima=[]
            pareto=[]
            designated=[]
            one_pair=[]
            if a1 is not None:
                for slot,b in enumerate(self.orbit(a)):
                    marked=self.one_pole(b)
                    assert marked["height"]==a1["height"]
                    designated.append(self.modular_construction(a,slot))
                best=float("inf")
                cap=min(a1["height"],a2["height"])
                for H in range(1,cap+1):
                    score=self.best_at(a,H)
                    minima.append(score)
                    if score and score["poles"]<best:
                        best=score["poles"]
                        pareto.append((H,best))
                assert pareto and pareto[-1]==(cap,1)
                one_pair=[self.supported_one_pair_any_height(b) for b in (a,self.tau(a))]
            else:
                assert order%3!=0 and self.best_at(a,2) is None
            bounded[a]=tuple(pareto)
            rows.append({"class":a,"order":order,"pareto_height_poles":pareto,
                         "one_pole_bfs_in_two_cycles":[a1,a2],"designated_proofs_in_first_cycle":designated,
                         "any_height_one_zero_one_pole":one_pair,"best_at_heights_from_one":minima})
        for a in self.elements:
            assert bounded[a]==bounded[self.sigma(a)]==bounded[self.tau(a)]
        counts=Counter(bounded.values())
        distributions=[{"pareto_height_poles":key,"class_count":n,
                         "conditional_density":str(Fraction(n,len(self.elements)))}
                        for key,n in sorted(counts.items())]
        return {"moduli":self.moduli,"sigma_columns":self.sigma_matrix,"tau_columns":self.tau_matrix,
                "chosen_target":self.target,"ordered_class_rows":rows,"conditional_density_by_spectrum":distributions}
