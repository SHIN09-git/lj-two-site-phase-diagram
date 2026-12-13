"""Rebuild the original list and certify the 22 + 44 digit transient bounds.

Run: python -B verify.py   (Python >=3.10, standard library only).
All decisions use integer or rational comparisons. Floats are for display only.
"""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from support import check, support_points

ALPH = range(5,28)
LOW, HIGH = Q(35,41), Q(28,29)
REFERENCE = "7c2bbbd23bae8c15d4fbf6ee1c285249ac526acebba1e0b2be2c9f0b9a1408be"
W = (6,17,8,9,8,8,16,7,7,10,8,13,13,5,8,5,8,11,9,7,8,
     18,7,8,12,7,6,19,6,8,17,6,12,10,8,14,5,8,11,14,9,12)
T = (13,)+W+(6,)
E = (9,10,5,11,8,9,5,21,5,25,5,7,15,10,9,11,12,9,7,8,6,9)

def read(word, x):
    # Left-to-right composition: the last letter encountered is innermost
    # in the spatial sense, hence the outermost map in the composition.
    for a in word:
        x = 1 - 1/(a+1+x)
    return x

def pq(w,x,y):
    """Unsorted P=L_left+1, Q=L_right+1 at the central 1, with x,y outer tails."""
    k=len(w)//2
    return (1+w[k-1]+read(w[:k-1],x), 1+w[k]+read(w[:k:-1],y))

def line(kind,pair):
    """The boundary test is b - m V > k(V), V>=0, m>=0."""
    p,q=sorted(pair)
    check(6<p<=q)
    if kind=="edge":
        a,u=p-1, 1-1/q
        return (a*u-1)/(a-u), (a*u+1)/(a-u)
    check(kind=="third")
    return (p+q)/(p*q+1), (q-p)/(p*q+1)

@cache
def supports():
    return tuple(pair for pair,_ in support_points())

def clearance(kind,pair):
    b,m=line(kind,pair)
    tab=supports()
    i=bisect_left(tab,(m,))
    check(0<i<len(tab), "slope outside the support hull")
    u,c=tab[i-1]; v,d=tab[i]
    return b-(c*(v-m)+d*(m-u))/(v-u)

def penetration(kind,pair):
    """A positive value proves an interior hit at one of the 16 sampled heights."""
    b,m=line(kind,pair)
    return max(V.lo()*m+K.lo()-b for _,(V,K,*_) in support_points())

def hits(w,bans):
    for k in range(2,min(44,len(w))+1,2):
        for i in range(len(w)-k+1):
            z=w[i:i+k]
            if z in bans:
                yield (i,z,bans[z])

def clean(w,bans):
    return next(hits(w,bans),None) is None

def expand(big):
    return tuple(d for a in big for d in (a,1))

def periodic_hits(w,bans):
    check(len(w)>0)
    z=w*(2+43//len(w))
    return [(i,b,k) for i,b,k in hits(z[:len(w)+43],bans) if i<len(w)]

def byte_table(original):
    lines=["test,large_digits"]
    for w in sorted(original,key=lambda z:(len(z),z)):
        lines.append(original[w]+","+" ".join(map(str,w)))
    return ("\n".join(lines)+"\n").encode("ascii")

def neighbors(bans):
    return {a:tuple(b for b in ALPH if (a,b) not in bans) for a in ALPH}

def surround(active,bans):
    nn=neighbors(bans)
    return [(x,)+w+(y,) for w in active for x in nn[w[0]] for y in nn[w[-1]]
            if clean((x,)+w+(y,),bans)]

@cache
def reconstruct():
    # No input CSV, phase polynomials or imported decision code.
    check(any(H.lo()**2+t.lo()**2+4*t.lo()>5
              for _,(_,_,_,H,t) in support_points()),"digit 4")
    check(penetration("third",(6+Q(5,6),29+Q(5,6)))>0, "digit >=28")
    queue=[(a,b) for a in ALPH for b in ALPH if a<=b]
    bans={}; original={}; counts=Counter()
    cm=pm=Q(1)
    for n in range(2,45,2):
        check(queue and len(queue)==len(set(queue)))
        more=[]
        for w in queue:
            check(len(w)==n)
            lo=pq(w,LOW,LOW); hi=pq(w,HIGH,HIGH)
            x=clearance("edge",lo); y=clearance("third",hi)
            if min(x,y)>0:
                cm=min(cm,x,y)
                counts["pass"]+=1
                continue
            if x<=0 and (p:=penetration("edge",hi))>0:
                tag="edge"
            elif y<=0 and (p:=penetration("third",lo))>0:
                tag="third"
            else:
                counts["extend"]+=1
                more.append(w)
                continue
            pm=min(pm,p)
            check(w not in bans)
            counts[tag]+=1
            original[w]=tag
            bans[w]=bans[w[::-1]]=tag
        if n<44:
            queue=surround(more,bans)
        else:
            check(not more,"unresolved after 44")
    check(counts==Counter({"pass":5015,"extend":97,"edge":812,"third":6920}))
    check(len(original)==7732 and len(bans)==15449)
    digest=sha256(byte_table(original)).hexdigest()
    check(digest==REFERENCE, "list differs")
    check(cm>Q(38,10**50) and pm>Q(17,10**48), "table margins")
    return bans,original,counts,cm,pm

def warmup(kind,bans):
    # j starts at zero. Check crossed edges for j>=11 and the third for j>=22.
    # At every depth the full legal word is checked modulo reversal, but
    # at the last level the past and future bounds need both orientations.
    nn=neighbors(bans)
    queue=[(a,b) for a in ALPH for b in nn[a] if a<=b]
    last=22 if kind=="edge" else 44
    counts=[]; minimum=Q(1); winner=None
    for n in range(2,last+1,2):
        check(len(queue)==len(set(queue)) and queue)
        more=[]
        for w in queue:
            if n<last:
                x=LOW if kind=="edge" else HIGH
                d=clearance(kind,pq(w,x,x))
            elif kind=="edge":
                d=min(clearance(kind,pq(z,Q(5,6),LOW)) for z in (w,w[::-1]))
            else:
                d=Q(1)
                for z in (w,w[::-1]):
                    l=max(nn[z[0]]); r=max(nn[z[-1]])
                    x=Q(2*l+1,2*l+2)
                    y=Q(r+1,r+2)
                    d=min(d,clearance(kind,pq(z,x,y)))
            if d<=0:
                more.append(w)
            elif d<minimum:
                minimum,winner=d,w
        counts.append((n,len(queue)-len(more),len(more)))
        if not more:
            break
        if n==last:
            raise ArithmeticError(("unresolved warmup",kind,more[0]))
        queue=surround(more,bans)
    check(not more)
    passes=sum(x for _,x,_ in counts)
    expanded=sum(y for _,_,y in counts)
    if kind=="edge":
        check((passes,expanded)==(1745,18) and minimum>Q(2,10**25))
    else:
        check((passes,expanded)==(3354,79) and minimum>Q(64,10**50))
    return (counts,minimum,winner)

def bridge(bans):
    # Independent failure-link automaton over all proper prefixes.
    states={w[:j] for w in bans for j in range(len(w))}
    go={}; fail={():()}
    for w in sorted(states,key=len):
        if w:
            fail[w]=() if len(w)==1 else go[fail[w[:-1]]][w[-1]]
            check(fail[w] is not None, "nonminimal forbidden prefix")
        row={}
        for a in ALPH:
            z=w+(a,)
            f=go[fail[w]][a] if w else ()
            if z in bans:
                row[a]=None
            elif z in states:
                check(f is not None)
                row[a]=z
            else:
                row[a]=f
        go[w]=row
    live=states
    while True:
        nxt={w for w in live if any(z in live for z in go[w].values())}
        if nxt==live:break
        live=nxt
    reset=()
    for _ in range(44):
        reset=go[reset][6]
    check(reset in live and go[reset][6]==reset)
    ok=live
    for _ in range(44):
        ok={w for w in ok if go[w][6] in ok}
    sizes=[len(ok)]
    for _ in range(4):
        ok={w for w in live if any(z in ok for z in go[w].values())}
        sizes.append(len(ok))
    check(ok==live and sizes==[18184,20010,20907,21384,21707],"bridge")
    return len(states),sizes

def examples(bans):
    check(all((a+2)*(b+2)<=225 for a in ALPH for b in ALPH if (a,b) not in bans))
    check(len(W)==42 and bans[T]=="third")
    pure=(12,)+W+(6,)
    shifted=(13,)+W+(5,)
    for z in (E,pure,shifted):
        check(not periodic_hits(z,bans), "not a legal period")
    # p=100 with nonempty prefix [100] has beta_0=1/(100+R)<1/200.
    e=penetration("edge",pq(E,Q(1,200),HIGH))
    # No prefix, period (12,W,6): beta_0=R>12.
    d=penetration("third",pq(pure,Q(12),LOW))
    # Prefix [100,1], period (13,W,5): beta_0>200/201.
    # Its future digit beyond 5 is 13.
    f=penetration("third",pq(shifted,Q(200,201),read((13,),LOW)))
    check(e>Q(33,10**24) and d>Q(12,10**46) and f>Q(4,10**48))
    for a in (12,13):
        ray=W[::-1]+(a,)+(6,)*44
        check(clean(ray,bans))
        whole=ray[::-1]+(6,)+ray
        seen=list(hits(whole,bans))
        check(seen==([] if a==12 else [(44,T,"third"),(87,T[::-1],"third")]))
        block=(6,)*44+(a,)+W+(6,)*44
        check(list(hits(block,bans))==([] if a==12 else [(44,T,"third")]))
    check(not [(w,k) for w,k in bans.items() if all(6<=x<=13 for x in w)])
    return e,d,f

def run():
    bans,orig,counts,cm,pm=reconstruct()
    print("Reconstructed:",counts, "rows",len(orig),"with reversals",len(bans))
    print("SHA256:",sha256(byte_table(orig)).hexdigest())
    print("Table minimum certified margins (pass, hit):",float(cm),float(pm))
    for k in ("edge","third"):
        stats,m,w=warmup(k,bans)
        print(k,"(width,certified,extend):",stats)
        print("minimum certified margin",float(m),"at",w)
    print("Three strict transient penetrations:",*[float(x) for x in examples(bans)])
    print("Proper prefix count and successive bridge counts:",bridge(bans))
    print("All discrete certificate checks passed.")

if __name__=="__main__":
    run()
