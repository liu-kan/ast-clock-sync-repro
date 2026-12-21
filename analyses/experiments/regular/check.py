"""Independent verification of the printed 0.001 ns brackets using integer arithmetic.

This program uses the original reliability formula and no numerical library.
The only truncations are outward bounds to multiples of 10^(-44), with exact
rational operations and integer square roots in between.
"""
import argparse, csv, json, math
from pathlib import Path
from fractions import Fraction as Fr
HERE=Path(__file__).resolve().parent
UNIT=10**44
S=Fr(8339102379953801,10**17)
def certify(n_in,n_out,on,A,upper):
    def cut(x):
        num,den=x.as_integer_ratio()
        return Fr((UNIT*num+(den-1 if upper else 0))//den,UNIT)
    def root(x):
        a=x.numerator*UNIT**2
        b=x.denominator
        j=math.isqrt(a//b)
        if upper and j*j*b<a:j+=1
        return Fr(j,UNIT)
    Z=cut((S/A)**2)
    Y=360*Z
    H=Fr(1)
    ok=[]
    for k in range(1,480):
        G=min(Fr(1),Fr(5,2)*root((2*Y+Fr(3,2)*Z)/(k*k+1)))
        mu=(n_in+n_out*H)/(n_in+n_out)
        w=H*G/(mu+n_in+n_out*H*G)
        gamma=Fr(8,5)*n_out*w
        assert 0<gamma<1
        Y=cut(max(2*Z,9*Y/10+(1+k*k)*gamma*gamma/40)/(1-gamma)**2)
        Z=cut(Z/(1-gamma)**2)
        if on:H=cut((19*H+max(Fr(3,20),G))/20)
        if k>=240:ok.append(16*Z-k*k)
    # Either a block is strictly inside the tolerance even at lower Z,
    # or every block has a violation even at upper Z.
    value=max(min(ok[j:j+15]) for j in range(226))
    return (value<0 if upper else value>0)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=HERE)
    ap.add_argument('--save',type=Path)
    args=ap.parse_args()
    if not __debug__:raise RuntimeError('Run without -O')
    def table(name):
        with (args.source/name).open(encoding='utf8') as f:return list(csv.DictReader(f))
    a=table('critical.csv')
    v=table('observer.csv')
    assert len(a)==12 and len(v)==47
    found=set()
    n=0
    high={}
    for row in a:
        n_in,n_out,hist=[int(row[k]) for k in ('internal','cross','history')]
        assert n_in>=n_out>=1 and (n_in,n_out,hist) not in found
        found.add((n_in,n_out,hist))
        low=Fr(row['last_pass'])
        upper=Fr(row['first_fail']) if row['first_fail'] else None
        assert upper==low+Fr(1,1000) if upper else low==24
        high[(n_in,n_out,hist)]=low
        for point in [low,upper]:
            if point is None:continue
            predicted=int(point==low)
            assert certify(n_in,n_out,hist,point,not predicted),(n_in,n_out,hist,point)
            n+=1
            rec,=[s for s in v if (int(s['internal']),int(s['cross']),int(s['history']))==(n_in,n_out,hist) and Fr(s['offset_ns'])==point]
            assert int(rec['success'])==predicted and int(rec['nodes'])==24
        control=[s for s in v if (int(s['internal']),int(s['cross']),int(s['history']))==(n_in,n_out,hist) and Fr(s['offset_ns'])==6]
        assert {int(s['nodes']) for s in control}=={24,28} and len(control)==2
        assert {int(s['success']) for s in control}=={int(low>=6)}
    assert all(Fr(s['phase_error_ns'])<Fr(2,10**11) and Fr(s['increment_error_ns'])<Fr(1,10**12)
               and int(s['events'])==0 for s in v)
    for n_in,n_out,hist in found:
        if hist:assert high[n_in,n_out,1]<high[n_in,n_out,0]
    for h in [0,1]:
        assert high[2,1,h]>high[3,1,h]>high[4,1,h]>high[7,1,h]
        assert high[3,1,h]<high[2,2,h] and high[7,1,h]<high[6,2,h]
    result=dict(verified_endpoints=n,scenarios=len(found),observer_checks=len(v),
        arithmetic='Exact rational operations, outward fixed-point rounding at 44 decimal places and integer square roots')
    print(result)
    if args.save:args.save.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main()
