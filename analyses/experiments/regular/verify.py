"""Critical intergroup offsets. Scalar search, rigorous bracketing, direct replay.

The two-group reduction uses a static graph, declared unit uncertainty, exact
differences and no other disturbance. All times and the threshold are fixed by
the paper. This separate deterministic check needs no GNSS product.
"""
import argparse,csv,hashlib,json,math,os,sys
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path

S0=D('0.08339102379953801')
LIMIT=24000                         # search within 24 ns per 30 s, in 0.001 ns units
CASES=[(2,1),(3,1),(2,2),(4,1),(7,1),(6,2)]
HERE=Path(__file__).resolve().parent
LO=Context(prec=72,rounding=ROUND_FLOOR)
HI=Context(prec=72,rounding=ROUND_CEILING)

def explicit(n_in,n_out,A,history):
    """Ordinary arithmetic on unscaled (E,C,H). E is in reference units."""
    E=A/float(S0)
    C=360.
    H=1.
    states=[(E,C,H,0.,0.)]
    for k in range(1,480):
        mu=(n_in+n_out*H)/(n_in+n_out)
        G=min(1.,2.5*math.sqrt((1.5+2*C)/(1+k*k))/max(E,1.e-150))
        gamma=1.6*n_out*G*H/(mu+n_in+n_out*G*H)
        C=max(2.,.9*C+.025*(1+k*k)*(gamma*E)**2)
        E=E*(1-gamma)
        if history:H=.95*H+.05*max(G,.15)
        states.append((E,C,H,G,gamma))
    return states

def best_hold(values):
    assert len(values)==480
    return min((max(values[t:t+15]),t) for t in range(240,466))

def prediction(states):
    return best_hold([t*row[0]/2 for t,row in enumerate(states)])

def bound(n_in,n_out,amp_milli,history,lower):
    """Enclose Z=1/E^2, Y=C Z and H using monotonicity and directed rounding.

    lim is the selected rounding direction. inv rounds the opposite way
    for positive denominators. All subtractions have nonnegative results.
    """
    assert n_in>=n_out>=1 and amp_milli>0
    lim,inv=(LO,HI) if lower else (HI,LO)
    mul,add,div=lim.multiply,lim.add,lim.divide
    x=div(mul(S0,1000),amp_milli)
    Z=mul(x,x)
    Y=mul(360,Z)
    H=D(1)
    trace=[]
    # gamma_k = 1.6 / (1 + 1/[(n_in+n_out)G] + n_in(n_in+n_out+1)/[(n_in+n_out) n_out H G])
    for k in range(1,480):
        a=1+k*k
        p=div(add(mul(D('1.5'),Z),mul(2,Y)),a)
        # Decimal square root is correctly rounded to nearest even.
        s=lim.sqrt(p)
        s=lim.next_minus(s) if lower else lim.next_plus(s)
        G=min(D(1),mul(D('2.5'),s))
        v=mul(n_in+n_out,G)
        den=inv.add(1,inv.add(inv.divide(1,v),inv.divide(n_in*(n_in+n_out+1),mul(mul(v,n_out),H))))
        gamma=div(D('1.6'),den)
        assert 0<gamma<1
        b=inv.subtract(1,gamma)
        factor=inv.multiply(b,b)
        Y=div(max(mul(2,Z),add(mul(D('0.9'),Y),mul(D('0.025'),mul(a,mul(gamma,gamma))))),factor)
        Z=div(Z,factor)
        if history:H=add(mul(D('0.95'),H),mul(D('0.05'),max(G,D('0.15'))))
        if k>=240:trace.append(div(mul(16,Z),k*k))
    # An eligible 15-epoch block passes if the minimum of 16 Z_k/k^2 is at least one.
    return max(min(trace[j:j+15]) for j in range(226))

def bracket(n_in,n_out,history):
    """Find adjacent millipoints. Only the outward bounds certify the result."""
    a,b=0,LIMIT+1
    while b-a>1:
        k=(a+b)//2
        if prediction(explicit(n_in,n_out,k/1000.,history))[0]<=2:a=k
        else:b=k
    assert a>0
    band=dict(internal=n_in,cross=n_out,history=int(history),last_pass=f'{a/1000:.3f}',
              first_fail=f'{b/1000:.3f}' if b<=LIMIT else '',pass_score='',fail_score='')
    probes=[]
    for k,name in [(a,'pass'),(b,'fail')]:
        if k>LIMIT:continue
        lo=bound(n_in,n_out,k,history,True)
        hi=bound(n_in,n_out,k,history,False)
        assert lo<=hi and (lo>1 if name=='pass' else hi<1),(n_in,n_out,history,k,lo,hi)
        band[name+'_score']=str(lo if name=='pass' else hi)
        probes.append(k)
    return band,probes

def network(m,n_in,n_out):
    """Two rings with n_in internal neighbours and n_out regular cross links per node."""
    assert m%2==0 and 1<=n_out<=n_in<m and n_in>=2
    pairs=set()
    def edge(i,j):
        assert i!=j
        pairs.add((min(i,j),max(i,j)))
    for i in range(m):
        for g in [0,m]:
            for k in range(1,n_in//2+1):edge(g+i,g+(i+k)%m)
            if n_in%2:edge(g+i,g+(i+m//2)%m)
        for k in range(n_out):edge(i,m+(i+k)%m)
    assert len(pairs)==m*(n_in+n_out)
    for i in range(2*m):
        near=[j if i==a else a for a,j in pairs if a==i or j==i]
        assert len(near)==n_in+n_out and sum((j<m)==(i<m) for j in near)==n_in
    return np.array(sorted(pairs),dtype=int).T

def replay(n_in,n_out,m,amp_milli,history,cfg,run):
    A=amp_milli/1000.
    theory=explicit(n_in,n_out,A,history)
    ij=network(m,n_in,n_out)
    i,j=ij
    T=480
    n=2*m
    steps=np.r_[np.ones(m),-np.ones(m)]*(A/float(S0)/2)
    phase=np.arange(T)[:,None]*steps[None,:]
    z=phase[:,i]-phase[:,j]
    obs=dict(ij=ij,z=z,available=np.ones_like(z,dtype=bool),sigma=np.ones_like(z),
             geom=np.zeros_like(z),hw=np.zeros_like(z),time_s=30.*np.arange(T))
    res=run(obs,cfg,'ea_adts' if history else 'no_history')
    assert not res['events'].any() and not res['phase_resets'].any()
    assert not res['admitted'][0].any() and res['admitted'][1:].all()
    est=res['estimate']
    sign=np.r_[np.ones(m),-np.ones(m)]
    error=np.array([s[0] for s in theory])[:,None]*sign[None,:]/2.
    actual=phase-est[:,:,0]
    actual-=actual.mean(axis=1,keepdims=True)
    D_err=steps[None,:]-est[:,:,1]
    D_err-=D_err.mean(axis=1,keepdims=True)
    phase_max=float(abs(actual-np.arange(T)[:,None]*error).max()*float(S0))
    inc_max=float(abs(D_err-error).max()*float(S0))
    assert max(phase_max,inc_max)<1e-7,(n_in,n_out,history,A,phase_max,inc_max)
    rmse=np.sqrt(np.mean(actual*actual,axis=1))
    test,t=best_hold(rmse)
    pred,_=prediction(theory)
    assert (test<=2)==(pred<=2) and abs(test-pred)*float(S0)<1e-7
    return dict(internal=n_in,cross=n_out,nodes=n,history=int(history),offset_ns=f'{A:.3f}',
        success=int(test<=2),best_peak_ns=f'{float(test)*float(S0):.17g}',phase_error_ns=f'{phase_max:.6g}',
        increment_error_ns=f'{inc_max:.6g}',events=int(np.count_nonzero(res['events'])))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def emit(file,rows):
    with file.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main():
    global np
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--public',type=Path,default=os.getenv('AST_PUBLIC'))
    ap.add_argument('--scalar-only',action='store_true')
    arg=ap.parse_args()
    if not __debug__:raise RuntimeError('Run without -O')
    out=arg.out.resolve()
    if out==HERE or out in HERE.parents or HERE in out.parents:raise ValueError('Choose a new output folder')
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise ValueError(f'Expected an empty directory, got {out}')
    tests=[]
    bands=[]
    for n_in,n_out in CASES:
        for on in [True,False]:
            item,points=bracket(n_in,n_out,on)
            print(n_in,n_out,'on' if on else 'off',item['last_pass'],item['first_fail'],flush=True)
            bands.append(item)
            for a in sorted(set(points+[6000])):
                tests.append((n_in,n_out,12,a,on))
    emit(out/'critical.csv',bands)
    if arg.scalar_only:return
    if not arg.public:ap.error('Set AST_PUBLIC or use --public')
    for k in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
    import numpy as np
    base=arg.public.resolve()/'baseline/experiment'
    spec=base/'config/study_protocol.json'
    cfg=json.loads(spec.read_text(encoding='utf-8-sig'))
    assert float(S0)==cfg['public_protocol']['reference_ns']
    assert cfg['steps']==480 and cfg['dt_s']==30. and cfg['fault']['epoch_s']==7200.
    assert cfg['metrics']['hold_steps']==15 and cfg['metrics']['threshold_ns']==2.
    for key,val in dict(alpha=.8,huber_kappa=2.5,history_rate=.05,history_floor=.15,
                        scale_floor_ns=2.,recovery_vote_fraction=.6).items():
        assert cfg['algorithm'][key]==val
    sys.path.insert(0,str(base))
    from src.error_aware_observer import run
    rows=[replay(*case,cfg,run) for case in tests]
    rows2=[replay(n_in,n_out,14,6000,on,cfg,run) for n_in,n_out in CASES for on in [True,False]]
    for row in rows2:
        other,=[z for z in rows if all(row[k]==z[k] for k in ('internal','cross','history','offset_ns'))]
        assert row['success']==other['success'] and abs(float(row['best_peak_ns'])-float(other['best_peak_ns']))<1.e-7
    rows+=rows2
    emit(out/'observer.csv',rows)
    d=dict(brackets=len(bands),within_search=sum(bool(x['first_fail']) for x in bands),
        observer_paths=len(rows),epochs=480,detections=sum(a['events'] for a in rows),
        maximum_error={f:max(float(a[f]) for a in rows) for f in ('phase_error_ns','increment_error_ns')},
        inputs={str(p.relative_to(base)):sha(p) for p in (spec,base/'src/network_model.py',base/'src/error_aware_observer.py')})
    (out/'report.json').write_text(json.dumps(d,indent=2)+'\n',encoding='utf8')
    print(d,flush=True)
if __name__=='__main__':main()
