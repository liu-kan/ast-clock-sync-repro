"""Reproduce the coupled-error identities, secant cases, and DKCF product diagnosis.
Stress-test the normalized cut lemma and the uniform-window estimate numerically.
"""
from service import *
import json, contextlib, tempfile
from src.network_model import weights,laplacian

def test_lemma():
    count=0; err=0.
    for n in (3,4,6,10,25,36):
        ij=np.array(np.triu_indices(n,1));i,j=ij
        m=n-1
        for h in (.05,.15,.5,.96,1.):
            mu=(m-1+h)/m; X=2*h/(h+mu);Y=1/mu
            raw=np.where(i==0,h,1.)
            total=np.bincount(i,raw,minlength=n)+np.bincount(j,raw,minlength=n)
            base=2*raw*m/(total[i]+total[j])
            for g in (.02,.3,.8,1.):
                w=weights(base*np.where(i==0,g,1.),ij,n)
                pred=g*X/(1+g*X+(m-1)*Y)
                v=np.r_[m,-np.ones(m)]
                assert np.allclose(w[i==0],pred) and (h==1 or pred<g/(m+g))
                L=laplacian(w,ij,n)
                err=max(err,np.max(abs(L@v-n*pred*v)))
                count+=1
    assert err<1.e-11
    return count,float(err)

def test_window():
    rng=np.random.default_rng(20261218);checked=0
    low=0.; excess=-1.
    for n in (3,4,6,12):
        for T in (1,2,3,8,16):
            I=np.eye(n); P=I-1./n
            ij=np.array(np.triu_indices(n,1));i,j=ij
            for q in range(40):
                cs=rng.uniform(0.,1.,(T,len(i)))*(rng.random((T,len(i)))<.25)
                for u in range(n-1):cs[u%T,np.where((i==u)&(j==u+1))[0]]=rng.uniform(.01,1.)
                prod=P.copy();A=np.zeros((n,n))
                for c in cs:
                    L=laplacian(weights(c,ij,n),ij,n)
                    A+=L;prod=(I-.8*L)@prod
                    low=min(low,np.linalg.eigvalsh(I-.8*L)[0])
                lam=np.linalg.eigvalsh(A)[1]
                J=(1+1.6*np.sqrt(T*(T-1)/2))**2
                theta=np.sqrt(1.-min(.5,.8*(2-1.6)*lam/J))
                excess=max(excess,np.linalg.norm(prod,2)-theta)
                assert lam>0 and np.linalg.norm(prod,2)<=theta+1e-12
                checked+=1
    return checked,float(low),float(excess)

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    from theory_checks import audit as rep, ten as prior
    with (out/'ten_nodes.csv').open('w') as f,contextlib.redirect_stdout(f):
        print('case,k2,node,secant,centered_increment,common_slope,abs_eps0,abs_eps2,raw_error,corrected_error,bound,written')
        for mode in ['single','extra_phase','balanced']:
            prior.replay(mode,json.loads((PKG/'configs/dynamic_development_protocol.json').read_text())['base_configuration'])
    print('Cut identity, window bound',test_lemma(),test_window(),flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        scratch=Path(tmp)
        reset=rep.reset_table(scratch)
        assert len(reset)==17 and reset.applied.sum()==6
        reset.to_csv(out/'reset_candidates.csv',index=False)
        for f in scratch.glob('*.csv'):
            if 'verification' in f.name:
                (out/f.name).write_bytes(f.read_bytes())
        dk=rep.product_table()
        dk.to_csv(out/'DKCF_product.csv',index=False)
        print(dk)
    age=pd.read_csv(PKG/'results_summary/phase2_thm2_by_tau.csv')
    assert age['count'].sum()==21659 and age.iloc[-1]['count']==1 and age.violations.sum()==0
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=DIR/'results')
    main(p.parse_args().out.resolve())
