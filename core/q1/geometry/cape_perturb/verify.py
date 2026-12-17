"""Second certificate implementation and standalone integrity/reaggregation checks."""
import csv,hashlib,json,os
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.linalg import eigh

def independently_bound(X,P,y,b,Z,delta):
    """Solve the metric systems directly and use a symmetric generalized eigenproblem."""
    e=np.einsum('ij,j->i',X,b)-y
    grad=np.einsum('ij,i->j',X,np.sign(e)*np.minimum(abs(e),delta))+P.dot(b)
    A=P.copy()
    dim=len(b);norms=[]
    for _ in range(9):
        invt=np.linalg.solve(A,np.column_stack((grad,X.T,Z.T)))
        dual=np.sqrt(max(0.,grad.dot(invt[:,0])))
        test=np.einsum('ij,ji->i',Z,invt[:,1+len(X):])
        norm2=eigh(Z.T@Z,A,subset_by_index=(dim-1,dim-1),eigvals_only=True)[0]
        norms.append(dual*min(np.sqrt(np.maximum(test,0.)).mean(),np.sqrt(norm2/len(Z))))
        train=dual*np.sqrt(np.maximum(0.,np.einsum('ij,ji->i',X,invt[:,1:len(X)+1])))
        idx=(train>0.)&(abs(e)<delta)
        w=np.minimum(1.,(delta-abs(e[idx]))/train[idx])
        R=np.sqrt(w)[:,None]*X[idx]
        A=P+R.T@R
    return np.array(norms)

def read(path):
    with path.open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))

def verify_tables(here,write=False):
    data=read(here/'cases.csv');geom=read(here/'geometry.csv')
    assert len(geom)==8 and len(data)==264
    def grp(rows,k,cm):
        return [r for r in rows if int(r['fold'])==k and int(r['cm'])==cm]
    def vec(rows,key):
        return np.array([float(r[key]) for r in rows])
    def mx(rows,key):
        return float(max(vec(rows,key)))
    summary=[]
    for k in (1,6):
        orig={r['survey']:(r['tr_hash'],r['te_hash']) for r in grp(data,k,0)}
        assert len(orig)==33
        for cm in (0,1,5,10):
            group=grp(data,k,cm)
            assert {r['survey']:(r['tr_hash'],r['te_hash']) for r in group}==orig
            assert len(group)==33 and len(grp(geom,k,cm))==1
            clean=[r for r in group if int(r['day'])>=0 and not int(r['flag'])]
            assert len(clean)==30 and sum(int(r['flag']) for r in group)==2
            assert sum(r['survey']=='pre' for r in group)==1
            for r in group:
                d,d0,t,ridge,ref,lo,hi,solv=[float(r[j]) for j in ('D','D0','actual','ridge','refined','lower','upper','solver_bound')]
                assert d>=0 and d0>0 and t>=0 and ref<=ridge+1.e-10
                eps=solv+1.e-10
                assert t<=ref+eps and 2.*abs(d0-d)<=t+eps
                assert abs(lo-max(0.,d0-.5*ref))<1.e-12 and abs(hi-d0-.5*ref)<1.e-12
                assert lo-eps<=d<=hi+eps
                assert abs(float(r['ratio'])-ref/(2.*d0))<1.e-10
                assert abs(float(r['ridge_ratio'])-ridge/(2.*d0))<1.e-10
            summary_row=dict(fold=k,cm=cm,n=len(clean),new_fail=int(mx(clean,'new_fail')),
                positive_ridge=int(sum(vec(clean,'ridge_ratio')<1.)),
                positive_refined=int(sum(vec(clean,'lower')>0.)))
            metrics={v:vec(clean,v) for v in ('sig_rel','D','D0','actual','ridge','refined','ridge_ratio','ratio')}
            if cm:
                assert (metrics['actual']>0.).all()
                for v in ('ridge','refined'):
                    metrics[v+'_over_actual']=metrics[v]/metrics['actual']
            else:
                for v in ('ridge','refined'):metrics[v+'_over_actual']=None
            for name,values in metrics.items():
                for label,fn in [('min',min),('median',np.median),('max',max)]:
                    summary_row[name+'_'+label]=float(fn(values)) if values is not None else ''
            summary.append(summary_row)
    path=here/'summary.csv'
    if write:
        with path.open('w',encoding='utf8',newline='') as f:
            writer=csv.DictWriter(f,list(summary[0]),lineterminator='\n')
            writer.writeheader();writer.writerows(summary)
    assert read(path)==[{k:str(v) for k,v in row.items()} for row in summary]
    base=[r for r in data if int(r['cm'])==0]
    return dict(cases=len(data),fits=2*len(data),certificate_pairs_checked=18*len(data),
        baseline_model_predictions_checked=2*len(base),max_relative_gradient=mx(data,'max_relgrad'),
        max_solver_mae_bound=mx(data,'solver_bound'),max_independent_error=mx(data,'max_cross_error'),
        max_original_prediction_error=mx(base,'baseline_prediction_diff'),
        max_original_operator_error=mx(grp(geom,1,0)+grp(geom,6,0),'baseline_column_diff'),
        max_test_operator_error=mx(geom,'max_test_diff'),max_jvp_vs_gram_relative_l2=mx(geom,'jvp_gram_rel'),
        max_unshifted_signature_gap=mx(base,'sig_rel'),max_new_failures=mx(geom,'new_fail'),
        max_new_sign_reversals=mx(geom,'new_sign_flips'),max_bound_excess=float(max(
             vec(data,'actual')-vec(data,'refined'))),max_interval_excess=float(max(
             np.abs(vec(data,'D')-vec(data,'D0'))-vec(data,'refined')/2.)))

if __name__=='__main__':
    here=Path(__file__).resolve().parent
    check=json.loads((here/'checks.json').read_text(encoding='utf8'))
    for key,expected in check['source_sha256_before_and_after'].items():
        with (here/key).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected,key
    audit=verify_tables(here)
    assert all(check[k]==v for k,v in audit.items())
    print('Checks passed:',audit)
