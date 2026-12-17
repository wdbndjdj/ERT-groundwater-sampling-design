"""Check the manuscript fragments against the archived tables; optional local TeX proof."""
import argparse,csv,hashlib,json,re,subprocess,tempfile
from pathlib import Path

HERE=Path(__file__).resolve().parent
Q1=HERE.parents[1]
ORBIT=Q1/'cape/orbits/fixed_primary_1.25_nested'
PERT=HERE.parent/'cape_perturb'

def text(path):
    return path.read_text(encoding='utf8')

def csvfile(path):
    with path.open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))

def verify():
    main,si=map(text,(HERE/'main.tex',HERE/'si.tex'))
    for t in (main,si):
        assert not re.search(r'\\(documentclass|begin\{document\}|section\{)',t)
        assert t.count('{')==t.count('}')
    sources=(HERE/'reflection.bib',Q1/'venue/nearest.bib',Q1/'external_na/sources.bib')
    pool='\n'.join(text(p) for p in sources)
    keys=sorted({v for group in re.findall(r'\\citep\{([^}]+)\}',main+si) for v in group.split(',')})
    bib=[]
    for k in keys:
        found=re.findall(r'@\w+\{'+k+r',.*?\n\}',pool,flags=re.S)
        assert len(found)==1,(k,len(found))
        doi=re.search(r'doi\s*=\s*\{([^}]+)',found[0]).group(1)
        assert doi.lower() in text(HERE/'CITATIONS.md').lower()
        bib.extend(found)
    summary=csvfile(PERT/'summary.csv')
    raw=csvfile(PERT/'cases.csv')
    checks=json.loads(text(PERT/'checks.json'))
    tbl=[row for row in summary if int(row['cm'])]
    numeric=[re.split(r'\s*&\s*',r.strip().rstrip('\\').strip()) for r in si.splitlines() if re.match(r'^\d+\s*&',r)]
    assert len(numeric)==len(tbl)==6
    cols=('sig_rel_median','D_median','ridge_ratio_median','ratio_median','ratio_max','refined_over_actual_median')
    factors=(100,1,100,100,100,1)
    for line,r in zip(numeric,tbl,strict=True):
        fmt=[format(float(r[name])*factor,'.4f' if name=='D_median' else '.2f') for name,factor in zip(cols,factors,strict=True)]
        assert line==[r['fold'],r['cm'],*fmt],(line,fmt)
    assert sum(int(r['positive_refined']) for r in tbl)==180
    assert sum(int(r['positive_ridge']) for r in tbl)==174
    assert sum(float(r['lower'])>0 and int(r['cm'])>0 for r in raw)==198
    assert len(raw)==checks['cases']==264
    assert checks['max_interval_excess']<=0 and checks['max_bound_excess']<=0
    assert checks['max_original_prediction_error']<1.13e-12
    assert checks['max_independent_error']<1.6e-13
    assert checks['max_jvp_vs_gram_relative_l2']<1.7e-15
    assert checks['max_new_failures']==checks['max_new_sign_reversals']==0
    assert round(max(float(r['refined_over_actual_max']) for r in tbl),2)==29.26
    primary=json.loads(text(ORBIT/'checks.json'))
    assert primary['n_outer']==198 and primary['n_double']==29 and primary['max_inner_difference']<1.43e-14
    lookup={r['survey']:float(r['D']) for r in raw if r['fold']=='1' and r['cm']=='0'}
    observed=[r for r in csvfile(ORBIT/'mirror.csv') if r['predictor']=='primary']
    assert len(observed)==len(lookup)==33
    maxdiff=max(abs(lookup[r['survey']]-float(r['D'])) for r in observed)
    assert maxdiff<1.e-10
    for row in observed:
        I,P,m,D,C=[float(row[k]) for k in ('MAE_I','MAE_P','MAE_mid','D','agreement')]
        E=(I+P)*.5-D
        assert abs(C-(P-I)/(2*D))<1.e-12 and E>=0 and E+D*abs(C)-1.e-12<=m<=E+D+1.e-12
        if row['survey']=='pre':
            assert [round(v,3) for v in (I,P-I,C,E,D)]==[3.429,.583,.781,3.347,.373]
    synthetic=json.loads(text(HERE/'checks.json'))
    assert sum(r['examples'] for r in synthetic['huber'])==96
    assert [r['pairs'] for r in synthetic['grid']]==[54,0,0,0,0,52]
    assert abs(synthetic['asymmetry']['displaced_determinant']+.000286255)<5.e-10
    assert abs(synthetic['asymmetry']['derivative']+.539279)<5.e-7
    files=[HERE/name for name in ('main.tex','si.tex','CITATIONS.md','reflection.bib','checks.json')]
    files.extend([PERT/'summary.csv',PERT/'cases.csv',PERT/'checks.json',ORBIT/'checks.json',ORBIT/'mirror.csv'])
    info=dict(citation_keys=keys,table_values_checked=6*8,unshifted_archive_D_max_error=maxdiff,
        source_sha256={p.relative_to(Q1).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    return info,'\n\n'.join(bib)

def compile_proof(bib,save_proof=False):
    import pymupdf as fitz
    wrapper=r"""\documentclass[12pt,a4paper]{article}
\usepackage[margin=3cm]{geometry}
\usepackage{fontspec}\setmainfont{Times New Roman}
\usepackage{amsmath,amssymb,booktabs,natbib}
\begin{document}
\section{Main-text extract}
\input{main}
\section{Supplementary information}
\input{si}
\bibliographystyle{plainnat}
\bibliography{matched}
\end{document}
"""
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        t=Path(tmp)
        for fn in ('main.tex','si.tex'):(t/fn).write_bytes((HERE/fn).read_bytes())
        (t/'proof.tex').write_text(wrapper,encoding='utf8')
        (t/'matched.bib').write_text(bib+'\n',encoding='utf8')
        proc=subprocess.run(['tectonic','-C','--keep-logs','proof.tex'],cwd=t,capture_output=True,text=True,encoding='utf8')
        print(proc.stdout,'\n'.join(s for s in proc.stderr.splitlines() if 'accessing absolute path' not in s)[-1800:])
        assert proc.returncode==0,'compile'
        logfile=(t/'proof.log').read_text(encoding='utf8',errors='replace')
        warnings=[s for s in logfile.splitlines() if any(x in s for x in ('Overfull','undefined','Missing character','multiply defined'))]
        with fitz.open(t/'proof.pdf') as doc:
            pagecount=len(doc)
            middle=next(i for i,p in enumerate(doc) if '55.73' in p.get_text() and '66.15' in p.get_text())
            assert all('??' not in p.get_text() for p in doc)
            if save_proof:
                doc[middle].get_pixmap(matrix=fitz.Matrix(1.35,1.35)).save(HERE/'table-proof.png')
        assert not warnings,warnings
    return dict(exit_code=proc.returncode,command='tectonic -C --keep-logs proof.tex',pages=pagecount,
        table_page=middle+1,overfull_undefined_missing_character_duplicate_label=warnings)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--tex',action='store_true')
    ap.add_argument('--save-proof',action='store_true')
    args=ap.parse_args()
    info,bib=verify()
    if args.tex:
        info['compile']=compile_proof(bib,args.save_proof)
        (HERE/'audit.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print(info)
