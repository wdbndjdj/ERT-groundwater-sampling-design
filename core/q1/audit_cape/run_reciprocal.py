"""Sequential runner. Use --fast-python if scipy/shared solver requires another env."""
from pathlib import Path
import argparse,os,sys,subprocess
HERE=Path(__file__).resolve().parent
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--fast-python',default=sys.executable)
    p.add_argument('--workers',type=int,default=2,choices=[1,2,3])
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    env=os.environ.copy()
    for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        env[name]='1'
    def run(py,*params):
        print(params,flush=True)
        subprocess.run([py,'-B','-X','utf8',*params],cwd=HERE,env=env,check=True)
    run(sys.executable,'r5_layout.py')
    run(args.fast_python,'r5_run.py','--workers',str(args.workers),*(['--resume'] if args.resume else []))
    for script in ['r5_verify.py','r5_score.py','r5_review.py','r5_table.py']:
        run(sys.executable,script)
if __name__=='__main__':main()
