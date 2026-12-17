"""Companion numerical helper; unused field-site pipeline omitted."""
import numpy as np

def scores(obs,pred):
    r=pred-obs
    if not (len(r) and np.isfinite(r).all()): raise ValueError('Invalid score sample')
    return dict(n=len(r),mdae=float(np.median(abs(r))),mae=float(np.mean(abs(r))),
                rmse=float(np.sqrt(np.mean(r*r))),bias=float(np.median(r)),
                p90=float(np.quantile(abs(r),.9)),hit=float(np.mean((obs*pred)>0)))
