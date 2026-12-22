"""Rebuild observer.csv once with the official colour-science 0.4.6 wheel.
Read the standard observer as data. The renderer needs only the derived weights.
"""
import ast
import hashlib
from pathlib import Path
import sys
import zipfile

import numpy as np


def weights(wheel):
    if hashlib.sha256(wheel.read_bytes()).hexdigest() != '4cd90e6d500c16f3c24225da57031e1944de52fec6b484f5bb3d4ea7d0cfee08':
        raise ValueError('Expected colour_science-0.4.6-py3-none-any.whl')
    with zipfile.ZipFile(wheel) as z:
        tree=ast.parse(z.read('colour/colorimetry/datasets/cmfs.py'))
    table=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.AnnAssign)
               and n.target.id=='DATA_CMFS_STANDARD_OBSERVER')['CIE 1931 2 Degree Standard Observer']
    nm=np.arange(360,831)
    xyz=np.array([table[i] for i in nm])
    rgb=xyz@np.array([[3.24045,-.96927,.05564],[-1.53714,1.87601,-.20403],[-.49853,.04156,1.05723]])
    solar=nm.astype(float)**-5/np.expm1(14387770./(5772*nm))
    w=rgb*solar[:,None]
    w/=w.sum(axis=0)
    # Integrate linear 5 nm basis functions against 1 nm solar RGB weights.
    knots=nm[::5]
    return np.column_stack((knots,np.maximum(0,1-abs(knots[:,None]-nm)/5)@w))


if __name__=='__main__':
    np.savetxt(Path(__file__).with_name('observer.csv'),weights(Path(sys.argv[1])),
               fmt=['%d','%.12g','%.12g','%.12g'],delimiter=',',header='nm,R,G,B')
