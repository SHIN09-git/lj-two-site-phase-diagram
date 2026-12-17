"""Plane and higher-dimensional cross-checks of normal rectangular roots."""
from itertools import product
from math import pi
import numpy as np


def test_cut(layers,R,p,q,nr):
    d=len(layers)
    v=np.array(list(product(range(-R,R+1),repeat=d)))
    v=v[np.any(v,axis=1)]
    Q=np.sum((v*np.array(layers))**2,axis=1)
    r,s=(p+2)/2,(q+2)/2
    D=Q**-r;E=Q**-s
    corners=np.array(list(product([0,pi],repeat=d))[1:])
    stochastic=np.random.default_rng(157).uniform(0,pi,(nr,d))
    support=np.vstack((corners,stochastic))
    root=[]
    for k in support:
        w=2*np.sin(v@k/2)**2
        root.append((w@D)/(w@E))
    L=(v*v).T@D/((v*v).T@E)
    lo,hi=float(min(L)),max(root[:len(corners)])
    j=int(np.argmax(root[:len(corners)]))
    assert lo<min(root) and max(root[len(corners):])<hi
    assert np.array_equal(corners[j],np.sort(corners[j])[::-1])
    print('spacings',layers,'p,q',p,q,'minimum axial',lo,
          'maximum',hi,'corner',(corners[j]/pi).astype(int).tolist())
    return tuple((corners[j]/pi).astype(int))


if __name__=='__main__':
    assert test_cut([1.,1.025],52,12,6,220)==(1,1)
    assert test_cut([1.,1.05],52,12,6,220)==(1,0)
    assert test_cut([1.,2.],46,12,6,220)==(1,0)
    test_cut([1.,1.18],58,7.8,3.14,240)
    test_cut([1.,1.17,1.17],15,14,5.55,200)
    test_cut([1.,1.06,1.21,1.29],7,11,5.15,140)
