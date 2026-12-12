"""Deterministic operating coverage and pair-start E-optimal selection."""
from itertools import combinations

import numpy as np


def time_whiten(array, rho, axis):
    if rho == 0:
        return array
    mean = array.mean(axis=axis, keepdims=True)
    return (array-mean)/np.sqrt(1-rho) + mean/np.sqrt(1-rho+array.shape[axis]*rho)


def local_terms(a, g):
    return np.einsum("...ri,...rj->...ij",a,a), np.einsum("...ri,...r->...i",a,g), np.sum(g*g,axis=-1)


def information(m, c, u):
    denominator = np.where(u>0,u,1.)
    return m-c[..., :,None]*c[...,None,:]/denominator[...,None,None]


def smallest(d):
    return (d[...,0,0]+d[...,1,1])/2-np.hypot((d[...,0,0]-d[...,1,1])/2,d[...,0,1])


def criterion(m,c,u):
    return smallest(information(m,c,u)).min(axis=0)


def choose(a,g,row_ids,budget=8):
    order = np.argsort(row_ids,kind="stable")
    m,c,u = local_terms(a[:,order],g[:,order])
    i,j = np.array(list(combinations(range(len(order)),2))).T
    values = criterion(m[:,i]+m[:,j],c[:,i]+c[:,j],u[:,i]+u[:,j])
    first = np.argmax(values)
    selected = [int(i[first]),int(j[first])]
    for _ in range(budget-2):
        tm = m[:,selected].sum(axis=1,keepdims=True)
        tc = c[:,selected].sum(axis=1,keepdims=True)
        tu = u[:,selected].sum(axis=1,keepdims=True)
        scores = criterion(tm+m,tc+c,tu+u)
        scores[selected] = -np.inf
        selected.append(int(np.argmax(scores)))
    return np.sort(order[selected])


def spread(ws,row_ids,budget=8):
    order = np.argsort(row_ids,kind="stable")
    w = ws[order]
    chosen = [int(np.argmin(np.sum(w*w,axis=1)))]
    dist = np.sum((w[:,None]-w[None,:])**2,axis=-1)
    near = dist[chosen[0]].copy()
    while len(chosen)<budget:
        near[chosen] = -np.inf
        new = int(np.argmax(near))
        chosen.append(new)
        near = np.minimum(near,dist[new])
    return np.sort(order[chosen])


def design_geometry(a,g,rho=0.):
    aw, gw = time_whiten(a,rho,1), time_whiten(g,rho,1)
    m,c,u = local_terms(aw,gw)
    f = information(m.sum(axis=1),c.sum(axis=1),u.sum(axis=1))
    spectra = np.linalg.eigvalsh(f)
    assert np.all(spectra>0)
    return f,spectra
