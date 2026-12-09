"""Finite-domain, two-factor interpolation and bounded global inverse fits."""

from dataclasses import dataclass

import numpy as np

from scenarios import CONFIG

METHODS=("bilinear","triangular")
GRID=np.array(CONFIG["grid_factors"])
STEP=GRID[1]-GRID[0]
SWITCH_TOL=1e-10


@dataclass(frozen=True)
class Cell:
    index: tuple
    origin: np.ndarray
    values: np.ndarray  # f00, f10, f01, f11 with observations concatenated by point

    def feature(self, a, b, mode):
        f00,f10,f01,f11=self.values
        if mode=="bilinear":
            return f00+(f10-f00)*a+(f01-f00)*b+(f11-f10-f01+f00)*a*b
        if a>=b:
            return f00+(f10-f00)*a+(f11-f10)*b
        return f00+(f11-f01)*a+(f01-f00)*b


def cells_from_nodes(points, nodes):
    # A missing/invalid corner rules out the full cell for both interpolators.
    for i in range(len(GRID)-1):
        for j in range(len(GRID)-1):
            factors=[(GRID[a],GRID[b]) for a,b in ((i,j),(i+1,j),(i,j+1),(i+1,j+1))]
            if not all((point,key) in nodes for point in points for key in factors):
                continue
            values=np.array([np.concatenate([nodes[point,key] for point in points]) for key in factors])
            yield Cell((i,j),np.array(factors[0]),values)


def predict(cells, factor, mode):
    for cell in cells:
        a,b=(factor-cell.origin)/STEP
        if -SWITCH_TOL<=a<=1+SWITCH_TOL and -SWITCH_TOL<=b<=1+SWITCH_TOL:
            return cell.feature(np.clip(a,0,1),np.clip(b,0,1),mode),cell.index
    return None,None


def edge_fit(y, a, b):
    vector=b-a
    denom=vector@vector
    fraction=np.clip((y-a)@vector/denom,0.,1.) if denom>0 else np.zeros(len(y))
    delta=y-(a+fraction[:,None]*vector)
    return fraction,np.einsum("ni,ni->n",delta,delta)


def polynomial_mult(a,b):
    # Coefficients in increasing order, with rows indexing independent problems.
    terms=np.zeros((np.broadcast_shapes(a.shape[:-1],b.shape[:-1])[0],a.shape[-1]+b.shape[-1]-1))
    for k in range(a.shape[-1]):
        terms[:,k:k+b.shape[-1]]+=a[:,k:k+1]*b
    return terms


def real_roots(coef):
    """Vectorized companion matrices with degree reduction for degenerate cases."""
    n,m=coef.shape
    scale=np.max(abs(coef),axis=1)
    degree=np.max(np.where(abs(coef)>scale[:,None]*1e-13,np.arange(m),0),axis=1)
    roots=np.full((n,m-1),np.nan)
    for d in range(1,m):
        rows=np.flatnonzero(degree==d)
        if not len(rows):
            continue
        p=coef[rows,:d+1]
        if d==1:
            roots[rows,0]=-p[:,0]/p[:,1]
        else:
            matrix=np.zeros((len(rows),d,d))
            matrix[:,0,:]=-p[:,d-1::-1]/p[:,-1,None]
            matrix[:,1:,:-1]=np.eye(d-1)
            eig=np.linalg.eigvals(matrix).astype(np.complex128)
            roots[rows,:d]=np.where(abs(eig.imag)<=1e-7,eig.real,np.nan)
    return roots


def improve(best, losses, trial, values, feasible):
    use=feasible & (values<losses)
    best[use]=trial[use]
    losses[use]=values[use]


def interior_bilinear(y, vertices, best, losses):
    a,b0,c0,f11=vertices
    b=b0-a
    c=c0-a
    d=f11-b0-c0+a
    r=y-a
    # After profiling v, the squared objective is M(u) - N(u)^2 / D(u).
    # D is the squared norm of c+u*d, N its dot product with r-u*b.
    n=np.column_stack((r@c,r@d-b@c,np.full(len(y),-b@d)))
    dd=np.array([[c@c,2*(c@d),d@d]])
    nd=n[:,1:]*np.arange(1,3)
    dp=dd[:,1:]*np.arange(1,3)
    mp=np.column_stack((-2*(r@b),np.full(len(y),2*(b@b))))
    deriv_poly=(polynomial_mult(mp, polynomial_mult(dd,dd))
                -2*polynomial_mult(polynomial_mult(n,nd),dd)
                +polynomial_mult(polynomial_mult(n,n),dp))
    for u in real_roots(deriv_poly).T:
        stable=np.isfinite(u)&(u>=-SWITCH_TOL)&(u<=1+SWITCH_TOL)
        x=np.clip(np.where(stable,u,0.),0.,1.)
        direction=c+x[:,None]*d
        denominator=np.einsum("ni,ni->n",direction,direction)
        rem=r-x[:,None]*b
        numer=np.einsum("ni,ni->n",rem,direction)
        v=np.divide(numer,denominator,out=np.full_like(numer,np.nan),where=denominator>1e-24)
        feasible=stable & np.isfinite(v)&(v>=-SWITCH_TOL)&(v<=1+SWITCH_TOL)
        v=np.clip(np.where(feasible,v,0.),0.,1.)
        delta=rem-v[:,None]*direction
        improve(best,losses,np.column_stack((x,v)),np.einsum("ni,ni->n",delta,delta),feasible)


def interior_triangular(y, vertices, best, losses):
    a,b,c,d=vertices
    for greater,columns in ((True,np.column_stack((b-a,d-b))),(False,np.column_stack((d-c,c-a)))):
        xy=(y-a)@np.linalg.pinv(columns).T
        bound=((xy>=-SWITCH_TOL)&(xy<=1+SWITCH_TOL)).all(axis=1)
        side=xy[:,0]-xy[:,1] if greater else xy[:,1]-xy[:,0]
        feasible=bound & (side>=-SWITCH_TOL)
        trial=np.clip(xy,0,1)
        delta=y-(a+trial@columns.T)
        improve(best,losses,trial,np.einsum("ni,ni->n",delta,delta),feasible)


def inverse(y, cells, mode):
    """Minimize over all valid cells, their edges, and their interior stationary points."""
    solutions=np.full((len(y),2),np.nan)
    losses=np.full(len(y),np.inf)
    located=np.full((len(y),2),-1)
    corners=np.array([[0.,0.],[1.,0.],[0.,1.],[1.,1.]])
    edges=((0,1),(0,2),(1,3),(2,3))
    if mode=="triangular":
        edges+=((0,3),)
    for cell in cells:
        xy=np.full((len(y),2),np.nan)
        local=np.full(len(y),np.inf)
        for start,end in edges:
            t,chi=edge_fit(y,cell.values[start],cell.values[end])
            vertex=corners[start]+t[:,None]*(corners[end]-corners[start])
            improve(xy,local,vertex,chi,np.isfinite(chi))
        if mode=="bilinear":
            interior_bilinear(y,cell.values,xy,local)
        else:
            interior_triangular(y,cell.values,xy,local)
        better=local<losses
        solutions[better]=cell.origin+STEP*xy[better]
        losses[better]=local[better]
        located[better]=cell.index
    return solutions,losses,located
