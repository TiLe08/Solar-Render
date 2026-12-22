"""Cross-check point solutions using oriented winding of the mapped ray grid."""
import numpy as np
from .model import population

def winding(lens,source,n,ds):
    x,y=lens.grid(n,n,ds)
    u=(np.arange(n)-(n-1)/2)*ds
    x*= -1
    y*= -1
    x+=u[None,:]-source[0]
    y+=u[:,None]-source[1]
    # Signed intersections with the positive source-plane x ray.
    def crossing(a,b,c,d):
        hit=(b>0)!=(d>0)
        j,i=np.nonzero(hit)
        dx=c[j,i]-a[j,i]
        dy=d[j,i]-b[j,i]
        hitx=a[j,i]-b[j,i]*dx/dy>0
        out=np.zeros(a.shape,np.int8)
        out[j,i]=np.sign(dy)*hitx
        return out
    h=crossing(x[:,:-1],y[:,:-1],x[:,1:],y[:,1:])
    v=crossing(x[:-1],y[:-1],x[1:],y[1:])
    ring=h[:-1]+v[:,1:]-h[1:]-v[:,:-1]
    j,i=np.nonzero(ring)
    return np.stack((u[i]+ds/2,u[j]+ds/2,ring[j,i]),axis=1)

def check(result):
    lens,_=population(result['scene'])
    source=result['scene']['quasar']
    rows=result['images']
    points=np.array([[r['x_arcsec'],r['y_arcsec']] for r in rows])
    err=[]
    for p,r in zip(points,rows):
        d=np.eye(2)*1e-5
        a,J,psi=lens.terms(p)
        alpha=np.array([(lens.terms(p+h)[2]-lens.terms(p-h)[2])/2e-5 for h in d])
        deriv=np.array([(lens.terms(p+h)[0]-lens.terms(p-h)[0])/2e-5 for h in d])
        np.testing.assert_allclose(alpha,a,atol=2e-6)
        np.testing.assert_allclose(np.eye(2)-deriv,J,atol=2e-7)
        err.append(np.linalg.norm(p-a-source))
        np.testing.assert_allclose(r['mu']*np.linalg.det(J),1,atol=1e-7)
    if max(err)>1e-8:
        raise ValueError('inconsistent point solution')
    for n,ds in [(1601,.075),(3201,.036)]:
        w=winding(lens,source,n,ds)
        dist=np.linalg.norm(w[:,None,:2]-points[None,:,:],axis=2)
        print('grid',n,'winding count',len(w),'parity sum',w[:,2].sum())
        if len(w)!=len(points) or np.any(dist.min(0)>ds) or w[:,2].sum()!=1:
            print(w)
            raise ValueError('check for unresolved or missed images')
        np.testing.assert_equal(w[dist.argmin(0),2],np.sign([r['mu'] for r in rows]))
    print('max residual',max(err))
    print('max separation',np.linalg.norm(points[None,:,:]-points[:,None,:],axis=2).max())

if __name__=='__main__':
    import sys,json
    from pathlib import Path
    check(json.loads(Path(sys.argv[1]).read_text()))
