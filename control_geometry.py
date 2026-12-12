"""Recover exact reference probes and the original pseudo-control side from archived inputs."""
import sys
sys.path.insert(0,'prior')
from extract import features, chains, lines, rect, np, itertools
points=[];paths=[]
for i,j in itertools.combinations(sorted(features),2):
    a,b=features[i],features[j]
    if not a.Intersects(b):continue
    q=a.Boundary().Intersection(b.Boundary()).Intersection(rect)
    if sum(l.Length() for l in lines(q))<100:continue
    for xy in chains(q):
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
        n=int(s[-1]//100)
        def at(d):return np.stack([np.interp(d,s,k) for k in xy.T],axis=-1)
        for z in range(n):
            c=(s[-1]-100*n)/2+50+100*z
            d=c+np.arange(-45,50,10)
            p=at(d); tangent=at(d+5)-at(d-5)
            normal=tangent[:,::-1]*[1,-1]
            normal/=np.linalg.norm(normal,axis=1)[:,None]
            points.append(np.stack([p,normal]));paths.append(at(c+np.arange(-45,46,1)))
points=np.stack(points); paths=np.stack(paths)
px=np.floor((points[:,0,:,0]-338000)/10).astype(int)
py=np.floor((5192000-points[:,0,:,1])/10).astype(int)
assert np.array_equal(np.stack([py,px],axis=1),np.load('edge_ref.npz')['sections'])
np.savez('control_geom.npz',probes=points,path=paths)
