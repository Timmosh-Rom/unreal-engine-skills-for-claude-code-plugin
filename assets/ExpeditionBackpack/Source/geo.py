"""Stage 1: build the backpack (mm, CAD axes: pocket side -Y, wearer side +Y, Z up)."""
import bpy, numpy as np, pickle, sys, os, math, time
from scipy.spatial import ConvexHull, cKDTree
from scipy.ndimage import gaussian_filter1d
from mathutils import Vector
from mathutils.bvhtree import BVHTree
S=os.environ['S']; rng=np.random.default_rng(7)
M={n:i for i,n in enumerate("cordura boot webbing binding mesh canvas polymer steel anodized thread ziptape teeth patch bottle foam".split())}
PARTS={}
nrm=lambda a:a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-12)

class Part:
    def __init__(s,name,V,patches,extras=None):
        s.name=name; s.V=np.asarray(V,float); s.P=patches; s.ex=extras or []; PARTS[name]=s
    def faces(s):
        F=[];
        for p in s.P:
            I=p['idx']; F.append(np.stack([I[:-1,:-1],I[1:,:-1],I[1:,1:],I[:-1,1:]],-1).reshape(-1,4))
        return np.concatenate(F)
    def normals(s):
        F=s.faces(); V=s.V; n=np.cross(V[F[:,2]]-V[F[:,0]],V[F[:,3]]-V[F[:,1]]); N=np.zeros_like(V)
        for k in range(4): np.add.at(N,F[:,k],n)
        return nrm(N)
    def smooth(s,it,lam=.5,V=None):
        F=s.faces(); E=np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,3]],F[:,[3,0]]]); V=(s.V if V is None else V).copy()
        d=np.zeros(len(V)); np.add.at(d,E[:,0],1); np.add.at(d,E[:,1],1)
        for _ in range(it):
            A=np.zeros_like(V); np.add.at(A,E[:,0],V[E[:,1]]); np.add.at(A,E[:,1],V[E[:,0]]); V+=lam*(A/d[:,None]-V)
        return V
    def bvh(s): return BVHTree.FromPolygons([Vector(v) for v in s.V],[tuple(map(int,f)) for f in s.faces()])

def axis_grid(h,step,stride):
    n=max(1,round(2*h/step/stride))*stride; return np.linspace(-h,h,n+1)
def box(name,half,center,r,mats,step=3.,stride=6,shape=None):
    """Six-panel rounded box; panel keys -x +x -y +y -z +z."""
    h=np.array(half,float); g=[axis_grid(h[a],step,stride) for a in range(3)]; key={}; V=[]; P=[]
    for ax in range(3):
        for sg in (-1,1):
            a,b=[(1,2),(2,0),(0,1)][ax]
            if sg<0: a,b=b,a
            A,B=np.meshgrid(g[a],g[b],indexing='ij'); p=np.zeros(A.shape+(3,)); p[...,a]=A; p[...,b]=B; p[...,ax]=sg*h[ax]
            idx=np.zeros(A.shape,int)
            for i in range(A.shape[0]):
                for j in range(A.shape[1]):
                    k=tuple(np.round(p[i,j],3)+0.)
                    if k not in key: key[k]=len(V); V.append(p[i,j])
                    idx[i,j]=key[k]
            fu,fv=(A,B) if b==2 or ax==2 else (B,A)
            nm=('-' if sg<0 else '+')+'xyz'[ax]
            P.append(dict(name=nm,idx=idx,fab=np.stack([p[...,a if b==2 or (ax==2 and a==0) else b],p[...,b if b==2 or (ax==2 and a==0) else a]],-1),
                lu=np.arange(0,A.shape[0],stride),lv=np.arange(0,A.shape[1],stride),mat=np.full((A.shape[0]-1,A.shape[1]-1),M[mats.get(nm,mats['*'])])))
    p=np.array(V); rr=np.minimum(r,h); inner=np.clip(p,-(h-rr),h-rr); d=(p-inner)/rr; q=inner+rr*nrm(d)
    # keep flat faces flat
    if shape is not None: q=shape(q,p)
    return Part(name,q+np.array(center,float),P)
def border(part,face):
    I=next(p for p in part.P if p['name']==face)['idx']
    return np.concatenate([I[0,:-1],I[:-1,-1],I[-1,:0:-1],I[:0:-1,0]])

SIMONLY=os.environ.get('SIMONLY')
def sim(part,pin,grow=.04,press=1.2,frames=32,bend=.4,colliders=(),tens=25,gravity=0.):
    if SIMONLY and part.name not in SIMONLY.split(','): return
    import hashlib
    h=hashlib.md5(part.V.round(4).tobytes()+np.asarray(pin,float).round(3).tobytes()+repr((grow,press,frames,bend,tens,gravity)).encode()).hexdigest(); cf=f'{S}/cache/{h}.npy'
    if os.path.exists(cf): part.V=np.load(cf); return
    t=time.time(); sc=bpy.context.scene
    for o in list(bpy.data.objects): bpy.data.objects.remove(o)
    me=bpy.data.meshes.new('c'); me.from_pydata((part.V/100).tolist(),[],part.faces().tolist()); ob=bpy.data.objects.new('c',me); sc.collection.objects.link(ob)
    vg=ob.vertex_groups.new(name='pin')
    for w in np.unique(np.round(pin,2)):
        if w>0: vg.add(np.where(np.round(pin,2)==w)[0].tolist(),float(w),'REPLACE')
    md=ob.modifiers.new('cl','CLOTH'); c=md.settings; c.quality=7; c.mass=.25; c.vertex_group_mass='pin'; c.pin_stiffness=3
    c.tension_stiffness=c.compression_stiffness=tens; c.shear_stiffness=8; c.bending_stiffness=bend; c.tension_damping=c.compression_damping=10; c.bending_damping=1.
    c.air_damping=4; c.shrink_min=c.shrink_max=-grow; c.use_pressure=True; c.uniform_pressure_force=press; c.effector_weights.gravity=gravity
    md.collision_settings.use_collision=bool(colliders); md.collision_settings.distance_min=.02
    for q in colliders:
        m2=bpy.data.meshes.new('k'); m2.from_pydata((q.V/100).tolist(),[],q.faces().tolist()); o2=bpy.data.objects.new('k',m2); sc.collection.objects.link(o2); o2.modifiers.new('k','COLLISION'); o2.collision.thickness_outer=.02
    md.point_cache.frame_start=1; md.point_cache.frame_end=frames
    for f in range(1,frames+1): sc.frame_set(f)
    ev=ob.evaluated_get(bpy.context.evaluated_depsgraph_get()).data; co=np.zeros(len(ev.vertices)*3,'f'); ev.vertices.foreach_get('co',co); co=co.reshape(-1,3)*100
    print(part.name,'sim',len(co),'verts',round(time.time()-t,1),'s max move',np.abs(co-part.V).max().round(1),flush=True)
    part.V=co.astype(float); part.V=part.smooth(1,.35); os.makedirs(S+'/cache',exist_ok=True); np.save(cf,part.V)

# ---------- sweeps ----------
def lowpick(P,maxang=13,maxlen=48,extra=()):
    T=nrm(np.gradient(P,axis=0)); out=[0]; 
    for i in range(1,len(P)):
        a=math.degrees(math.acos(np.clip(T[i]@T[out[-1]],-1,1))); L=np.linalg.norm(P[i]-P[out[-1]])
        if a>maxang or L>maxlen: out.append(i)
    if len(P)-1-out[-1]<2 and len(out)>1: out.pop()
    out.append(len(P)-1); return np.array(sorted(set(out)|set(extra)))
def resample(P,step):
    P=np.asarray(P,float); d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; n=max(4,int(round(d[-1]/step))); t=np.linspace(0,d[-1],n+1)
    return np.stack([np.interp(t,d,P[:,k]) for k in range(P.shape[1])],1)
def spline(C,step=3.):
    from scipy.interpolate import CubicSpline
    C=np.asarray(C,float); d=np.r_[0,np.cumsum(np.sqrt(np.linalg.norm(np.diff(C,axis=0),axis=1)))]; return resample(CubicSpline(d,C)(np.linspace(0,d[-1],600)),step)
def sweep(name,P,N,sec,lv,mat,closed=False,loop=False,maxang=13,maxlen=48,wscale=None,tw=None):
    """sec: (m,2) across/height; N: outward normals along the path."""
    P=np.asarray(P,float); T=nrm(np.gradient(P,axis=0))
    if loop: T=nrm(np.roll(P,-1,0)-np.roll(P,1,0))
    N=nrm(N-(N*T).sum(-1,keepdims=True)*T); W=np.cross(T,N); n=len(P); m=len(sec)
    ws=np.ones(n) if wscale is None else wscale
    V=P[:,None]+W[:,None]*(sec[None,:,0:1]*ws[:,None,None])+N[:,None]*sec[None,:,1:2]
    idx=np.arange(n*m).reshape(n,m)
    if closed: idx=np.concatenate([idx,idx[:,:1]],1)
    if loop: idx=np.concatenate([idx,idx[:1]],0)
    L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(np.r_[P,P[:1]] if loop else P,axis=0),axis=1))]
    s2=np.r_[sec,sec[:1]] if closed else sec; C=np.r_[0,np.cumsum(np.linalg.norm(np.diff(s2,axis=0),axis=1))]
    fab=np.stack(np.meshgrid(L,C-C[-1]/2,indexing='ij'),-1)
    lu=lowpick(np.r_[P,P[:1]] if loop else P,maxang,maxlen); 
    # orientation
    i=n//2; a=V[i,m//2] if not closed else None
    idx=idx[:,::-1]; fab=fab[:,::-1]; lv=np.array(sorted(idx.shape[1]-1-np.array(lv)))
    p=dict(name='s',idx=idx,fab=fab,lu=lu,lv=lv,mat=np.full((idx.shape[0]-1,idx.shape[1]-1),M[mat]))
    pt=Part(name,V.reshape(-1,3),[p]); f=pt.faces(); fn=np.cross(pt.V[f[:,2]]-pt.V[f[:,0]],pt.V[f[:,3]]-pt.V[f[:,1]]); c=pt.V[f].mean(1)
    ctr=np.repeat(P-N*(0 if closed else 5),idx.shape[1]-1,0)[:len(c)] if len(c)==len(P)*(idx.shape[1]-1) else np.repeat((P-N*(0 if closed else 5))[:idx.shape[0]-1],idx.shape[1]-1,0)
    if ((c-ctr)*fn).sum()<0: p['idx']=p['idx'][:,::-1]; p['fab']=p['fab'][:,::-1]; p['lv']=np.array(sorted(idx.shape[1]-1-p['lv']))
    pt.path=(P,N,W); return pt
def web_sec(w,t,k=7,closed=False):
    e=[(-w/2,-t/2),(-w/2,t*.1),(-w/2+.25*t,t*.38),(-w/2+.7*t,t/2)]; mid=[(x,t/2) for x in np.linspace(-w/2+.7*t,w/2-.7*t,k+2)[1:-1]]
    s=e+mid+[(-x,y) for x,y in e[::-1]]; lv=[0,3,4+k,7+k]
    if closed: s+= [(x,-t/2) for x in np.linspace(w/2,-w/2,k+2)[1:-1]]; lv=[0,2,5+k,7+k,len(s)]
    return np.array(s),lv
def tuck(P,N,d,ends='both',n=3):
    P=P.copy(); r=np.linspace(1,0,n+1)[:-1]**1.0
    if ends in('both','start'): P[:n]-=N[:n]*(d*r)[:,None]
    if ends in('both','end'): P[-n:]-=N[-n:]*(d*r[::-1])[:,None]
    return P
def stitch_mesh(pts,tan,nor,L=3.2,w=.5,mat='thread'):
    ring=np.array([[math.cos(a),math.sin(a)] for a in np.linspace(0,2*np.pi,7)[:-1]]); prof=[(-.5,.35),(-.28,1),(.28,1),(.5,.35)]
    base=np.array([[x*L,c*w*r,s*w*r*.8] for x,r in prof for c,s in ring]); F=[]
    for k in range(3):
        for i in range(6): a=k*6+i;b=k*6+(i+1)%6; F.append((a,b,b+6,a+6))
    T=nrm(tan); N=nrm(nor-(nor*T).sum(-1,keepdims=True)*T); B=np.cross(N,T)
    V=pts[:,None]+T[:,None]*base[None,:,0:1]+B[:,None]*base[None,:,1:2]+N[:,None]*base[None,:,2:3]
    F=np.array(F); return (V.reshape(-1,3),(F[None]+np.arange(len(pts))[:,None,None]*24).reshape(-1,4),M[mat])
def stitch_line(P,N,pitch=5.,off=.25,**k):
    d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; t=np.arange(pitch/2,d[-1],pitch)
    if len(t)<1: return None
    I=lambda A:np.stack([np.interp(t,d,A[:,j]) for j in range(3)],1); T=I(np.gradient(P,axis=0)); return stitch_mesh(I(P)+nrm(I(N))*off,T,I(N),**k)
def ribbon(name,P,N,w,t,mat='webbing',closed=False,stitch=2.4,tucked=0,ends='both',bars=(),**k):
    s,lv=web_sec(w,t,closed=closed); 
    if tucked: P=tuck(P,N,tucked,ends)
    pt=sweep(name,P,N,s,lv,mat,closed=closed,**k); P,N,W=pt.path
    if stitch:
        for sg in(-1,1):
            for q in ([1,-1] if closed else [1]): pt.ex.append(stitch_line(P+W*sg*(w/2-stitch)+N*q*t/2,N*q))
    for b in bars: boxx(pt,b,w,t)
    return pt
def boxx(pt,b,w,t,L=None):
    """Box-X tack stitched on a strap, centred at path index b."""
    P,N,W=pt.path; L=L or w*.7; T=nrm(np.gradient(P,axis=0)); i=int(np.clip(b,0,len(P)-1)); o,n,x,y=P[i]+N[i]*t/2,N[i],T[i],W[i]; a=w/2-4.5
    c=[o+x*u*L/2+y*v*a for u,v in((-1,-1),(1,-1),(1,1),(-1,1))]
    for A,B in((c[0],c[1]),(c[1],c[2]),(c[2],c[3]),(c[3],c[0]),(c[0],c[2]),(c[1],c[3])):
        q=resample(np.array([A,B]),1.5); r=stitch_line(q,np.repeat(n[None],len(q),0),4.2,.3); r and pt.ex.append(r)
def pipe(name,P,r=2.6,mat='binding',N=None,loop=True,low=4,step=3.,maxlen=30,**k):
    P=resample(np.r_[P,P[:1]] if loop else P,step); P=P[:-1] if loop else P
    if loop: P=np.stack([gaussian_filter1d(P[:,i],1.5,mode='wrap') for i in range(3)],1)
    if N is None: N=nrm(P-P.mean(0))
    else: N=np.array([N(p) for p in P])
    a=np.linspace(0,2*np.pi,13)[:-1]; sec=np.stack([np.sin(a),np.cos(a)],1)*r; return sweep(name,P,N,sec,list(range(0,13,12//low)),mat,closed=True,loop=loop,maxlen=maxlen,**k)
def hull_path(parts,ax,at,band,A,B,via,sel=None,step=3.,off=1.):
    """Taut strap: convex outline of parts sliced at axis=at, from A to B passing near via (2D)."""
    k=[i for i in range(3) if i!=ax]; Q=np.concatenate([p.V for p in parts]); Q=Q[np.abs(Q[:,ax]-at)<band]
    if sel is not None: Q=Q[sel(Q)]
    q=Q[:,k]; h=q[ConvexHull(q).vertices]; R=resample(np.r_[h,h[:1]],1.)[:-1]; n=len(R); f=lambda p:int(np.argmin(np.linalg.norm(R-np.array(p),axis=1)))
    a,b,v=f(A),f(B),f(via); fw=[(a+i)%n for i in range((b-a)%n+1)]; bw=[(a-i)%n for i in range((a-b)%n+1)]
    r=R[fw] if v in fw else R[bw]; r=np.stack([gaussian_filter1d(r[:,i],4,mode='nearest') for i in(0,1)],1); r=resample(r,step)
    t=nrm(np.gradient(r,axis=0)); nn=np.stack([t[:,1],-t[:,0]],1); c=q.mean(0); 
    if ((r-c)*nn).sum()<0: nn=-nn
    r=r+nn*off; P=np.zeros((len(r),3)); N=np.zeros_like(P); P[:,k]=r; N[:,k]=nn; P[:,ax]=at; return P,N
def seams(part,face,rows=(2,),pitch=5.):
    """Topstitch rows running parallel to a panel's border."""
    I=next(p for p in part.P if p['name']==face)['idx']; N=part.normals()
    for r in rows:
        J=I[r:I.shape[0]-r,r:I.shape[1]-r]; l=np.concatenate([J[0,:-1],J[:-1,-1],J[-1,:0:-1],J[:0:-1,0],J[:1,0]]); part.ex.append(stitch_line(part.V[l],N[l],pitch))
def noise3(p,scale,seed=0,oct=3):
    from mathutils import noise
    o=np.array([seed*17.3,seed*5.1,seed*9.7]); return np.array([noise.fractal(Vector((q+o*scale)/scale),1.,2.,oct) for q in p])
def crumple(part,amp,scale,seed=0,mask=None):
    d=noise3(part.V,scale,seed)*amp; part.V=part.V+part.normals()*(d if mask is None else d*mask)[:,None]
smooth=lambda x,a,b:np.clip((x-a)/(b-a),0,1)**2*(3-2*np.clip((x-a)/(b-a),0,1))
gauss=lambda x,m,s:np.exp(-((x-m)/s)**2)
