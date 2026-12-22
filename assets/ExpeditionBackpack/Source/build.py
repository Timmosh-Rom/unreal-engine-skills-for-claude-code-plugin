import os,sys; sys.path.insert(0,os.path.dirname(__file__))
from geo import *
ONLY=os.environ.get('FAST')
HW=[]  # (stl, name, matrix 4x4, mat)
def place(stl,name,o,x,y,mat,s=1.): 
    x=nrm(np.array(x,float)); y=np.array(y,float); y=nrm(y-(y@x)*x); z=np.cross(x,y); m=np.eye(4); m[:3,0]=x*s; m[:3,1]=y*s; m[:3,2]=z*s; m[:3,3]=o; HW.append((stl,name,m,mat))
def on_strap(pt,i,stl,name,mat,lift=0.,flip=1):
    P,N,W=pt.path; T=nrm(np.gradient(P,axis=0)); i=int(i) if i>=0 else len(P)+int(i); y=T[i]*flip; x=np.cross(y,N[i]); place(stl,name,P[i]+N[i]*lift,x,y,mat); return i
def at(pt,ax,v,lo=0,hi=None):
    P=pt.path[0]; hi=hi or len(P); return lo+int(np.argmin(np.abs(P[lo:hi,ax]-v)))
step=3. if not ONLY else 6.; st=6 if not ONLY else 3

# ---- main compartment
def bshape(q,p):
    f=smooth(p[:,2],-60,200); q=q.copy(); q[:,0]*=1-.055*f; q[:,1]=(q[:,1]-92)*(1-.10*f)+92
    q[:,1]-=7*smooth(-p[:,2],40,190)*(p[:,1]<80); return q
body=box('body',(160,92,192),(0,-97,325),40,{'*':'cordura','-z':'boot'},step,st,bshape)
for p in body.P:       # reinforced boot around the base
    if p['name']!='-z':
        z=p['fab'][...,1]; z=(z[:-1,:-1]+z[1:,1:])/2; p['mat'][z<-126]=M['boot']
V=body.V; rest=V.copy(); pin=np.zeros(len(V)); 
for f in('-y','+y'): pin[border(body,f)]=1
pin[V[:,1]>-12]=1; pin[np.abs(rest[:,2]-199)<step*.6]=1; pin[border(body,'-z')]=1
band=np.zeros(len(V)); side=(np.abs(V[:,0])>90)
for z in(430,): band=np.maximum(band,gauss(V[:,2],z,11)*side*(V[:,1]<-12))
band=np.maximum(band,gauss(np.abs(V[:,0]),82,14)*((V[:,1]<-150)&(V[:,2]>395)))
body.V=V-body.normals()*(band*4.5)[:,None]; pin=np.maximum(pin,(band>.75)*1.)
sim(body,pin,grow=.085,press=.9,bend=.12)

# ---- lid pocket
def lshape(q,p):
    q=q.copy(); f=smooth(-p[:,1],-60,108); q[:,2]-=16*f*(1+.0*p[:,2]); q[:,2]+=(p[:,2]>0)*5*np.cos(p[:,0]/170*1.4); return q
lid=box('lid',(163,104,44),(0,-104,556),36,{'*':'cordura'},step,st,lshape)
V=lid.V; pin=np.zeros(len(V)); pin[border(lid,'+z')]=1; pin[border(lid,'-z')]=1
rz=lid.V[:,2]; band=gauss(np.abs(V[:,0]),82,14)*(V[:,2]>530); pin=np.maximum(pin,(band>.8)*1.); lid.V=V-lid.normals()*(band*5)[:,None]
sim(lid,pin,grow=.08,press=1.0,bend=.12)

# ---- front pocket
def pshape(q,p):
    q=q.copy(); f=smooth(p[:,2],-20,102); q[:,1]+=np.where(p[:,1]<20,9*f,0); return q
pocket=box('pocket',(114,37,100),(0,-224,287),27,{'*':'cordura'},step,st,pshape)
V=pocket.V; pin=np.zeros(len(V)); pin[V[:,1]>-196]=1; pin[border(pocket,'-y')]=1
sim(pocket,pin,grow=.075,press=.85,bend=.12)

# ---- side pouches
pouch=[]
for sg,nm in((1,'pouch_R'),(-1,'pouch_L')):
    q=box(nm,(33,60,88),(sg*188,-103,243),24,{'*':'cordura'},step,st)
    V=q.V; pin=np.zeros(len(V)); pin[np.abs(V[:,0])<166]=1; pin[border(q,'+x' if sg>0 else '-x')]=1
    q.V=V+rng.normal(0,.15,V.shape); sim(q,pin,grow=.075+.01*(sg>0),press=.9,bend=.12); pouch.append(q)

# ---- bedroll: outer wrap with an overlapping edge, spiral ends
nth,L=(128 if not ONLY else 64),205; nx=int(round(2*L/(step*st)))*st; th=np.linspace(0,2*np.pi,nth+1)[:-1]; xs=np.linspace(-L,L,nx+1); R0=57.
def rr(t,x): return R0+4.5*(t/(2*np.pi))-7*(gauss(np.abs(x),64,13))+1.0*np.sin(3*t+x/60)
T0=math.radians(200); TT,XX=np.meshgrid(th,xs,indexing='ij'); RR=rr(TT,XX); A=TT+T0
Vr=np.stack([XX,-100+RR*np.cos(A),66+RR*np.sin(A)],-1); idx=np.arange(nth*(nx+1)).reshape(nth,nx+1); idx=np.r_[idx,idx[:1]]
fab=np.stack(np.meshgrid(np.r_[th,2*np.pi]*R0,xs,indexing='ij'),-1); V=[Vr.reshape(-1,3)]; P=[dict(name='wrap',idx=idx,fab=fab,lu=np.arange(0,nth+1,nth//32),lv=np.arange(0,nx+1,st),mat=np.full((nth,nx),M['canvas']))]
for sg in(-1,1):
    nr=24; e=idx[:,0 if sg<0 else -1]; base=sum(map(len,V)); ring=[e]; rad=np.linspace(1,0.03,nr+1); vs=[]
    for k in range(1,nr+1):
        rho=rad[k]*R0; s=(rho/8.2-th/(2*np.pi))%1; bump=3.2*np.abs(np.sin(np.pi*s))**.55; xk=sg*(L-1.5+min(k,3)*.9+0*k)+sg*(bump-1.)-sg*6*(1-rad[k])**2
        rk=rad[k]*rr(th,np.full(nth,sg*L)); vs.append(np.stack([xk,-100+rk*np.cos(th+T0),66+rk*np.sin(th+T0)],1)); ring.append(np.r_[base+(k-1)*nth+np.arange(nth),base+(k-1)*nth])
    V.append(np.concatenate(vs)); I=np.stack(ring,1); I=I[:,::-1] if sg<0 else I
    xy=np.stack([np.r_[th,2*np.pi]*0,np.r_[th,0]*0],-1); f2=np.concatenate(V)[I][...,1:]; lv=np.array([0,8,nr]); lv=lv if sg>0 else np.sort(nr-lv)
    P.append(dict(name='cap',idx=I,fab=f2,lu=np.arange(0,nth+1,nth//32),lv=lv,mat=np.full((nth,nr),M['foam'])))
roll=Part('bedroll',np.concatenate(V),P); V=roll.V; pin=np.zeros(len(V)); nw=nth*(nx+1); pin[nw:]=1; x=V[:nw,0]; pin[:nw]=np.maximum((np.abs(np.abs(x)-64)<9),np.abs(x)>L-2); pin[:nw]=np.maximum(pin[:nw],np.isin(np.arange(nw)//(nx+1),(0,nth-1))*.6)
sim(roll,pin,grow=.075,press=.7,bend=.18)
if SIMONLY: sys.exit()

# ---- back panel pads and lumbar
for sg,nm in((1,'pad_R'),(-1,'pad_L')):
    q=box(nm,(50,10,120),(sg*62,3,322),10,{'*':'mesh','+x':'binding','-x':'binding','+z':'binding','-z':'binding'},4,5); V=q.V
    g=sum(gauss(V[:,2],z,5) for z in(262,322,382)); q.V=V-np.stack([0*g,4.2*g*(V[:,1]>4),0*g],1)+np.stack([0*g,3*np.cos((V[:,0]-sg*62)/50*1.5)*(V[:,1]>4),0*g],1); crumple(q,.8,30,3)
q=box('lumbar',(118,12,34),(0,4,166),12,{'*':'mesh','+x':'binding','-x':'binding','+z':'binding','-z':'binding'},4,4); V=q.V; q.V=V+np.stack([0*V[:,0],4*np.cos(V[:,0]/118*1.4)*(V[:,1]>4),0*V[:,0]],1); crumple(q,.8,30,4)

# ---- shoulder harness
def torso_n(P): 
    c=np.stack([P[:,0]*.45,np.full(len(P),112.),np.clip(P[:,2],-1e9,452)],1); return nrm(P-c)
harness=[]
for sg in(1,-1):
    C=[(67,2,452),(69,14,498),(76,52,532),(86,106,541),(96,164,518),(104,206,455),(109,222,380),(118,216,305),(136,186,238)]
    P=spline([(sg*a,b,c) for a,b,c in C],3.); N=torso_n(P); n=len(P); t=np.linspace(0,1,n)
    wv=68/68*(1-.18*smooth(-t,-.12,0)-.0*t)*(1-.40*smooth(t,.72,1)); w,tk=68,15
    sec=[]; k=30
    for i in range(k):  # padded section with a thin sewn edge
        u=-1+2*i/(k-1); sec.append((u*w/2,(tk/2)*(1-abs(u)**5)**.6+.6))
    sec=np.array(sec+[(-a*.97,-b*.75) for a,b in sec[1:-1]]); m=len(sec)
    s=sweep('strap_'+'RL'[sg<0],P,N,sec,[0,4,14,25,29,m//2+8,m-7,m],'cordura',closed=True,wscale=wv,maxlen=34,maxang=12)
    crumple(s,1.1,26,11+sg); X,Nn,W=s.path; harness.append(s)
    e=X+W*(w/2*wv)[:,None]; e2=X-W*(w/2*wv)[:,None]; tr=slice(3,n)
    for j,E in enumerate((e,e2)):
        pts=E[tr]; tree=cKDTree(pts); nn=Nn[tr]; b=pipe(f'strapedge_{"RL"[sg<0]}{j}',pts,2.6,'binding',N=lambda p,tree=tree,nn=nn:nn[tree.query(p)[1]],loop=False,low=3,maxlen=60,maxang=16)
        Q=X+(1 if j==0 else -1)*W*(w/2*wv-7)[:,None]; 
        bv=s.bvh(); hit=[bv.find_nearest(Vector(a)) for a in Q+Nn*8]; s.ex.append(stitch_line(np.array([h[0] for h in hit])[tr],Nn[tr],5))
    # load-bearing webbing down the pad centre, sewn at intervals
    top=np.array([bv.find_nearest(Vector(a))[0] for a in X+Nn*10]); i0,i1=int(n*.10),int(n*.93); tack=[int(n*q) for q in(.2,.36,.52,.70,.86)]
    puff=np.abs(np.sin(np.pi*np.interp(np.arange(n),[0]+tack+[n],np.arange(len(tack)+2))))*1.6
    w1=ribbon('strapweb_'+'RL'[sg<0],(top+Nn*(1.+puff)[:,None])[i0:i1],Nn[i0:i1],25,1.8,tucked=3,bars=[q-i0 for q in tack],maxlen=44)
    # D-ring on a sewn tab
    j=int(n*.60)-i0; Pw,Nw,Ww=w1.path; Tw=nrm(np.gradient(Pw,axis=0)); place('dring',f'dring_{"RL"[sg<0]}',Pw[j]+Nw[j]*3.4,Ww[j]*1,Tw[j]*1+Nw[j]*.25,'steel',.92)
    # adjuster webbing: ladder lock at the pad end back to the pack's lower corner
    a=X[-1]; C2=[X[-1]-nrm(X[-1]-X[-3])*16+Nn[-1]*3,X[-1]+nrm(X[-1]-X[-3])*14+Nn[-1]*3,(sg*150,120,196),(sg*152,60,172),(sg*147,8,160),(sg*138,-10,158)]
    Pq=spline(C2,3.); cn=np.stack([np.zeros(len(Pq)),np.full(len(Pq),100.),np.full(len(Pq),330.)],1); q=ribbon('adjust_'+'RL'[sg<0],Pq,nrm(Pq-cn),25,1.8,closed=True,maxlen=44)
    i=on_strap(q,5,'slider','ladder_'+'RL'[sg<0],'polymer',-1.2,1)
    Pt=spline([a+Nn[-1]*7+nrm(X[-1]-X[-3])*6,a+Nn[-1]*10+nrm(X[-1]-X[-3])*24,a+Nn[-1]*8+np.array([0,-12,-52]),a+Nn[-1]*7+np.array([0,-14,-88])],3.)
    ribbon('tail_'+'RL'[sg<0],Pt,np.repeat(Nn[-1:],len(Pt),0),25,1.8,closed=True,maxlen=40,bars=[len(Pt)-5])
    # load lifter from the pack top to the strap apex
    ia=int(n*.40); A=top[ia]+Nn[ia]*3.6; B=np.array([sg*70,-6,520.]); mid=(A+B)/2+np.array([0,0,1.]); Pl=spline([B,mid,A,A+(X[ia+8]-X[ia])*1.],3.); q=ribbon('lifter_'+'RL'[sg<0],Pl,nrm(np.array([[0,-.25,1.]])*(1-smooth(np.linspace(0,1,len(Pl)),.35,.85))[:,None]+Nn[ia]*smooth(np.linspace(0,1,len(Pl)),.35,.85)[:,None]),20,1.8,closed=True,maxlen=60,bars=[len(Pl)-6])
    on_strap(q,len(Pl)*.46,'slider','lifterlock_'+'RL'[sg<0],'polymer',-1.2)
    s.meta=(X,Nn,W,top)
# sternum strap
X,Nn,W,top=harness[0].meta; i=int(np.argmin(np.abs(X[:,2]-405)+(X[:,1]<150)*999)); wd=W[i]*np.sign(W[i][0]*X[i][0]); a=top[i]+Nn[i]*5.2; e1=a+wd*13; e0=a-wd*14
C=[e1,a,e0,(e0[0]*.5,e0[1]+5,e0[2]-1),(0,e0[1]+6,e0[2]-2)]; C=C+[(-x,y,z) for x,y,z in C[-2::-1]]
Ps=spline(C,3.); f=1-smooth(np.minimum(np.linspace(0,1,len(Ps)),np.linspace(1,0,len(Ps))),.10,.28); f=f[:,None]; NL=Nn[i]*np.array([[1.,1,1]]); NR=NL*[-1,1,1]; Ns=np.where((np.arange(len(Ps))<len(Ps)/2)[:,None],NL,NR)*f+np.array([[0,1.,0]])*(1-f)
q=ribbon('sternum',Ps,nrm(Ns),25,1.8,closed=True,maxlen=40,maxang=9,bars=[5,len(Ps)-6]); on_strap(q,len(Ps)//2,'buckle','buckle_sternum','polymer',-4.5)
on_strap(q,len(Ps)*.27,'slider','sternlock','polymer',-1.2)
# haul handle
Ph=spline([(-24,-1,462),(-25,1,484),(-25,8,512),(-16,16,535),(0,18,542),(16,16,535),(25,8,512),(25,1,484),(24,-1,462)],3.); c=np.array([0,12,490.]); u=np.linspace(-1,1,len(Ph)); k=smooth(np.abs(u),.45,.8)[:,None]; ribbon('handle',Ph,nrm(nrm(Ph-c)*(1-k)+np.array([[0,1.,0]])*k),25,3.0,closed=True,maxlen=34,bars=[5,len(Ph)-6])

# ---- seams: piping and topstitch
for pt,fs in((body,('-y','+y')),(lid,('+z',)),(pocket,('-y',)),(pouch[0],('+x',)),(pouch[1],('-x',))):
    N0=pt.normals(); tr=cKDTree(pt.V)
    for f in fs: pipe(f'pipe_{pt.name}{f}',pt.V[border(pt,f)],2.7,'binding',N=lambda p,N0=N0,tr=tr:N0[tr.query(p)[1]])
for pt,fs in((body,('-y','+x','-x')),(lid,('+z','-y','+x','-x')),(pocket,('-y','+z','+x','-x')),(pouch[0],('+x','-y','+y')),(pouch[1],('-x','-y','+y'))):
    for f in fs: seams(pt,f,(3 if step<4 else 2,))
def ring_at(pt,z0,faces,off):
    Nn=pt.normals()
    for f in faces:
        p=next(p for p in pt.P if p['name']==f); z=p['fab'][...,1]; 
        ax=1 if np.ptp(z[0])>1 else 0; j=int(np.argmin(np.abs((z[0] if ax else z[:,0])-z0)))+off; l=p['idx'][:,j] if ax else p['idx'][j]; pt.ex.append(stitch_line(pt.V[l],Nn[l],5))
for o in(1,3): ring_at(body,-126,('-y','+x','-x'),o)

# ---- MOLLE field on the front pocket
bvp=pocket.bvh()
def conform(P,N,bv,off,w,maxd=25,sm=3):
    """Lay a strap on a surface: raycast along -N across the width, keep the proudest hit, tilt to the surface."""
    P=np.asarray(P,float); N=nrm(np.asarray(N,float)); T=nrm(np.gradient(P,axis=0)); W=np.cross(T,N); d=np.full((len(P),5),-1e9)
    for a,u in enumerate(np.linspace(-.46,.46,5)):
        for i in range(len(P)):
            h=bv.ray_cast(Vector(P[i]+W[i]*u*w+N[i]*maxd),Vector(-N[i]),maxd*3); 
            if h[0] is not None: d[i,a]=maxd-h[3]
    ok=d.max(1)>-1e8; sl=(d[:,4]-d[:,0])/(.92*w); sl[~ok]=0; sl=np.clip(gaussian_filter1d(sl,sm),-.6,.6); m=np.where(ok,d.max(1)*.5+np.where(d>-1e8,d,np.nan_to_num(d.max(1))[:,None]).mean(1)*.5,0); m=gaussian_filter1d(m,sm)
    N2=nrm(N-W*sl[:,None]); return P+N*(m+off)[:,None],N2
for r,z in enumerate((226,266,306)):
    xs=np.arange(-104,104.1,3.); P0=np.stack([xs,np.full(len(xs),-262.),np.full(len(xs),float(z))],1); P1,N1=conform(P0,np.repeat([[0,-1.,0]],len(xs),0),bvp,1.2,25)
    tk=np.arange(-95,96,38.); P1=P1+N1*(1.7*np.abs(np.sin(np.pi*(xs+95)/38)))[:,None]; q=ribbon(f'molle_{r}',P1,N1,25,1.8,tucked=3,maxlen=20,maxang=9)
    PP,NN,WW=q.path
    for x in tk:
        i=int(np.argmin(np.abs(xs-x)))
        for dx in(-.9,.9):
            pp=np.array([PP[i]+WW[i]*u+NN[i]*.9+np.array([dx,0,0]) for u in np.linspace(-11.5,11.5,14)]); q.ex.append(stitch_line(pp,np.repeat(NN[i:i+1],14,0),2.2,.35,L=2.2,w=.55))
# ---- zips
def zipper(name,P0,N0,bv,flip=1):
    P1,N1=conform(P0,N0,bv,1.7,24); q=ribbon(name,P1,N1,24,1.4,'ziptape',tucked=2.5,stitch=1.8,maxlen=26); Pq,Nq,Wq=q.path; d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Pq,axis=0),axis=1))]; t=np.arange(6,d[-1]-6,1.75)
    I=lambda A:np.stack([np.interp(t,d,A[:,j]) for j in range(3)],1); p,n,w=I(Pq),nrm(I(Nq)),nrm(I(Wq)); g=nrm(np.gradient(p,axis=0)); s=np.where(np.arange(len(t))%2,1.,-1.)
    c=np.array([[a,b,e] for a in(-1,1) for b in(-1,1) for e in(-1,1)],float); Vt=(p+w*(s*.9)[:,None]+n*1.1)[:,None]+g[:,None]*c[None,:,0:1]*.62+w[:,None]*c[None,:,1:2]*2.1+n[:,None]*c[None,:,2:3]*1.0
    F=np.array([(0,1,3,2),(4,6,7,5),(0,4,5,1),(2,3,7,6),(0,2,6,4),(1,5,7,3)]); q.ex.append((Vt.reshape(-1,3),(F[None]+np.arange(len(t))[:,None,None]*8).reshape(-1,4),M['teeth'])); return q
xs=np.arange(-100,100.1,3.); z1=zipper('zip_pocket',np.stack([xs,0*xs-256,0*xs+347],1),np.repeat([[0,-1.,.15]],len(xs),0),bvp)
P,N,W=z1.path; i=30; y=-nrm(P[i+1]-P[i-1]); place('zip_pull','pull_pocket',P[i]+N[i]*1.2,np.cross(y,N[i]),y,'steel')
xs=np.arange(-140,140.1,3.); z2=zipper('zip_lid',np.stack([xs,0*xs-208,0*xs+541],1),np.repeat([[0,-1.,0]],len(xs),0),lid.bvh())
P,N,W=z2.path; i=len(P)-11; place('zip_pull','pull_lid',P[i]+N[i]*1.2,np.cross(nrm(P[i+1]-P[i-1]),N[i]),nrm(P[i+1]-P[i-1]),'steel')

# ---- lid straps: over the lid, taut down to the front pocket
for sg in(1,-1):
    P,N=hull_path([lid,pocket],0,sg*82,13,(-52,604),(-262,322),(-230,480),off=1.2); q=ribbon('lidstrap_'+'RL'[sg<0],P,N,25,1.8,tucked=3,bars=[5,len(P)-7],maxlen=40)
    z=q.path[0][:,2]; i=at(q,2,447,len(P)//2); on_strap(q,i,'buckle','buckle_lid_'+'RL'[sg<0],'polymer',-3.2,-1); on_strap(q,i-17,'slider','slider_lid_'+'RL'[sg<0],'polymer',-1.)
# ---- side compression straps
for sg in(1,-1):
    P,N=hull_path([body],2,430,13,(sg*150,-8),(sg*92,-196),(sg*160,-100),off=1.1); q=ribbon('compress_'+'RL'[sg<0],P,N,25,1.8,tucked=3,bars=[5,len(P)-6],maxlen=30); on_strap(q,at(q,1,-92),'buckle','buckle_side_'+'RL'[sg<0],'polymer',-1.5)
# ---- pouch flaps and their straps
for sg,pq in((1,pouch[0]),(-1,pouch[1])):
    nm='RL'[sg<0]; P,N=hull_path([pq],1,-103,54,(sg*160,331),(sg*228,268),(sg*215,330),sel=lambda Q:Q[:,2]>225,off=2.0); e=N[-1:]*.0
    s,lv=web_sec(112,3.4,28); f=sweep('flap_'+nm,P,N,s,lv,'cordura',maxang=14,maxlen=24); PP,NN,WW=f.path
    for a in(-1,1): f.ex.append(stitch_line(PP+WW*a*51+NN*1.7,NN))
    k=np.linspace(-51,51,35); f.ex.append(stitch_line(np.array([PP[-3]+WW[-3]*u+NN[-3]*1.7 for u in k]),np.repeat(NN[-3:-2],35,0)))
    crumple(f,.9,24,20+sg); 
    ed=np.concatenate([PP+WW*56,(PP[-1]+WW[-1]*np.linspace(56,-56,38)[:,None])[1:-1],(PP-WW*56)[::-1]]); en=np.concatenate([NN,np.repeat(NN[-1:],36,0),NN[::-1]]); tr=cKDTree(ed)
    pipe('flapedge_'+nm,ed,2.4,'binding',N=lambda p,tr=tr,en=en:en[tr.query(p)[1]],loop=False,low=3,maxlen=34,maxang=20)
    P,N=hull_path([f,pq],1,-103,13,(sg*190,340),(sg*226,196),(sg*232,270),off=1.2); q=ribbon('pouchstrap_'+nm,P,N,25,1.8,tucked=3,bars=[6,len(P)-6],maxlen=26); on_strap(q,at(q,2,258),'buckle','buckle_pouch_'+nm,'polymer',-2.6,-1)
# ---- bedroll straps, hung from the base
for sg in(1,-1):
    P,N=hull_path([roll],0,sg*64,11,(-60,122),(-140,122),(-100,2),off=1.1); 
    up=np.array([[sg*64,-182,150],[sg*64,-176,135]]); q=ribbon('rollstrap_'+'RL'[sg<0],P,N,25,1.8,tucked=0,maxlen=26,maxang=16,bars=[]); 
    j=int(np.argmin(np.abs(q.path[0][:,2]-66)+(q.path[0][:,1]>-100)*999)); on_strap(q,j,'buckle','buckle_roll_'+'RL'[sg<0],'polymer',-2.4,1)
    P,N=hull_path([roll,body],0,sg*64,11,(-155,66+20),(-197,176),(-180,130),sel=lambda Q:(Q[:,1]<-100)&(Q[:,2]<215),off=2.2); ribbon('rolltab_'+'RL'[sg<0],P,N,25,1.8,tucked=3,ends='end',bars=[len(P)-6],maxlen=30)
# ---- patch on the lid strap field
xs=np.arange(-38,38.1,3.); P0=np.stack([xs,0*xs-200,0*xs+432],1); P1,N1=conform(P0,np.repeat([[0,-1.,0]],len(xs),0),body.bvh(),1.2,46); s,lv=web_sec(48,2.,18); q=sweep('patch',P1,N1,s,lv,'patch',maxlen=26); PP,NN,WW=q.path
for a in(-1,1): q.ex.append(stitch_line(PP+WW*a*21.5+NN*1.,NN,3.4))
for i in(1,-2): q.ex.append(stitch_line(np.array([PP[i]+WW[i]*u+NN[i]*1. for u in np.linspace(-21,21,15)]),np.repeat(NN[i][None],15,0),3.4))
# ---- carabiner on a sewn loop
m=PARTS['molle_2'].path; i=int(np.argmin(np.abs(m[0][:,0]+76))); o=m[0][i]; th=np.radians(4.5); up=np.array([0,-np.sin(th)*-1,np.cos(th)]); rc=o+np.array([0,-10.5,3.]); cw=.92
place('carabiner','carabiner',rc-up*41*cw-np.array([1.,0,0])*2,[1,0,0],np.cross(up,[1,0,0]),'anodized',cw)
C=[o+[0,-1.8,-11],o+[0,-2.2,-3],rc+[0,5.0,1.5],rc+[0,1,6.2],rc+[0,-5.2,1.8],rc+[0,-1.5,-6.5],o+[0,-4.4,-10]]; Pc=spline(C,1.2); cc=(rc+o+[0,-3,-6])/2; Nc=nrm(Pc-cc)*[0,1,1]; ribbon('biner_loop',Pc,Nc,13,1.5,closed=True,stitch=2.,maxang=24,maxlen=14)

pickle.dump((PARTS,HW,M),open(S+'/geo.pkl','wb'))
print(len(PARTS),'fabric parts',sum(len(p.V) for p in PARTS.values()),'verts;',len(HW),'hardware'); 
lowt=sum(2*(len(p['lu'])-1)*(len(p['lv'])-1) for q in PARTS.values() for p in q.P); print('low fabric tris',lowt)
for q in PARTS.values(): print(q.name,sum(2*(len(p['lu'])-1)*(len(p['lv'])-1) for p in q.P),end=' | ')
