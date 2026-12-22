import numpy as np, os; from PIL import Image, ImageDraw, ImageFont; from scipy.ndimage import gaussian_filter as G
S=os.environ['S']; os.makedirs(S+'/tiles',exist_ok=True); rng=np.random.default_rng(3); n=512
def save(nm,a): a=(a-a.min())/(np.ptp(a)+1e-9); Image.fromarray((a*65535).astype(np.uint16)).save(f'{S}/tiles/{nm}.png')
y,x=np.mgrid[0:n,0:n]/n
def weave(k,step=1,over=1,jit=.12):   # over/under threads; step=1 plain, twill with over=2
    u,v=x*k,y*k; i,j=np.floor(u).astype(int),np.floor(v).astype(int); a,b=rng.normal(1,jit,(k,k)),rng.normal(1,jit,(k,k)); per=2*over
    top=((i+j*step)%per)<over; fu,fv=u%1-.5,v%1-.5
    warp=np.sqrt(np.clip(1-(fu*2.0)**2,0,1))*(.62+.38*np.cos(np.pi*fv)); weft=np.sqrt(np.clip(1-(fv*2.0)**2,0,1))*(.62+.38*np.cos(np.pi*fu))
    return np.where(top,warp*a[i%k,j%k],weft*b[i%k,j%k])
save('cordura',G(weave(16),1.2,mode='wrap')+.05*G(rng.normal(0,1,(n,n)),1.5,mode='wrap')); save('canvas',G(weave(24,1,2,.15),1,mode='wrap'))
k=8; zz=np.abs((x*k)%1-.5)*2; r=(y*16+zz*1.6)%1; save('webbing',G(np.sqrt(np.clip(1-(2*r-1)**2,0,1))*(.75+.25*np.sin(np.pi*((x*k*2)%1))),1.2,mode='wrap'))
c=np.zeros((n,n))+1.; k=8
for i in range(k):
    for j in range(k):
        cx,cy=(i+.5*(j%2))/k,(j+.25)/k; dx=(x-cx+.5)%1-.5; dy=(y-cy+.5)%1-.5; c=np.minimum(c,np.clip(np.hypot(dx,dy)*k*2.6-.35,0,1))
save('mesh',G(c,2,mode='wrap'))
# embroidered patch: 76 x 48 mm, original mark
W,H=1520,960; im=Image.new('L',(W,H),0); d=ImageDraw.Draw(im); m=60; d.rounded_rectangle((m,m,W-m,H-m),40,outline=255,width=26)
d.polygon([(300,640),(620,250),(760,430),(880,300),(1220,640)],fill=255); d.polygon([(620,250),(545,345),(610,390),(650,345),(700,400),(720,378)],fill=90); d.line((260,690,1260,690),fill=255,width=18)
f=ImageFont.truetype(next(p for p in ('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf','/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf') if os.path.exists(p)),105); d.text((W/2,775),'HIGH ROUTE',font=f,fill=255,anchor='mm'); im.save(S+'/tiles/patch.png')
