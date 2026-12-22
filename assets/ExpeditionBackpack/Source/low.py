"""Stage 2: low-poly mesh with packed UVs. Writes low.pkl (LOD0 arrays, per-part)."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from scene import *
DROP={'body':['+z'],'pocket':['+y'],'pouch_R':['-x'],'pouch_L':['+x'],'pad_R':['-y'],'pad_L':['-y'],'lumbar':['-y']}
SCALE={('lid','-z'):.5,('body','-z'):.55,('body','+y'):.7}; HWT=dict(buckle=420,slider=190,dring=130,carabiner=460,zip_pull=230)
def main():
    P,HW,_=pickle.load(open(S+'/geo.pkl','rb')); reset(); sc=bpy.context.scene; out=[]
    def obj(name,V,F,uvs,cage,share=None,hard=False):
        me=bpy.data.meshes.new(name); me.from_pydata((V*.001).tolist(),[],F); uv=me.uv_layers.new(name='UVMap'); uv.data.foreach_set('uv',np.asarray(uvs,'f').ravel()); me.polygons.foreach_set('use_smooth',np.ones(len(F),bool))
        o=bpy.data.objects.new(name,me); sc.collection.objects.link(o); o['cage']=cage; o['share']=share or ''; o['hard']=hard; out.append(o); return o
    for p in P.values():
        isbox=len(p.P)>1; Vs=p.V if not isbox else .25*p.smooth(3)+.75*p.smooth(14); mp={}; V=[]; F=[]; U=[]
        cg=13. if isbox else (3.2 if 'strap_' not in p.name and 'flap_' not in p.name else 6.)
        for q in p.P:
            if q['name'] in DROP.get(p.name,[]): continue
            I=q['idx'][np.ix_(q['lu'],q['lv'])]; f=q['fab'][np.ix_(q['lu'],q['lv'])]*SCALE.get((p.name,q['name']),1.)
            a=f[1:,1:]-f[:-1,:-1]; b=f[:-1,1:]-f[1:,:-1]; sg=np.sign((a[...,0]*b[...,1]-a[...,1]*b[...,0]).sum()); f=f.copy(); f[...,0]*=sg
            J=np.vectorize(lambda k:mp.setdefault(k,len(mp)))(I); 
            for i in range(I.shape[0]-1):
                for j in range(I.shape[1]-1):
                    c=[(i,j),(i+1,j),(i+1,j+1),(i,j+1)]; v=[int(J[x]) for x in c]; t=[tuple(f[x]) for x in c]
                    keep=[k for k in range(4) if v[k]!=v[k-1]]
                    if len(set(v))<3: continue
                    F.append([v[k] for k in keep]); U+= [t[k] for k in keep]
        V=np.zeros((len(mp),3)); 
        for k,i in mp.items(): V[i]=Vs[k]
        obj(p.name,V,F,U,cg)
    first={}
    for stl,name,m,mat in HW:
        V,F=load_stl(stl)
        if stl not in first:
            o=obj(name,V,F.tolist(),np.zeros((len(F)*3,2)),1.3,None,True); bpy.context.view_layer.objects.active=o; o.select_set(True)
            d=o.modifiers.new('w','WELD'); d.merge_threshold=1e-5; bpy.ops.object.modifier_apply(modifier='w'); d=o.modifiers.new('d','DECIMATE'); d.ratio=HWT[stl]/len(o.data.polygons); bpy.ops.object.modifier_apply(modifier='d')
            bpy.ops.object.mode_set(mode='EDIT'); bpy.ops.mesh.select_all(action='SELECT'); bpy.ops.mesh.normals_make_consistent(); bpy.ops.uv.smart_project(angle_limit=math.radians(62),island_margin=.01,scale_to_bounds=False); bpy.ops.uv.average_islands_scale(); bpy.ops.object.mode_set(mode='OBJECT'); o.select_set(False)
            me=o.data; n=len(me.loops); uv=np.zeros(n*2,'f'); me.uv_layers[0].data.foreach_get('uv',uv); co=np.zeros(len(me.vertices)*3,'f'); me.vertices.foreach_get('co',co); co=co.reshape(-1,3)*1000; uv=uv.reshape(-1,2); A=Au=0
            for f in me.polygons:
                a,b,c=[co[i] for i in f.vertices[:3]]; A+=np.linalg.norm(np.cross(b-a,c-a)); l=f.loop_start; e,g=uv[l+1]-uv[l],uv[l+2]-uv[l]; Au+=abs(e[0]*g[1]-e[1]*g[0])
            uv*=math.sqrt(A/Au)*1.25; me.uv_layers[0].data.foreach_set('uv',uv.ravel()); first[stl]=(name,co,[list(f.vertices) for f in me.polygons],uv)
            W=co@m[:3,:3].T+m[:3,3]; me.vertices.foreach_set('co',(W*.001).astype('f').ravel()); me.update()
        else:
            fn,co,F0,uv=first[stl]; obj(name,co@m[:3,:3].T+m[:3,3],F0,uv,1.3,fn,True)
    # pack unique charts only
    uq=[o for o in out if not o['share']]
    bpy.ops.object.select_all(action='DESELECT'); 
    for o in uq: o.select_set(True)
    bpy.context.view_layer.objects.active=uq[0]; bpy.ops.object.mode_set(mode='EDIT'); bpy.ops.mesh.select_all(action='SELECT'); bpy.ops.uv.select_all(action='SELECT')
    bpy.ops.uv.pack_islands(udim_source='CLOSEST_UDIM',rotate=True,rotate_method='CARDINAL',scale=True,margin_method='FRACTION',margin=.0022,shape_method='CONCAVE'); bpy.ops.object.mode_set(mode='OBJECT')
    data=[]
    for o in out:
        me=o.data; uv=np.zeros(len(me.loops)*2,'f'); me.uv_layers[0].data.foreach_get('uv',uv); co=np.zeros(len(me.vertices)*3,'f'); me.vertices.foreach_get('co',co)
        data.append(dict(name=o.name,V=co.reshape(-1,3).copy(),F=[list(f.vertices) for f in me.polygons],uv=uv.reshape(-1,2).copy(),cage=o['cage']*.001,share=o['share'],hard=bool(o['hard'])))
    by={d['name']:d for d in data}
    for d in data:
        if d['share']: d['uv']=by[d['share']]['uv'].copy()
    pickle.dump(data,open(S+'/low.pkl','wb'))
    tr=sum(sum(len(f)-2 for f in d['F']) for d in data); 
    def uarea(d):
        l=0;a=0
        for f in d['F']:
            u=d['uv'][l:l+len(f)]; l+=len(f); a+=abs(sum(u[i-1][0]*u[i][1]-u[i][0]*u[i-1][1] for i in range(len(f))))/2
        return a
    def sarea(d): return sum(sum(np.linalg.norm(np.cross(d['V'][f[i]]-d['V'][f[0]],d['V'][f[i+1]]-d['V'][f[0]]))/2 for i in range(1,len(f)-1)) for f in d['F'])
    print('LOD0 tris',tr,'verts',sum(len(d['V']) for d in data)); print('UV fill %.1f%%'%(100*sum(uarea(d) for d in data if not d['share'])))
    b=by['body']; print('body texel density px/cm @4K: %.1f'%(4096*math.sqrt(uarea(b)/sarea(b))/100)); print('uv range',min(d['uv'].min() for d in data),max(d['uv'].max() for d in data))
    im=__import__('PIL.Image',fromlist=['x']); from PIL import ImageDraw; I=im.new('RGB',(1024,1024),(20,20,22)); dr=ImageDraw.Draw(I)
    for d in data:
        l=0
        for f in d['F']:
            u=d['uv'][l:l+len(f)]; l+=len(f); dr.polygon([(x*1024,(1-y)*1024) for x,y in u],fill=(60,75,70),outline=(150,190,170))
    I.save(S+'/uv.png')
main()
