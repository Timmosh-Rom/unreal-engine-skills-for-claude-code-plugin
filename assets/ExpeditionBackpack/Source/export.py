"""Stage 4: composite textures, build LODs + collision + sockets, export FBX/GLB."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from scene import *; from bake import join_low
from PIL import Image; from scipy.ndimage import gaussian_filter, zoom
from scipy.spatial import ConvexHull
OUT=os.environ['OUT']; T=OUT+'/Textures'; N='ExpeditionBackpack'; PIV=np.array([0,.013,.400]); RATIO=(1,.5,.25,.15)
def textures():
    os.makedirs(T,exist_ok=True); L=lambda n:np.load(f'{S}/bake_{n}.npy').astype('f'); c=L('color'); sr=np.where(c<.0031308,c*12.92,1.055*np.maximum(c,1e-6)**(1/2.4)-.055)
    ao=gaussian_filter(L('ao')[...,0],.8); k=c.shape[0]//ao.shape[0]; ao=np.repeat(np.repeat(ao,k,0),k,1) if k>1 else ao; ao=gaussian_filter(ao,1.) if k>1 else ao
    orm=L('orm'); orm[...,0]=np.clip(orm[...,0]*(.12+.88*ao),0,1); sr*=(.86+.14*orm[...,:1]); n=L('normal'); v=n*2-1; ln=np.linalg.norm(v,axis=-1,keepdims=True); v=np.where(ln>.2,v/np.maximum(ln,1e-6),[0,0,1]); v[...,2]=np.maximum(v[...,2],.05); n=v*.5+.5
    q=lambda a:(a.clip(0,1)*255+.5).astype('u1'); r=lambda nm,a:Image.fromarray(q(a)).save(f'{T}/{nm}.png',optimize=False,compress_level=7)
    r(f'T_{N}_BC',sr); r(f'T_{N}_ORM',orm); d=n.copy(); d[...,1]=1-d[...,1]; r(f'T_{N}_N',d)   # N is DirectX (Unreal); GL copy goes in the GLB
    os.makedirs(S+'/gl',exist_ok=True); 
    for nm,a in(('BC',sr),('ORM',orm),('N',n)): Image.fromarray(q(a)).resize((2048,2048),Image.LANCZOS).save(f'{S}/gl/{nm}.jpg',quality=90,subsampling=0)
def material(d,ext,gl):
    m=bpy.data.materials.new('M_'+N); m.use_nodes=True; t=m.node_tree; b=next(n for n in t.nodes if n.type=='BSDF_PRINCIPLED'); 
    def I(n,cs): i=t.nodes.new('ShaderNodeTexImage'); i.image=bpy.data.images.load(f'{d}/{n}.{ext}'); i.image.colorspace_settings.name=cs; return i
    pre='' if gl else f'T_{N}_'; c,o,n=I(pre+'BC','sRGB'),I(pre+'ORM','Non-Color'),I(pre+'N','Non-Color'); s=t.nodes.new('ShaderNodeSeparateColor'); t.links.new(o.outputs[0],s.inputs[0]); t.links.new(c.outputs[0],b.inputs['Base Color']); t.links.new(s.outputs[1],b.inputs['Roughness']); t.links.new(s.outputs[2],b.inputs['Metallic'])
    nm=t.nodes.new('ShaderNodeNormalMap'); t.links.new(n.outputs[0],nm.inputs[1]); t.links.new(nm.outputs[0],b.inputs['Normal'])
    if gl:   # occlusion slot for the glTF exporter
        g=bpy.data.node_groups.new('glTF Material Output','ShaderNodeTree'); g.interface.new_socket('Occlusion',in_out='INPUT',socket_type='NodeSocketFloat'); k=t.nodes.new('ShaderNodeGroup'); k.node_tree=g; t.links.new(s.outputs[0],k.inputs[0])
    return m
def lods(mat):
    data=pickle.load(open(S+'/low.pkl','rb')); L0=join_low(data,None,False,f'SM_{N}_LOD0'); me=L0.data; co=np.zeros(len(me.vertices)*3,'f'); me.vertices.foreach_get('co',co); co=(co.reshape(-1,3)-PIV)*[-1,-1,1]; me.vertices.foreach_set('co',co.astype('f').ravel()); me.materials.append(mat); me.update(); res=[L0]
    for i,r in enumerate(RATIO[1:],1):
        o=L0.copy(); o.data=L0.data.copy(); o.name=o.data.name=f'SM_{N}_LOD{i}'; bpy.context.scene.collection.objects.link(o); bpy.context.view_layer.objects.active=o
        d=o.modifiers.new('d','DECIMATE'); d.ratio=r; d.use_collapse_triangulate=True; bpy.ops.object.modifier_apply(modifier='d'); res.append(o)
    return res
def hulls(co_parts):
    out=[]
    for i,names in enumerate(co_parts):
        V=np.concatenate([d['V'] for d in pickle.load(open(S+'/low.pkl','rb')) if d['name'] in names]); V=(V-PIV)*[-1,-1,1]; D=geo.nrm(np.array([(x,y,z) for x in(-1,0,1) for y in(-1,0,1) for z in(-1,0,1) if (x,y,z)!=(0,0,0)],float)); P=V[np.unique([np.argmax(V@d) for d in D])]
        h=ConvexHull(P); u={k:j for j,k in enumerate(h.vertices)}; F=[]
        for s,e in zip(h.simplices,h.equations): a,b,c=s; F.append([u[a],u[b],u[c]] if np.cross(P[b]-P[a],P[c]-P[a])@e[:3]>0 else [u[a],u[c],u[b]])
        me=bpy.data.meshes.new('u'); me.from_pydata(P[h.vertices].tolist(),[],F); o=bpy.data.objects.new(f'UCX_SM_{N}_{i:02d}',me); bpy.context.scene.collection.objects.link(o); out.append(o)
    return out
def fbx(path,objs):
    bpy.ops.object.select_all(action='DESELECT'); [o.select_set(True) for o in objs]
    bpy.ops.export_scene.fbx(filepath=path,use_selection=True,object_types={'MESH','EMPTY'},mesh_smooth_type='FACE',use_tspace=True,use_custom_props=True,add_leaf_bones=False,bake_anim=False,path_mode='STRIP',axis_forward='-Z',axis_up='Y',apply_unit_scale=True)
if __name__=='__main__':
    if 'tex' in sys.argv: textures()
    os.makedirs(OUT,exist_ok=True); reset(); bpy.context.scene.unit_settings.system='METRIC'; mat=material(S+'/gl','jpg',True); L=lods(mat); u=hulls([('body','pocket'),('lid',),('bedroll',),('pouch_R',),('pouch_L',)])
    print('tris',[len(o.data.polygons) for o in L],'dims m',[round(x,3) for x in L[0].dimensions],'hulls',[len(o.data.vertices) for o in u])
    bpy.ops.object.select_all(action='DESELECT'); L[0].select_set(True); bpy.ops.export_scene.gltf(filepath=f'{OUT}/{N}.glb',export_format='GLB',use_selection=True,export_tangents=True,export_yup=True)
    for o in L[1:]: o.select_set(False)
    n0=L[0].name; L[0].name=f'SM_{N}'; fbx(f'{OUT}/SM_{N}.fbx',[L[0]]+u); L[0].name=n0          # LOD0 + collision
    g=bpy.data.objects.new(f'SM_{N}',None); bpy.context.scene.collection.objects.link(g); g['fbx_type']='LodGroup'
    for o in L: o.parent=g
    fbx(f'{OUT}/SM_{N}_LODs.fbx',[g]+L)        # LOD group
    bpy.ops.wm.save_as_mainfile(filepath=S+'/final.blend')
