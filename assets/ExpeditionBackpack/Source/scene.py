import bpy,numpy as np,pickle,os,math,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import geo,mats
from mathutils import Matrix,Vector
S=os.environ['S']; NAMES={v:k for k,v in geo.M.items()}
def reset():
    bpy.ops.wm.read_factory_settings(use_empty=True)
def mesh_from(name,V,F,mat,fab=None,rest=None,ms=None):
    me=bpy.data.meshes.new(name); me.from_pydata((V*.001).tolist(),[],F.tolist() if isinstance(F,np.ndarray) else F)
    for x in ms: me.materials.append(x)
    me.polygons.foreach_set('material_index',np.asarray(mat,'i')); me.polygons.foreach_set('use_smooth',np.ones(len(me.polygons),bool))
    a=me.attributes.new('rest','FLOAT_VECTOR','POINT'); a.data.foreach_set('vector',np.asarray(V if rest is None else rest,'f').ravel())
    uv=me.uv_layers.new(name='fab')
    if fab is not None: uv.data.foreach_set('uv',np.asarray(fab,'f').ravel())
    me.update(); o=bpy.data.objects.new(name,me); bpy.context.scene.collection.objects.link(o); return o
def high(parts,hw,off=None):
    mats.UNIT=.001; ps=parts['patch'].P[0]['fab'] if 'patch' in parts else None
    if ps is not None: mats.PATCH=(1. if False else 0.,1.,1.)
    ms=[mats.make(NAMES[i]) for i in range(len(NAMES)) if NAMES[i]!='bottle' or True] if False else [mats.make(NAMES[i]) if NAMES[i] in mats.D else bpy.data.materials.new('x') for i in range(len(NAMES))]
    objs=[]
    for k,p in enumerate(parts.values()):
        Vs=[p.V];Fs=[p.faces()];Ms=[np.concatenate([q['mat'].ravel() for q in p.P])]; fb=[]
        for q in p.P:
            f=q['fab']; fb.append(np.stack([f[:-1,:-1],f[1:,:-1],f[1:,1:],f[:-1,1:]],2).reshape(-1,2))
        n=len(p.V)
        for e in p.ex:
            if e is None: continue
            Vs.append(e[0]);Fs.append(e[1]+n);Ms.append(np.full(len(e[1]),e[2]));fb.append(np.zeros((len(e[1])*4,2)));n+=len(e[0])
        V=np.concatenate(Vs); o=mesh_from('H_'+p.name,V,np.concatenate(Fs),np.concatenate(Ms),np.concatenate(fb),V,ms); objs.append(o)
    for stl,name,m,mat in hw:
        V,F=load_stl(stl); W=V@m[:3,:3].T+m[:3,3]; o=mesh_from('H_'+name,W,F,np.full(len(F),geo.M[mat]),None,W,ms); o.data.set_sharp_from_angle(angle=math.radians(38)); objs.append(o)
    return objs,ms
_c={}
def load_stl(n):
    if n in _c: return _c[n]
    d=np.fromfile(f'{S}/hw/{n}.stl',dtype=np.dtype([('n','<3f4'),('v','<9f4'),('a','<u2')]),offset=84); V=d['v'].reshape(-1,3).astype(float)
    U,i=np.unique(V.round(4),axis=0,return_inverse=True); F=i.reshape(-1,3); F=F[(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2])]; _c[n]=(U,F); return _c[n]
def studio(res=(900,1100),spp=48,env=.5):
    sc=bpy.context.scene; sc.render.engine='CYCLES'; sc.cycles.device='CPU'; sc.cycles.samples=spp; sc.cycles.use_denoising=True; sc.cycles.max_bounces=5; sc.render.resolution_x,sc.render.resolution_y=res; sc.render.film_transparent=False
    sc.view_settings.view_transform='AgX'; sc.view_settings.look='AgX - Medium High Contrast'
    w=bpy.data.worlds.new('w'); sc.world=w; w.use_nodes=True; t=w.node_tree; bg=t.nodes.get('Background') or t.nodes.new('ShaderNodeBackground'); out=t.nodes.get('World Output') or t.nodes.new('ShaderNodeOutputWorld'); t.links.new(bg.outputs[0],out.inputs[0])
    e=t.nodes.new('ShaderNodeTexEnvironment'); e.image=bpy.data.images.load(os.path.join(bpy.utils.resource_path('LOCAL'),'datafiles/studiolights/world/studio.exr')); lp=t.nodes.new('ShaderNodeLightPath'); mx=t.nodes.new('ShaderNodeMix'); mx.data_type='RGBA'; t.links.new(lp.outputs['Is Camera Ray'],mx.inputs[0]); t.links.new(e.outputs[0],mx.inputs[6]); mx.inputs[7].default_value=(.10,.105,.11,1); t.links.new(mx.outputs[2],bg.inputs[0]); bg.inputs[1].default_value=env
    def area(loc,size,pw,col,tgt=(0,-.1,.32)):
        l=bpy.data.lights.new('a','AREA'); l.size=size; l.energy=pw; l.color=col; o=bpy.data.objects.new('a',l); sc.collection.objects.link(o); o.location=loc; o.rotation_euler=(Vector(tgt)-Vector(loc)).to_track_quat('-Z','Y').to_euler()
    area((-1.3,-1.6,1.5),.7,52,(1,.95,.88)); area((1.7,-.9,.8),1.2,20,(.85,.92,1)); area((.5,1.6,1.4),.8,40,(1,.97,.92)); area((-1.4,1.3,.7),.8,18,(.85,.92,1))
def cam(az,el,dist=1.9,tgt=(0,-.09,.315),lens=70):
    sc=bpy.context.scene; c=bpy.data.cameras.new('c'); c.lens=lens; o=bpy.data.objects.new('c',c); sc.collection.objects.link(o); a,e=math.radians(az),math.radians(el); d=Vector((math.sin(a)*math.cos(e),-math.cos(a)*math.cos(e),math.sin(e))); o.location=Vector(tgt)+d*dist; o.rotation_euler=(-d).to_track_quat('-Z','Y').to_euler(); sc.camera=o; return o
def shoot(path): bpy.context.scene.render.filepath=path; bpy.ops.render.render(write_still=True)
