import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from scene import *
def join_low(data,off=None,cage=False,name='low'):
    V=[];F=[];U=[];sharp=[];n=0
    for k,d in enumerate(data):
        v=d['V'].copy()
        if cage:
            N=np.zeros_like(v)
            for f in d['F']:
                a=np.cross(v[f[1]]-v[f[0]],v[f[2]]-v[f[0]])
                if len(f)>3: a=a+np.cross(v[f[2]]-v[f[0]],v[f[3]]-v[f[0]])
                for i in f: N[i]+=a
            v=v+geo.nrm(N)*d['cage']
        if off: v=v+off[d['name']]
        V.append(v); F+=[[i+n for i in f] for f in d['F']]; U.append(d['uv']); n+=len(v)
    me=bpy.data.meshes.new(name); me.from_pydata(np.concatenate(V).tolist(),[],F); uv=me.uv_layers.new(name='UVMap'); uv.data.foreach_set('uv',np.concatenate(U).ravel()); me.polygons.foreach_set('use_smooth',np.ones(len(F),bool))
    # hard edges on UV borders of the plastic and metal parts
    import collections; hf=set(); k=0
    for d in data:
        if d['hard']: hf.update(range(k,k+len(d['F'])))
        k+=len(d['F'])
    lu=np.concatenate(U); E=collections.defaultdict(list)
    for f in me.polygons:
        if f.index in hf:
            L=list(f.loop_indices)
            for i,l in enumerate(L):
                m=L[(i+1)%len(L)]; E[me.loops[l].edge_index].append({me.loops[l].vertex_index:tuple(lu[l].round(5)),me.loops[m].vertex_index:tuple(lu[m].round(5))})
    for e,x in E.items():
        if len(x)==2 and x[0]!=x[1]: me.edges[e].use_edge_sharp=True
    me.update(); o=bpy.data.objects.new(name,me); bpy.context.scene.collection.objects.link(o)
    bpy.context.view_layer.objects.active=o; o.select_set(True); t=o.modifiers.new('t','TRIANGULATE'); t.quad_method='FIXED'; bpy.ops.object.modifier_apply(modifier='t'); o.select_set(False); return o
if __name__=='__main__':
    what,res,spp=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); P,HW,_=pickle.load(open(S+'/geo.pkl','rb')); data=pickle.load(open(S+'/low.pkl','rb')); reset(); sc=bpy.context.scene; sc.render.engine='CYCLES'; sc.cycles.samples=spp; sc.cycles.use_denoising=False; sc.cycles.max_bounces=2
    im=bpy.data.images.new('b',res,res,float_buffer=True,alpha=True); im.colorspace_settings.name='Non-Color'; sc.render.bake.margin=int(res/200); sc.render.bake.margin_type='EXTEND'
    if what=='ao':
        low=join_low(data); w=bpy.data.worlds.new('w'); sc.world=w; w.light_settings.distance=.25; objs=[]
    else:
        uq=[d for d in data if not d['share']]; off={d['name']:np.array([(k%8)*1.,(k//8)*1.,0]) for k,d in enumerate(uq)}
        low=join_low(uq,off); cage=join_low(uq,off,True,'cage'); cage.hide_render=True; objs,ms=high(P,HW)
        for o in list(objs):
            n=o.name[2:]
            if n in off: o.location=off[n]
            else: objs.remove(o); bpy.data.objects.remove(o)
        if what!='normal':
            for m in ms:
                if 'c' in m: mats.mode(m,'EMC' if what=='color' else 'EMO')
    m=bpy.data.materials.new('L'); m.use_nodes=True; t=m.node_tree.nodes.new('ShaderNodeTexImage'); t.image=im; m.node_tree.nodes.active=t; low.data.materials.append(m)
    bpy.ops.object.select_all(action='DESELECT'); [o.select_set(True) for o in objs]; low.select_set(True); bpy.context.view_layer.objects.active=low
    kw=dict(use_selected_to_active=True,use_cage=True,cage_object='cage',cage_extrusion=0.,max_ray_distance=0.) if objs else {}
    if what=='normal': kw.update(normal_space='TANGENT')
    bpy.ops.object.bake(type={'normal':'NORMAL','ao':'AO'}.get(what,'EMIT'),margin=int(res/200),use_clear=True,**kw)
    a=np.zeros(res*res*4,'f'); im.pixels.foreach_get(a); np.save(f'{S}/bake_{what}.npy',a.reshape(res,res,4)[::-1,:,:3].astype('f2')); print('baked',what,res)
