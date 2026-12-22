import bpy,os,sys,numpy as np; from PIL import Image; OUT=os.environ['OUT']; ok=True
def t(n,c,x=''): 
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',n,x)
for f in('SM_ExpeditionBackpack.fbx','SM_ExpeditionBackpack_LODs.fbx'):
    bpy.ops.wm.read_factory_settings(use_empty=True); bpy.ops.import_scene.fbx(filepath=f'{OUT}/{f}'); M=[o for o in bpy.data.objects if o.type=='MESH']; print(f,sorted((o.name,len(o.data.loop_triangles) or sum(len(p.vertices)-2 for p in o.data.polygons)) for o in M))
    for o in M:
        if o.name.startswith('UCX'): t(o.name+' <=32 verts',len(o.data.vertices)<=32,len(o.data.vertices)); continue
        me=o.data; W=np.array([o.matrix_world@v.co for v in me.vertices]); t(o.name+' size m',.4<np.ptp(W[:,0])<.6 and .5<np.ptp(W[:,2])<.75,np.ptp(W,0).round(3)); t('  wearer side faces -Y',W[:,1].min()<-.2 and W[:,1].min()>-.27,(W[:,1].min().round(3),W[:,1].max().round(3)))
        uv=np.array([d.uv for d in me.uv_layers[0].data]); t('  UV in 0-1',uv.min()>=-1e-4 and uv.max()<=1.0001); t('  one material',len(me.materials)==1,[m.name for m in me.materials]); 
        a=np.array([p.area for p in me.polygons]); t('  degenerate tris under 1%',(a<1e-10).mean()<.01,int((a<1e-10).sum()))
for k in('BC','ORM','N'):
    i=Image.open(f'{OUT}/Textures/T_ExpeditionBackpack_{k}.png'); a=np.asarray(i.resize((512,512))); t(f'{k} 4096 RGB',i.size==(4096,4096) and i.mode=='RGB',(os.path.getsize(i.filename)>>20,'MB',a.reshape(-1,3).mean(0).round()))
print('ALL PASS' if ok else 'PROBLEMS')
