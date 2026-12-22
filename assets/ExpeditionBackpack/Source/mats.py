import bpy,os; S=os.environ['S']
def lin(h): h=h.lstrip('#'); c=[int(h[i:i+2],16)/255 for i in(0,2,4)]; return tuple(x/12.92 if x<=.04045 else ((x+.055)/1.055)**2.4 for x in c)+(1,)
class G:
    def __init__(s,m): s.m=m; m.use_nodes=True; s.t=m.node_tree; s.t.nodes.clear()
    def n(s,ty,props={},**k):
        o=s.t.nodes.new(ty); [setattr(o,a,b) for a,b in props.items()]
        for a,b in k.items(): s.set(o.inputs[int(a[1:]) if a[0]=='i' and a[1:].isdigit() else a.replace('_',' ')],b)
        return o
    def set(s,i,b):
        if hasattr(b,'is_output') or isinstance(b,bpy.types.NodeSocket): s.t.links.new(b,i)
        else: i.default_value=b
    def math(s,op,a,b=0.,c=0.,clamp=False): return s.n('ShaderNodeMath',dict(operation=op,use_clamp=clamp),i0=a,i1=b,i2=c).outputs[0]
    def mix(s,f,a,b,mode='MIX'):
        o=s.n('ShaderNodeMix',dict(data_type='RGBA',blend_type=mode)); s.set(o.inputs[0],f); s.set(o.inputs[6],a); s.set(o.inputs[7],b); return o.outputs[2]
    def rng(s,v,a,b,c=0.,d=1.): return s.n('ShaderNodeMapRange',dict(interpolation_type='SMOOTHSTEP'),i0=v,i1=a,i2=b,i3=c,i4=d).outputs[0]
    def noise(s,vec,scale,det=4,rough=.55): return s.n('ShaderNodeTexNoise',Vector=vec,Scale=scale,Detail=det,Roughness=rough).outputs[0]
def img(nm,cs='Non-Color'): i=bpy.data.images.load(f'{S}/tiles/{nm}.png',check_existing=True); i.colorspace_settings.name=cs; return i
#       colour, rough, metal, tile, tile mm, bump mm, crumple mm, wear, dust
D=dict(cordura=('#575640',.86,0,'cordura',21,.38,.55,.35,.55),boot=('#2d2f29',.78,0,'cordura',26,.45,.4,.4,.8),webbing=('#8b7654',.82,0,'webbing',14,.42,.12,.35,.4),
 binding=('#33352c',.85,0,'webbing',9,.22,.15,.5,.3),mesh=('#262725',.93,0,'mesh',30,.9,.3,.1,.35),canvas=('#6e5c47',.93,0,'canvas',26,.35,.9,.25,.5),foam=('#7d6b55',.95,0,'canvas',20,.2,.5,.3,.3),
 polymer=('#121212',.44,0,None,1,0,.03,.30,.16),steel=('#77766f',.40,1,None,1,0,.03,.6,.25),anodized=('#b8431b',.36,1,None,1,0,.02,.9,.2),thread=('#a3926d',.8,0,None,1,0,0,.1,.25),
 ziptape=('#1e1f1c',.88,0,'cordura',12,.2,.1,.3,.35),teeth=('#4a463d',.42,.75,None,1,0,0,.6,.1),patch=('#33382d',.85,0,'canvas',12,.3,.1,.2,.2))
def make(nm):
    col,ro,me,tile,tmm,bmp,crm,wear,dust=D[nm]; m=bpy.data.materials.new('H_'+nm); g=G(m); base=lin(col)
    rest=g.n('ShaderNodeAttribute',dict(attribute_name='rest')).outputs['Vector']; fab=g.n('ShaderNodeUVMap',dict(uv_map='fab')).outputs[0]
    sep=g.n('ShaderNodeSeparateXYZ',Vector=rest).outputs; geo=g.n('ShaderNodeNewGeometry'); nz=g.n('ShaderNodeSeparateXYZ',Vector=geo.outputs['Normal']).outputs[2]
    big=g.noise(rest,.012,3); mid=g.noise(rest,.05,5); fine=g.noise(rest,.35,4); grain=g.noise(rest,1.4,3)
    c=g.mix(g.rng(big,.3,.7),tuple(x*.80 for x in base[:3])+(1,),tuple(min(1,x*1.18) for x in base[:3])+(1,)); c=g.mix(g.rng(fine,.35,.7,0,.35),c,tuple(x*.62 for x in base[:3])+(1,))
    h=None
    if tile:
        t=g.n('ShaderNodeTexImage',dict(image=img(tile)),Vector=g.n('ShaderNodeVectorMath',dict(operation='SCALE'),i0=fab,Scale=1/tmm).outputs[0]).outputs[0]
        c=g.mix(g.rng(t,.0,.75,.55,0.),c,(0.004,.004,.003,1)); h=g.math('MULTIPLY',t,bmp)
    if nm=='patch':
        mp=g.n('ShaderNodeMapping',dict(vector_type='POINT'),Vector=fab,Location=(PATCH[0],.5,0),Scale=(PATCH[1]/76,-PATCH[2]/50,1)).outputs[0]; p=g.n('ShaderNodeTexImage',dict(image=img('patch'),extension='CLIP'),Vector=mp).outputs[0]
        c=g.mix(p,c,lin('#b9a67c')); h=g.math('ADD',h,g.math('MULTIPLY',p,.7))
    # worn, sun-faded high points and dark grime in the recesses
    pt=geo.outputs['Pointiness']; cv=g.rng(pt,.505,.56) if me==0 and tile else g.rng(pt,.52,.62); cc=g.rng(pt,.495,.43)
    wr=g.math('MULTIPLY',g.math('MULTIPLY',cv,g.rng(mid,.38,.62)),wear)
    light={'polymer':'#3f3e3b','steel':'#b9b7ae','anodized':'#a9a59c','teeth':'#8d8878'}.get(nm); c=g.mix(wr,c,lin(light) if light else tuple(min(1,x*2.1+.025) for x in base[:3])+(1,))
    c=g.mix(g.math('MULTIPLY',cc,.65),c,tuple(x*.30 for x in base[:3])+(1,))
    low=g.rng(sep[2],235,20); up=g.rng(nz,.1,.95); d=g.math('ADD',g.math('MULTIPLY',low,.75),g.math('MULTIPLY',up,.40)); d=g.math('MULTIPLY',g.math('MULTIPLY',d,g.rng(g.math('ADD',mid,g.math('MULTIPLY',grain,.25)),.50,.85)),dust,clamp=True)
    c=g.mix(d,c,lin('#8a7b62'))
    sp=g.math('MULTIPLY',g.rng(g.noise(rest,.09,6,.7),.62,.70),g.math('MULTIPLY',low,.45)); c=g.mix(sp,c,lin('#4a3d2c')) if nm in('cordura','boot','canvas','webbing') else c
    r=g.math('ADD',ro,g.math('MULTIPLY',g.math('SUBTRACT',fine,.5),.28)); r=g.math('ADD',r,g.math('MULTIPLY',d,.35)); r=g.math('ADD',r,g.math('MULTIPLY',cc,.12),clamp=True)
    mt=g.math('MULTIPLY',me,g.math('SUBTRACT',1.,d)) if me else 0.
    cr=g.math('MULTIPLY',g.math('ADD',mid,g.math('MULTIPLY',fine,.35)),crm*2.2); h=cr if h is None else g.math('ADD',h,cr)
    b=g.n('ShaderNodeBump',Strength=1.,Distance=UNIT,Height=h).outputs[0] if (tile or crm) else None
    bs=g.n('ShaderNodeBsdfPrincipled',Base_Color=c,Roughness=r,Metallic=mt); bs.inputs['Sheen Weight'].default_value=0.12 if (tile and me==0) else 0; bs.inputs['Sheen Roughness'].default_value=.5
    if b: g.set(bs.inputs['Normal'],b)
    out=g.n('ShaderNodeOutputMaterial'); g.t.links.new(bs.outputs[0],out.inputs[0])
    ao=g.n('ShaderNodeAmbientOcclusion',dict(samples=12),Distance=UNIT*14).outputs['AO']; orm=g.n('ShaderNodeCombineColor',i0=ao,i1=r,i2=mt).outputs[0]
    m['c']=c.node.name; e=g.n('ShaderNodeEmission',dict(name='EMC'),Color=c); e2=g.n('ShaderNodeEmission',dict(name='EMO'),Color=orm); bs.name='BSDF'; out.name='OUT'; return m
UNIT=.001; PATCH=(0,1,1)
def mode(m,k): t=m.node_tree; t.links.new(t.nodes[k].outputs[0],t.nodes['OUT'].inputs[0])
