import bpy,sys,json,pickle,numpy as np,re
bpy.ops.wm.open_mainfile(filepath=sys.argv[1],use_scripts=False,load_ui=False)
dg=bpy.context.evaluated_depsgraph_get()
out={}
def sysname(o):
    for c in o.users_collection:
        m=re.match(r'(\d): ',c.name)
        if m: return int(m.group(1))
for o in bpy.data.objects:
    if o.type not in('MESH','CURVE'): continue
    s=sysname(o)
    if s is None or re.search(r'\.[ijgst]$',o.name): continue
    try:
        # insertions: use base mesh; others evaluated
        if o.type=='MESH' and s==2: me=o.data; M=o.matrix_world
        else:
            e=o.evaluated_get(dg); me=e.to_mesh(); M=o.matrix_world
        n=len(me.vertices)
        if n<3: continue
        v=np.empty(n*3,np.float32); me.vertices.foreach_get('co',v); v=v.reshape(-1,3)
        A=np.array(M); v=(v@A[:3,:3].T+A[:3,3]).astype(np.float32)
        me.calc_loop_triangles()
        f=np.empty(len(me.loop_triangles)*3,np.int32); me.loop_triangles.foreach_get('vertices',f); f=f.reshape(-1,3)
        if np.linalg.det(A[:3,:3])<0: f=f[:,::-1]
        out[o.name]=dict(s=s,v=v,f=f,p=o.parent.name if o.parent else None,c=[c.name for c in o.users_collection])
    except Exception as ex: print('ERR',o.name,ex)
pickle.dump(out,open(''+sys.argv[2]+'/za.pkl','wb'))
print(len(out))
for n in ['Humerus.r','Humerus.l','Radius.r','Femur.r','Sternum','Calcaneus.r']:
    if n in out: print(n,len(out[n]['v']),out[n]['v'].min(0),out[n]['v'].max(0))
