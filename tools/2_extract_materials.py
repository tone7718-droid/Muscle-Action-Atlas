import bpy,sys,pickle,numpy as np
bpy.ops.wm.open_mainfile(filepath=sys.argv[1],use_scripts=False,load_ui=False)
import collections
dg=bpy.context.evaluated_depsgraph_get(); out={}; cnt=collections.Counter()
for o in bpy.data.objects:
    if o.type!='MESH' or not any(c.name.startswith('4: ') or c.name.startswith('7: ') for c in o.users_collection): continue
    names=[m.material.name if m.material else '' for m in o.material_slots]
    if len(names)==0: continue
    me=o.evaluated_get(dg).to_mesh(); me.calc_loop_triangles()
    a=np.empty(len(me.loop_triangles),np.int32); me.loop_triangles.foreach_get('material_index',a)
    out[o.name]=(names,a); 
    if o.name.endswith('.r'): cnt[tuple(names)]+=1
pickle.dump(out,open(''+sys.argv[2]+'/mat.pkl','wb')); print('MATS',cnt.most_common(30))
