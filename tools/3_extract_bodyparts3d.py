import sys,os; os.chdir(sys.argv[2])  # za.pkl 이 있는 폴더
import numpy as np,struct,pickle
D=sys.argv[1].rstrip('/')+'/'  # BodyParts3D stl 폴더
def stl(i):
    b=open(D+i+'.stl','rb').read(); n=struct.unpack('<I',b[80:84])[0]
    a=np.frombuffer(b[84:84+50*n],np.dtype([('n','<f4',3),('v','<f4',(3,3)),('a','<u2')]))['v'].reshape(-1,3)
    v,inv=np.unique(a.round(4),axis=0,return_inverse=True); return v.astype(np.float32),inv.reshape(-1,3).astype(np.int32)
o=pickle.load(open('za.pkl','rb'))
P=[];Q=[]
inv={}
for l in open(D+'../parts_list_e.txt',encoding='utf8'):
    p=l.rstrip('\n').split('\t'); 
    if len(p)>1: inv[p[1].lower()]=p[0]
for a,b in [('right semispinalis thoracis','Semispinalis thoracis muscle.r'),('left semispinalis thoracis','Semispinalis thoracis muscle.l'),('right semispinalis cervicis','Semispinalis colli muscle.r'),('right coccygeus','Coccygeus muscle.r'),('left coccygeus','Coccygeus muscle.l'),('right iliococcygeus','Iliococcygeus muscle.r')]+[(f'{w} lumbar vertebra',f'Vertebra L{i}') for i,w in enumerate(['first','second','third','fourth','fifth'],1)]+[(f'{w} cervical vertebra',f'Vertebra C{i}') for i,w in [(3,'third'),(5,'fifth'),(7,'seventh')]]+[('atlas','Atlas (C1)'),('occipital bone','Occipital bone')]:
    try: v,_=stl(inv[a]); P.append((v.min(0)+v.max(0))/2); w=o[b]['v']; Q.append((w.min(0)+w.max(0))/2); print(a,P[-1].round(1),Q[-1].round(4),len(v))
    except Exception as e: print('x',a,e)
P=np.array(P);Q=np.array(Q)
A=np.linalg.lstsq(np.c_[P,np.ones(len(P))],Q,rcond=None)[0]; print(A.round(6)); print((np.c_[P,np.ones(len(P))]@A-Q).round(4))
def grid(v,f,h):
    k=np.round(v/h).astype(np.int64); _,inv=np.unique(k,axis=0,return_inverse=True); inv=inv.ravel(); n=inv.max()+1
    c=np.stack([np.bincount(inv,v[:,j],n) for j in range(3)],1)/np.bincount(inv,minlength=n)[:,None]; f=inv[f]; f=f[(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2])]; return c.astype(np.float32),f.astype(np.int32)
bp={}
def put(name,i,side=None):
    v,f=stl(i); v=(np.c_[v,np.ones(len(v))]@A).astype(np.float32)
    if side: k=(v[f].mean(1)[:,0]<0)==(side=='r'); f=f[k]; u,ix=np.unique(f,return_inverse=True); v=v[u]; f=ix.reshape(-1,3)
    v,f=grid(v,f,.0013); bp[name]=dict(s=4,v=v,f=f.astype(np.int32),p=None,c=['BodyParts3D']); print(name,len(v),len(f),v.mean(0).round(3))
put('Semispinalis capitis muscle.r','FMA22876');put('Semispinalis capitis muscle.l','FMA22877');put('Puborectalis muscle.r','FMA45856');put('Puborectalis muscle.l','FMA45857')
for s in 'rl':
    put('Anterior intertransversarii colli muscles.'+s,'FMA71442',s);put('Posterior intertransversarii colli muscles.'+s,'FMA71443',s);put('Lateral intertransversarii lumborum muscles.'+s,'FMA71444',s);put('Medial intertransversarii lumborum muscles.'+s,'FMA76775',s)
pickle.dump(bp,open('bp.pkl','wb'))
