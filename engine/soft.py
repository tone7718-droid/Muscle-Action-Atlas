"""관절을 움직이지 않는 근육(표정·눈꺼풀·혀·인두·골반바닥 등): 부드러운 변형장으로 작용을 보여 준다"""
import sys,os; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,HERE+'/../data']
from run import *; from softs import S
def field(p,F,e):
    """p(m) -> 이동한 p. F: ('g',중심,이동mm,시그마mm) ('s',중심,배율xyz,시그마) ('z',z0,z1,이동) ('p',고정점,시그마)"""
    q=np.asarray(p,float).copy(); P=np.asarray(p,float)*1000
    for f in F:
        if f[0]=='g': w=np.exp(-((P-f[1])**2).sum(1)/(2*f[3]**2)); q+=w[:,None]*np.array(f[2])*e/1000
        if f[0]=='s': w=np.exp(-((P-f[1])**2).sum(1)/(2*f[3]**2)); q+=w[:,None]*(P-f[1])*(np.array(f[2])-1)*e/1000
        if f[0]=='z': w=np.clip((P[:,2]-f[1])/(f[2]-f[1]),0,1); w=w*w*(3-2*w); q+=w[:,None]*np.array(f[3])*e/1000
    for f in F:
        if f[0]=='p': w=1-np.exp(-((P-f[1])**2).sum(1)/(2*f[2]**2)); q=p+(q-p)*w[:,None]
    return q.astype(np.float32)
def mirror(F): return F+[(f[0],[-f[1][0],*f[1][1:]],[-f[2][0],*f[2][1:]] if f[0]=='g' else f[2],f[3]) for f in F if f[0] in 'gs' and abs(f[1][0])>1e-6]
SKIN=(.96,.77,.66)
def sclip(m,a,out,sheet=False,N=12):
    B=G['B']; o=B.o; c=dict(S[a['code'][5:]]); side=c.get('side','rl'); fl=c['f'] if c.get('one') else mirror(c['f']); cut=c.get('cut')
    q0,q1=c.get('q0',{}),c.get('q1',c.get('q0',{}))
    def cutf(v,f): return f if not cut else f[v[f][:,:,0].mean(1)>-.0005]
    bones=[]; soft=[]
    for n in c.get('bones',[]): bones.append((n,1.))
    for n in c.get('ghost',[]): bones.append((n,.28))
    exp=lambda n:[k for k in ([n] if n in o else [n+'.r',n+'.l']) if k in o]
    grp={b:g for g,bs in B.bones.items() for b in bs}
    BL=[(k,al) for n,al in bones for k in exp(n)]; SL=[(k,col,al) for n,col,al in c.get('soft',[]) for k in exp(n)]
    if c.get('skin'):
        SL+=[(k,(.45,.33,.27) if 'airs of eyebrow' in k else (.86,.52,.48) if k.startswith(('Tubercle of upper','Labial')) else SKIN,1. if 'airs of eyebrow' in k or (c['joint']=='face' and k.endswith('.l') and c.get('half',1)) else c['skin']) for k,x in o.items() if x['s']==9 and x['v'][:,2].mean()>1.5 and 'airs of head' not in k and 'yelash' not in k and 'triangle' not in k]
    mus=[]
    for nm in m['mesh']:
        n=nm.replace('proc:','proc_')
        for k in ([n] if n in o else [n+'.'+d for d in side if n+'.'+d in o]): mus.append(k)
    MU=[Mus(B,[k],['skull'],['skull'],nopath=True,mat=B.mat,smooth=1) for k in mus]
    ez=[ease(i/(N-1)) for i in range(N)]; soften=set(c.get('sb',[]))
    look=c['view']; look=ALIAS.get(look) or VIEW.get(look) if isinstance(look,str) else look
    vh=H-TOP-BOT; cam=gfx.Cam(look,np.array(c['c'])/1000,c['h']/1000,W=W,H=vh); foll=c.get('follow'); fr=[]
    bell=[]
    for mu in MU:  # 근육 가운데가 가장 굵어지도록
        v=mu.v; C=v.mean(0); U=np.linalg.svd(v-C,full_matrices=False)[2][0]; t=(v-C)@U; t=(t-t.min())/(np.ptp(t)+1e-9); bell.append(np.clip(4*t*(1-t),0,1)*(1-mu.ten))
    for i in ([0,N-1] if sheet else range(N)):
        e=ez[i]; T=B.pose({k:q0.get(k,0)*(1-e)+q1.get(k,0)*e for k in {**q0,**q1}}); it=[]; k=1; FT=T.get(foll,np.eye(4)) if foll else np.eye(4)
        for n,al in BL:
            x=o[n]; f=cutf(x['v'],x['f']) if n not in c.get('nocut',()) else x['f']
            if not len(f): continue
            g=grp.get(n); v=field(x['v'],fl,e) if n in soften else x['v']; v=ap(T[g],v).astype(np.float32) if g else v
            it.append((v,f,MV if n in soften or (g and np.abs(T[g]-np.eye(4)).max()>1e-4 and q1!=q0) else IV,al,k)); k+=1
        if c.get('ribs'):
            for v,f,mv in carts(B,T,{f'rib{j}.{d}' for j in range(1,13) for d in 'rl'},set()): it.append((v,f,IV*np.float32(.93),c['ribs'],k)); k+=1
        for n,col,al in SL:
            x=o[n]; f=x['f'] if al<1 and not c.get('cutsoft') else cutf(x['v'],x['f'])
            if len(f): it.append((ap(FT,x['v'] if n.startswith(('Sclera','Cornea')) else field(x['v'],fl,e if n not in c.get('keep',()) else 0.)).astype(np.float32),f,col,al,9000 if al<1 or x['s']==9 and 'airs' not in n else k)); k+=1
        for mu,b in zip(MU,bell):
            v=field(mu.v,fl,e); v=v+gfx.vnormals(v,mu.f)*(b*min(mu.r,.004)*.28*e*c.get('bulge',1))[:,None]; it.append((ap(FT,v).astype(np.float32),mu.f,mu.color(e),1.,k)); k+=1
        im=Image.fromarray(gfx.render(cam,it))
        for p in c.get('arr',[]):
            # 화살표: 변형장이 그 점을 실제로 옮기는 방향 (보이도록 길이만 늘림)
            p=np.array([p])/1000; TE=lambda e_:B.pose({k_:q0.get(k_,0)*(1-e_)+q1.get(k_,0)*e_ for k_ in {**q0,**q1}}).get(foll or 'pelvis',np.eye(4))
            A=cam.proj(ap(TE(0),p))[0,:2]; Z1=cam.proj(ap(TE(1),field(p,fl,1.)))[0,:2]; d=Z1-A; L=np.linalg.norm(d)
            if L<1.5: continue
            arrow(im,[A,A+d/L*max(L,40)],e)
        fr.append((im,e))
    t1=f"{m['ko']} ({m['old']})" if m['old']!=m['ko'] else m['ko']; fs=[frame(im,t1,m['la'],c['ko'],e) for im,e in fr]; n=f"{m['id']}--{a['code'].replace(':','-')}"
    if sheet:
        w=Image.new('RGB',(W*2,H)); w.paste(fs[0],(0,0));w.paste(fs[1],(W,0)); w.resize((W,H//2),Image.LANCZOS).save(f'{out}/{n}.png')
    else: save(fs,f'{out}/{n}')
    return n,0
def sjob(x):
    try: return sclip(*x)
    except Exception as e:
        import traceback; return x[0]['id']+'/'+x[1]['code'],'ERR '+repr(e)+traceback.format_exc()[-300:]
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('out'); p.add_argument('--sheet',action='store_true'); p.add_argument('--only'); a=p.parse_args(); os.makedirs(a.out,exist_ok=True)
    G['B']=body(); J=[(m,c,a.out,a.sheet) for m in load() for c in m['acts'] if c['code'].startswith('soft:') and (not a.only or m['id'] in a.only.split(','))]
    with mp.Pool(4) as P: res=P.map(sjob,J,chunksize=1)
    for n,r in res:
        if isinstance(r,str): print(n,r)
    print(len(res),'soft clips')
