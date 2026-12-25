"""모든 동작에서 수축하는 섬유가 실제로 짧아지는지 검사한다.
근육 메시 위에서 닿는곳→이는곳 최단 경로(섬유 가닥 대용)를 여러 개 구하고, 시작 자세와 최대 수축 자세의 길이를 비교한다.
python check_length.py [out.json]"""
from soft import *; from scipy.sparse.csgraph import dijkstra; import scipy.sparse as sp, warnings; warnings.filterwarnings('ignore')
def graph(v,f,groups=None):
    e=np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]); kn=cKDTree(v).query(v,k=min(6,len(v)))[1]; e=np.concatenate([e]+[np.c_[kn[:,0],kn[:,j]] for j in range(1,kn.shape[1])])
    w=np.linalg.norm(v[e[:,0]]-v[e[:,1]],axis=1)+1e-7; A=sp.coo_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(v),)*2).tocsr(); m=sp.coo_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(v),)*2).tocsr(); A.data/=m.data; return A
def strands(v,f,src,dst,K=24,qt=0.):
    """dst 정점 K개에서 가장 가까운 src까지의 표면 최단 경로"""
    A=graph(v,f); dst=dst[np.linspace(0,len(dst)-1,min(K,len(dst))).astype(int)]
    D,P=dijkstra(A,directed=False,indices=dst,return_predecessors=True); out=[]
    for k in range(len(dst)):
        r=D[k][src]; ok=np.isfinite(r)
        if not ok.any(): continue
        s_=src[ok]; j=s_[np.argsort(r[ok])[int(qt*(len(s_)-1))]]
        p=[j]
        while p[-1]!=dst[k]: p.append(P[k][p[-1]])
        out.append(np.array(p))
    return out
def ln(v,p,n=12):
    q=v[p]; s=np.linspace(0,len(q)-1,min(n,len(q))).astype(int); return np.linalg.norm(np.diff(q[s],axis=0),axis=1).sum()
def change(S_,a,b,w=None):
    r=np.array([ln(b,p)/ln(a,p)-1 for p in S_ if ln(a,p)>1e-5]); 
    if w is not None: k=np.array([w[p].mean()>.6 for p in S_ if ln(a,p)>1e-5]); r=r[k] if k.any() else r
    return float(np.median(r)*100),float((r<0).mean()*100)
ST={}
def pull(B,mu,m,S_,mix,n=6):
    """모멘트팔 검사: 부착점을 뼈에 고정된 점으로 보고, 부착부에서 힘줄이 당기는 방향으로 두 부착점이 얼마나 가까워지는지 적분한다 (mm, 음수=짧아짐)"""
    E=np.linspace(0,1,n+1); near=lambda L,p:min((x for x in L if x in mu.g),key=lambda x:B.kd(x).query(p)[0]); tot=[]
    TT=[B.pose(mix(e)) for e in E]; VV=[mu.deform(T) for T in TT]
    for p in S_:
        a,b=near(m['o'],mu.v[p[0]]),near(m['i'],mu.v[p[-1]]); k=max(2,int(len(p)*.2)); s=0
        for j in range(n):
            q=(VV[j][p]+VV[j+1][p])/2; ta=q[k]-q[0]; ta/=np.linalg.norm(ta)+1e-9; tb=q[-1-k]-q[-1]; tb/=np.linalg.norm(tb)+1e-9
            da=ap(TT[j+1][a],mu.v[p[0]])-ap(TT[j][a],mu.v[p[0]]); db=ap(TT[j+1][b],mu.v[p[-1]])-ap(TT[j][b],mu.v[p[-1]]); s-=da@ta+db@tb
        tot.append(s*1000)
    return np.array(tot)
def pick(v,idx,s,keep=.35):
    for j in range(0,len(s),2):
        c=v[idx,'xyz'.index(s[j])]*(1 if s[j+1]=='+' else -1); idx=idx[c>=np.quantile(c,1-keep)]
    return idx
def fibres(B,m,mu,code='*'):
    sel=lambda k:(lambda d:d.get(code,d.get('*','')))(dict(x.split('~') for x in m['opt'].get(k,'').split(',') if x)); key=(m['id'],sel('fs'),sel('fd'))
    if key not in ST:
        g=mu.g; D=np.stack([B.kd(x).query(mu.v)[0] for x in g],1); do=np.min([D[:,g.index(x)] for x in m['o'] if x in g],0); di=np.min([D[:,g.index(x)] for x in m['i'] if x in g],0)
        po=np.where((do<=max(.004,np.quantile(do,.06)))&(do<di))[0]; pi=np.where((di<=max(.004,np.quantile(di,.06)))&(di<do))[0]
        if not len(po): po=np.argsort(do-di-mu.v[:,1]*(mu.endpull>0))[:max(8,len(do)//12)]
        if not len(pi): pi=np.argsort(di-do+mu.v[:,1]*(mu.endpull>0))[:max(8,len(do)//12)]
        rnd=np.random.RandomState(0)
        if len(po) and len(pi):  # 부착부 가운데 서로 가장 먼 쪽 절반(실제 이는곳·닿는곳 끝)만 쓴다
            A=graph(mu.v,mu.f); da=dijkstra(A,directed=False,indices=po,min_only=True); db=dijkstra(A,directed=False,indices=pi,min_only=True)
            from scipy.sparse.csgraph import connected_components as cc
            lab=cc(A,directed=False)[1]; far=lambda q,d:(lambda q:np.concatenate([(lambda r:r[d[r]>=np.median(d[r])])(q[lab[q]==k]) for k in np.unique(lab[q])]) if len(q) else q)(q[np.isfinite(d[q])])
            po,pi=(pick(mu.v,po,sel('fs')) if sel('fs') else far(po,db)),(pick(mu.v,pi,sel('fd')) if sel('fd') else far(pi,da))
        ST[key]=strands(mu.v,mu.f,po,rnd.permutation(pi),qt=.5) if len(po) and len(pi) else []
    return ST[key]
def skel(x):
    m,a=x; B=G['B']
    try:
        mo=spec(B,m,a); mu=muscles(B,m,code=a['code']); w=None
        if a.get('fib'):
            y=mu.v[:,1]; q=np.quantile(y,[.30,.52]); w=np.clip((q[1]-y)/(q[1]-q[0]),0,1); w=w if a['fib']=='ant' else 1-w
        q0,q1=mo.get('q0',{}),mo['q1']; P=lambda q:mu.deform(B.pose(q)); S_=fibres(B,m,mu,a['code'])
        mix=lambda e:{k:(q0.get(k,0)*(1-e)+q1.get(k,q0.get(k,0))*e if k!='_fix' else q1.get(k,q0.get(k))) for k in {**q0,**q1}}
        pu=pull(B,mu,m,S_,mix); kk=np.array([w[p].mean()>.6 for p in S_]) if w is not None else np.ones(len(S_),bool); pu=pu[kk] if kk.any() else pu
        return m['id'],a['code']+('/'+a['fib'] if a.get('fib') else ''),*change(S_,P(q0),mu.pullend(P({**q0,**q1}),1),w),float(np.median(pu)),float((pu<0).mean()*100)
    except Exception as e: return m['id'],a['code'],None,repr(e)
def softj(x):
    m,a=x; B=G['B']; o=B.o; c=dict(S[a['code'][5:]]); fl=c['f'] if c.get('one') else mirror(c['f']); R=[]
    try:
        q0,q1=c.get('q0',{}),c.get('q1',c.get('q0',{})); foll=c.get('follow')
        for nm in m['mesh']:
            n=nm.replace('proc:','proc_')
            for k in ([n] if n in o else [n+'.'+d for d in 'r' if n+'.'+d in o]):
                v,f=o[k]['v'].astype(float),o[k]['f']; C=v.mean(0); U,s,Vt=np.linalg.svd(v-C,full_matrices=False); v1=field(v,fl,1.)
                t=(v-C)@Vt[0]; src=np.where(t<=np.quantile(t,.05))[0]; dst=np.where(t>=np.quantile(t,.95))[0]; 
                if m['id']=='genioglossus': d=np.linalg.norm(v-np.array([0,-.079,.0]) *[0,1,0]-[0,0,1.503],axis=1); src=np.argsort(d)[:20]; dst=np.where(v[:,1]>np.quantile(v[:,1],.6))[0]  # 턱끝가시 → 혀뿌리 뒤섬유
                S_=strands(v,f,src,dst); r,p=change(S_,v,v1)
                # 고리·얇은 판은 둘레/넓이 변화로도 잰다
                ar=lambda z:np.linalg.norm(np.cross(z[f[:,1]]-z[f[:,0]],z[f[:,2]]-z[f[:,0]]),axis=1).sum(); R.append((r,p,(ar(v1)/ar(v)-1)*100,len(v)))
        w=np.array([x[3] for x in R],float); R=np.array(R); M=(R[:,:3]*w[:,None]).sum(0)/w.sum()
        return m['id'],a['code'],float(M[0]),float(M[1]),float(M[2])
    except Exception as e: return m['id'],a['code'],None,repr(e)
if __name__=='__main__':
    G['B']=body(); only=sys.argv[2].split(',') if len(sys.argv)>2 else None; J=[(m,a) for m in load() for a in m['acts'] if not only or m['id'] in only]
    with mp.Pool(4) as P: r=P.map(skel,[j for j in J if not j[1]['code'].startswith('soft:')],chunksize=8); s=P.map(softj,[j for j in J if j[1]['code'].startswith('soft:')],chunksize=4)
    json.dump(dict(skel=r,soft=s),open(sys.argv[1] if len(sys.argv)>1 else 'length.json','w'),ensure_ascii=False,indent=0)
    print('골격 동작',len(r),'짧아짐',sum(x[2] is not None and x[2]<-.5 for x in r)); [print(x[0],x[1],*(np.round(x[2:],1) if x[2] is not None else x[2:])) for x in r if x[2] is None or x[2]>=-.5 or x[4]>-.3]
    [print('연부: 가닥은 길어지고 넓이만 줄어듦',*x) for x in s if x[2] is not None and x[2]>.5]
    print('연부 동작',len(s),'짧아짐',sum(x[2] is not None and min(x[2],x[4])<-.5 for x in s)); [print(*x) for x in s if x[2] is None or min(x[2],x[4])>=-.5]
