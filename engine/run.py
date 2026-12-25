"""python run.py out [--sheet] [--only id,id] [--region m_upper] : 골격 동작 클립을 만든다 (연부조직 동작은 soft.py)"""
import sys,os,json,argparse; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,HERE+'/../data']
from scene import *; from motions import M; from parse import load; import multiprocessing as mp
os.environ['OMP_NUM_THREADS']='1'
MODEL=os.environ.get('MODEL',HERE+'/../model')
def body():
    o=pickle.load(open(MODEL+'/za.pkl','rb')); o.update(pickle.load(open(MODEL+'/bp.pkl','rb'))); 
    import shapes; shapes.add(o)
    B=Body(o); B.mat=pickle.load(open(MODEL+'/mat.pkl','rb')); return B
def sub(o,n,sg):
    x=o[n]; f=x['f'][x['v'][x['f']][:,:,0].mean(1)*sg>0]; u,ix=np.unique(f,return_inverse=True); return x['v'][u],ix.reshape(-1,3).astype(np.int32)
def muscles(B,m,mir=False,code=None):
    mu=muscles_(B,m,mir); st=dict(x.split('~') for x in m['opt'].get('str','').split(',') if x)
    k=code if code in st else '*' if '*' in st else None
    if k:
        fl=lambda L:[x[:-2]+'.l' if mir and x.endswith('.r') else x for x in L]; mu.use_string(fl(m['o']),fl(m['i']),float(st[k]))
    mu.endpull=float(m['opt'].get('endpull',0)); mu.sink=float(dict(x.split('~') for x in m['opt'].get('sink','').split(',') if x).get(code,0)); return mu
def muscles_(B,m,mir=False):
    op=m['opt']; d='l' if mir else 'r'; fl=lambda L:[(x[:-2]+'.l' if x.endswith('.r') else x[:-2]+'.r' if x.endswith('.l') else x) if mir else x for x in L]
    names=[]
    for x in m['mesh']:
        n=x.replace('proc:','proc_'); 
        if n+'.'+d in B.o: names.append(n+'.'+d)
        elif op.get('split'):
            k=f'{n}|{d}'; v,f=sub(B.o,n,1 if mir else -1); B.o[k]=dict(v=v,f=f,s=4,p=None,c=[]); names.append(k)
        else: names.append(n)
    sk=op.get('skip','').split(',')
    return Mus(B,names,fl(m['o']),fl(m['i']),via=fl([x for x in op.get('via','').split(',') if x]),skip=sk,mat=B.mat,nopath='pathskip' in op)
def spec(B,m,a):
    mo=dict(M[a['code']]); v=a.get('view'); op=m['opt']
    if v in('shank','medshank'): mo['show']='shank'; mo['focus']=['tib.r']+mo['focus']; mo['view']=(-1,.4,0) if v=='medshank' else (1,.8,-.15)
    elif v: mo['view']=v
    if op.get('cutjaw') and a['code'].startswith('jaw'): mo['focus']=['mandible']
    if op.get('focus')=='elb': mo['focus']=[(B.J['elb.r'],.085)]; mo['nofit']=1
    pc=lambda k:(lambda d:d.get(a['code'],d.get('*','')))(dict(x.split('~') if '~' in x else ('*',x) for x in op.get(k,'').split('/') if x)); L=lambda k:[x for x in pc(k).split('+') if x]
    if L('foc'): mo['focus']=L('foc'); mo['zoom']=1
    if L('hid'): mo['hide']=list(mo.get('hide',()))+[g for h in L('hid') for g in ([f'rib{i}.{d}' for i in range(1,13) for d in 'rl']+['sternum'] if h=='ribs' else ['scap.r','scap.l','hum.r','hum.l','clav.r','clav.l'] if h=='arms' else [h])]
    if L('trk'): mo['track']=L('trk')
    mo['gho']=L('gho')
    return mo
FIB={'ant':'앞섬유','post':'뒤섬유','upper':'위섬유','lower':'아래섬유','long':'긴갈래'}
def partw(B,mu,fib):
    """수축하는 섬유의 비중 0..1. ant/post: 앞뒤, upper/lower: 위아래, long: 첫째 메시(긴갈래)"""
    if fib=='long': n=len(B.o[mu.names[0]]['v']); return (np.arange(len(mu.v))<n).astype(np.float32)
    y=mu.v[:,1] if fib in('ant','post') else -(mu.v[:,2]+.35*np.abs(mu.v[:,0])); q=np.quantile(y,[.30,.52] if fib in('ant','post') else [.42,.62]); w=np.clip((q[1]-y)/(q[1]-q[0]),0,1)
    return (w if fib in('ant','upper') else 1-w).astype(np.float32)
def clip(m,a,out,sheet=False):
    B=G['B']; mo=spec(B,m,a); mus=[muscles(B,m,code=a['code'])]
    fib=a.get('fib')
    if fib: mus[0].part=partw(B,mus[0],fib); mus[0].bell=mus[0].bell*mus[0].part  # 일부 섬유만 수축
    if mo.get('both') and not m['opt'].get('mid'): mus.append(muscles(B,m,True,code=a['code']))
    gh=['Mandible','Lower','Zygomatic'] if m['opt'].get('cutjaw') else mo.get('gho',[])
    hd=[f'rib{i}.{d}' for i in range(1,13) for d in 'rl']+['sternum'] if m['opt'].get('hidebones')=='ribs' else [g for g in R_ARM if g not in('clav.r','scap.r')] if m['opt'].get('hidebones')=='arm' else []
    aux=[Mus(B,['proc_cord.'+d],['thyroid'],['aryt.'+d],nopath=True) for d in 'rl'] if mo.get('cords') else []
    fr,rep=build(B,mus,mo,only=[0,11] if sheet else None,aux=aux,ghost=gh,hide=hd)
    t1=f"{m['ko']} ({m['old']})" if m['old']!=m['ko'] else m['ko']; cap=mo['ko']+(' · '+FIB[fib] if fib else ''); r=0
    fs=[frame(im,t1,m['la'],cap,e) for im,e in fr]; n=f"{m['id']}--{a['code'].replace('.','-')}"
    if sheet:
        w=Image.new('RGB',(W*2,H)); w.paste(fs[0],(0,0));w.paste(fs[1],(W,0)); w.resize((W,H//2),Image.LANCZOS).save(f'{out}/{n}.png')
    else: save(fs,f'{out}/{n}')
    return n,round(float(r)*100,1)
G={}
def job(x):
    try: return clip(*x)
    except Exception as e:
        import traceback; return x[0]['id']+'/'+x[1]['code'],'ERR '+repr(e)+traceback.format_exc()[-300:]
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('out'); p.add_argument('--sheet',action='store_true'); p.add_argument('--only'); p.add_argument('--region'); a=p.parse_args(); os.makedirs(a.out,exist_ok=True)
    L=load(); G['B']=body(); J=[(m,c,a.out,a.sheet) for m in L for c in m['acts'] if not c['code'].startswith('soft:') and (not a.only or m['id'] in a.only.split(',')) and (not a.region or m['region']==a.region)]
    with mp.Pool(4) as P: res=P.map(job,J,chunksize=1)
    rp=a.out+'/report.json'; old=json.load(open(rp)) if os.path.exists(rp) else {}; old.update(dict(res)); json.dump(old,open(rp,'w'),indent=0,ensure_ascii=False)
    for n,r in res:
        if isinstance(r,str) or r>-1: print(n,r)
    print(len(res),'clips')
