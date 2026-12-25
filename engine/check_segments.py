"""마디마다 짧게 이어지는 근육(갈비사이근·뭇갈래근·돌림근)은 뼈 부착점 사이 직선거리로 길이 변화를 검사한다."""
from run import *
B=body(); V=B.V; bad=0
def out(n,L):
    global bad; r=np.array(L); ok=np.median(r)<0; bad+=not ok; print('OK ' if ok else 'BAD',n,f'{np.median(r)*100:+.2f}%  (짧아진 비율 {(r<0).mean()*100:.0f}%, {len(r)}개)')
def sp_(k): v=V(VN[k]); return v[np.argsort(-v[:,1])[:12]].mean(0)
def tv(k): v=V(VN[k]); return v[np.argsort(v[:,0])[:12]].mean(0)
S_=SPINE[::-1][:24][::1]; S_=['C1','C2','C3','C4','C5','C6','C7']+[f'T{i}' for i in range(1,13)]+[f'L{i}' for i in range(1,6)]
def ms(code,lo,ups):
    m=M[code]; A,Z_=B.pose(m.get('q0',{})),B.pose({**m.get('q0',{}),**m['q1']}); L=[]
    for k in lo:
        for u in ups:
            j=S_.index(k)-u
            if j<1: continue
            a,b=tv(k),sp_(S_[j]); L.append(np.linalg.norm(ap(Z_[k],a)-ap(Z_[S_[j]],b))/np.linalg.norm(ap(A[k],a)-ap(A[S_[j]],b))-1)
    return L
T_=[f'T{i}' for i in range(1,13)]
out('돌림근 반대쪽 돌림',ms('tr.rotcp',T_,(1,2))); out('등뭇갈래근 반대쪽 돌림',ms('tr.rotcp',T_,(2,3,4))); out('등뭇갈래근 폄',ms('tx.ext',T_,(2,3,4))); out('허리뭇갈래근 반대쪽 돌림',ms('tr.rotcp',['L3','L4','L5'],(2,3,4))); out('허리뭇갈래근 폄',ms('lx.ext',['L3','L4','L5'],(2,3,4))); out('목뭇갈래근 반대쪽 돌림',ms('nk.rotcp',['C4','C5','C6','C7'],(2,3))); out('목뭇갈래근 폄',ms('nk.ext',['C4','C5','C6','C7'],(2,3)))
def ribs(code,dy,sel):
    """dy: 위 갈비뼈 부착점이 아래 부착점보다 얼마나 뒤(+)에 있나 (m)"""
    m=M[code]; A,Z_=B.pose(m.get('q0',{})),B.pose({**m.get('q0',{}),**m['q1']}); L=[]
    for i in range(2,10):
        u,d=V(f'{ORD[i-1]} rib.r'),V(f'{ORD[i]} rib.r'); 
        for y in np.linspace(-.02,.06,9):
            a=u[np.argsort(abs(u[:,1]-(y+dy)))[:30]]; b=d[np.argsort(abs(d[:,1]-y))[:30]]; a=a[a[:,0]<np.quantile(a[:,0],.5)]; b=b[b[:,0]<np.quantile(b[:,0],.5)]; a=a[a[:,2].argmin()]; b=b[b[:,2].argmax()]
            L.append(np.linalg.norm(ap(Z_[f'rib{i}.r'],a)-ap(Z_[f'rib{i+1}.r'],b))/np.linalg.norm(ap(A[f'rib{i}.r'],a)-ap(A[f'rib{i+1}.r'],b))-1)
    return L
out('바깥갈비사이근 갈비뼈 올림',ribs('rib.up',.015,0)); out('속갈비사이근 갈비뼈 내림',ribs('rib.dn',-.015,0)); out('맨속갈비사이근 갈비뼈 내림',ribs('rib.dn',-.015,0))
sys.exit(bad>0)
