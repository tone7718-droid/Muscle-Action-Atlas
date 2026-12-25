"""근육 + 동작 -> 프레임"""
import numpy as np, pickle, scipy.sparse as sp, sys
from kin import *; import gfx
from PIL import Image, ImageDraw, ImageFont
import os
HERE=os.path.dirname(os.path.abspath(__file__))
IV=np.array([.93,.89,.79],np.float32); MV=np.array([.66,.80,.95],np.float32); TEN=np.array([.93,.88,.82],np.float32)
RELAX=np.array([.82,.52,.46],np.float32); FIRE=np.array([.80,.13,.10],np.float32)
_ft={}
def font(sz,w='Bold'):
    return _ft.setdefault((sz,w),ImageFont.truetype(f'{HERE}/Pretendard-{w}.ttf',sz))
class Mus:
    """피부처럼 뼈를 따라가는 근육 메시. o/i: 이는곳/닿는곳 뼈 그룹, via: 추가 그룹, skip: 제외 그룹"""
    def __init__(s,B,names,o,i,via=(),skip=(),mat=None,mesh=None,sharp=4,smooth=14,bulge=1.,nopath=False):
        s.B=B; s.names=names; s.bulge=bulge; V=[];F=[];tn=[];n=0
        for nm in names:
            if mesh and nm in mesh: v,f=mesh[nm]; t=np.zeros(len(f),bool)
            else:
                x=B.o[nm]; v,f=x['v'],x['f']; t=np.zeros(len(f),bool)
                if mat and nm in mat: ns,a=mat[nm]; t=np.array([k<len(ns) and ns[k] in('Tendon','Fascia','Ligament') for k in a]); t=t if len(t)==len(f) else np.zeros(len(f),bool)
            V.append(v);F.append(f+n);tn.append(t);n+=len(v)
        v=s.v=np.concatenate(V).astype(np.float32); f=s.f=np.concatenate(F).astype(np.int32); tn=np.concatenate(tn)
        c=np.zeros(len(v));k=np.zeros(len(v)); 
        for j in range(3): np.add.at(c,f[:,j],tn);np.add.at(k,f[:,j],1)
        s.ten=(c/np.maximum(k,1)).astype(np.float32); s.nr=gfx.vnormals(v,f)
        gs=[]
        for a in o:
            for b in i: gs+=B.path(a,b)
        s.g=g=[x for x in dict.fromkeys(list(o)+list(i)+([] if nopath else gs)+list(via)) if x not in skip and x in B.bones]
        D=np.stack([B.kd(x).query(v)[0] for x in g],1); W=1/(np.maximum(D,.0025)**sharp); W/=W.sum(1,keepdims=True)
        e=np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]); kn=cKDTree(v).query(v,k=5)[1]; e=np.concatenate([e]+[np.c_[kn[:,0],kn[:,j]] for j in range(1,5)])
        A=sp.coo_matrix((np.ones(len(e)*2),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(v),)*2).tocsr(); A.data[:]=1; A=sp.diags(1/np.maximum(A.sum(1).A1 if hasattr(A.sum(1),'A1') else np.asarray(A.sum(1)).ravel(),1))@A
        pin=np.clip(1-D.min(1)/.006,0,1)[:,None]*.7; W0=W.copy()
        for _ in range(smooth): W=(A@W)*(1-pin)+W0*pin
        s.W=W/W.sum(1,keepdims=True); s.A=A
        do=np.min([D[:,g.index(x)] for x in o if x in g] or [np.zeros(len(v))],0); di=np.min([D[:,g.index(x)] for x in i if x in g] or [np.zeros(len(v))],0)
        # 섬유 방향 매개변수: 이는곳 부착점군 -> 닿는곳 부착점군
        po=v[do<=max(.004,np.quantile(do,.04))]; pi=v[(di<=max(.004,np.quantile(di,.04)))]
        a=cKDTree(po).query(v)[0]; b=cKDTree(pi).query(v)[0]; s.t=(a/(a+b+1e-9))
        a_,b_,c_=v[f[:,0]],v[f[:,1]],v[f[:,2]]; vol=abs(np.einsum('ij,ij->i',a_,np.cross(b_,c_)).sum()/6)
        s.L0=s.length(v); s.r=min(.02,np.sqrt(vol/(np.pi*max(s.L0,.005)))); 
        bell=4*s.t*(1-s.t)*(1-s.ten)
        for _ in range(8): bell=A@bell
        s.bell=bell
    def length(s,v):
        q=np.quantile(s.t,np.linspace(0,1,9)); q[-1]+=1e-6; c=[v[(s.t>=q[k])&(s.t<q[k+1])].mean(0) for k in range(8) if ((s.t>=q[k])&(s.t<q[k+1])).any()]
        return np.linalg.norm(np.diff(c,axis=0),axis=1).sum()
    string=None
    def use_string(s,o,i,u0=0.):
        """끈 모형: 각 정점을 이는곳·닿는곳 부착점에 이어진 섬유로 보고, 두 부착점의 이동을 섬유 위치 비율로 나눠 준다.
        뼈에 붙어 도는 대신 섬유가 곧게 당겨진다. u0: 섬유의 이 비율부터 닿는곳 이동을 따른다."""
        from scipy.sparse.csgraph import dijkstra
        v,f=s.v,s.f; o=[x for x in o if x in s.B.bones]; i=[x for x in i if x in s.B.bones]
        def near(L): D=np.stack([s.B.kd(x).query(v)[0] for x in L],1); return D.min(1),D.argmin(1)
        do,go=near(o); di,gi=near(i)
        e=np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]); kn=cKDTree(v).query(v,k=6)[1]; e=np.concatenate([e]+[np.c_[kn[:,0],kn[:,j]] for j in range(1,6)]); e=np.unique(np.sort(e,1),axis=0); e=e[e[:,0]!=e[:,1]]
        w=np.linalg.norm(v[e[:,0]]-v[e[:,1]],axis=1)+1e-6; A=sp.coo_matrix((w,(e[:,0],e[:,1])),shape=(len(v),)*2).tocsr()
        po=np.where((do<=max(.004,np.quantile(do,.06)))&(do<di))[0]; pi=np.where((di<=max(.004,np.quantile(di,.06)))&(di<do))[0]
        if not len(po): po=np.argsort(do-di)[:max(8,len(do)//12)]
        if not len(pi): pi=np.argsort(di-do)[:max(8,len(do)//12)]
        dj=lambda q:dijkstra(A,directed=False,indices=q,min_only=True,return_predecessors=True)
        a=dj(po)[0]; b=dj(pi)[0]; far=lambda q,g,d:np.concatenate([(lambda r:r[d[r]>=np.median(d[r])])(q[g[q]==k]) for k in np.unique(g[q])]); po,pi=far(po,go,b),far(pi,gi,a)  # 뼈마다 가장 먼 쪽 절반이 실제 부착부
        a,_,sa=dj(po); b,_,sb=dj(pi); big=~np.isfinite(a)|~np.isfinite(b); a[big]=cKDTree(v[po]).query(v[big])[0]; b[big]=cKDTree(v[pi]).query(v[big])[0]
        sa[big]=po[cKDTree(v[po]).query(v[big])[1]]; sb[big]=pi[cKDTree(v[pi]).query(v[big])[1]]
        u=a/(a+b+1e-9); u=np.clip((u-u0)/(1-u0),0,1); u=np.where(u0>0,u*u*(3-2*u)*.5+u*.5,u)
        for _ in range(6): u=s.A@u
        s.string=(o,i,go,gi,sa,sb,u,np.clip(1-do/.004,0,1)*(u<.3),np.clip(1-di/.004,0,1)*(u>.7))
    def deform(s,T):
        if s.string is None: return dqs(s.v,s.W,[T[x] for x in s.g])
        o,i,go,gi,sa,sb,u,ro,ri=s.string; v=s.v; Do=np.stack([ap(T[g],v)-v for g in o]); Di=np.stack([ap(T[g],v)-v for g in i]); n=np.arange(len(v))
        eo=Do[go,n]; ei=Di[gi,n]; d1=eo[sa]*(1-ro[:,None])+eo*ro[:,None]; d2=ei[sb]*(1-ri[:,None])+ei*ri[:,None]
        for _ in range(8): d1=s.A@d1; d2=s.A@d2
        return v+d1*(1-u[:,None])+d2*u[:,None]
    endpull=0.; sink=0.
    def pullend(s,v,act):
        """닿는곳이 뼈가 아니라 힘줄인 근육(발바닥네모근): 앞쪽 끝을 뒤로 당긴다 (mm)"""
        if not s.endpull: return v
        y=s.v[:,1]; w=(y.max()-y)/np.ptp(y); return v+(w*s.endpull*act/1000)[:,None]*np.array([0,1.,0])
    def at(s,T,act):
        v=s.pullend(s.deform(T),act)
        if s.sink:  # 뼈 뒤로 비치지 않도록 닿는곳 쪽을 가슴우리 안쪽으로 조금 넣는다 (mm)
            w=np.clip((s.t-.45)/.35,0,1); w=w*w*(3-2*w); d=s.B.thorax()[0]-v; d[:,2]=0; d/=np.linalg.norm(d,axis=1,keepdims=True); v=v+d*(w*s.sink*act/1000)[:,None]
        n=gfx.vnormals(v,s.f); return (v+n*(s.bell*s.r*.30*s.bulge*act)[:,None]).astype(np.float32)
    part=None
    def color(s,act):
        c=RELAX*(1-act)+FIRE*act
        if s.part is not None: c=RELAX*(1-act*s.part[:,None])+FIRE*act*s.part[:,None]
        return (c*(1-s.ten[:,None]*.85)+TEN*s.ten[:,None]*.85).astype(np.float32)
def ease(x): return (1-np.cos(np.pi*x))/2
VIEW=dict(ant=(0,1,0),post=(0,-1,0),lat=(1,0,0),med=(-1,0,0),antlat=(.7,1,-.1),postlat=(.8,-1,-.1),antmed=(-.6,1,-.1),postmed=(-.7,-1,-.1),sup=(0,.25,-1),inf=(0,.25,1),supant=(0,1,-.7),suppost=(0,-1,-.8),latant=(1,.45,-.1),latpost=(1,-.45,-.1))
W,H,TOP,BOT=540,600,66,58
SPEC={'Sclera.r':(.97,.96,.94),'Iris.r':(.25,.42,.55),'Cornea.r':(.45,.6,.72)}
def draw(B,cam,bones,T,muscles,act,moving,extra=(),cart=None,only=None,ghost=(),clip=None):
    it=[]; k=1
    for g in bones:
        for b in B.bones[g]:
            if only and b not in only: continue
            x=B.o[b]; v=ap(T[g],x['v']).astype(np.float32); f=x['f']
            if clip: f=f[x['v'][f][:,:,clip[0]].mean(1)*clip[1]>clip[2]*clip[1]]
            if not len(f): continue
            it.append((v,f,SPEC.get(b,MV if g in moving else IV),.3 if any(b.startswith(q) for q in ghost) else 1.,k)); k+=1
    if cart:
        for v,f,m in cart: it.append((v,f,(MV if m else IV)*np.float32(.93),1.,k)); k+=1
    for m in muscles: it.append((m.at(T,act),m.f,m.color(act),1.,k)); k+=1
    it+=[(v,f,c,a,k+j) for j,(v,f,c,a) in enumerate(extra)]
    return it
def arrow(im,pts,prog,color=(24,95,210)):
    """추적점이 실제로 지나간 궤적을 그대로 화살표로 그린다"""
    pts=np.asarray(pts)[:,:2]; L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(pts,axis=0),axis=1))]
    if L[-1]<12: return
    S=3; o=Image.new('RGBA',(im.width*S,im.height*S),(0,0,0,0)); d=ImageDraw.Draw(o)
    u=np.linspace(0,L[-1],40); P=np.c_[np.interp(u,L,pts[:,0]),np.interp(u,L,pts[:,1])]*S
    hd=min(17,L[-1]*.5)*S; k=max(1,np.searchsorted(u*S,L[-1]*S-hd)); dv=P[-1]-P[k-1]; dv/=np.linalg.norm(dv)+1e-9; nv=np.array([-dv[1],dv[0]]); tip=P[-1]; ba=tip-dv*hd
    for w,c in ((11*S,(255,255,255,235)),(6*S,color+(255,))):
        q=[tuple(x) for x in P[:k]]+[tuple(ba)]; d.line(q,fill=c,width=w,joint='curve'); r=w/2; d.ellipse([q[0][0]-r,q[0][1]-r,q[0][0]+r,q[0][1]+r],fill=c)
        e=(2.5*S if w>8*S else 0); d.polygon([tuple(tip+dv*e*1.6),tuple(ba+nv*(hd*.62+e)-dv*e),tuple(ba-nv*(hd*.62+e)-dv*e)],fill=c)
    im.paste(o.resize(im.size,Image.LANCZOS),(0,0),o.resize(im.size,Image.LANCZOS))
def frame(img,t1,t2,cap,act,note='단순화한 교육용 모형 · Z-Anatomy (CC BY-SA 4.0)'):
    c=Image.new('RGB',(W,H),(255,255,255)); c.paste(img,(0,TOP)); d=ImageDraw.Draw(c)
    f=25
    while d.textlength(t1,font(f))>W-28: f-=1
    d.text((14,9),t1,(28,32,44),font(f)); f=15
    while d.textlength(t2,font(f,'Medium'))>W-28: f-=1
    d.text((14,41),t2,(105,112,128),font(f,'Medium')); d.line([(0,TOP-1),(W,TOP-1)],(226,230,237))
    d.rectangle([0,H-BOT,W,H],fill=(243,246,251)); f=19
    while d.textlength(cap,font(f))>W-28: f-=1
    d.text((14,H-BOT+8),cap,(24,95,210),font(f)); d.text((14,H-BOT+36),note,(140,147,160),font(11,'Medium'))
    # 수축 막대
    x0=W-134; d.rounded_rectangle([x0,H-20,W-14,H-12],4,fill=(222,227,235))
    if act>.03: d.rounded_rectangle([x0,H-20,x0+int(120*act),H-12],4,fill=(214,32,24))
    d.text((x0,H-36),'수축',(140,147,160),font(11,'Medium'))
    return c
def save(fr,path,mp4=True,n=None):
    """fr: 0..1 단계 프레임 목록 -> 왕복 GIF(+MP4)"""
    seq=[fr[0]]+fr[1:]+fr[-2:0:-1]; dur=[520]+[75]*(len(fr)-2)+[850]+[60]*(len(fr)-2)
    mt=Image.new('RGB',(W*3,H)); [mt.paste(fr[j],(W*i,0)) for i,j in enumerate((0,len(fr)//2,-1))]
    pal=mt.quantize(128,method=Image.Quantize.MEDIANCUT,dither=Image.Dither.NONE); TR=255
    pv=None; q=[]
    for x in seq:  # 거의 안 변한 화소는 투명 처리해 용량을 줄인다
        a=np.asarray(x).astype(np.int16)
        if pv is None: pv=a.copy(); same=np.zeros(a.shape[:2],bool)
        else: same=np.abs(a-pv).max(2)<9; pv=np.where(same[...,None],pv,a)
        k=np.asarray(x.quantize(palette=pal,dither=Image.Dither.NONE)).copy(); k[same]=TR
        z=Image.fromarray(k,'P'); z.putpalette((pal.getpalette()+[0]*768)[:768]); z.info['transparency']=TR; q.append(z)
    q[0].save(path+'.gif',save_all=True,append_images=q[1:],duration=dur,loop=0,optimize=False,disposal=1,transparency=TR)
    os.makedirs(os.path.join(os.path.dirname(path),'..','mp4'),exist_ok=True)
    if mp4:
        import subprocess
        p=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s',f'{W}x{H}','-r','15','-i','-','-c:v','libx264','-pix_fmt','yuv420p','-crf','25','-preset','fast','-threads','1','-movflags','+faststart',os.path.join(os.path.dirname(path),'..','mp4',os.path.basename(path)+'.mp4')],stdin=subprocess.PIPE)
        for _ in range(2):
            for x,d in zip(seq,dur):
                for _ in range(max(1,round(d/66.7))): p.stdin.write(x.tobytes())
        p.stdin.close();p.wait()
