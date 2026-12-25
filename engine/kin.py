"""관절 운동 엔진 (오른쪽 기준).
좌표: 오른쪽=-x, 앞=-y, 위=+z (단위 m). 부호 규칙은 DOF 표 참고 — 모든 방향은 tests/test_directions.py 가 수치로 검사한다."""
import numpy as np, pickle, os, re
from scipy.spatial import cKDTree
X=np.array([1.,0,0]);Y=np.array([0,1.,0]);Z=np.array([0,0,1.])
def rot(ax,deg,c):
    ax=np.asarray(ax,float);ax=ax/np.linalg.norm(ax);a=np.radians(deg);K=np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]])
    R=np.eye(3)+np.sin(a)*K+(1-np.cos(a))*K@K; T=np.eye(4);T[:3,:3]=R;T[:3,3]=np.asarray(c)-R@np.asarray(c);return T
def tr(v): T=np.eye(4);T[:3,3]=v;return T
def ap(T,p): return np.asarray(p)@T[:3,:3].T+T[:3,3]
def sphere(p):
    A=np.c_[2*p,np.ones(len(p))];s=np.linalg.lstsq(A,(p**2).sum(1),rcond=None)[0];return s[:3]
ORD=['First','Second','Third','Fourth','Fifth','Sixth','Seventh','Eighth','Ninth','Tenth','Eleventh','Twelfth']
SPINE=['L5','L4','L3','L2','L1','T12','T11','T10','T9','T8','T7','T6','T5','T4','T3','T2','T1','C7','C6','C5','C4','C3','C2','C1']
VN={**{s:f'Vertebra {s}' for s in SPINE},'C1':'Atlas (C1)','C2':'Axis (C2)'}
CARP=['Scaphoid','Lunate','Triquetrum','Pisiform','Trapezium','Trapezoid','Capitate','Hamate']
class Body:
    def __init__(s,path):
        s.o=path if isinstance(path,dict) else pickle.load(open(path,'rb')); s.bones={}; o=s.o
        def add(g,*names): s.bones.setdefault(g,[]).extend(n for n in names if n in o)
        add('pelvis','Sacrum','Coccyx','Hip bone.r','Hip bone.l')
        for v in SPINE: add(v,VN[v])
        for i,n in enumerate(ORD,1):
            for d in 'rl': add(f'rib{i}.{d}',f'{n} rib.{d}')
        add('sternum','Manubrium of sternum','Body of sternum','Xiphoid process')
        s.cart=[k for k in o if k.startswith('Costal cartilage of')]
        used={'Mandible','Hyoid bone','Thyroid cartilage','Cricoid cartilage'}
        s.teeth_low=[k for k in o if k.startswith('Lower ') and re.search('molar|canine|incisor',k)]
        add('mandible','Mandible',*s.teeth_low)
        skull=[k for k in o if o[k]['s']==1 and re.search(r'^(Frontal|Parietal|Occipital|Temporal|Sphenoid|Ethmoid|Maxilla|Zygomatic|Nasal|Lacrimal|Palatine|Vomer|Inferior nasal|Upper .*(molar|canine|incisor)|Major alar|Lateral process of nasal)',k)]
        add('skull',*skull)
        add('hyoid','Hyoid bone'); add('thyroid','Thyroid cartilage'); add('cricoid','Cricoid cartilage')
        for d in 'rl':
            add('aryt.'+d,'Arytenoid cartilage.'+d,'Corniculate cartilage.'+d)
            for g,n in dict(clav='Clavicle',scap='Scapula',hum='Humerus',uln='Ulna',rad='Radius',fem='Femur',pat='Patella').items(): add(f'{g}.{d}',f'{n}.{d}')
            add('hand.'+d,*[f'{c} bone.{d}' for c in CARP]); add('mc1.'+d,f'First metacarpal bone.{d}')
            for k in range(2,6): add(('hand.' if k<4 else f'mc{k}.')+d,f'{ORD[k-1]} metacarpal bone.{d}')
            for k in range(1,6):
                nm=ORD[k-1].lower()
                for ph,pn in dict(p='Proximal',m='Middle',d='Distal').items():
                    add(f'{ph}{k}.{d}',f'{pn} phalanx of {nm} finger of hand.{d}'); add(f't{ph}{k}.{d}',f'{pn} phalanx of {nm} finger of foot.{d}')
            add('tib.'+d,'Tibia.'+d,'Fibula.'+d); add('tal.'+d,'Talus.'+d)
            add('foot.'+d,*[f'{b}.{d}' for b in ['Calcaneus','Cuboid bone','Navicular bone','Medial cuneiform bone','Intermediate cuneiform bone','Lateral cuneiform bone','Sesamoid bones of foot']],*[f'{ORD[k]} metatarsal bone.{d}' for k in range(5)])
        add('eye.r','Sclera.r','Cornea.r','Iris.r'); add('lid.r','Superior tarsus.r')
        s.bones={g:b for g,b in s.bones.items() if b}
        s.par={'pelvis':None,'eye.r':'skull','lid.r':'skull'}
        p='pelvis'
        for v in SPINE: s.par[v]=p;p=v
        s.par.update(skull='C1',mandible='skull',hyoid='C3',thyroid='C5',cricoid='C6',sternum='T5')
        s.par['aryt.r']=s.par['aryt.l']='cricoid'
        for i in range(1,13):
            for d in 'rl': s.par[f'rib{i}.{d}']=f'T{i}'
        for d in 'rl':
            ch=[('clav','sternum'),('scap','T5'),('hum','scap'),('uln','hum'),('rad','uln'),('hand','rad'),('mc1','hand'),('p1','mc1'),('d1','p1'),('fem','pelvis'),('tib','fem'),('pat','fem'),('tal','tib'),('foot','tal'),('tp1','foot'),('td1','tp1')]
            for k in range(2,6): ch+=([(f'mc{k}','hand')] if k>3 else [])+[(f'p{k}',f'mc{k}' if k>3 else 'hand'),(f'm{k}',f'p{k}'),(f'd{k}',f'm{k}'),(f'tp{k}','foot'),(f'tm{k}',f'tp{k}'),(f'td{k}',f'tm{k}')]
            for a,b in ch: s.par[f'{a}.{d}']=b if b in('sternum','T5','pelvis') else f'{b}.{d}'
        s.joints(); s._kd={}
    def V(s,n): return s.o[n]['v']
    def gv(s,g): return np.concatenate([s.V(b) for b in s.bones[g]])
    def end(s,n,frac,toward):
        v=s.V(n); d=v@np.asarray(toward,float); q=np.quantile(d,1-frac) ; return v[d>=q]
    def joints(s):
        J=s.J={}; V=s.V
        for d,sg in (('r',1),('l',-1)):
            h=V('Humerus.'+d); hd=h[(h[:,2]>h[:,2].max()-.045)]; hd=hd[hd[:,0]*sg>np.median(hd[:,0]*sg)]; J['gh.'+d]=sphere(hd)
            f=V('Femur.'+d); fh=f[(f[:,0]*sg>(f[:,0]*sg).max()-.03)&(f[:,2]>f[:,2].max()-.12)]; J['hip.'+d]=sphere(fh)
            lo=h[h[:,2]<h[:,2].min()+.022]; J['elb.'+d]=np.array([lo[:,0].mean(),lo[:,1].mean(),h[:,2].min()+.014])
            r=V('Radius.'+d);u=V('Ulna.'+d); rt=r[r[:,2]>r[:,2].max()-.015].mean(0); ub=u[u[:,2]<u[:,2].min()+.02].mean(0); J['pro.'+d]=rt; J['proax.'+d]=(rt-ub)/np.linalg.norm(rt-ub)
            ca=V('Capitate bone.'+d); J['wr.'+d]=ca[ca[:,2]>np.quantile(ca[:,2],.8)].mean(0)
            def tip(n,q=.12,lowdir=None):
                v=V(n); c=v.mean(0); U=np.linalg.svd(v-c,full_matrices=False)[2][0]
                return v,c,U
            def dist_end(n,ref):  # 근위 뼈 ref에서 먼 쪽 끝 중심
                v,c,U=tip(n); 
                if (c-ref)@U<0: U=-U
                t=(v-c)@U; e=v[t>np.quantile(t,.86)]; m=e.mean(0); return m, U
            w=J['wr.'+d]
            tz=V('Trapezium bone.'+d).mean(0); mc=V('First metacarpal bone.'+d); J['cmc1.'+d]=(tz+mc[np.argsort(((mc-tz)**2).sum(1))[:40]].mean(0))/2
            m,U=dist_end('First metacarpal bone.'+d,w); J['p1.'+d]=m; J['u1.'+d]=U
            m,_=dist_end('Proximal phalanx of first finger of hand.'+d,w); J['d1.'+d]=m
            for k in range(2,6):
                nm=ORD[k-1].lower()
                m,U=dist_end(f'{ORD[k-1]} metacarpal bone.{d}',w); mv=V(f'{ORD[k-1]} metacarpal bone.{d}'); J[f'mc{k}.{d}']=mv[np.argsort(((mv-w)**2).sum(1))[:30]].mean(0); J[f'p{k}.{d}']=m; J[f'u{k}.{d}']=U
                for ph,q in (('m','Proximal'),('d','Middle')): J[f'{ph}{k}.{d}'],_=dist_end(f'{q} phalanx of {nm} finger of hand.{d}',w)
            c1,c2=f[(f[:,2]<f[:,2].min()+.045)],None; J['kn.'+d]=np.array([c1[:,0].mean(),np.quantile(c1[:,1],.62),f[:,2].min()+.024])
            ta=V('Talus.'+d); J['an.'+d]=np.array([ta[:,0].mean(),np.quantile(ta[:,1],.62),ta[:,2].max()-.012])
            J['st.'+d]=ta.mean(0)-[0,0,.012]
            an=J['an.'+d]
            m,_=dist_end('First metatarsal bone.'+d,an); J['tp1.'+d]=m; m,_=dist_end('Proximal phalanx of first finger of foot.'+d,an); J['td1.'+d]=m
            for k in range(2,6):
                nm=ORD[k-1].lower(); J[f'tp{k}.{d}'],_=dist_end(f'{ORD[k-1]} metatarsal bone.{d}',an)
                for ph,q in (('m','Proximal'),('d','Middle')): J[f't{ph}{k}.{d}'],_=dist_end(f'{q} phalanx of {nm} finger of foot.{d}',an)
            cl=V('Clavicle.'+d); J['sc.'+d]=cl[cl[:,0]*sg>np.quantile(cl[:,0]*sg,.93)].mean(0); J['ac.'+d]=cl[cl[:,0]*sg<np.quantile(cl[:,0]*sg,.07)].mean(0)
            sc=V('Scapula.'+d); J['scc.'+d]=sc.mean(0)+[0,0,.03]
        def body(n): v=V(n); return v[v[:,1]<np.quantile(v[:,1],.45)]
        ce={v:body(VN[v]).mean(0) for v in SPINE}; s.vc=ce
        sa=V('Sacrum'); prev=sa[sa[:,2]>np.quantile(sa[:,2],.9)]; prev=prev[prev[:,1]<np.quantile(prev[:,1],.5)].mean(0)
        for v in SPINE: J[v]=(prev+ce[v])/2 if v!='L5' else prev*.6+ce[v]*.4; prev=ce[v]
        at=V('Atlas (C1)'); J['skull']=np.array([0,at[:,1].mean(),at[:,2].max()]); J['C1']=np.array([0,at[:,1].mean()-.005,at[:,2].mean()])
        m=V('Mandible'); co=m[(m[:,2]>m[:,2].max()-.02)&(m[:,1]>np.quantile(m[:,1],.85))]; J['tmj']=np.array([0,co[:,1].mean(),m[:,2].max()-.006])
        for i in range(1,13):
            for d,sg in (('r',1),('l',-1)): r=V(f'{ORD[i-1]} rib.{d}'); J[f'rib{i}.{d}']=r[r[:,1]>np.quantile(r[:,1],.0)][np.argsort(-r[:,0]*sg)[:max(6,len(r)//25)]].mean(0) if i>2 else r[np.argsort(((r-ce[f'T{i}'])**2).sum(1))[:20]].mean(0)
        J['eye']=sphere(V('Sclera.r')) if 'Sclera.r' in s.o else np.zeros(3); th=V('Thyroid cartilage'); J['ct']=np.array([0,th[:,1].max()-.004,th[:,2].min()+.006])
        for d in 'rl': J['aryt.'+d]=V('Arytenoid cartilage.'+d).mean(0)
        for i in range(1,13):
            for d in 'rl': r=V(f'{ORD[i-1]} rib.{d}'); J[f'rib{i}.{d}']=r[np.argsort(((r-ce[f'T{i}'])**2).sum(1))[:20]].mean(0)
    # ---------- 어깨뼈: 가슴우리(타원체) 표면을 따라 미끄러지는 운동 ----------
    def scapula(s,d,m,prot,elev,up):
        """위쪽돌림 축은 어깨뼈 판에 수직. 돌린 뒤 어깨뼈 안쪽모서리·아래각이 갈비뼈와의 거리를 지키고
        빗장뼈 길이가 변하지 않도록 작은 보정(기울임 2 + 이동 3)을 최소제곱으로 구한다."""
        from scipy.optimize import least_squares
        key=(d,round(prot,4),round(elev,4),round(up,4)); C=s.__dict__.setdefault('_sc',{})
        if key in C: return C[key]
        if not(prot or elev or up): return np.eye(4)
        J=s.J; ec,er=s.thorax(); V=s.V('Scapula.'+d); mu=V.mean(0); n=np.linalg.svd(V-mu,full_matrices=False)[2][2]; n=n*np.sign(n[1])  # 뒤쪽을 향하는 법선
        ac,sc=J['ac.'+d],J['sc.'+d]; piv=ac*.5+J['scc.'+d]*.5
        P=rot(Z*m,prot-max(0,up)*.2,ec)@tr([0,0,elev*.001+max(0,up)*.00025])@rot(n*m,up,piv)
        x=V[:,0]*m; k=x>np.quantile(x,.8); M=V[k]; q=M[np.argsort(M[:,2])[np.linspace(0,len(M)-1,9).astype(int)]]; low=V[V[:,2]<V[:,2].min()+.012]; q=np.r_[q,low[:3]]
        g=lambda p:(np.linalg.norm((p-ec)/er,axis=1)-1)*er.min(); g0=g(q); L0=np.linalg.norm(ac-sc)
        c=ap(P,J['scc.'+d]); nn=P[:3,:3]@n; a1=np.cross(np.cross(nn,Z),nn); a1/=np.linalg.norm(a1); a2=np.cross(nn,a1); h=np.cross(Z,nn); h/=np.linalg.norm(h)
        def comp(x): return tr((x[2]*nn+x[3]*h+x[4]*.3*Z)*.01)@rot(a1,x[0]*10,c)@rot(a2,x[1]*10,c)@P  # 어깨뼈 면 안에서의 돌림은 보정하지 않는다
        def res(x): T=comp(x); return np.r_[(g(ap(T,q))-g0)*300,(np.linalg.norm(ap(T,ac)-sc)-L0)*600,x*[.1,.1,.02,.6,.6]]
        C[key]=comp(least_squares(res,np.zeros(5)).x); return C[key]
    def thorax(s):
        if not hasattr(s,'_th'):
            from scipy.optimize import least_squares
            P=np.concatenate([s.V(f'{ORD[i-1]} rib.{d}') for i in range(2,9) for d in 'rl'])
            c0=np.array([0,(P[:,1].min()+P[:,1].max())/2,P[:,2].min()+.08]); a=np.arctan2(P[:,1]-c0[1],P[:,0]); r=np.linalg.norm(P[:,:2]-c0[:2],axis=1); b=(np.round(a/.12)*1000+np.round(P[:,2]/.02)).astype(int); O=np.array([P[b==k][r[b==k].argmax()] for k in np.unique(b)])
            f=lambda x:np.linalg.norm((O-[0,x[0],x[1]])/x[2:],axis=1)-1
            x=least_squares(f,[c0[1],c0[2],.13,.10,.2],bounds=([c0[1]-.03,c0[2]-.06,.1,.07,.14],[c0[1]+.03,c0[2]+.08,.17,.14,.30]),loss='soft_l1',f_scale=.05).x; s._th=(np.array([0,x[0],x[1]]),np.abs(x[2:]))
        return s._th
    # ---------- 자세 -> 그룹별 변환 ----------
    def pose(s,q):
        """q: {'elb.flex':90,...} 오른쪽이 기본, '.l' 접미사로 왼쪽"""
        J=s.J; L={}
        g=lambda k,df=0: q.get(k,df)
        for d,m in (('r',1),('l',-1)):
            e='' if d=='r' else '.l'
            G=lambda k: q.get(k+e,0)
            # 견갑골
            c=J['scc.'+d]; S=s.scapula(d,m,G('scap.prot'),G('scap.elev'),G('scap.up'))
            c1=ap(S,c); S=rot(X,G('scap.tilt'),c1) @ rot(Z*m,G('scap.irot'),ap(S,J['ac.'+d])) @ S
            L['scap.'+d]=S
            a0=J['ac.'+d]-J['sc.'+d]; a1=ap(S,J['ac.'+d])-J['sc.'+d]
            ax=np.cross(a0,a1); n=np.linalg.norm(ax); C=np.eye(4)
            if n>1e-9: C=rot(ax,np.degrees(np.arctan2(n,a0@a1)),J['sc.'+d])
            L['clav.'+d]=C @ (rot(a0,-G('clav.post'),J['sc.'+d]) if G('clav.post') else np.eye(4))
            gh=J['gh.'+d]; up=J['gh.'+d]-J['elb.'+d]
            L['hum.'+d]=rot(Z*m,G('sh.hadd'),gh)@rot(Y*m,G('sh.abd'),gh)@rot(-X,G('sh.flex'),gh)@rot(up*m,G('sh.irot'),gh)
            L['uln.'+d]=rot(-X,G('elb.flex'),J['elb.'+d])
            L['rad.'+d]=rot(J['proax.'+d]*m,G('fa.pron'),J['pro.'+d])
            L['hand.'+d]=rot(-X,G('wr.flex'),J['wr.'+d])@rot(Y*m,G('wr.rad'),J['wr.'+d])
            L['mc1.'+d]=rot(-Y*m,G('th.flex'),J['cmc1.'+d])@rot(-X,G('th.pabd'),J['cmc1.'+d])@rot(J['u1.'+d]*-1*m,G('th.opp'),J['cmc1.'+d])
            tf=np.array([-.45,-.9*m,0]); u=J['u1.'+d]; tf=tf-(tf@u)*u
            L['p1.'+d]=rot(tf,G('th.mcp'),J['p1.'+d]); L['d1.'+d]=rot(tf,G('th.ip'),J['d1.'+d])
            for k in range(2,6):
                def F(n): return q.get(f'f{k}.{n}{e}',q.get(f'f.{n}{e}',0))
                L[f'p{k}.{d}']=rot(Y*m,F('abd'),J[f'p{k}.{d}'])@rot(-X,F('mcp'),J[f'p{k}.{d}']); L[f'm{k}.{d}']=rot(-X,F('pip'),J[f'm{k}.{d}']); L[f'd{k}.{d}']=rot(-X,F('dip'),J[f'd{k}.{d}'])
                if k>3: L[f'mc{k}.{d}']=rot(-X,G(f'f{k}.cmc'),J[f'mc{k}.{d}'])@rot(-Y*m,G(f'f{k}.cmc')*.35,J[f'mc{k}.{d}'])
                def T(n): return q.get(f't{k}.{n}{e}',q.get(f't.{n}{e}',0))
                L[f'tp{k}.{d}']=rot(Z*m,T('abd'),J[f'tp{k}.{d}'])@rot(X,T('mtp'),J[f'tp{k}.{d}']); L[f'tm{k}.{d}']=rot(X,T('pip'),J[f'tm{k}.{d}']); L[f'td{k}.{d}']=rot(X,T('dip'),J[f'td{k}.{d}'])
            hp=J['hip.'+d]; L['fem.'+d]=rot(Z*m,G('hip.hadd'),hp)@rot(Y*m,G('hip.abd'),hp)@rot(-X,G('hip.flex'),hp)@rot((hp-J['kn.'+d])*m,G('hip.irot'),hp)
            L['tib.'+d]=rot(X,G('kn.flex'),J['kn.'+d])@rot(Z*m,G('kn.irot'),J['kn.'+d])
            pk=G('kn.flex'); L['pat.'+d]=rot(X,pk*.62,J['kn.'+d])@tr([0,.011*min(1,pk/60),0]) if pk else np.eye(4)
            if G('pat.up'): L['pat.'+d]=tr([0,0,G('pat.up')*.001])@L['pat.'+d]
            L['tal.'+d]=rot(-X,G('an.df'),J['an.'+d]); L['foot.'+d]=rot([.25*m,-.72,.65],G('st.inv')*m,J['st.'+d])
            L['tp1.'+d]=rot(Z*m,G('ha.abd'),J['tp1.'+d])@rot(X,G('ha.mtp'),J['tp1.'+d]); L['td1.'+d]=rot(X,G('ha.ip'),J['td1.'+d])
        def seg(v,c,f,l,r): return rot(X,f,c)@rot(-Y,l,c)@rot(-Z,r,c)
        lum={'L5':(.2,.12,.05),'L4':(.2,.16,.05),'L3':(.18,.18,.05),'L2':(.15,.18,.06),'L1':(.12,.16,.08),'T12':(.08,.1,.22),'T11':(.04,.06,.22),'T10':(.03,.04,.27)}
        th={f'T{i}':1/9 for i in range(1,10)}
        cv={'C7':(.14,.18,.09),'C6':(.17,.18,.09),'C5':(.18,.18,.09),'C4':(.17,.18,.09),'C3':(.12,.14,.09),'C2':(.08,.08,.05),'C1':(.04,.0,.5),'skull':(.10,.06,0)}
        for v in SPINE+['skull']:
            f=l=r=0
            if v in lum: w=lum[v]; f+=w[0]*g('tr.flex');l+=w[1]*g('tr.lat');r+=w[2]*g('tr.rot')
            if v in th: f+=th[v]*g('tx.flex');l+=th[v]*g('tx.lat');r+=th[v]*g('tx.rot')
            if v in cv: w=cv[v]; f+=w[0]*g('nk.flex');l+=w[1]*g('nk.lat');r+=w[2]*g('nk.rot')
            if v=='skull': f+=g('hd.flex');l+=g('hd.lat')
            if v=='C1': r+=g('hd.rot')
            if v in('L5','L4','L3','L2','L1','T12','T11','T10','T9','T8','T7','T6','T5','T4','T3','T2','T1','C7','C6','C5','C4','C3','C2') and v+'.flex' in q: f+=q[v+'.flex']
            if v+'.lat' in q: l+=q[v+'.lat']
            if v+'.rot' in q: r+=q[v+'.rot']
            L[v]=seg(v,J[v],f,l,r)
        L['pelvis']=rot(X,g('pv.ant'),(J['hip.r']+J['hip.l'])/2)@rot(-Y,g('pv.hike'),J['hip.l'])@tr([0,0,0])
        # 갈비뼈: rib.up = 앞끝 올림(펌프손잡이)+옆 올림(양동이손잡이)
        for i in range(1,13):
            for d,m in (('r',1),('l',-1)):
                u=q.get(f'rib{i}.up',q.get('rib.up',0)); u=q.get(f'rib{i}.up.{d}',u); w=min(1,i/8)
                L[f'rib{i}.{d}']=rot(-X,u*(1-.55*w),J[f'rib{i}.{d}'])@rot(Y*m,u*(.35+.65*w),J[f'rib{i}.{d}'])
        u=g('rib.up'); L['sternum']=tr([0,-u*.0016,u*.0021])
        L['mandible']=rot(X,g('jaw.open'),J['tmj'])
        op=max(0,g('jaw.open')); L['mandible']=tr([g('jaw.lat')*.001,-(op*.35+g('jaw.prot'))*.001,-op*.12*.001])@rot(Z,g('jaw.lat')*-.0,J['tmj'])@L['mandible']
        L['hyoid']=tr([0,g('hy.ant')*-.001,g('hy.up')*.001]); L['thyroid']=tr([0,g('hy.ant')*-.001,(g('hy.up')*g('thy.follow',1)+g('thy.up'))*.001])
        L['cricoid']=tr([0,g('hy.ant')*-.001,(g('hy.up')*g('thy.follow',1)+g('thy.up'))*.001])
        L['cricoid']=L['cricoid']@rot(-X,g('cr.tilt'),J['ct'])
        for d,m in (('r',1),('l',-1)): L['aryt.'+d]=tr([m*g('ar.med')*.001,-g('ar.ant')*.001,0])@rot(Z*m,g('ar.yaw'),J['aryt.'+d])
        ec=J['eye']; L['eye.r']=rot(-X,g('eye.up'),ec)@rot(Z,g('eye.add'),ec)@rot(Y,g('eye.int'),ec); L['lid.r']=rot(-X,g('lid.up'),ec)
        T={}
        def get(k):
            if k in T: return T[k]
            p=s.par[k]; T[k]=(get(p) if p else np.eye(4))@L[k]; return T[k]
        for k in s.bones: get(k)
        fx=q.get('_fix')
        if fx: I=np.linalg.inv(T[fx]); T={k:I@t for k,t in T.items()}
        return T
    def kd(s,g):
        if g not in s._kd: s._kd[g]=cKDTree(s.gv(g))
        return s._kd[g]
    def path(s,a,b):
        def up(k):
            r=[k]
            while s.par[k]: k=s.par[k];r.append(k)
            return r
        A,B=up(a),up(b); c=next(x for x in A if x in B); return A[:A.index(c)+1]+B[:B.index(c)]
# ---------- 이중 쿼터니언 스키닝 ----------
def T2dq(T):
    from scipy.spatial.transform import Rotation as Rn
    r=Rn.from_matrix(T[:3,:3]).as_quat(); r=np.r_[r[3],r[:3]]; t=np.r_[0,T[:3,3]]
    return r,.5*qm(t,r)
def qm(a,b):
    a0,a1,a2,a3=np.moveaxis(np.asarray(a),-1,0);b0,b1,b2,b3=np.moveaxis(np.asarray(b),-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
def dqs(v,W,Ts):
    R,D=zip(*[T2dq(T) for T in Ts]); R=np.array(R);D=np.array(D); sg=np.sign(R@R[W.sum(0).argmax()]); sg[sg==0]=1; R=R*sg[:,None];D=D*sg[:,None]
    r=W@R;d=W@D; n=np.linalg.norm(r,axis=1,keepdims=True); r/=n;d/=n; c=r*[1,-1,-1,-1]
    t=2*qm(d,c)[:,1:]; q=r[:,1:]; w=r[:,:1]; u=2*np.cross(q,v); return v+w*u+np.cross(q,u)+t
