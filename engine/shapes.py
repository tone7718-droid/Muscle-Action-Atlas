"""3D 모형에 없는 작은 근육을 뼈 표지점 사이의 단순한 방추·띠·고리 모양으로 만든다"""
import numpy as np
def tube(P,ra,rb=None,n=48,k=12,taper=.35,up=(0,0,1)):
    P=np.asarray(P,float); rb=rb or ra; s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]; u=np.linspace(0,s[-1],n)
    # 부드러운 곡선 보간
    from scipy.interpolate import make_interp_spline
    C=make_interp_spline(s,P,k=min(3,len(P)-1))(u); T=np.gradient(C,axis=0); T/=np.linalg.norm(T,axis=1,keepdims=True)
    A=np.cross(T,up); A/=np.linalg.norm(A,axis=1,keepdims=True)+1e-9; B=np.cross(A,T); w=taper+(1-taper)*np.sin(np.pi*np.linspace(0,1,n))**.7
    th=np.linspace(0,2*np.pi,k,endpoint=False); V=[C[i]+w[i]*(ra*np.cos(th)[:,None]*A[i]+rb*np.sin(th)[:,None]*B[i]) for i in range(n)]
    F=[]
    for i in range(n-1):
        for j in range(k): a=i*k+j;b=i*k+(j+1)%k;c=a+k;d=b+k; F+=[[a,c,b],[b,c,d]]
    V=np.concatenate(V+[C[:1],C[-1:]]); m=n*k
    for j in range(k): F+=[[m,j,(j+1)%k],[m+1,(n-1)*k+(j+1)%k,(n-1)*k+j]]
    return V.astype(np.float32),np.array(F,np.int32)
def ring(c,ax,r,w,h,arc=(0,360),n=60,ry=None):
    ax=np.asarray(ax,float);ax/=np.linalg.norm(ax); a=np.cross(ax,[1,0,0.001]); a/=np.linalg.norm(a); b=np.cross(ax,a); ry=ry or r
    t=np.radians(np.linspace(*arc,n)); P=[np.asarray(c)+r*np.cos(x)*b+ry*np.sin(x)*a for x in t]; 
    return tube(P,w,h,n=n,taper=1 if arc[1]-arc[0]>=360 else .5,up=ax)
def join(*M):
    V=[];F=[];n=0
    for v,f in M: V.append(v);F.append(f+n);n+=len(v)
    return np.concatenate(V),np.concatenate(F)
def add(o):
    def put(n,m,mirror=True):
        v,f=m; o['proc_'+n+'.r']=dict(v=v,f=f,s=4,p=None,c=[]); 
        if mirror: o['proc_'+n+'.l']=dict(v=v*np.float32([-1,1,1]),f=f[:,::-1],s=4,p=None,c=[])
    def ex(n,*d): v=o[n]['v']; return v[(v@np.asarray(d,float)).argmax()].astype(float)
    ce=lambda n:o[n]['v'].mean(0).astype(float)
    # 성대(인대)와 성대근
    vp=ex('Arytenoid cartilage.r',0,-1,-.5); th=o['Thyroid cartilage']['v']; ant=np.array([-.0012,th[abs(th[:,0])<.004][:,1].min()+.006,vp[2]-.0005]); put('cord',tube([ant,vp],.0011,.0016,taper=.8))
    ar=ce('Arytenoid cartilage.r'); put('vocalis',tube([ant+[-.0022,.001,-.001],(ant+vp)/2+[-.0032,0,-.001],vp+[-.0022,.001,-.001]],.0016,.0022,taper=.5))
    put('oblary',tube([ar+[-.004,.004,-.005],[0,ar[1]+.0065,ar[2]],ar*[-1,1,1]+[.0005,.003,.008]],.0011,.0013),)
    # 팔꿉관절근
    h=o['Humerus.r']['v']; oc=ex('Ulna.r',0,.3,1); put('artcub',join(*[tube([oc+[dx,.004,.045],oc+[dx*.8,.006,.02],oc+[dx*.6,-.002,.001]],.004,.002) for dx in (-.008,0,.008)]))
    # 무릎관절근
    pt=ex('Patella.r',0,0,1); put('artgenu',join(*[tube([pt+[dx,.012,.085],pt+[dx,.008,.045],pt+[dx*.9,.006,.012]],.005,.002) for dx in (-.009,.004)]))
    # 작은허리근
    l1=o['Vertebra L1']['v']; b=np.array([-.026,l1[:,1].min()+.02,l1[:,2].mean()+.01]); hb=o['Hip bone.r']['v']; k=hb[(hb[:,1]<np.quantile(hb[:,1],.25))]; pe=np.array([-.058,-.022,.885]); pe=hb[((hb-pe)**2).sum(1).argmin()].astype(float)
    put('psoasmin',tube([b,b*.5+pe*.5+[-.012,-.018,.012],pe+[0,-.004,.004]],.006,.004,taper=.2))
    # 가로돌기사이근(등)
    P=[]
    for a,bn in (('T10','T11'),('T11','T12'),('T12','L1')):
        u=o['Vertebra '+a]['v'];w=o['Vertebra '+bn]['v']; pa=u[u[:,0].argmin()].astype(float);pb=w[w[:,0].argmin()].astype(float); P.append(tube([pa+[.003,0,-.004],pb+[.003,0,.004]],.0035,.0025))
    put('intertransthor',join(*P))
    # 갈비밑근: 갈비뼈각 안쪽면에서 두 마디 아래로
    R=['First','Second','Third','Fourth','Fifth','Sixth','Seventh','Eighth','Ninth','Tenth','Eleventh','Twelfth']; P=[]
    for i in (7,8,9):
        for x in (-.062,-.075):
            u=o[R[i-1]+' rib.r']['v'];w=o[R[i+1]+' rib.r']['v']
            def pick(v,x): q=v[(v[:,1]>v[:,1].max()-.05)]; return q[(abs(q[:,0]-x)*3-(-q[:,1])*0).argmin()].astype(float)
            P.append(tube([pick(u,x)+[0,-.008,0],pick(w,x+.012)+[0,-.008,.002]],.005,.0015))
    put('subcostal',join(*P))
    add2(o,put,ex,ce)
def add2(o,put,ex,ce):
    mm=lambda *P:[np.array(p,float)/1000 for p in P]
    T=lambda P,a,b=None,**k:tube(mm(*P),a/1000,(b or a)/1000,**k)
    sk=np.concatenate([o[k]['v'] for k in ('Temporal bone.r','Parietal bone.r','Occipital bone','Frontal bone','Sphenoid bone')])*1000
    def surf(y,z,off=2.5): q=sk[(abs(sk[:,1]-y)<9)&(abs(sk[:,2]-z)<9)]; return (q[:,0].min()-off,y,z)
    # ── 얼굴·귀 ──
    put('depsuper',T([(-7,-84,1602),(-11,-90,1608),(-17,-93,1614)],2.6,1.2))
    put('transmenti',T([(-20,-80,1499),(-10,-86,1490),(0,-88,1488)],2.2,1.2,taper=.7))
    put('auriant',join(*[T([surf(-26,1600+d),surf(-14,1597+d),(-70,-4,1594+d*.5)],2,.9) for d in(-3,2,7)]))
    put('aurisup',join(*[T([surf(y,1646),surf(4+(y-4)*.7,1626),(-72,4+(y-4)*.35,1605)],3,.9) for y in(-20,-8,4,16,28)]))
    put('auripost',join(*[T([surf(34,1581+d),surf(26,1581+d),(-71,15,1580+d)],2.2,1) for d in(-5,4)]))
    put('helmaj',T([(-75,-5,1589),(-77,-5,1596),(-78,-3,1603)],1.5,.8)); put('helmin',T([(-74,-4,1585),(-75,-1,1587),(-75,4,1587)],1.4,.8))
    put('tragicus',join(*[T([(-74,y,1571),(-74.5,y,1583)],1.1,.7) for y in(-8,-5.5,-3)])); put('pyrauri',T([(-74,-6,1582),(-75,-6,1593)],1.1,.7))
    put('antitrag',T([(-79,-1,1566),(-82,5,1566),(-84,11,1570)],1.6,.8))
    put('transauri',join(*[T([(-73,16+abs(z-1583)*-.1,z),(-79,21,z),(-85,20,z)],1.2,.7) for z in(1571,1575,1579,1583,1587)])); put('oblauri',join(*[T([(-73,15,1590+d),(-79,18,1594+d),(-84,17,1598+d)],1.1,.7) for d in(0,3)]))
    # 귓속뼈·고막: 원본 모형의 해당 부분은 비영리 조건 자료가 섞였을 수 있어 쓰지 않고, 단순한 모양으로 새로 만들었다
    ball=lambda c,r:T([np.array(c)+[0,0,-r],c,np.array(c)+[0,0,r]],r,r,taper=.25)
    own=lambda n,M:o.__setitem__(n+'.r',dict(v=M[0],f=M[1],s=1,p=None,c=[]))
    own('Malleus',join(ball((-47.6,4.2,1584.7),1.35),T([(-47.6,4.2,1584.5),(-47.9,3.8,1582.2),(-48.5,3.1,1580),(-49,2.6,1578.2)],.62,.55,taper=.7)))
    own('Incus',join(ball((-46.7,6.7,1584.3),1.45),T([(-46.7,6.9,1584.4),(-46.5,8.3,1584.5),(-46.4,9.8,1584.4)],.8,.7,taper=.45),T([(-46.6,6.6,1583.9),(-46.2,6.4,1582.2),(-45.8,5.9,1580.7),(-45.1,5.3,1580.5)],.5,.45,taper=.7)))
    own('Stapes',join(ball((-44.7,5.1,1580.6),.45),ring(np.array((-43.1,4.7,1580.9))/1000,(.05,0,1),1.55/1000,.27/1000,.24/1000,ry=1.2/1000),T([(-41.5,3.1,1581.1),(-41.4,4.6,1581.1),(-41.5,6.1,1581.1)],.75,.28,taper=.6)))
    nx=np.array([-.80,-.42,-.42]);nx/=np.linalg.norm(nx);e1=np.cross(nx,[0,0,1.]);e1/=np.linalg.norm(e1);e2=np.cross(nx,e1); um=np.array([-49.1,2.5,1578.1]); K=40; R_=[0,.33,.66,1.]; tv=[um]
    for r in R_[1:]: tv+=[um+nx*1.7*r+4.3*r*(np.cos(a)*e1+np.sin(a)*e2) for a in np.linspace(0,2*np.pi,K,endpoint=False)]
    tf=[[0,1+j,1+(j+1)%K] for j in range(K)]+[q for i in range(2) for j in range(K) for a,b in [(1+i*K+j,1+i*K+(j+1)%K)] for q in ([a,a+K,b],[b,a+K,b+K])]
    own('Tympanic membrane',(np.float32(np.array(tv)/1000),np.int32(tf)))
    m=np.array([-48.34,3.99,1581.93]); s=np.array([-42.53,4.69,1580.85])
    put('tensortymp',T([m+[20,-17,-7],m+[7,-4,-2.2],m+[4.6,-1,-1.8],m+[.8,-.6,-1.6]],0.95,.85,taper=.3)); put('stapedius',T([s+[-.6,6.5,.6],s+[-.4,3.6,.4],s+[-.5,.8,.1]],.6,.6,taper=.3))
    # ── 혀·입천장·인두 ──
    sty=o['Stylohyoid muscle.r']['v']; sty=sty[sty[:,2].argmax()].astype(float)*1000
    put('styloglossus',T([sty,(-22,-22,1531),(-16,-40,1522),(-12,-68,1518)],3.2,2)); put('suplong',join(*[T([(x,-30,1521),(x,-40,1533),(x,-55,1536.5),(x*.8,-68,1530),(x*.6,-76,1520)],2,1.4,taper=.5) for x in(-3,-8)]))
    put('inflong',T([(-7,-30,1508),(-8,-48,1507),(-6,-70,1514)],3,2.6)); put('translin',join(*[T([(0,y,z),(-8,y,z+1),(-15,y,z-1)],1.4,1.4,taper=.6) for y,z in((-36,1522),(-44,1527),(-52,1529),(-60,1527),(-68,1521))]))
    put('vertlin',join(*[T([(x,y,z),(x,y,z-9),(x,y,z-19)],1.3,1.3,taper=.6,up=(0,1,0)) for x in(-4,-10) for y,z in((-36,1530),(-44,1535),(-52,1536),(-60,1534),(-67,1529))]))
    sp=o['Sphenoid bone']['v']*1000; q=sp[(sp[:,0]<-8)&(sp[:,0]>-24)]; ham=q[q[:,2].argmin()]
    put('lvp',T([(-23,-3,1569),(-16,-12,1560),(-3,-24,1552)],3,2.2,taper=.5)); put('tvp',T([(-23,-19,1572),ham+[-1.5,2,8],ham+[-1,1,-.5],(-8,-31,1550),(-1,-32,1550.5)],3.2,1.2,taper=.4))
    put('uvulae',T([(-1.6,-46,1553),(-1.6,-28,1554),(-1.4,-16,1546)],1.5,1.3)); put('palatoglossus',T([(-6,-27,1549),(-15,-28,1541),(-16,-33,1530),(-12,-40,1521)],2.2,1.4,taper=.5))
    put('salpingo',T([(-19,-7,1567),(-15,0,1548),(-13,3,1518),(-14,1,1488)],1.8,1.4))
    # ── 손·발의 빠진 갈래 ──
    v0=o['Palmar interossei muscles.r']; J=[(v0['v'],v0['f'])]; R=['First','Second','Third','Fourth','Fifth']
    for k,side in ((2,1),(4,-1)):  # 둘째: 안쪽(자쪽)면, 넷째: 가쪽(노쪽)면
        mc=o[R[k-1]+' metacarpal bone.r']['v'];pp=o[f'Proximal phalanx of {R[k-1].lower()} finger of hand.r']['v']; a=mc[mc[:,2]>np.quantile(mc[:,2],.75)].mean(0);b=mc.mean(0);c=pp[pp[:,2]>np.quantile(pp[:,2],.85)].mean(0); d=np.array([.0062*side,-.0045,0]); J.append(tube([a+d,b+d,c+d*[1,.6,0]],.0036,.0028))
    put('palmint',join(*J)); w0=o['Lumbrical muscles of foot.r']; J=[(w0['v'],w0['f'])]
    for k in (3,4,5):
        mt=o[R[k-1]+' metatarsal bone.r']['v'];pp=o[f'Proximal phalanx of {R[k-1].lower()} finger of foot.r']['v']; a=mt[mt[:,1]>np.quantile(mt[:,1],.8)].mean(0);b=mt.mean(0);c=pp[pp[:,1]>np.quantile(pp[:,1],.8)].mean(0); J.append(tube([a*.6+b*.4+[.004,0,-.012],b+[.005,-.008,-.012],c+[.006,0,-.002]],.0028,.0022))
    put('lumbfoot',join(*J))
    ad=o['Abductor digiti minimi of hand.r']['v']; c=ad[ad[:,2]>np.quantile(ad[:,2],.55)].mean(0)*1000; y=ad[:,1].min()*1000
    put('palbrev',join(*[T([c+[-20,y-c[1]+1,d-4],c+[-9,y-c[1]-4,d-3],c+[3,y-c[1]-1,d]],1.9,1) for d in(-9,-4,1,6)]))
    # ── 골반바닥·샅 ── (hip 뼈 표지점에서 계산)
    hb=o['Hip bone.r']['v']*1000; it=hb[(hb[:,2]<np.quantile(hb[:,2],.05))].mean(0); sy=hb[(hb[:,0]>-8)]; pb=np.array([-7,sy[:,1].max()-2,sy[:,2].mean()])
    ram=lambda t:it*(1-t)+np.array([-9,sy[:,1].mean(),sy[:,2].min()])*t
    PB=np.array([0,38,807.]); G=dict(it=it,pb=pb,PB=PB)
    put('puboperinealis',T([pb+[-3,2,-8],(-14,8,818),(-7,30,812),PB],3,1.8)); put('puboprostaticus',T([pb+[-3,2,-6],(-19,2,822),(-17,22,819),(-3,33,817)],3,1.8)); put('pubovaginalis',T([pb+[-3,2,-6],(-17,2,820),(-14,24,816),(0,33,814)],3.2,1.8,taper=.6))
    put('stp',T([it+[9,-8,6],it*.5+PB*.5+[0,-1,1],PB],3.4,2)); r=ram(.35); put('dtp',join(*[T([r+[5,3+d,8],(-14,26+d*.5,814),(0,27+d*.5,814)],3.2,1.4) for d in(-6,0,6)]))
    cc=o['Corpus cavernosum of penis']['v']*1000; r=cc[cc[:,0]<-3]; ends=[r[(r[:,1]>np.quantile(r[:,1],a))&(r[:,1]<=np.quantile(r[:,1],b))].mean(0) for a,b in((.9,1),(.6,.75),(.42,.52))]; put('ischiocav',T([it+[8,-10,4],ends[0]+[-1,0,-5],ends[1]+[0,0,-6],ends[2]+[0,0,-5]],4.6,2.4))
    cs=o['Corpus spongiosum of penis']['v']*1000; B=lambda y:cs[abs(cs[:,1]-y)<7].mean(0) if (abs(cs[:,1]-y)<7).any() else np.array([0,y,800.])
    put('bulbospong',join(*[T([PB+[0,-3-6*i,-3],B(18-9*i)+[-9.5,0,-3],B(8-10*i)+[-6,-2,7]],3.4,1.6) for i in range(4)]))
    U=o['Urethra']['v']*1000; u=U[abs(U[:,2]-806)<4]; u=u[u[:,1]>-10]; uc=u.mean(0) if len(u) else np.array([0,14,806.]); G['uc']=uc
    rg=lambda c,ax,rr,w,h,**k:ring(np.array(c)/1000,ax,rr/1000,w/1000,h/1000,**{a:(b/1000 if a=='ry' else b) for a,b in k.items()})
    mid=lambda n,M:put(n,M,False)
    def both(n,M): put(n,M,False); o['proc_'+n]=o.pop('proc_'+n+'.r')
    uc=np.array([0,13,816.]); both('eus',rg(uc,(0,0,1),6.5,2.6,3.5)); both('eas',join(rg((0,57,803),(0,0,1),10,3,2.2,ry=8),rg((0,57,809),(0,0,1),10.5,3.6,3,ry=8.5),rg((0,57,816),(0,0,1),10.5,3.6,3,ry=8.5)))
    both('eusf',rg((0,-2,812),(0,0,1),6.5,2.2,3.5)); both('suv',rg((0,11,806),(0,0,1),13,2.6,2.6,ry=22)); 
    rr=ram(.55); both('compurethrae',tube(np.array([rr+[4,2,6],(-14,-8,809),(0,-12,809),(14,-8,809),rr*[-1,1,1]+[-4,2,6]])/1000,.003,.002,taper=.6))
    # 보조 기관(회색/분홍)
    both('uret_f',T([(0,-2,798),(0,-2,815),(0,0,842)],3.4,3.4,taper=1)); both('vag_f',T([(0,17,798),(0,17,815),(0,24,850)],9,5.5,taper=1,up=(0,1,0)))
    both('rectum',T([(0,57,799),(0,54,812),(0,43,824),(0,52,848),(0,64,880)],8.5,8,taper=.95,up=(1,0,0)))
    t=ce('Testis.r')*1000; put('cremaster',join(*[T([(-46+i*3,-32,858),(-38+i*2,-58,815),t+[-9+i*1.5,0,8],t+[-5+i,-3,-15],t+[7-i,-2,0],(-22+i,-60,800),(-24+i,-44,846)],1.3,1.1,taper=.8,n=90) for i in range(3)]))
