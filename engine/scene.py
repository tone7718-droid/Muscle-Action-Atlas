"""동작 하나를 받아 카메라·뼈·화살표를 정하고 클립을 만든다"""
from clip import *
R_ARM=['clav.r','scap.r','hum.r','uln.r','rad.r','hand.r','mc4.r','mc5.r','mc1.r','p1.r','d1.r']+[f'{a}{k}.r' for k in range(2,6) for a in 'pmd']
R_LEG=['fem.r','pat.r','tib.r','tal.r','foot.r','tp1.r','td1.r']+[f't{a}{k}.r' for k in range(2,6) for a in 'pmd']
AX=SPINE+['pelvis','sternum','skull','mandible','hyoid','thyroid','cricoid','aryt.r','aryt.l']+[f'rib{i}.{d}' for i in range(1,13) for d in 'rl']
SHOW=dict(arm=AX+R_ARM+['clav.l','scap.l'],fore=['hum.r','uln.r','rad.r']+R_ARM[5:],shortfore=['hum.r','uln.r','rad.r']+R_ARM[5:],hand=['uln.r','rad.r']+R_ARM[5:],leg=['pelvis','L5','L4','L3','L2','L1','T12']+R_LEG,shank=['fem.r']+R_LEG[1:],foot=['tib.r']+R_LEG[3:],trunk=AX+['clav.r','clav.l','scap.r','scap.l','hum.r','hum.l','fem.r','fem.l'],head=AX+['clav.r','clav.l','scap.r','scap.l','hum.r','hum.l'],skull=['skull','mandible','hyoid','C1','C2','C3','C4'])
ALIAS=dict(obt=(.15,-1,-.55),medarm=(-.8,.75,-.1),jawinf2=(.25,.75,1),post2=(.35,-1,.12),hipin=(-.35,1,-.2),jawinf=(.75,.7,.75),antmed2=(-.12,1,-.05),medv=(-1,.35,-.05),med2=(-.55,1,-.05),inflat=(.45,.3,1),postmed=(-.75,-1,-.05))
def trackpt(B,k):
    J=B.J; V=B.V
    def tip(b,ref): v=V(b); return v[((v-ref)**2).sum(1).argmax()]
    ex=lambda n,ax,sg:(lambda v:v[(v[:,ax]*sg).argmax()])(V(n))
    if k=='hand': return 'd3.r',tip('Distal phalanx of third finger of hand.r',J['wr.r'])
    if k[0]=='f' and k[1:].isdigit(): return f'd{k[1]}.r',tip(f'Distal phalanx of {ORD[int(k[1])-1].lower()} finger of hand.r',J['wr.r'])
    if k[0]=='t' and k[1:].isdigit(): return f'td{k[1]}.r',tip(f'Distal phalanx of {ORD[int(k[1])-1].lower()} finger of foot.r',J['an.r'])
    if k[0]=='@': g=k[1:]; v=B.gv(g); return g,v[(v[:,2]-3*abs(v[:,0]-v[:,0].mean())).argmax()]
    if k=='elbow': return 'hum.r',J['elb.r']+[0,.02,-.01]
    if k=='thumb': return 'd1.r',tip('Distal phalanx of first finger of hand.r',J['wr.r'])
    if k=='toe': return 'td2.r',tip('Distal phalanx of second finger of foot.r',J['an.r'])
    if k=='hallux': return 'td1.r',tip('Distal phalanx of first finger of foot.r',J['an.r'])
    if k=='knee': return 'fem.r',ex('Patella.r',1,-1)
    if k=='ankle': return 'tib.r',J['an.r']
    if k=='heel': return 'foot.r',ex('Calcaneus.r',1,1)
    if k=='chin': v=V('Mandible'); return 'mandible',v[(-v[:,1]-abs(v[:,0])-.4*v[:,2]).argmax()]
    if k=='nose': return 'skull',ex('Nasal bone.r',1,-1)
    if k=='clivus': v=V('Occipital bone'); return 'skull',v[(v[:,1]).argmin()]
    if k=='mast': return 'skull',ex('Temporal bone.r',2,-1)
    if k=='asis': v=V('Hip bone.r'); return 'pelvis',v[(-v[:,1]+.8*v[:,2]).argmax()]
    if k=='crestl': return 'pelvis',ex('Hip bone.l',2,1)
    if k=='occ': return 'skull',ex('Occipital bone',1,1)
    if k=='vertex': return 'skull',ex('Parietal bone.r',2,1)
    if k=='sternum': return 'sternum',ex('Manubrium of sternum',1,-1)
    if k=='xiphoid': return 'sternum',ex('Body of sternum',2,-1)
    if k=='acromion': return 'scap.r',J['ac.r']+[-.01,0,.012]
    if k=='infangle': return 'scap.r',ex('Scapula.r',2,-1)
    if k=='shoulderL': return 'clav.l',J['ac.l']
    if k=='shoulderR': return 'clav.r',J['ac.r']
    if k=='crest': return 'pelvis',ex('Hip bone.r',2,1)
    if k.startswith('rib'): return k+'.r',ex(ORD[int(k[3:])-1]+' rib.r',0,-1)
    if k=='hyoid': return 'hyoid',ex('Hyoid bone',1,-1)
    if k=='thyroidpt': return 'thyroid',ex('Thyroid cartilage',1,-1)
    if k=='pupil': return 'eye.r',ex('Cornea.r',1,-1)+[0,-.004,0]
    if k=='iris12': return 'eye.r',J['eye']+[0,-.0095,.0095]
    if k=='lid': return 'lid.r',ex('Superior tarsus.r',1,-1)
    if k.startswith('vocal'): v=V('Arytenoid cartilage.'+k[-1]); return 'aryt.'+k[-1],v[(-v[:,1]-.5*v[:,2]).argmax()]
    if k.startswith('aryt'): return k,ex('Arytenoid cartilage.'+k[-1],2,1)
    if k=='cricarch': return 'cricoid',ex('Cricoid cartilage',1,-1)
    raise KeyError(k)
CARTG={}
def carts(B,T,shown,moving,clip=None):
    out=[]
    for n in B.cart:
        i=[o.lower() for o in ORD].index(n.split(' of ')[1].split(' ')[0])+1; d=n[-1]; g=f'rib{i}.{d}'
        if g not in shown: continue
        if n not in CARTG: CARTG[n]=Mus(B,[n],[g],['sternum'],nopath=True,smooth=30)
        m=CARTG[n]; f=m.f
        if clip: f=f[m.v[f][:,:,clip[0]].mean(1)*clip[1]>clip[2]*clip[1]]
        if len(f): out.append((dqs(m.v,m.W,[T[x] for x in m.g]).astype(np.float32),f,g in moving or 'sternum' in moving))
    return out
def build(B,mus,mo,N=12,only=None,aux=(),ghost=(),hide=()):
    q0=mo.get('q0',{}); q1=mo['q1']; show=SHOW[mo['show']] if isinstance(mo['show'],str) else mo['show']
    hide=set(mo.get('hide',()))|set(hide); show=[g for g in show if g in B.bones and g not in hide]; clip=mo.get('clip'); only_=mo.get('only')
    mix=lambda e:{k:(q0.get(k,0)*(1-e)+q1.get(k,q0.get(k,0))*e if k!='_fix' else q1.get(k,q0.get(k))) for k in {**q0,**q1}}
    E=[ease(i/(N-1)) for i in range(N)]; TT=[B.pose(mix(e)) for e in E]; A,Z_=TT[0],TT[-1]
    def mvd(g): p=B.gv(g)[::20]; return np.linalg.norm(ap(A[g],p)-ap(Z_[g],p),axis=1).max()
    mx=max(mvd(g) for g in show); moving={g for g in show if mvd(g)>max(.0004,min(.0025,mx*.04))}
    look=mo['view']; look=ALIAS.get(look) or VIEW.get(look) if isinstance(look,str) else look
    vh=H-TOP-BOT; cam=gfx.Cam(look,(0,0,0),1,W=W,H=vh); pts=[]
    for g in mo['focus']:
        if isinstance(g,tuple): c,r=g; pts.append(np.array([c-r,c+r,c+[r,-r,0],c+[-r,r,0]]))
        elif g in B.bones: pts+=[ap(T[g],B.gv(g)[::7]) for T in (A,TT[N//2],Z_)]
    pts+=[m.at(T,0) for m in mus for T in (A,Z_)]
    tr_=mo.get('track'); trs=[tr_] if isinstance(tr_,str) else (tr_ or []); path=[]
    for k in trs: g,p=trackpt(B,k); path.append(np.array([ap(T[g],p) for T in TT]))
    if not mo.get('zoom') and not mo.get('nofit'): pts+=path
    P=np.concatenate(pts)@cam.R.T; lo,hi=P.min(0),P.max(0); c=(lo+hi)/2
    half=max((hi[0]-lo[0])/2,(hi[1]-lo[1])/2*W/vh)*mo.get('pad',1.1); cam=gfx.Cam(look,cam.R.T@c,half,W=W,H=vh)
    fr=[]
    for i in (range(N) if only is None else only):
        T=TT[i]; ex=[]
        for m in aux: ex.append((dqs(m.v,m.W,[T[x] for x in m.g]).astype(np.float32),m.f,(.96,.93,.80),1.))
        im=Image.fromarray(gfx.render(cam,draw(B,cam,show,T,mus,E[i],moving,ex,carts(B,T,show,moving,clip) if any(g.startswith('rib') for g in show) else None,only_,ghost,clip)))
        for p in path: arrow(im,cam.proj(p),E[i])
        fr.append((im,E[i]))
    rep=[(m.length(m.deform(A)),m.length(m.deform(Z_))) for m in mus]
    return fr,rep
