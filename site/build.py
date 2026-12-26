"""data/*.txt 와 만들어진 GIF·MP4 로 muscles.json, 갤러리(index.html), 부위별 문서를 만든다.  python site/build.py <저장소 폴더>"""
import sys,os,json,re
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE+'/../data']
from parse import load; from motions import M; from softs import S
R=sys.argv[1]
REG=[('머리·목','head-neck'),('팔·어깨','upper-limb'),('몸통','trunk'),('다리','lower-limb')]
JK={'abdomen':'배','ankle':'발목관절','atlanto-axial':'고리중쇠관절','atlanto-occipital':'고리뒤통수관절','auricle':'귓바퀴','cervical':'목뼈','costovertebral':'갈비척추관절','diaphragm':'가로막','elbow':'팔꿉관절','eye':'눈','face':'얼굴','finger':'손가락','finger 2':'둘째손가락','finger 5':'새끼손가락','glenohumeral':'어깨관절','hallux':'엄지발가락','hand':'손','hip':'엉덩관절','hyoid':'목뿔뼈','knee':'무릎관절','larynx':'후두','lumbopelvic':'허리골반','middle ear':'가운데귀','pelvic floor':'골반바닥','perineum':'샅','pharynx':'인두','radioulnar':'노자관절','scapulothoracic':'어깨가슴관절','scrotum':'음낭','soft palate':'물렁입천장','spine':'척주','sternoclavicular':'복장빗장관절','subtalar':'목말밑관절','temporomandibular':'턱관절','thumb':'엄지손가락','toe 5':'새끼발가락','toes 2-5':'둘째~다섯째발가락','toes 3-5':'셋째~다섯째발가락','tongue':'혀','wrist':'손목관절'}
MED={'transversus-menti'}
URL='https://muscle-action-atlas.vercel.app/'
SYN={'an.pf':'족저굴곡 저굴','an.df':'족배굴곡 배굴','hip.stab':'트렌델렌버그','scap.up':'상방회전 상회전','scap.down':'하방회전 하회전'}
# 움직임 연결 도감(Movement-Chain-Atlas)의 움직임 id. 오른쪽 근육 기준이라 "같은 쪽"은 오른쪽, "반대쪽"은 왼쪽이다
MOVE={'glenohumeral':('shoulder','flexion extension abduction adduction external-rotation internal-rotation horizontal-abduction horizontal-adduction'),'scapulothoracic':('scapula','elevation depression protraction retraction upward-rotation downward-rotation anterior-tilt posterior-tilt'),'elbow':('elbow','flexion extension'),'hip':('hip','flexion extension abduction adduction external-rotation internal-rotation'),'knee':('knee','flexion extension'),'ankle':('ankle','dorsiflexion plantarflexion'),'subtalar':('ankle','inversion eversion'),'radioulnar':('forearm','pronation supination'),'wrist':('wrist','flexion extension radial-deviation ulnar-deviation'),'cervical':('neck','flexion extension'),'spine':('trunk','flexion extension')}
SIDE={'lateral flexion':'side-bending-right','ipsilateral rotation':'rotation-right','contralateral rotation':'rotation-left'}
NOMOVE={'hip-abdf'}  # 굽힌 자세의 벌림은 시작 자세가 다르다
def movement(mo,motion):
    if motion=='sh-extf': return 'shoulder-extension-from-flexion'
    x=MOVE.get(mo['joint']); d=mo['dir'].replace(' ','-')
    if not x or motion in NOMOVE: return None
    if x[0] in('neck','trunk') and mo['dir'] in SIDE: return x[0]+'-'+SIDE[mo['dir']]
    return x[0]+'-'+d if d in x[1].split() else None
def aliases(ids):
    import fnmatch; al={}
    for l in open(HERE+'/../data/aliases.txt',encoding='utf8'):
        l=l.strip()
        if not l or l[0]=='#': continue
        n,p=l.split('|')
        for q in p.split(','):
            hit=fnmatch.filter(ids,q); assert hit,q
            for i in hit: al.setdefault(i,[]).append(n)
    return al
def export():
    out=[]; miss=[]; AL=aliases([m['id'] for m in load()])
    for m in load():
        A=[]
        for a in m['acts']:
            c=a['code']; mo=S[c[5:]] if c.startswith('soft:') else M[c]; f=f"{m['id']}--{c.replace('.','-').replace(':','-')}"
            for p in (f'gif/{f}.gif',f'mp4/{f}.mp4'):
                if not os.path.exists(f'{R}/{p}'): miss.append(p)
            fib={'ant':'앞섬유','post':'뒤섬유','upper':'위섬유','lower':'아래섬유','long':'긴갈래'}.get(a.get('fib'))
            j=mo['joint'] or 'spine'
            d=dict(id=f,motion=c.replace('soft:','').replace('.','-'),ko=mo['ko'],en=mo['en'],joint=j,joint_ko=JK[j],direction=mo['dir'],gif=f'gif/{f}.gif',mp4=f'mp4/{f}.mp4')
            if fib: d['fibres']=fib
            d['poster']=f'poster/{f}.webp'
            if c in SYN: d['search']=SYN[c]
            if movement(mo,d['motion']): d['movement']=movement(mo,d['motion'])
            A.append(d)
        e=dict(id=m['id'],ta2=m['ta2'],name_ko=m['ko'],name_ko_old=m['old'],name_en=m['en'],name_la=m['la'],region=m['region'],group=m['section'],origin=m['origin'],insertion=m['insertion'],nerve=m['nerve'],model='schematic' if any('proc:' in x for x in m['mesh']) else '3d-atlas',actions=A)
        if m['opt'].get('part'): e['part_of_ta2']=m['opt']['part']
        if m['opt'].get('note'): e['note']=m['opt']['note']
        if m['opt'].get('ref'): e['refs']=[dict(zip(('label','doi'),x.split('>'))) for x in m['opt']['ref'].split(',')]
        if m['id'] in AL: e['search']=' '.join(AL[m['id']])
        out.append(e)
    return out,miss
def readme(n,base,L):
    """README 의 개수를 실제 파일에서 센 값으로 맞춘다"""
    p=R+'/README.md'; t=open(p,encoding='utf8').read()
    t=re.sub(r'\*\*근육 \d+개\*\*, 카드 \d+장, 작용 GIF \*\*\d+개\*\*',f'**근육 {base}개**, 카드 {len(L)}장, 작용 GIF **{n}개**',t)
    for reg,slug in REG:
        X=[m for m in L if m['region']==reg]; t=re.sub(r'(\(docs/'+slug+r'\.md\) \| )\d+ \| \d+',lambda k:f"{k[1]}{len(X)} | {sum(len(m['actions']) for m in X)}",t)
    open(p,'w',encoding='utf8').write(t)
def main():
    L,miss=export(); n=sum(len(m['actions']) for m in L); base=len({m.get('part_of_ta2') or m['ta2'] for m in L})
    ids=[a['id'] for m in L for a in m['actions']]; assert len(set(ids))==len(ids) and len({m['id'] for m in L})==len(L)
    os.makedirs(R+'/docs',exist_ok=True); os.makedirs(R+'/data',exist_ok=True)
    doc=dict(license='CC BY-SA 4.0',counts=dict(cards=len(L),muscles=base,actions=n),muscles=L)
    readme(n,base,L)
    json.dump(doc,open(R+'/data/muscles.json','w',encoding='utf8'),ensure_ascii=False,indent=1)
    open(R+'/data/muscles.js','w',encoding='utf8').write('window.ATLAS='+json.dumps(doc,ensure_ascii=False,separators=(',',':'))+';')
    open(R+'/index.html','w',encoding='utf8').write(open(HERE+'/index.html',encoding='utf8').read().replace('@M@',str(base)).replace('@A@',str(n)).replace('@URL@',URL))
    for reg,slug in REG:
        X=[m for m in L if m['region']==reg]; t=[f'# {reg}','',f'근육 카드 {len(X)}개, 작용 {sum(len(m["actions"]) for m in X)}개. [처음으로](../README.md)','']; g=list(dict.fromkeys(m['group'] for m in X))
        t+=['바로가기: '+', '.join(f'[{x}](#{re.sub(r"[^0-9a-z가-힣 -]","",x.lower()).replace(" ","-")})' for x in g),'']
        for x in g:
            t+=[f'## {x}','']
            for m in X:
                if m['group']!=x: continue
                t+=[f'### {m["name_ko"]}'+(f' ({m["name_ko_old"]})' if m['name_ko_old']!=m['name_ko'] else ''),'',f'*{m["name_la"]}* / {m["name_en"]}','',f'- 이는곳: {m["origin"]}',f'- 닿는곳: {m["insertion"]}',f'- 신경: {m["nerve"]}']+([f'- 참고: {m["note"]}'] if m.get('note') else [])+([f'- 출처: '+', '.join(f"[{r['label']}](https://doi.org/{r['doi'].replace('(','%28').replace(')','%29')})" for r in m['refs'])] if m.get('refs') else [])+(['- 그림: 단순한 도식 모양'] if m['model']=='schematic' else [])+['']
                A=m['actions']
                for i in range(0,len(A),3):
                    B=A[i:i+3]; t+=['| '+' | '.join(a['ko']+(f' · {a["fibres"]}' if a.get('fibres') else '') for a in B)+' |','|'+'---|'*len(B),'| '+' | '.join(f'<img src="../{a["gif"]}" width="260" loading="lazy" alt="{m["name_ko"]}: {a["ko"]}">' for a in B)+' |','']
        open(f'{R}/docs/{slug}.md','w',encoding='utf8').write('\n'.join(t))
    print('카드',len(L),'근육',base,'작용',n,'빠진 파일',len(miss)); print(miss[:6]); 
    for reg,_ in REG: X=[m for m in L if m['region']==reg]; print(reg,len(X),sum(len(m['actions']) for m in X))
    print('도식',sum(m['model']=='schematic' for m in L)); return miss
def posters():
    """첫 화면 그림(webp), 링크 미리보기, 아이콘"""
    from PIL import Image,ImageDraw,ImageFont; os.makedirs(R+'/poster',exist_ok=True)
    for f in os.listdir(R+'/gif'):
        if f.endswith('.gif'):
            q=f'{R}/poster/{f[:-4]}.webp'
            if not os.path.exists(q) or os.path.getmtime(q)<os.path.getmtime(f'{R}/gif/{f}'): Image.open(f'{R}/gif/{f}').convert('RGB').save(q,quality=62,method=6)
    w=Image.new('RGB',(1200,630),(255,255,255)); d=ImageDraw.Draw(w); F=lambda s,k:ImageFont.truetype(f'{HERE}/../engine/Pretendard-{k}.ttf',s)
    for i,n in enumerate(('serratus-anterior--scap-up','gluteus-medius--hip-stab','biceps-brachii--elb-flex')):
        g=Image.open(f'{R}/gif/{n}.gif'); g.seek(11); g=g.convert('RGB').crop((0,68,540,540)); w.paste(g.resize((400,350),Image.LANCZOS),(i*400,230))
    d.text((56,48),'근육 작용 도감',(28,32,44),F(76,'Bold')); L,_=export(); d.text((60,150),f"근육 {len({m.get('part_of_ta2') or m['ta2'] for m in L})}개의 작용 {sum(len(m['actions']) for m in L)}가지를 움직이는 3D 그림으로",(93,102,120),F(36,'Medium')); w.save(R+'/og.png',optimize=True)
    def ic(s):
        k=8; z=Image.new('RGBA',(s*k,s*k),(0,0,0,0)); e=ImageDraw.Draw(z); u=s*k/64; e.rounded_rectangle([0,0,64*u,64*u],14*u,fill=(24,95,210)); e.polygon([(x*u,y*u) for x,y in SP],fill=(255,255,255)); return z.resize((s,s),Image.LANCZOS)
    import math; SP=[(32+9.5*math.sin(t*math.pi/40)*(1 if t<=40 else 1),10+44*(t/40 if t<=40 else 2-t/40)) for t in range(81)]
    ic(180).convert('RGB').save(R+'/apple-touch-icon.png'); ic(32).save(R+'/favicon.ico',sizes=[(32,32)])
    open(R+'/favicon.svg','w').write('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64"><rect width="64" height="64" rx="14" fill="#185fd2"/><path d="M32 10C46 24 46 40 32 54 18 40 18 24 32 10z" fill="#fff"/></svg>')
if __name__=='__main__': posters(); sys.exit(bool(main()))
