"""data/*.txt 와 만들어진 GIF·MP4 로 muscles.json, 갤러리(index.html), 부위별 문서를 만든다.  python site/build.py <저장소 폴더>"""
import sys,os,json,re
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE+'/../data']
from parse import load; from motions import M; from softs import S
R=sys.argv[1]
REG=[('머리·목','head-neck'),('팔·어깨','upper-limb'),('몸통','trunk'),('다리','lower-limb')]
JK={'abdomen':'배','ankle':'발목관절','atlanto-axial':'고리중쇠관절','atlanto-occipital':'고리뒤통수관절','auricle':'귓바퀴','cervical':'목뼈','costovertebral':'갈비척추관절','diaphragm':'가로막','elbow':'팔꿉관절','eye':'눈','face':'얼굴','finger':'손가락','finger 2':'둘째손가락','finger 5':'새끼손가락','glenohumeral':'어깨관절','hallux':'엄지발가락','hand':'손','hip':'엉덩관절','hyoid':'목뿔뼈','knee':'무릎관절','larynx':'후두','lumbopelvic':'허리골반','middle ear':'가운데귀','pelvic floor':'골반바닥','perineum':'샅','pharynx':'인두','radioulnar':'노자관절','scapulothoracic':'어깨가슴관절','scrotum':'음낭','soft palate':'물렁입천장','spine':'척주','sternoclavicular':'복장빗장관절','subtalar':'목말밑관절','temporomandibular':'턱관절','thumb':'엄지손가락','toe 5':'새끼발가락','toes 2-5':'둘째~다섯째발가락','toes 3-5':'셋째~다섯째발가락','tongue':'혀','wrist':'손목관절'}
MED={'transversus-menti'}
def export():
    out=[]; miss=[]
    for m in load():
        A=[]
        for a in m['acts']:
            c=a['code']; mo=S[c[5:]] if c.startswith('soft:') else M[c]; f=f"{m['id']}--{c.replace('.','-').replace(':','-')}"
            for p in (f'gif/{f}.gif',f'mp4/{f}.mp4'):
                if not os.path.exists(f'{R}/{p}'): miss.append(p)
            fib={'ant':'앞섬유','post':'뒤섬유'}.get(a.get('fib'))
            j=mo['joint'] or 'spine'
            d=dict(id=f,motion=c.replace('soft:','').replace('.','-'),ko=mo['ko'],en=mo['en'],joint=j,joint_ko=JK[j],direction=mo['dir'],gif=f'gif/{f}.gif',mp4=f'mp4/{f}.mp4')
            if fib: d['fibres']=fib
            A.append(d)
        e=dict(id=m['id'],ta2=m['ta2'],name_ko=m['ko'],name_ko_old=m['old'],name_en=m['en'],name_la=m['la'],region=m['region'],group=m['section'],origin=m['origin'],insertion=m['insertion'],nerve=m['nerve'],model='schematic' if any('proc:' in x for x in m['mesh']) else '3d-atlas',actions=A)
        if m['opt'].get('part'): e['part_of_ta2']=m['opt']['part']
        if m['opt'].get('note'): e['note']=m['opt']['note']
        out.append(e)
    return out,miss
def main():
    L,miss=export(); n=sum(len(m['actions']) for m in L); base=len({m.get('part_of_ta2') or m['ta2'] for m in L})
    ids=[a['id'] for m in L for a in m['actions']]; assert len(set(ids))==len(ids) and len({m['id'] for m in L})==len(L)
    os.makedirs(R+'/docs',exist_ok=True); os.makedirs(R+'/data',exist_ok=True)
    doc=dict(license='CC BY-SA 4.0',counts=dict(cards=len(L),muscles=base,actions=n),muscles=L)
    json.dump(doc,open(R+'/data/muscles.json','w',encoding='utf8'),ensure_ascii=False,indent=1)
    open(R+'/data/muscles.js','w',encoding='utf8').write('window.ATLAS='+json.dumps(doc,ensure_ascii=False,separators=(',',':'))+';')
    open(R+'/index.html','w',encoding='utf8').write(open(HERE+'/index.html',encoding='utf8').read())
    for reg,slug in REG:
        X=[m for m in L if m['region']==reg]; t=[f'# {reg}','',f'근육 카드 {len(X)}개, 작용 {sum(len(m["actions"]) for m in X)}개. [처음으로](../README.md)','']; g=list(dict.fromkeys(m['group'] for m in X))
        t+=['바로가기: '+', '.join(f'[{x}](#{re.sub(r"[^0-9a-z가-힣 -]","",x.lower()).replace(" ","-")})' for x in g),'']
        for x in g:
            t+=[f'## {x}','']
            for m in X:
                if m['group']!=x: continue
                t+=[f'### {m["name_ko"]}'+(f' ({m["name_ko_old"]})' if m['name_ko_old']!=m['name_ko'] else ''),'',f'*{m["name_la"]}* / {m["name_en"]}','',f'- 이는곳: {m["origin"]}',f'- 닿는곳: {m["insertion"]}',f'- 신경: {m["nerve"]}']+([f'- 참고: {m["note"]}'] if m.get('note') else [])+(['- 그림: 단순한 도식 모양'] if m['model']=='schematic' else [])+['']
                A=m['actions']
                for i in range(0,len(A),3):
                    B=A[i:i+3]; t+=['| '+' | '.join(a['ko']+(f' · {a["fibres"]}' if a.get('fibres') else '') for a in B)+' |','|'+'---|'*len(B),'| '+' | '.join(f'<img src="../{a["gif"]}" width="260" loading="lazy" alt="{m["name_ko"]}: {a["ko"]}">' for a in B)+' |','']
        open(f'{R}/docs/{slug}.md','w',encoding='utf8').write('\n'.join(t))
    print('카드',len(L),'근육',base,'작용',n,'빠진 파일',len(miss)); print(miss[:6]); 
    for reg,_ in REG: X=[m for m in L if m['region']==reg]; print(reg,len(X),sum(len(m['actions']) for m in X))
    print('도식',sum(m['model']=='schematic' for m in L)); return miss
if __name__=='__main__': sys.exit(bool(main()))
