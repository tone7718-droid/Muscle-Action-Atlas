import csv,os,re
D=os.path.dirname(os.path.abspath(__file__))
# TA2 목록 파일의 오타를 바로잡은 이름
FIX={'flexor-digitorum-superficialis':('Flexor digitorum superficialis','Flexor superficialis digitorum'),'flexor-digiti-minimi-pedis':('Flexor digiti minimi of foot','Flexor digiti minimi pedis'),'lateral-cricoarytenoid':('Lateral crico-arytenoid muscle','Musculus cricoarytenoideus lateralis')}
def load():
    ta={}
    for l in open(os.path.join(D,'ta2_muscles.csv'),encoding='utf8'):
        p=l.rstrip('\n').split(';'); ta[p[0]]=p[1:]
    out=[]
    for f,reg in (('m_head','머리·목'),('m_upper','팔·어깨'),('m_trunk','몸통'),('m_lower','다리')):
        sec=''
        for l in open(f'{D}/{f}.txt',encoding='utf8'):
            l=l.strip()
            if not l or l[0]=='#': continue
            if l[0]=='@': sec=l[1:];continue
            p=l.split('|'); assert len(p)==12,(len(p),l)
            o=dict(x.split('=',1) for x in p[11].split(';') if x)
            en,la=ta.get(p[1],[None,None])[:2] if p[1] in ta else ('Puborectalis muscle','Musculus puborectalis')
            en,la=FIX.get(p[0],(en,la)); acts=[dict(code=a) if ':' not in a or a.startswith('soft:') and a.count(':')==1 else dict(code=a.rsplit(':',1)[0],view=a.rsplit(':',1)[1]) for a in p[10].split(',')]
            for a in acts:
                if '/' in a['code']: a['code'],a['fib']=a['code'].split('/')
                if '/' in a.get('view',''): a['view'],a['fib']=a['view'].split('/')
            out.append(dict(id=p[0],ta2=p[1],ko=p[2],old=p[3],en=re.sub(r' \((part of )?muscular system\)','',en),la=re.sub(r' \((part of )?muscular system\)','',la),region=reg,section=sec,origin=p[4],insertion=p[5],nerve=p[6],mesh=p[7].split(';'),o=p[8].split(','),i=p[9].split(','),acts=acts,opt=o))
    return out
