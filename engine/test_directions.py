"""모든 관절 자유도의 방향을 해부학 정의대로 수치로 검사한다 (오른쪽: 바깥=-x, 앞=-y, 위=+z)"""
from run import *
B=body(); J=B.J
def d(q,trk,q0=None): g,p=trackpt(B,trk); return (ap(B.pose({**(q0 or {}),**q})[g],p)-ap(B.pose(q0 or {})[g],p))*1000
LAT,MED,ANT,POST,UP,DN=(-1,0,0),(1,0,0),(0,-1,0),(0,1,0),(0,0,1),(0,0,-1)
H90={'hip.flex':80,'kn.flex':85}; E90={'elb.flex':90}
C=[('어깨 굽힘','sh.flex',40,'hand',ANT,{}),('어깨 폄','sh.flex',-30,'hand',POST,{}),('어깨 벌림','sh.abd',40,'hand',LAT,{}),('어깨 안쪽돌림','sh.irot',40,'hand',MED,E90),('어깨 가쪽돌림','sh.irot',-40,'hand',LAT,E90),('어깨 수평모음','sh.hadd',40,'hand',ANT,{'sh.abd':85}),
('어깨뼈 올림','scap.elev',20,'acromion',UP,{}),('어깨뼈 벌림','scap.prot',15,'infangle',LAT,{}),('어깨뼈 모음','scap.prot',-15,'infangle',MED,{}),('어깨뼈 위쪽돌림','scap.up',30,'infangle',LAT,{}),
('팔꿉 굽힘','elb.flex',40,'hand',ANT,{}),('엎침','fa.pron',80,'thumb',ANT,{}),('엎침 끝','fa.pron',150,'thumb',MED,{}),('손목 굽힘','wr.flex',40,'hand',ANT,{}),('손목 노쪽','wr.rad',20,'hand',LAT,{}),('손가락 굽힘','f.mcp',50,'f3',ANT,{}),('둘째손가락 벌림','f2.abd',15,'f2',LAT,{}),('다섯째손가락 벌림','f5.abd',-20,'f5',MED,{}),('엄지 손바닥쪽벌림','th.pabd',35,'thumb',ANT,{}),('엄지 굽힘','th.flex',25,'thumb',MED,{}),('엄지 폄','th.flex',-25,'thumb',LAT,{}),
('엉덩 굽힘','hip.flex',40,'ankle',ANT,{}),('엉덩 벌림','hip.abd',30,'ankle',LAT,{}),('엉덩 안쪽돌림(발은 바깥으로)','hip.irot',30,'ankle',LAT,{'kn.flex':90}),('엉덩 가쪽돌림(발은 안으로)','hip.irot',-30,'ankle',MED,{'kn.flex':90}),('굽힌 엉덩관절 벌림','hip.hadd',-30,'knee',LAT,H90),
('무릎 굽힘','kn.flex',60,'heel',POST,{}),('정강뼈 안쪽돌림','kn.irot',20,'toe',MED,{}),('발등굽힘','an.df',20,'toe',UP,{}),('발바닥굽힘','an.df',-30,'toe',DN,{}),('안쪽번짐(발 안쪽 들림)','st.inv',20,'hallux',MED,{}),('발가락 굽힘','t.mtp',30,'toe',DN,{}),('엄지발가락 벌림','ha.abd',15,'hallux',MED,{}),('새끼발가락 벌림','t5.abd',-20,'t5',LAT,{}),
('몸통 굽힘','tr.flex',30,'sternum',ANT,{}),('몸통 오른쪽 굽힘','tr.lat',25,'shoulderR',DN,{}),('몸통 오른쪽 돌림','tr.rot',30,'sternum',LAT,{}),('목 굽힘','nk.flex',30,'nose',DN,{}),('목 오른쪽 굽힘','nk.lat',30,'vertex',LAT,{}),('머리 오른쪽 돌림','nk.rot',40,'nose',LAT,{}),('갈비뼈 올림(앞)','rib.up',12,'xiphoid',UP,{}),('갈비뼈 올림(옆)','rib.up',12,'rib7',UP,{}),
('턱 벌림','jaw.open',20,'chin',DN,{}),('턱 내밀기','jaw.prot',8,'chin',ANT,{}),('턱 왼쪽(대측)','jaw.lat',8,'chin',MED,{}),('목뿔뼈 올림','hy.up',10,'hyoid',UP,{}),
('눈 올림','eye.up',25,'pupil',UP,{}),('눈 모음','eye.add',25,'pupil',MED,{}),('눈 안쪽돌림(12시가 코쪽)','eye.int',15,'iris12',MED,{}),('눈꺼풀 올림','lid.up',20,'lid',UP,{}),('성대 벌림','ar.yaw',-25,'vocal.r',LAT,{}),('성대 모음','ar.yaw',15,'vocal.r',MED,{}),('반지연골 앞 올림','cr.tilt',12,'cricarch',UP,{})]
bad=0
for n,k,v,t,ax,q0 in C:
    x=d({k:v},t,q0); c=x@np.array(ax); ok=c>0.5*np.linalg.norm(x)*.8 and c>.3; bad+=not ok
    print('OK ' if ok else 'BAD',n,x.round(1))
print(len(C)-bad,'/',len(C)); sys.exit(bad>0)
