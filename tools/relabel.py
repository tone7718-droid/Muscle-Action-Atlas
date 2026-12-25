"""3D 모형 없이, 만들어진 클립의 아래쪽 작용 이름만 바꾼다.  python tools/relabel.py <클립 id>
이름은 data/motions.py 에서 읽는다. GIF, MP4, 첫 화면 그림을 함께 고친다."""
import sys,os,shutil,subprocess,tempfile
import numpy as np
from PIL import Image,ImageDraw,ImageFont
R=os.path.dirname(os.path.abspath(__file__))+'/..'; sys.path.insert(0,R+'/data')
from motions import M
i=sys.argv[1]; code=next(c for c in M if c.replace('.','-')==i.split('--')[1]); cap=M[code]['ko']
g=Image.open(f'{R}/gif/{i}.gif'); W,H=g.size; fr=[]; dur=[]
for k in range(g.n_frames): g.seek(k); dur.append(g.info['duration']); fr.append(g.convert('RGB'))
BOT=58; y0=H-BOT; h=34; w=W-140; f=ImageFont.truetype(R+'/engine/Pretendard-Bold.ttf',19)
s=Image.new('RGB',(w,h),(243,246,251)); d=ImageDraw.Draw(s); assert d.textlength(cap,f)<w-14; d.text((14,8),cap,(24,95,210),font=f)
for x in fr: x.paste(s,(0,y0))
mt=Image.new('RGB',(W*3,H)); [mt.paste(fr[j],(W*n,0)) for n,j in enumerate((0,len(fr)//4,len(fr)//2))]
pal=mt.quantize(128,method=Image.Quantize.MEDIANCUT,dither=Image.Dither.NONE); pv=None; q=[]
for x in fr:
    a=np.asarray(x).astype(np.int16); same=np.zeros(a.shape[:2],bool) if pv is None else np.abs(a-pv).max(2)<9
    pv=a.copy() if pv is None else np.where(same[...,None],pv,a); k=np.asarray(x.quantize(palette=pal,dither=Image.Dither.NONE)).copy(); k[same]=255
    z=Image.fromarray(k); z.putpalette((pal.getpalette()+[0]*768)[:768]); q.append(z)
with tempfile.TemporaryDirectory() as t:
    s.save(t+'/s.png')
    subprocess.run(['ffmpeg','-y','-loglevel','error','-i',f'{R}/mp4/{i}.mp4','-i',t+'/s.png','-filter_complex',f'overlay=0:{y0}','-c:v','libx264','-pix_fmt','yuv420p','-crf','21','-preset','slow','-movflags','+faststart',t+'/o.mp4'],check=True); shutil.copyfile(t+'/o.mp4',f'{R}/mp4/{i}.mp4')
q[0].save(f'{R}/gif/{i}.gif',save_all=True,append_images=q[1:],duration=dur,loop=0,optimize=False,disposal=1,transparency=255)
Image.open(f'{R}/gif/{i}.gif').convert('RGB').save(f'{R}/poster/{i}.webp',quality=62,method=6); print(i,cap,len(fr))
