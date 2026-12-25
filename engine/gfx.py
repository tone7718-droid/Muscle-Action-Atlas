"""렌더 유틸: 메시 묶음 -> RGB 이미지"""
import numpy as np, ctypes, os
_l=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'raster.so'))
_f=np.ctypeslib.ndpointer(np.float32,flags='C'); _i=np.ctypeslib.ndpointer(np.int32,flags='C')
_l.render.argtypes=[ctypes.c_int,ctypes.c_int,_f,_f,_f,_i,_i,_f,ctypes.c_int,ctypes.c_float,_f,_i,_f]; _l.render.restype=None
SS=2
class Cam:
    """직교 카메라. look: 카메라가 바라보는 방향(월드), up"""
    def __init__(s,look,center,half,up=(0,0,1),W=560,H=560):
        z=-np.array(look,float); z/=np.linalg.norm(z); x=np.cross(up,z); x/=np.linalg.norm(x); y=np.cross(z,x)
        s.R=np.array([x,y,z]); s.c=np.array(center,float); s.half=half; s.W=W; s.H=H
    def proj(s,p,ss=1):
        q=(np.asarray(p)-s.c)@s.R.T; k=s.W/2/s.half*ss
        return np.stack([q[...,0]*k+s.W*ss/2, s.H*ss/2-q[...,1]*k, q[...,2]],-1)
def vnormals(v,f):
    a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]; n=np.cross(b-a,c-a); r=np.zeros_like(v)
    for k in range(3):
        for j in range(3): r[:,j]+=np.bincount(f[:,k],n[:,j],len(v))
    return r/(np.linalg.norm(r,axis=1,keepdims=True)+1e-12)
def render(cam,items,bg=(1,1,1)):
    """items: [(v,f,color(3)|(n,3),alpha,id)]"""
    V=[];N=[];C=[];F=[];I=[];A=[];o=0
    for v,f,c,a,i in items:
        V.append(v);N.append(vnormals(v,f)); C.append(np.broadcast_to(np.asarray(c,np.float32),v.shape)); F.append(f+o); I.append(np.full(len(f),i)); A.append(np.full(len(f),a)); o+=len(v)
    V=np.concatenate(V);N=np.concatenate(N)@cam.R.T
    W,H=cam.W*SS,cam.H*SS
    p=np.ascontiguousarray(cam.proj(V,SS),np.float32); out=np.zeros((H,W,4),np.float32); ids=np.zeros((H,W),np.int32); zb=np.zeros((H,W),np.float32)
    F=np.ascontiguousarray(np.concatenate(F),np.int32)
    _l.render(W,H,p,np.ascontiguousarray(N,np.float32),np.ascontiguousarray(np.concatenate(C),np.float32),F,np.ascontiguousarray(np.concatenate(I),np.int32),np.ascontiguousarray(np.concatenate(A),np.float32),len(F),2*cam.half/W,out,ids,zb)
    a=out[...,3:]; im=out[...,:3]*a+np.asarray(bg,np.float32)*(1-a)
    im=im.reshape(cam.H,SS,cam.W,SS,3).mean((1,3))
    return (im*255+.5).clip(0,255).astype(np.uint8)
