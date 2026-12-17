"""Validate the symbolic word on the half-period orbit enclosure, using all time segments."""
import pickle,json
from flint import arb,acb,ctx
from validated import vstep
from f004_guard import require
ctx.prec=480
p=pickle.load(open('orbit_box.pkl','rb'))
r=arb(2)**-p['r_exp']+arb(2)**-300
# The exact dyadic z0 centre is enclosed by the serialized decimal.
S=[acb(arb(p['v'][0])+arb(0,r)),acb(arb(p['v'][1])+arb(0,r)),acb(arb(p['z0'])+arb(0,arb(2)**-300))]
H=arb(p['v'][2])+arb(0,r);require(H>0,'nonpositive half-period')
N=512;h=H/N; hu=arb(h.upper()); hb=acb(hu/2+arb(0,hu/2))
def side(a):
    require(a>0 or a<0,'endpoint too close to section')
    return 1 if a>0 else -1
word=[];cross=[]
for j in range(N):
    q=vstep(S,hb,80); nxt=vstep(S,acb(h),80)
    a,b=side(S[2].real-27),side(nxt[2].real-27)
    if (q[2].real-27).contains(0):
        fz=(q[0]*q[1]-8*q[2]/3).real
        require(fz>0 or fz<0,'section crossing not certified transverse: '+str(j))
        if a!=b:
            require((fz>0 and a<b) or (fz<0 and a>b),'direction contradiction')
            if a<b:
                x=q[0].real; require(x>0 or x<0,'symbol sign uncertain')
                word.append('B' if x>0 else 'A');cross.append(j)
    else:require(a==b,'missed section crossing')
    S=nxt
half=''.join(word);full=half+half.translate(str.maketrans('AB','BA'))
require(len(full)==4 and min(full[i:]+full[:i] for i in range(4))=='AABB','unexpected word: '+full)
print('CERTIFIED WORD',full,'half upward crossing step indices',cross)
json.dump({'half_word':half,'word':full,'upward_crossing_steps_first_half':cross,'steps':N,'status':'PASS'},open('word_certificate.json','w'),indent=2)
