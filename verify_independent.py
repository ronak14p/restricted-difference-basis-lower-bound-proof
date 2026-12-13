"""Independent direct point evaluation and recursive rational range proof."""
from math import factorial,isqrt
from fractions import Fraction as R
import json,sys
from pathlib import Path
def reject(value):raise ValueError("integer certificate required")
if not __debug__:raise RuntimeError('run without -O')
D=10**24
def cosine(n):
    # Input in billionths, divide by 64. Fixed point series and six doublings.
    assert abs(n)<=64*10**9
    a=n*n
    term=v=D
    for i in range(2,33,2):
        term=(-term*a)//((64*10**9)**2*i*(i-1))
        v+=term
    for i in range(6):v=(2*v*v)//D-D
    return v

def sinc(t):
    # t in units of 1/10000, direct alternating series with remainder
    assert 0<t<=510000
    z=R(t,10000)
    term=tot=R(1)
    for i in range(2,261,2):
        term*=-z*z/(i*(i+1))
        tot+=term
    return tot # even final index i/2, remaining alternating tail negative

def support(row):
    lo,hi,constant,terms=row
    assert all(type(t)==int for t in [lo,hi,constant]) and 0<=lo<hi<=501
    assert -10**9<=constant<=10**9
    assert sum(abs(w) for t,b,w in terms)<5*10**9
    assert sum(w*t*t for t,b,w in terms)<121*10**17
    base=constant*(156036 if constant>=0 else 156035)*10**7
    first=0
    for t,b,w in terms:
        assert all(type(i)==int for i in (t,b,w)) and w>0
        if t==44934:first+=w
        else:
            a=R(43471,100000)+2*sinc(t)
            cap=isqrt((a.numerator*D)//a.denominator)+1
            assert R(cap**2,D)>a
            base+=w*cap
    assert base<=626560000*10**12
    assert base+first*16*10**9<=(626560000+342000*16)*10**12
    # grid step 1/2000, final half step by explicit endpoint
    for j in [*range(-4*hi,4001-4*lo,2),4001-4*lo]:
        lhs=constant*D+sum(w*cosine(b+25*t*j) for t,b,w in terms)
        assert lhs>D*(6100+max(0,10**9-2250*j*j)),(lo,j)

def rectangles(a,b,c,d,depth=0):
    # y in [a,b], q in [c,d]. Direct upper enclosure before clearing p.
    assert depth<45
    L=R(62656,100000)+R(171,500)*a
    H=R(62656,100000)+R(171,500)*b
    p=L-d
    z=H+R(20,37)*d
    h=R(4,75)*(1+R(43,50)*d)/p
    assert p>h and z<R('1.56036')
    ub=(H-c)*z+h*(R('1.56036')-z)+max(0,R(971,4000000)-a*a)*(1+3*d/p)*R(125,2)
    if ub<R(43471,100000)+R(4,75):return 1
    if b-a>d-c:
        m=(a+b)/2
        return rectangles(a,m,c,d,depth+1)+rectangles(m,b,c,d,depth+1)
    m=(c+d)/2
    return rectangles(a,b,c,m,depth+1)+rectangles(a,b,m,d,depth+1)

def modular(B):
    assert len(B)==90 and B[0]==0 and B[-1]==6967
    seen=0
    for j,a in enumerate(B):
        for b in B[:j]:
            assert a>b
            seen|=(1<<(a-b))|(1<<(8011-a+b))
    assert seen==(1<<8011)-2
    marks=sum(1<<(r+offset) for offset in [0,8011,32044,48066] for r in B)
    assert marks.bit_count()==360
    cover=0
    while marks:
        pos=(marks&-marks).bit_length()-1
        cover|=marks>>pos
        marks&=marks-1
    assert (cover+1)&- (cover+1)==1<<49110
    assert R(129600,49109)<R(16384,6166)

def replay():
    obj=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'certificates/witness.json').read_text(),parse_float=reject,parse_constant=reject)
    assert obj['cost']==243471
    assert R('1.56035')**2<R(243471,100000)<R('1.56036')**2
    assert factorial(33)>D and 500*5**6<D//10**15
    assert 2*sinc(44934)<-R('0.43446725')
    for x,bound in [(1000,1200),(40,16),(75,55)]:
        assert cosine(x*4493400)+10**9<D*(1000-bound)//1000
    assert min(R(6,5)/i-R(21,6*i*i) for i in range(4,4000))>R(971,4000000)
    assert all(k*k*100000>243471*n for n,k in [(1,2),(2,3),(3,3)])
    assert R('0.43471')+R(4,75)-R(971,4000000)*R(125,2)>R('1.56036')*R(3,10)
    for a,sign in [(44934,-1),(44935,1)]:
        diff=sinc(a)-R(cosine(a*100000),D)
        assert -sign*diff>R(1,10**10)
    assert 21722**2*(10000**2+44935**2)<10**18<21724**2*(10000**2+44934**2)
    assert 4224**2*121722<21722*10**8 and 4225**2*121724>21724*10**8
    assert 4224*1000>731*5776
    # Clear the squared amplitude scale 10**8 and denominator 121722/10**5.
    h_max=R(21724,100000)
    for u,f in [(R(8,100),h_max**2),(R(1,10),h_max*(1-4*R(21722,100000)**2)/3)]:
        assert (4224+5776*u)**2*121722 > 10**13*(h_max+f)
    assert 4*(191**2-540*269)+3*731*269>500*269
    assert R(1,2*36)*R(50,3)**2-2>R(37,20)
    assert 626560+342*16<633000 and 62656*(625-36)>59000*625
    assert 1600*(1+R(100,177))<2601
    assert 1600*10**6<3*(3600-2601)*(10**6-36*91**2)
    assert 3*(10**6-36*126**2)>10**6 and 16*933<55*300
    print('PASS finite cutoffs and trig bounds')
    print('PASS adaptive cells',rectangles(R(0),R(2,125),R(0),R(1,3)))
    rows=obj['kernels']
    assert rows[0][0]==0 and rows[-1][1]>=501
    for j,row in enumerate(rows):
        if j:assert row[0]==rows[j-1][1]
        support(row)
    assert len(obj['historical'])==4
    for B,m,n in zip(obj['historical'],[651,757,871,993],[4064,4713,5416,6166]):
        assert len(B)*(len(B)-1)==m-1 and B==sorted(set(B)) and B[0]==0
        acc=sum(1<<((x-y)%m) for x in B for y in B if x!=y)
        assert acc==2**m-2 and B[-1]==7*m-n-1
        A=sum(1<<(m*j+x) for x in B for j in (0,1,4,6))
        mask=0
        for j in range(A.bit_length()):
            if A>>j&1:mask|=A>>j
        assert mask%(2**(n+2))==2**(n+1)-1 and 3*A.bit_count()**2<8*n
    print('PASS historical cyclic and interval witnesses')
    modular(obj['singer'])
    print('PASS direct kernel grid and modular bitsets')
    for i in range(1,13):
        alt=obj['singer'].copy()
        alt[i]-=1
        try:modular(alt)
        except AssertionError:print('REJECT displaced mark',i)
        else:raise ValueError('invalid witness accepted')
    for row in rows:
        try:support([*row[:2],-900000000,row[3]])
        except AssertionError:print('REJECT lowered kernel',row[0])
        else:raise ValueError('invalid kernel accepted')
    print('PASS 243471/100000 restricted, 129600/49109 unrestricted upper')
if __name__=='__main__':replay()
