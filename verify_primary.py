"""Exact certificate replay by rotations and Bernstein subdivision."""
import sys,json,copy
from pathlib import Path
from fractions import Fraction as F
from math import factorial,isqrt
def reject(value):raise ValueError("integer certificate required")
if not __debug__: raise SystemExit('assertions required')
Q=10**30
def trig(x,s=0):
    # Taylor through degree 239, scaled floor
    assert abs(x)<=52 and abs(x)**240*Q<factorial(240)
    v=F(0)
    for j in range(239 if s else 238,-1,-2):
        v=F(1,factorial(j))-x*x*v
    return (v*(x if s else 1)*Q)//1

def kernel(row):
    l,h,b,terms=row
    assert 0<=l<h<=501 and abs(b)<=10**9 and len(terms)<=20
    start=-4*h
    line=[b*Q]*(4002+4*(h-l))
    bound=F(b)*F('1.56036' if b>=0 else '1.56035')
    slope=curv=0
    for u,v,w in terms:
        assert 0<u<=510000 and abs(v)<7*10**9 and 0<w<2*10**9
        t=F(u,10000)
        if u==44934:slope+=w
        else:
            square=F('.43471')+2*F(trig(t,1)+2,Q)/t
            bound+=w*F(isqrt(int(square*Q**2))+1,Q)
        curv+=w*t*t
        a=t*start/4000+F(v,10**9)
        c,s=trig(a),trig(a,1)
        m,n=trig(t/4000),trig(t/4000,1)
        for j in range(len(line)):
            line[j]+=w*c
            c,s=(c*m-s*n)//Q,(s*m+c*n)//Q
    assert curv<=120*10**9
    for y in [0,F('.016')]:
        assert bound+y*slope<=(F('.62656')+F('.342')*y)*10**9
    # 2e-6 margin includes rotation drift and interpolation
    for j,z in enumerate(line,start):
        assert z>=Q*(2000+max(0,10**9-2250*j*j)),(l,j)
    return h

def poly(y,q):
    u=F('.62656')+F('.342')*y
    p=u-q
    z=u+q/F('1.85')
    return (F('.43471')+F(4,75))*p-p*p*z-F(4,75)*(1+F('.86')*q)*(F('1.56036')-z)-(F('.00024275')-y*y)*(p+3*q)/F('.016')

def scalar():
    # cubic Bernstein coefficients from values at 0,1/3,2/3,1
    def convert(a,b,c,d):
        return a,(-5*a+18*b-9*c+2*d)/6,(2*a-9*b+18*c-5*d)/6,d
    for i in range(8):
        for j in range(16):
            cols=[convert(*(poly(F(3*i+k,1500),F(3*j+m,144)) for k in range(4))) for m in range(4)]
            assert min(v for col in zip(*cols) for v in convert(*col))>0,(i,j)

def basis(B):
    assert len(B)==90 and B==sorted(set(B)) and min(B)==0 and max(B)==6967
    assert len({(a-b)%8011 for a in B for b in B})==8011
    A=[a*8011+b for a in (0,1,4,6) for b in B]
    D={a-b for a in A for b in A}
    assert all(i in D for i in range(49110)) and 49110 not in D
    assert 360**2*6166<128**2*49109

def main():
    data=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'certificates/witness.json').read_text(),parse_float=reject,parse_constant=reject)
    assert data['cost']==243471
    theta=F('4.4934')
    assert -2*F(trig(theta,1)+2,Q)/theta>F('.43446725')
    assert trig(theta)+2<-Q//5
    assert 1-F(trig(theta*F('.04'))+2,Q)>F('.016')
    assert 1-F(trig(theta*F('.075'))+2,Q)>F('.055')
    assert F('1.56036')**2>F('2.43471')>F('1.56035')**2
    assert (F('.43471')+F(4,75)-F('.00024275')/F('.016'))>F('.30')*F('1.56036')
    for n in range(1,4000):
        if n<4:
            k=1
            while k*(k-1)<2*n:k+=1
            assert k*k>F('2.43471')*n
        else: assert F('2.43446725')+F('1.2')/n-theta**2/(6*n*n)>F('2.43471')>F('1.56035')**2
    for t,sg in [(F('4.4934'),-1),(F('4.4935'),1)]:
        assert -sg*(trig(t,1)-t*trig(t))>20
    for t,h,b,sg in [(F('4.4934'),F('.21724'),F('.4225'),1),(F('4.4935'),F('.21722'),F('.4224'),-1)]:
        assert sg*((1+t*t)*h*h-1)>0 and sg*((1+h)*b*b-h)>0
    assert F('.4224')/F('.5776')>F('.731')
    # Upper bounds for (h0 + sinc(j*alpha))/(1+h0), j = 2, 3.
    lo,hi=F('.21722'),F('.21724')
    assert (F('.4224')+F('.5776')*F('.08'))**2 > (hi+hi**2)/(1+lo)
    assert (F('.4224')+F('.5776')*F('.1'))**2 > (hi+hi*(1-4*lo**2)/3)/(1+lo)
    assert 4*(F('.191')**2/F('.269')-F('.54'))+3*F('.731')>F('.5')
    r,S,K=F('.04'),F('.06'),36
    assert 2*(1/(4*S*S)-K)/K>F('1.85')
    assert F('.62656')+F('.342')*F('.016')<F('.633')
    assert F('.62656')*(1-K*r*r)>F('.59')
    assert r*r*(1+F(1,3)/F('.59'))<F('.051')**2
    assert r*r/(S*S-F('.051')**2)<3*(1-K*F('.091')**2)
    assert 3*(1-K*F('.126')**2)>1
    assert F('.016')*(1+F('.633')/F('.30'))<F('.055')
    scalar()
    print('PASS small spans, Fourier constants and 128 Bernstein cells')
    end=0
    for row in data['kernels']:
        assert row[0]==end
        end=kernel(row)
    assert end==501
    assert len(data['historical'])==4
    for B,q,n in zip(data['historical'],[25,27,29,31],[4064,4713,5416,6166]):
        m=q*q+q+1
        assert len(B)==q+1 and min(B)==0 and max(B)==7*m-n-1
        assert len({(x-y)%m for x in B for y in B})==m
        A=[m*i+x for i in [0,1,4,6] for x in B]
        D={x-y for x in A for y in A}
        assert set(range(n+1))<=D and n+1 not in D
        assert 3*len(A)**2<8*n
    print('PASS historical spans 4064 4713 5416 6166')
    basis(data['singer'])
    print('PASS support kernels and 360^2/49109 unrestricted witness')
    tests=[]
    for i in range(6):
        for b in [-10**9,10**9]:
            row=copy.deepcopy(data['kernels'][i]);row[2]=b
            tests.append((kernel,row))
    for j in (1,20,87):
        B=data['singer'][:];B[j]+=1
        tests.append((basis,B))
    for i,(fn,item) in enumerate(tests):
        try:fn(item)
        except AssertionError:print('REJECT',i+1)
        else:raise AssertionError('accepted mutation')
    print('PASS restricted |A|^2 > 243471 n / 100000')
if __name__=='__main__':main()
