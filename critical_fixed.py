"""Independent fixed-point arithmetic for real critical discriminant jets.
No saddle approximation is used here. Inputs: any degree n>=2. Running at
two different precisions checks numerical stability, without interval guarantees.
"""
import sys, math, json
from decimal import Decimal as D, getcontext
Z=(0,)*5

def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def scale(a,c):
    return tuple(x*c for x in a)
def prod(a,b):
    w,x,y,z,v=a
    j,k,l,m,n=b
    return (w*j>>BITS,(w*k+x*j)>>BITS,(w*l+2*x*k+y*j)>>BITS,
            (w*m+3*x*l+3*y*k+z*j)>>BITS,(w*n+4*x*m+6*y*l+4*z*k+v*j)>>BITS)
def divide(a,b):
    w,x,y,z,v=a
    j,k,l,m,n=b
    A=(w<<BITS)//j
    B=((x<<BITS)-k*A)//j
    C=((y<<BITS)-l*A-2*k*B)//j
    E=((z<<BITS)-m*A-3*l*B-3*k*C)//j
    F=((v<<BITS)-n*A-4*m*B-6*l*C-4*k*E)//j
    return A,B,C,E,F
def logarithm(a):
    q=divide(a[1:]+(0,),a)
    return (int((abs(D(a[0]))/UNIT).ln()*UNIT),)+q[:4]
def evaljet(a,x):
    v=Z
    for z in reversed(a):
        v=plus(scale(v,x),z)
    return v

def halfpoly(n):
    odd=n%2
    m=n//2
    result=[Z]*(m+1)
    l,p=[2] if not odd else [1],[-1,1] if odd else [0,1]
    for j in range(m+1):
        # p_0=1 or 2, p_1=x or x-1, p_j=xp_{j-1}-p_{j-2}
        if j==0: poly=[1]
        elif j==1: poly=p
        else:
            v=[0]+p
            for k in range(len(l)): v[k]-=l[k]
            l,p=p,v
            poly=p
        r=-(m-j)*(n-m+j)
        factor=math.comb(n,m-j)
        x=int((D(2*r)/n).exp()*factor*UNIT)
        jet=tuple((x*r**a)>>a for a in range(5))
        for k,z in enumerate(poly):
            if z:result[k]=plus(result[k],scale(jet,z))
    return result

def logdisc(f):
    d=len(f)-1
    logsum=(int(d*D(d).ln()*UNIT),0,0,0,0)
    g=[tuple((j+1)*x//d for x in f[j+1]) for j in range(d)]
    for u in range(d-1,0,-1):
        # f,g are monic, with real, simple, strictly interlaced roots.
        c=sub(f[u],g[u-1])
        r=[sub(sub(f[i],g[i-1] if i else Z),prod(c,g[i])) for i in range(u)]
        coef=r[-1]
        if coef[0]>=0:raise ArithmeticError(('loss of interlacing',u,coef[0]))
        logsum=plus(logsum,scale(logarithm(coef),u))
        f,g=g,[divide(x,coef) for x in r]
    return logsum

def calculate(n,bits):
    global BITS,UNIT
    BITS,UNIT=bits,1<<bits
    getcontext().prec=math.ceil(bits*.302)+24
    f=halfpoly(n)
    S=scale(logdisc(f),2)
    S=plus(S,logarithm(evaljet(f,2)))
    S=plus(S,scale(logarithm(evaljet(f,-2)),1+2*(n%2)))
    # No time dilation in S; convert from s to Z after adding elementary terms.
    N,L=math.comb(n,2),math.comb(n,3)
    e=int((D(4)/n).exp()*UNIT)
    ele=plus(scale(logarithm((e-UNIT,e,e,e,e)),-N),
             (int((D((L+N)*4)/n-n*D(n).ln())*UNIT),(L+N)*UNIT,0,0,0))
    T=plus(S,ele)
    getcontext().prec=55
    Dn=D(n)
    return [D(S[0])/UNIT-n*Dn.ln()]+[D(T[i])/UNIT/(Dn*Dn.sqrt())**i for i in range(1,5)]

if __name__=='__main__':
    path=sys.argv[1]
    for i, x in enumerate(sys.argv[2:]):
        n=int(x)
        a=calculate(n,3*n+192)
        b=calculate(n,4*n+296)
        diff=max(abs(u-v) for u,v in zip(a,b))
        print(n,'cross-precision error',diff,flush=True)
        if diff>D('1e-32'):raise ArithmeticError(diff)
        with open(path,'w' if i == 0 else 'a') as f:
            f.write(json.dumps([n]+list(map(str,b)))+'\n')

