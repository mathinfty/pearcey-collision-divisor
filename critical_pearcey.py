"""Independent critical constants from phase integrals and individual Pearcey roots.
Run with mpmath. All numbers are numerical diagnostics, not enclosures.
"""
import sys,json,math
import mpmath as mp
m=mp.mpf
mp.mp.dps=74
pi=+mp.pi
c=mp.sqrt(3)/(8*pi)
Kstar=-7*c/12
Jstar=mp.log(mp.sqrt(3)/2)-pi/(6*mp.sqrt(3))
alpha=[1/(16*mp.sqrt(c)),-m(3)/64,3*mp.sqrt(c)/256,3*c/256]
beta=[mp.sqrt(c)*(mp.sqrt(3)*pi+9)/72,c/64]

def continuum(order):
    mp.mp.dps=70
    root=mp.findroot(lambda x:x-mp.coth(x),1)
    points,weights=mp.gauss_quadrature(order,'legendre')
    integrals=[m(0)]*9
    for node,weight in zip(points,weights):
        z=(1+node)*pi/4
        a=root*mp.sin(z)
        b=mp.sqrt(2*a*mp.coth(2*a)-a*a-1)
        A=a+1j*b
        D=2/(1-A*A)-2
        G=A*A/4
        S=mp.log(2)-mp.log(1-A*A)/2-A*A/2
        v=S.imag/pi
        b_a=(mp.coth(2*a)-2*a/mp.sinh(2*a)**2-a)/b
        jac=a/(2*pi)*(D*(1+1j*b_a)).imag*root*mp.cos(z)
        A1=a/(2*D)
        a1,b1=A1.real,A1.imag
        D1=4*A*A1/(1-A*A)**2-m(1)/2
        A2=(a1/2-D1*A1)/D
        a2,b2=A2.real,A2.imag
        D2=4*((A1**2+A*A2)/(1-A*A)**2+4*(A*A1)**2/(1-A*A)**3)
        A3=(a2/2-2*D1*A2-D2*A1)/D
        b3=A3.imag
        G1=-m(1)/16+A*A1/2
        G2=m(1)/32+(A1**2+A*A2)/2
        H=mp.arg(G)
        H1=(G1/G).imag
        H2=(G2/G-(G1/G)**2).imag
        Y=H/a
        Y1=(H1-a1*Y)/a
        Y2=(H2-a2*Y-2*a1*Y1)/a
        B=mp.log(a/mp.sqrt(4*abs(G)))
        Av=2j*pi/(a*D)
        gv=A*Av/(2*G)
        Bv=Av.real/a-gv.real/2
        psi=-H/(2*pi)
        psiv=-gv.imag/(2*pi)
        Rv=-pi*b/a
        Rvv=-pi*(Av.imag/a-b*Av.real/a**2)
        S3=-A*(1-A*A)/4
        S4=-(1-A*A)*(1-3*A*A)/8
        g=S4/(8*G**2)+5*S3**2/(24*G**3)
        J=B-psi*Rv
        K=g.real+psiv-psi*Bv+(psi*psiv-g.imag/pi)*Rv+psi**2*Rvv/2
        vals=[S.real,J,K-Kstar/v,b*b/4,b*b1/2,(b1*b1+b*b2)/2,
              (3*b1*b2+b*b3)/2-alpha[3]/v,-b*Y1,-b1*Y1-b*Y2-beta[1]/v]
        for i,value in enumerate(vals):
            integrals[i]+=value*jac*weight*pi/4
    R,J,K,I0,I1,I2,I3,B0,B1=integrals
    K-=Kstar*mp.log(2)
    I3-=alpha[3]*mp.log(2)
    B1-=beta[1]*mp.log(2)
    return [2*R-m(1)/2,2*J,-pi/(12*mp.sqrt(3))+2*K,
            m(1)/24+4*I0,-m(1)/8+4*B0,0,
            m(1)/32+4*I1,-m(1)/32+4*B1,-m(1)/64+4*I2,0,m(3)/256+4*I3]

def pearcey(k):
    mp.mp.dps=math.ceil(2.6*(k+1))+55
    c3=mp.sqrt(3)
    q0=2*mp.pi*(k+m(2)/3)/(3*c3)
    w=m(16)/3*(3*q0/4)**m('0.75')
    C=[mp.sqrt(2/mp.pi)/2*(m(3)/4)**m('.25')*mp.gamma(m('.25')),
      -mp.sqrt(2/mp.pi)/4*(m(3)/4)**m('.75')*mp.gamma(m('.75'))]
    for j in range(16*(k+1)+80):
        C.append(C[j]*3/(16*(2*j+4)*(2*j+3)*(2*j+2)))
    for it in range(12):
        t=w*w
        F,Fx,Fxx=C[-1],m(0),m(0)
        for coeff in reversed(C[:-1]):
            Fxx=t*Fxx+2*Fx
            Fx=t*Fx+F
            F=t*F+coeff
        Fw,Fww=2*w*Fx,2*Fx+4*t*Fxx
        if abs(F/Fw)<m('1e-39'):break
        w-=F/Fw
    else: raise ArithmeticError('Pearcey Newton iteration failed')
    assert abs(4*(3*w/16)**(m(4)/3)/3-q0)<m('.5')
    assert (-1)**(k+1)*Fw>0
    p=Fww/(2*Fw)
    c0=m(3)/16
    a=-c0*w/4-2*p**3
    b=-3*c0*p/4-6*p**2*a
    d=-5*c0*a/4-12*p*a**2-6*p**2*b
    k0=m(k)
    k1=k0+1
    L=mp.log(k1/k0) if k else m(0)
    A=mp.sqrt(k1)-mp.sqrt(k0)
    B=k1**m('1.5')-k0**m('1.5')
    res=[mp.log(abs(Fw))+pi/c3*(k+m('0.5'))-Jstar-Kstar*L,
         p*p-2*alpha[0]*B/3-2*beta[0]*A,
         2*p*a-alpha[1]-beta[1]*L,
         2*a*a+2*p*b-2*alpha[2]*A,
         6*a*b+2*p*d-alpha[3]*L]
    mp.mp.dps=50
    return res

def show(name,z):
    print(name,' '.join(mp.nstr(x,26) for x in z),flush=True)

def extrapolate(rows,offset):
    # each row gives N dyadic residual sum, omitting k>=N, with a Taylor tail.
    sums=[]
    for j in range(5):
        exponent=[1,m('.5'),1,m('.5'),1][j]
        # use distinct nodes powers in (1/N), starting at N^(-exponent)
        inds=list(range(len(rows)-offset,len(rows)))
        T=mp.matrix([[1 if i==0 else (m(1)/rows[k][0])**(exponent+i-1)
                      for i in range(offset)] for k in inds])
        rhs=mp.matrix([rows[k][j+1] for k in inds])
        sums.append(mp.lu_solve(T,rhs)[0])
    return sums

if __name__=='__main__':
    filename=sys.argv[1]
    for order in [48,80]:
        main=continuum(order)
        show('Phase integral terms',main)
    N=int(sys.argv[2])
    if N < 80: raise ValueError('Use at least 80 roots')
    rows=[]
    sums=[m(0)]*5
    for k in range(N):
        s=pearcey(k)
        sums=[v+y for v,y in zip(sums,s)]
        if (k+1)%4==0:
            rows.append([k+1]+sums)
            if len(rows)%4==0:show('Pearcey residuals '+str(k+1),sums)
    for degree in [6,8,10]:
        terms=extrapolate(rows[::2],degree)
        A0,B0,E0,A1,B1,E1,A2,E2,A3,E3,E4=main
        values=[A0,B0,E0+2*terms[0],A1,B1,E1+4*terms[1],
                 A2,E2+4*terms[2],A3,E3+4*terms[3],E4+4*terms[4]]
        show('Combined '+str(degree),values)
    with open(filename,'w') as out:
        json.dump({'data':list(map(str,values)),'rows':[list(map(str,row)) for row in rows]},out)

