"""Compare two unrelated routes to the critical cumulants."""
from decimal import Decimal as D, getcontext
import json
import pathlib
getcontext().prec=48
pi=D('3.14159265358979323846264338327950288419716939937510')
c=D(3).sqrt()/pi
u=list(map(D,json.loads(pathlib.Path("critical_pearcey.json").read_text())["data"]))
a0,b0,e0,a1,b1,e1,a2,e2,a3,e3,e4=u
def res(n,values):
    l=n.ln();r=n.sqrt()
    offsets=[a0*n*n+b0*n-7*c/48*l,a1*r*n+b1*r,a2*n+c/128*l,a3*r,3*c/512*l]
    return [v-s for v,s in zip(values,offsets)]
if __name__=='__main__':
    target=[e0,e1,e2,e3,e4]
    print("target ",*[f"{x:.12f}" for x in target])
    print("BETA   ",f"{e2/2:.16f}",f"{e3/6:.16f}",f"{e4/24:.16f}")
    for line in pathlib.Path("critical_fixed.jsonl").read_text().splitlines():
        z=list(map(D,json.loads(line)))
        n=z[0]
        if n<24:continue
        v=res(n,z[1:])
        print(str(n).rjust(7),*[f"{x:.12f}" for x in v])

from decimal import localcontext

def fitlimit(rows,d,order):
    cols=[(i,h) for i in range(order+1) for h in range(2 if i>0 and (i+d)%2==0 else 1)]
    A=[]
    for n,values in rows[-len(cols):]:
        A.append([(1/n.sqrt())**i*(n.ln()**h) for i,h in cols]+[values[d]])
    for i in range(len(cols)):
        p=A[i][i]
        A[i]=[x/p for x in A[i]]
        for j in range(len(cols)):
            if j==i: continue
            A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    return A[0][-1]

if __name__=='__main__':
    rows=[]
    for line in pathlib.Path("critical_fixed.jsonl").read_text().splitlines():
        z=list(map(D,json.loads(line)))
        n=z[0]
        if n>=24:rows.append((n,res(n,z[1:])))
    for k in range(2,min(10,(len(rows)-2)*2//3+1)):
        pred=[fitlimit(rows,d,k) for d in range(5)]
        print("fit",k,*[f"{x:.12f}" for x in pred])
        print("error",k,*[f"{x-t:+.2e}" for x,t in zip(pred,target)])

