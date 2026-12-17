from itertools import product
from math import isqrt
def psd(A):
    if not A:return True
    a,*r=A[0]
    if a<0:return False
    B=[x[1:] for x in A[1:]]
    if a==0:return not any(r) and psd(B)
    C=[[a*x-u*v for x,v in zip(y,r)] for y,u in zip(B,r)]
    return psd(C)
def options():
 for m,n,t,s in product((1,2),(0,1),(0,1),(-1,1)):
    if m+n>2:continue
    w=[1,m,2]+[1]*n
    labels=[1,21,14]+[56]*n
    v2=[1,21,14*t]+[0]*n
    v3=[1,0,14]+[56]*n
    I=range(len(w));f=1 if m==2 else -14
    for l in range(-4,25):
      if (l-2*s)%5 or (l-10)**2+49*(m+n+2)>225:continue
      for a,b,c,x in product(range(-5,26),range(-5,26),range(-5,26)if n else [0],range(-12,13)if n else [0]):
        if (a-m*l)%5 or (b-2*l)%5 or (not n and (b-l)%7):continue
        if n and ((c-l)%5 or (x+2)%5):continue
        M=[[l,7*m*s,-14*s],[7*s,a,f*s],[-7*s,f*s*m//2,b]]
        if n:
          M[0].append(7*s);M[1].append(-3*s);M[2].append(x*s);M.append([7*s,-3*s,2*x*s,c])
        bad=False
        for p,S in [(2,v2),(3,v3)]:
            y=[sum(R[j]*S[j] for j in I)for R in M]
            for i in I:
               q=1
               while labels[i]%(q*p)==0:q*=p
               if y[i]%q or S[i] and (y[i]-y[0]*labels[i])%(q*p):bad=True
        if bad: continue
        A=[[M[i][j]-10*(i==j)for j in I]for i in I]
        B=[[w[i]*(225*(i==j)-sum(A[i][r]*A[r][j]for r in I))for j in I]for i in I]
        if not psd(B):continue
        def check():
            for D in (12,24):
              for v in product(*(range(-isqrt(B[i][i]//2),isqrt(B[i][i]//2)+1)for i in I)):
                k,u,z,*h=v
                if not k or (k-D*l)%5 or (u-m*k)%5 or (z+2*k)%5 or n and (h[0]-k)%5:continue
                if (k+21*u+14*t*z)%(D//3) or (k+14*z+56*sum(h))%3:continue
                if not psd([[B[i][j]-2*v[i]*v[j]for j in I]for i in I]):continue
                yield (D,*v)
        yield (m,n,t,s,l,a,b,c,x),list(check())
if __name__=='__main__':
 R=list(options())
 print(len(R))
 for v,u in R:
    print(v,len(u),u[:5])

 assert len(R)==6 and all(not candidates for _,candidates in R)
