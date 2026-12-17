from itertools import product,combinations
def parse(n):
 w=[1]*n if n!=8 else (1,1,1,1,2,2)
 t=len(w)
 I=range(t);A=list(combinations(range(1,t),2))
 if n==8:A.remove((4,5))
 out=[]
 for a in product((-1,1),repeat=len(A)):
  B=[[int((i,j)not in [(4,5),(5,4)] or n!=8)for i in I]for j in I]
  for (i,j),x in zip(A,a):B[i][j]=B[j][i]=x
  C=[[sum(B[i][k]*B[k][j]*w[k]for k in I)for j in I]for i in I]
  if all(sum(C[i][k]*B[k][j]*w[k]for k in I)==2*C[i][j]+8*B[i][j]for i in I for j in I):
   out.append(B)
 return out
if __name__=='__main__':
 for n in (4,6,8):
  L=parse(n)
  print(n,len(L))
  for e in L[:3]:
   for row in e:print(row)
   print()

