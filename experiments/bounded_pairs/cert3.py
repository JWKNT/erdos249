import itertools,math,sys
def gen(line):
 T,raw,D,t0,target,*R=map(int,line.split())
 primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47]
 forms={}
 for j,t in itertools.product(range(8),[1,3,9]):
  if t!=1 and not j:continue
  d=(1<<j)*t
  l=D-T if j else 0;h=T if j else D
  if t!=1:
   if not raw:l=D-T//2;h=T//2
   if j==1:l=max(0,l);h=min(D,h)
  for z in range(l+t0,h+t0+1):
   if z%d:continue
   a,b=1152//d,1+2*z//d
   if (a*R[0]+b)%3==0:continue
   if any((2*z+d-r)%p==0 for p,r in zip(primes[1:],R[1:])):continue
   if z not in forms:forms[z]=a,b
 print('n',len(forms))
 C=math.gcd(*(a for a,b in forms.values()))
 forms=[(a//C,b) for a,b in forms.values()]
 for a in sorted(set(a for a,b in forms)):
  print(a,sorted(b for t,b in forms if t==a))
 for l in [2,*primes]:
  assert any(all((a*n+b)%l for a,b in forms) for n in range(l)),l
 scores=[]
 for (a,b),(c,d) in itertools.combinations(forms,2):
  g=math.gcd(a,c);f=c//g;h=a//g;rad=math.prod(p for p in [2,3] if f*h%p==0)
  m=rad*f;n=rad*h
  phi=lambda x:sum(math.gcd(j,x)==1 for j in range(x))
  assert phi(m)*a==phi(n)*c
  gap=abs(phi(m)*(b-1)-phi(n)*(d-1))
  assert 0<gap<=2*T,(a,b,c,d,gap)
  assert m*b!=n*d
  scores.append((gap,abs(m*b-n*d),(a,b,c,d)))
 print('largest gap',max(scores),'largest column gap',max(scores,key=lambda x:x[1]),'gaps',len(set(x[0]for x in scores)))
if __name__=='__main__':gen(sys.argv[1])
