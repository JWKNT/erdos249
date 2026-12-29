"""Integer certificates for sections 4, 5 and 6 of paired-intact-row-set.md.

Run with python3 -B experiments/paired_intact_row_set.py. Requires NumPy.
"""


def check_variation():
    from math import isqrt
    def root(x):
        return isqrt(isqrt(isqrt(x)))
    def h(t):
        return root(t**11//K**3)
    K=10**10
    for i in range(10000):
        c=i*10**6
        C=c+10**6
        lo=isqrt(K*K-C*C)
        hi=isqrt(K*K-c*c)+1
        u=K*K-(h(2*C)+1)**2
        t=h(lo) if u>=0 else h(hi)+1
        assert (549*root(lo**5*K**3)*K//(K+C)-560*K+
                230*h(2*c)+60*t*u//(K*K))>0
    n=32768
    def f(i): return 2*min(i,n-i)
    G=[]
    H=[]
    for i in range(n+1):
        x=31415926535*i//(2*n)
        c,s=K,x
        t,v=c,s
        for k in range(1,9):
            t=-t*x*x//(K*K*(2*k-1)*(2*k))
            v=-v*x*x//(K*K*(2*k)*(2*k+1))
            c+=t
            s+=v
        G.append(K-c)
        H.append(h(s))
    P=[230*z-60*z*z//K for z in H]
    Z=[834*G[i]-330*H[i]-P[i]+P[f(i)] for i in range(n+1)]
    M=Z[:]
    for i in reversed(range(n)):
        M[i]=min(M[i],M[i+1])
    for a in range(n//32,n+1):
        b=f(a)
        c=f(b)
        g=2*G[a]
        if (b-2)*31415926535>23600000000*n:
            g=max(g,G[b])
        r=7*834*g//10-405*H[a]-260*H[b]-P[a]+P[c]
        for j in range(1,4):
            r+=M[a>>j]+Z[c]
            c=f(c)
        assert r>7*K,(a,r)


def check_spatial():
    from math import isqrt
    import numpy as np
    K=10**6
    p,q=3141592,3141593
    step=500
    n=q//step+1
    def h(x):
        y=2*K
        v=5040*x*y**6-840*x**3*y**4+42*x**5*y**2-x**7
        return isqrt(isqrt(isqrt(v**11*K**8//(5040*y**7)**11)))
    H=np.array([h(i*step) for i in range(n)],dtype=np.int64)
    X=np.array([610*(max(i-2,0)*step)**2//(4000*K) for i in range(n)],
               dtype=np.int64)
    def conv(x,y):
        return np.array([np.min(x[:i+1]+y[i::-1]) for i in range(n)])
    def upper(y):
        return 103500+106500*y//K-44000*y*y//(K*K)+1
    marks=[(330,10,10),(405,14,10),(260,0,12)]
    counts=[]
    for a,v,w in marks:
     for b,u,z in marks:
        if a>b: continue
        A,B=v+u,w+z
        L=conv(conv(a*H//1000,b*H//1000),X)
        boxes=[(0,650000,0,q)]
        count=0
        while boxes:
            y,Y,r,R=boxes.pop()
            d=min(q,R+2*Y)
            if 2*d<=p: continue
            f=2*max(p-d,min(r,p-R),0)
            j=max(0,r-2*Y)//step
            h0=upper(Y)
            if d+Y<p: h0=min(h0,50400*d//K+1)
            t=2*50500*B*d-40*K*(610*y*y//(1000*K)+int(L[j]))
            test=t+2*K*A*h0-50500*(A+B)*f
            if test<0:
                count+=1
                continue
            assert max(Y-y,R-r)>1,(a,b,y,Y,r,R,test)
            if Y-y>R-r:
                m=(y+Y)//2
                boxes.extend([(y,m,r,R),(m,Y,r,R)])
            else:
                m=(r+R)//2
                boxes.extend([(y,Y,r,m),(y,Y,m,R)])
        counts.append(count)
    assert counts == [307,676,1445,117,255,56]


def check_two_misses():
    from math import factorial
    N=1<<20
    Q=10**10
    quad=N//4
    C=[0]*N
    for j in range(quad+1):
        x=62831853072*j//N
        v=sum(((-1)**i*x**(2*i)*Q)//(Q**(2*i)*factorial(2*i))
                for i in range(11))
        C[j]=C[-j]=v
        C[N//2-j]=C[N//2+j]=-v
    def score(j):
        d=[5*(C[(j<<i)%N]-C[((j+1024)<<i)%N]) for i in range(10)]
        d += [0,0,0]
        best=mx=0
        for i in range(12):
            best=max(best,mx+d[i]-7*d[i-1]//5,
                     d[i]+d[i+1]-22*d[i-1]//5)
            mx=max(mx,d[i-1]-7*d[i-2]//5)
        return sum(d)-best
    U=5*Q
    D=score(0)
    peak=total=0
    for j in range(N//2+1):
        k=D-min(score(j),score(-j))
        peak=max(peak,k)
        total+=(1 if j in (0,N//2) else 2)*max(701*U//100,k)
    assert 16833*U<10000*D and 1000*peak<14018*U
    assert 1000*total<9131*U*N


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_variation()
    check_spatial()
    check_two_misses()
    print("All three common-row certificates passed.")
