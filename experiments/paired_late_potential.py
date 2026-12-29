"""Certified rational bounds for the two endpoint potential inequalities."""
S=10**7
P0,P1=31415926,31415927
A=5600       # 100000 times .056
K=6460       # .0646
v=60000      # .6
# All degree and potential comparisons scaled by 3*100000*S**3.
def bound(box,high,s,goal):
    x,X,y,Y,r,R=box
    a=max(x,y)
    b=max(X,Y)
    d=min(P1,R+2*Y)
    if high:
        if d<P0-b: return True
        gain=(10350*S*S+10650*b*S-4700*b*b)*3*S
    else:
        d=min(d,P1-a)
        if d<r or d<118*S//100: return True
        gain=(5020*S*S+76*d*S-90*d*d)*3*d
    w=max(abs(2*R-P0),abs(2*r-P1))
    p=max(P0-d,0)
    drift=A*S*min(w*w-p*p,3*d*d-2*P0*d)
    charge=(s*max(r-2*X-2*Y,0)**2 + v*(x*x+y*y))*3*S
    return gain+drift-charge <= 3*goal*S**3

def run(high,s,goal):
    b=59*S//100
    queue=[(0,b,0,b,0,P1)]
    checked=0
    while queue:
        box=queue.pop()
        checked+=1
        if bound(box,high,s,goal):
            continue
        i=max((0,2,4),key=lambda j:box[j+1]-box[j])
        l,h=box[i:i+2]
        assert h-l>=2,box
        m=(l+h)//2
        queue.append(box[:i]+(l,m)+box[i+2:])
        queue.append(box[:i]+(m,h)+box[i+2:])
    print('high',high,'penalty',s,'upper',goal,'tested',checked)
if __name__=='__main__':
    for high in [False,True]:
        for s,goal in [(K,0),(K//4,18000),(K//2,11000)]:
            run(high,s,goal)
