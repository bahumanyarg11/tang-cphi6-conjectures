import numpy as np
K=14; N=4000000
c=np.load(f"cphi6_mod3^{K}_N{N}.npy")
def v3(x):
    x=int(x)%3**K
    if x==0: return K
    v=0
    while x%3==0: x//=3; v+=1
    return v
def minval(m,a):
    idx=np.arange(a,N,m); 
    if len(idx)==0: return None,0
    return min(v3(c[i]) for i in idx), len(idx)
print("Chen-Yin Thm 1.1: c(3^a n + lambda_a) = 0 mod 3^{floor(a/2)+2}")
for a in range(1,13):
    k=(a+1)//2
    lam=(3**(2*k-1)+1)//4 if a%2 else (3**(a+1)+1)//4
    mv,cnt=minval(3**a,lam)
    print(f"  a={a:2d} lam={lam:7d}  claimed v>={a//2+2:2d}  min v={mv} over {cnt} terms")
print("\nTang (1.24): c(3^{2a+1} n + (7*3^{2a}+1)/4) = 0 mod 3^{a+4}")
for a in range(1,7):
    m=3**(2*a+1); r=(7*3**(2*a)+1)//4
    mv,cnt=minval(m,r)
    print(f"  a={a} progression {m}n+{r}: claimed v>={a+4}, min v={mv} over {cnt} terms")
print("\nAll three sub-classes t of Chen-Yin even progressions 3^{2a}n+lam_{2a}  ->  3^{2a+1}n + lam_{2a} + t*3^{2a}")
for a in range(1,7):
    lam=(3**(2*a+1)+1)//4
    row=[]
    for t in range(3):
        mv,cnt=minval(3**(2*a+1),lam+t*3**(2*a)); row.append((t,mv,cnt))
    print(f"  a={a}: base claim v>={a+2};  (t, min v, #terms) = {row}")
print("\nSub-classes of odd progressions 3^{2a-1}n+lam_{2a-1} -> 3^{2a}n + lam + t*3^{2a-1}")
for a in range(1,7):
    lam=(3**(2*a-1)+1)//4
    row=[]
    for t in range(3):
        mv,cnt=minval(3**(2*a),lam+t*3**(2*a-1)); row.append((t,mv,cnt))
    print(f"  a={a}: base claim v>={(2*a-1)//2+2};  {row}")
