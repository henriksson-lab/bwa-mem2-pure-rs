import random,sys
# case file: one block per batch: "B bits a b od ed oi ei zdrop endbonus w n" then n lines "h0 target query"
seed,n=int(sys.argv[1]),int(sys.argv[2]); R=random.Random(seed)
def seq(n,p=0.01): return [4 if R.random()<p else R.randrange(4) for _ in range(n)]
def mutate(s,rate):
    o=[]
    for c in s:
        r=R.random()
        if r<rate*0.6: o.append(R.randrange(4))
        elif r<rate*0.8: pass
        elif r<rate: o+= [c]+[R.randrange(4) for _ in range(R.randrange(1,8))]
        else: o.append(c)
    if R.random()<0.3 and len(o)>20:
        p=R.randrange(len(o)); k=R.randrange(1,30)
        o = o[:p]+o[p+k:] if R.random()<.5 else o[:p]+seq(k)+o[p:]
    return o
for _ in range(n):
    bits=R.choice([8,16])
    if R.random()<0.4: a,b,od,ed,oi,ei,z,eb,w=1,4,6,1,6,1,100,5,100
    else:
        a=R.choice([1,1,2,3,5]);b=R.randrange(1,10);od=R.randrange(1,17);oi=R.choice([od,R.randrange(1,17)]);ed=R.randrange(1,5);ei=R.choice([ed,R.randrange(1,5)])
        z=R.choice([1,5,20,50,100,127]);eb=R.choice([0,5,5,20]);w=R.choice([1,2,3,5,10,30,100,100])
    if (od,ed)!=(oi,ei): w=R.choice([1,2,3]) # wider bands differ on purpose
    k=R.choice([16,64,64,100]); print("B",bits,a,b,od,ed,oi,ei,z,eb,w,k)
    for _ in range(k):
        while True:
            q=seq(R.choice([R.randrange(1,20),R.randrange(1,127 if bits==8 else 400)]))
            t=mutate(q,R.choice([0,0.02,0.1,0.3])) if R.random()<0.9 else []
            t=t+seq(R.randrange(0,60))
            if bits==8:q=q[:127];t=t[:127]
            if not t: continue
            h0=R.randrange(1,1+R.choice([10,40,120]))
            if bits==8 and h0+min(len(q),len(t))*a>=128: 
                m=(127-h0)//a
                if m<1: continue
                q=q[:m]
            # Upstream computes the band differently, see UPSTREAM_BUGS.md. Leave out where it matters.
            gain=[(len(q)*a+eb-o,e) for o,e in ((od,ed),(oi,ei))]
            up=min(g%(1<<bits)//e+1 for g,e in gain); here=max(1<<30 if g<0 else g//e+1 for g,e in gain)
            if min(w,up)!=min(w,here): continue
            break
        print(h0,"".join(map(str,t)),"".join(map(str,q)))
