"""Dead Zone: six-shelf server rack with a fan door. Model numbers, not measurements.
Servers on shelf i want airflow D (set by their load). The door supplies S of cool air.
If S < D the server sucks its own hot exhaust back in (recirculation) and its intake heats up."""
import numpy as np, json, os
M=1000; N=6; DT=20; ST=24*3600//DT; TC=21.; RC=1.2*1005; DTS=12.; SMAX=.045; WF=18.; LIM=27.
rng=np.random.default_rng(7)
# loads: every shelf idles at 150 W; jobs of 1-4 h take it to 350-600 W
P=np.full((M,N,ST),150.)
for m in range(M):
    for i in range(N):
        for _ in range(rng.poisson(1.6)):
            a=rng.integers(0,ST); P[m,i,a:a+rng.integers(3600//DT,4*3600//DT)]=rng.uniform(350,600)
blk=np.zeros((M,N)); w=rng.random(M)<.5; blk[np.where(w)[0],rng.integers(0,N,w.sum())]=.55   # half the days: cables block 55% of one shelf's air
noise=rng.normal(0,.3,(M,N))
def near(x): # average of a shelf and its neighbours
    a=np.concatenate([x[:,:1],x,x[:,-1:]],1); return (a[:,:-2]+a[:,1:-1]+a[:,2:])/3
def run(ver,KP=.28,SP=24.,KI=.003,V2=(25.,.12,.004)):
    need=np.zeros((M,N))
    T=np.full((M,N),TC+2.); X=T+DTS; s=np.full((M,N),.5); I=np.zeros((M,N)); on=np.zeros((M,N)); hot=np.zeros(M); anyhot=np.zeros(M,bool); pk=np.full(M,0.); E=0.; sw=0
    for k in range(ST):
        p=P[:,:,k]; D=p/(RC*DTS); r=T+noise
        if ver==0: s=np.ones((M,N))
        elif ver==1: # one thermostat on shelf 3, two thresholds
            o=np.where(r[:,2:3]>26,1,np.where(r[:,2:3]<23.5,0,on[:,:1])); sw+=np.abs(o-on[:,:1]).sum()*N; on=np.repeat(o,N,1); s=.3+.7*on
        elif ver==2: # all fans follow the hottest shelf
            sp,kp,ki=V2; e=r.max(1,keepdims=True)-sp; I=np.clip(I+e*ki*DT/20,0,1); s=np.repeat(np.clip(.2+I[:,:1]+kp*e,.2,1),N,1)
        elif ver==3: # own sensor, on or off
            o=np.where(r>26,1,np.where(r<23.5,0,on)); sw+=np.abs(o-on).sum(); on=o; s=.2+.8*on
        else: # own sensor, smooth speed
            sp,kp,ki=(SP,KP,KI) if ver==6 else (25.,.12,.01)   # v6 starts sooner and pushes harder
            e=r-sp; I=np.clip(I+e*ki*DT/20,0,1); s=np.clip(.2+I+kp*e,.2,1)
            if ver>=5: # neighbours help a shelf whose fan is already flat out; two thresholds stop flicker
                need=np.where((s>.98)&(r>25.5),1,np.where(r<24.6,0,need)); h=np.zeros((M,N)); h[:,1:]+=need[:,:-1]; h[:,:-1]+=need[:,1:]; s=np.where((h>0)&(need==0),np.maximum(s,.85),s)
        S=SMAX*s*(1-blk); extra=np.clip(S-D,0,None); sp=np.zeros((M,N)); sp[:,1:]+=.4*extra[:,:-1]; sp[:,:-1]+=.4*extra[:,1:]
        f=np.clip((S+sp)/D,0,1); Th=near(X); Ti=f*TC+(1-f)*Th
        T+=(Ti-T)*DT/90; X+=(T+DTS-X)*DT/240
        E+=(WF*(.06+.94*s**3)).sum()*DT/3.6e6; mx=T.max(1)
        if k>90: hot+=(mx>LIM)*DT/60; pk=np.maximum(pk,mx)
    return dict(ver=ver,hot_min_day=float(hot.mean()),days_ok=float(100*(hot==0).mean()),peak=float(pk.mean()),fan_w=float(E/M/24*1000),kwh_yr=float(E/M*365),switches=float(sw/M/N))
if __name__=='__main__':
    R=[run(v) for v in range(7)]
    base=R[0]['kwh_yr']
    for r in R: r['saved_pct']=100*(1-r['kwh_yr']/base); print({a:round(b,1) for a,b in r.items()})
    json.dump(R,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'rack.json'),'w'),indent=1)
