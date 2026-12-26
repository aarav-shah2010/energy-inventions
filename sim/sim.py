"""Reference simulations for three TSA Engineering Design concepts (theme: energy).
Every number printed here is a MODEL PREDICTION, not a physical test result."""
import numpy as np, json
OUT={}
# ---------- 1. TRIAGE: six homes, 48 V shared bus, 72 h blackout ----------
N=6; DT=5/60; STEPS=int(72/DT); CAP=1000.; ETA=.93; ILIM=2.0; RD=1.0; RL=0.21
def scen(M,seed):
    r=np.random.default_rng(seed); h=(np.arange(STEPS)*DT)%24
    clear=r.uniform(.1,.9,(M,3)); day=(np.arange(STEPS)*DT//24).astype(int)
    sun=np.clip(np.sin((h-6)/12*np.pi),0,None)*((h>6)&(h<18))
    pv=200*.80*sun[None,:]*clear[:,day]                      # M,T (same sky for the block)
    perm=np.argsort(r.random((M,N)),axis=1)
    t1=np.zeros((M,N,STEPS)); med=np.zeros((M,N),bool)
    prof=[100*np.ones(STEPS),40.*((h>=22)|(h<6))+15,15*np.ones(STEPS)]   # O2 concentrator; CPAP+cooler; insulin cooler
    for k in range(3):
        t1[np.arange(M),perm[:,k]]=prof[k]; med[np.arange(M),perm[:,k]]=True
    j=r.uniform(.8,1.2,(M,N,1))
    t2=(15*((h>=7)&(h<23))+10*((h>=18)&(h<23)))[None,None,:]*j
    t3=(40*((h>=12)&(h<22))+60*((h>=18)&(h<22)))[None,None,:]*j
    o2=np.zeros((M,N),bool); o2[np.arange(M),perm[:,0]]=True
    return pv,t1,t2,t3,med,r.uniform(.6,1,(M,N)),r,o2
def run(ver,M=1000,seed=7,cut=None,cap=CAP):
    pv,t1,t2,t3,med,soc,r,o2=scen(M,seed); E=soc*cap
    on2=np.ones((M,N),bool); on3=np.ones((M,N),bool); dwell=np.zeros((M,N)); sw=0
    un=np.zeros((M,N)); need=np.zeros((M,N)); s2=n2=s3=n3=0.
    gl=np.full(N-1,1/RL)
    if cut is not None: gl[cut]=1e-6
    L=np.zeros((N,N))
    for i in range(N-1): L[i,i]+=gl[i];L[i+1,i+1]+=gl[i];L[i,i+1]-=gl[i];L[i+1,i]-=gl[i]
    # v6: the oxygen home gets a second, separately limited 100 W line (two converters in parallel)
    lines=np.where(o2&(ver>=6),2.,1.); G=lines/RD; Lb=np.repeat(L[None],M,0); Lb[:,np.arange(N),np.arange(N)]+=G; Z=np.linalg.inv(Lb)
    un_o2=np.zeros(M)
    for t in range(STEPS):
        s=E/cap; vset=44+8*s
        if ver>=5: vset=vset-2.0*med                       # medical homes advertise "hungrier"
        if ver>=2:
            I=vset*G; V=np.einsum('mij,mj->mi',Z,I); cur=(vset-V)*G               # + = export
            cur=np.clip(cur,-ILIM*lines,ILIM*lines); cur=np.where((s<.10)&(cur>0),0,cur)
            if ver>=5: cur=np.where(med&(cur>0)&(s<.95),0,cur)
            ex=np.clip(cur,0,None).sum(1); im=np.clip(-cur,0,None).sum(1); m=np.minimum(ex,im)
            cur=np.where(cur>0,cur*(m/np.maximum(ex,1e-9))[:,None],cur*(m/np.maximum(im,1e-9))[:,None])
            pbus=np.where(cur>0,-cur*48/ETA,-cur*48*ETA)
        else: V=vset; pbus=0
        if ver>=3:
            Vm=V+r.normal(0,.10,V.shape); hy=.0 if ver==3 else .75; dwell+=DT
            ok=dwell>=(0 if ver==3 else .25)
            n3s=np.where(on3,Vm>49.,Vm>49.+hy); n2s=np.where(on2,Vm>46.5,Vm>46.5+hy)
            n3s=np.where(ok,n3s,on3); n2s=np.where(ok,n2s,on2)
            ch=(n3s!=on3)|(n2s!=on2); sw+=((n3s!=on3).sum()+(n2s!=on2).sum()); dwell=np.where(ch,0,dwell); on3,on2=n3s,n2s
        d1=t1[:,:,t]; d2=t2[:,:,t]; d3=t3[:,:,t]
        av=E/DT+pv[:,t][:,None]+pbus
        g1=np.minimum(d1,np.clip(av,0,None)); av1=av-g1
        g2=np.minimum(d2*on2,np.clip(av1,0,None)); av2=av1-g2
        g3=np.minimum(d3*on3,np.clip(av2,0,None))
        E=np.clip((av2-g3)*DT,0,cap)
        un+=(d1-g1>1e-6)*DT; un_o2+=((d1-g1>1e-6)&o2).sum(1)*DT; need+=(d1>0)*DT
        s2+=g2.sum();n2+=d2.sum();s3+=g3.sum();n3+=d3.sum()
    hrs=un.sum(1); w=un.max(1)
    return dict(ver=ver,med_uptime=100*(1-un.sum()/need.sum()),zero_interrupt=100*(hrs<1e-6).mean(),
      worst_home_dark_h=float(w.mean()),essentials=100*s2/n2,comfort=100*s3/n3,switches_per_home_day=sw/(M*N*3),o2_dark_h=float(un_o2.mean()))
OUT['triage']=[run(v) for v in (1,2,3,4,5,6)]
OUT['triage_break']=[run(v,cut=2) for v in (5,6)]
OUT['triage_cap']=[(c,run(6,cap=c)['med_uptime'],run(6,cap=c)['zero_interrupt'],run(1,cap=c)['med_uptime']) for c in (500,750,1000,1500,2000)]
# ---------- 2. ICE: night-made ice cools one bedroom through a daytime blackout ----------
def ice(kg,UA_room,fan_lpm,ua_tank=.6,eff=.7,hours=12):
    dt=30; T=26.; E=kg*334e3; warm=max(kg*4186.,1.); fan_lpm=fan_lpm if kg else 0; ua_tank=ua_tank if kg else 0; Tt=0.; log=[]
    for k in range(int(hours*3600/dt)):
        h=11+k*dt/3600; To=31+6*np.sin((h-9)/12*np.pi) if h<21 else 31
        mcp=1.2*1005*fan_lpm/60000; q=eff*mcp*max(T-Tt,0) if T>24 else 0
        leak=ua_tank*(T-Tt)
        if E>0:E-= (q+leak)*dt
        else: Tt+=(q+leak)*dt/warm
        T+=((To-T)*UA_room+120-q-leak)*dt/ (1.0e6); log.append((h,To,T,max(E,0)/max(kg*334e3,1)))
    return np.array(log)
rows=[]
for name,kg,ua,f in [('no ice',0,45,0),('v1 20 kg small fan',20,45,1500),('v2 40 kg small fan',40,45,1500),('v3 40 kg big fan',40,45,3500),('v4 40 kg big fan + window film',40,30,3500)]:
    l=ice(kg,ua,f); rows.append(dict(name=name,peak=float(l[:,2].max()),h_over_28=float((l[:,2]>28).sum()*30/3600),ice_left_h=float((l[:,3]>0).sum()*30/3600)))
OUT['ice']=rows; OUT['ice_kwh_40kg']=40*334/3600
# ---------- 3. LOOPBACK: drain-water heat recovery mat, effectiveness-NTU ----------
rows=[]
for name,A,U in [('v1 flat plate',.35,350),('v2 finned channel',.60,450),('v3 serpentine, 2x path',.60,800),('v4 + preheats both cold feeds',.60,800)]:
    lpm=7.6; md=lpm/60; Cd=md*4186; Td,Tc,Ts=36.,12.,40.
    if 'both' in name: Cc=Cd
    else:
        x=.65                                     # cold share through mixing valve only
        for _ in range(60):
            Cc=x*Cd; Cr=Cc/Cd; ntu=U*A/Cc
            e=ntu/(1+ntu) if abs(1-Cr)<1e-6 else (1-np.exp(-ntu*(1-Cr)))/(1-Cr*np.exp(-ntu*(1-Cr)))
            Tp=Tc+e*(Td-Tc); x=(50-Ts)/(50-Tp)
    Cr=Cc/Cd; ntu=U*A/Cc
    e=ntu/(1+ntu) if abs(1-Cr)<1e-6 else (1-np.exp(-ntu*(1-Cr)))/(1-Cr*np.exp(-ntu*(1-Cr)))
    q=e*Cc*(Td-Tc); tot=Cd*(Ts-Tc)
    rows.append(dict(name=name,eff=100*float(e),watts=float(q),saved=100*float(q/tot),kwh_yr=float(q/1000*8/60*2.5*365)))
OUT['loop']=rows
json.dump(OUT,open('sim/results.json','w'),indent=1,default=float)
for k,v in OUT.items():
    print('\n##',k)
    for r in (v if isinstance(v,list) else [v]): print(r if not isinstance(r,dict) else {a:(round(b,2) if isinstance(b,float) else b) for a,b in r.items()})
