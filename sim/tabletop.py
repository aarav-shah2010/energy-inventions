"""Predictions for the three TABLETOP prototypes. Model numbers, not measurements."""
import numpy as np, json
out={}
# TRIAGE: six 5 F supercaps on a 5 V line through 10 ohm links
def led(v,r,vf): return max(v-vf,0)/r
def triage(ver,rl=10.,F=5.,cut=False,n=60,seed=1):
    rng=np.random.default_rng(seed); T=[]
    for _ in range(n):
        v=rng.uniform(4.0,4.5,6); v[0]=4.3; on2=np.ones(6);on3=np.ones(6); t=0; dt=.25
        G=np.full(6,1/rl); 
        if ver>=3: G[0]*=2
        while t<7200:
            if ver>=1: bus=(G*v).sum()/G.sum(); i=(bus-v)*G
            else: bus=None;i=np.zeros(6)
            ref=np.full(6,bus) if ver>=1 else v
            if ver>=2: on3=(ref>3.6+.08*(1-on3)).astype(float); on2=(ref>3.0+.08*(1-on2)).astype(float)
            for k in range(6):
                d=on2[k]*led(v[k],220,2.0)+on3[k]*(led(v[k],100,3.0)+v[k]/100)
                if k==0: d+=led(v[k],150,2.0)+v[k]/100
                if k in(3,5): d+=led(v[k],150,2.0)
                v[k]=max(v[k]+(i[k]-d)*dt/F,0)
            t+=dt
            if v[0]<2.2: break
        T.append(t)
    return float(np.mean(T)/60),float(np.min(T)/60),float(np.max(T)/60)
out['triage_minutes']={k:[round(x,1) for x in triage(v)] for k,v in dict(alone=0,share=1,shed=2,second_link=3).items()}
# NIGHTICE: 26x18x21 cm foam-board room, two 0.5 L bottles at 45 C, 1 kg ice
def ice(kg,flow,Ta=24.,film=False,hrs=3):
    UA=.70*(.8 if film else 1); hb=.56; Cb=4186.; Cr=900.; T=Ta;Tb=45.;E=kg*334e3;Ti=0.;R=[]
    for s in range(int(hrs*3600)):
        q=1.2*1005*flow/6e4*.6*max(T-Ti-3,0) if kg else 0
        T+=(UA*(Ta-T)+hb*(Tb-T)-q)/Cr; Tb-=hb*(Tb-T)/Cb
        leak=.25*(Ta-Ti) if kg else 0
        if E>0:E-=q+leak
        elif kg: Ti+=(q+leak)/(kg*4186)
        R.append(T)
    R=np.array(R); return dict(at60=round(float(R[3600]),1),peak=round(float(R[600:].max()),1),ice_left_pct=round(100*max(E,0)/(kg*334e3)) if kg else None)
out['nightice']={'no ice':ice(0,0),'small fan 50 L/min':ice(1,50),'big fan 100 L/min':ice(1,100),'big fan + film':ice(1,100,film=True)}
# LOOPBACK: 3 m of 6.35 mm copper, warm 38 C at 1 L/min over it, cold 12 C at 0.4 L/min inside
def loop(U,qc=.4,qw=1.,L=3.):
    A=np.pi*.00635*L; Cc=qc/60*4186;Cw=qw/60*4186;Cm,CM=min(Cc,Cw),max(Cc,Cw);r=Cm/CM;N=U*A/Cm
    e=(1-np.exp(-N*(1-r)))/(1-r*np.exp(-N*(1-r))) if abs(r-1)>1e-6 else N/(1+N)
    return dict(eff=round(100*e),cold_out=round(12+e*Cm*26/Cc,1),watts=round(e*Cm*26))
out['loopback']={f'U={u}':loop(u) for u in(200,450,800)}
out['loopback_flow']={f'{q} L/min':loop(450,q) for q in(.2,.4,.6)}
json.dump(out,open('sim/tabletop.json','w'),indent=1);print(json.dumps(out,indent=1))
