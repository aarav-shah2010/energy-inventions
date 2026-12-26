"""Predictions for the TABLETOP rack: four card shelves, 2 W heaters, 40 mm 5 V fans. Model numbers, not measurements."""
import numpy as np, json, os
def go(mode,G=1.0,block=None,hot=3,mins=15,Ta=23.,C=45.,leak=.16):
    """G: air exchange of one fan at full speed (W per degree). hot: shelf with the heater on."""
    n=4;T=np.full(n,Ta);P=np.zeros(n);P[hot]=2.02;b=np.zeros(n)
    if block is not None:b[block]=.7
    s=np.zeros(n);on=np.zeros(n);need=np.zeros(n);E=0;R=[]
    for k in range(int(mins*60)):
        if mode=='off':s[:]=0
        elif mode=='full':s[:]=1
        elif mode=='one':on[:]=1 if T[1]>26 else (0 if T[1]<24.5 else on[0]);s=on.copy()
        else:
            s=np.clip((T-25)*.45,0,1);s[s<.25]=0
            need=np.where((s>.98)&(T>27.5),1,np.where(T<26.5,0,need))
            for i in range(n):
                if not need[i] and ((i and need[i-1]) or (i<n-1 and need[i+1])):s[i]=1
        f=s*(1-b);sp=np.zeros(n);sp[1:]+=.25*f[:-1];sp[:-1]+=.25*f[1:]
        T=T+(P-(leak+G*(f+sp))*(T-Ta)+.05*(np.r_[T[0],T[:-1]]-T)+.05*(np.r_[T[1:],T[-1]]-T))/C
        E+=(.45*s**1.6).sum()/3600;R.append(T.max())
    return dict(end=round(float(R[-1]),1),peak=round(max(R),1),fan_wh=round(E,2))
o={}
for nm,G in(('low guess',.6),('middle',1.0),('high guess',1.5)):
    o[nm]={'fans off':go('off',G),'all fans full':go('full',G),'one thermostat on shelf 2':go('one',G),'Dead Zone':go('dz',G),'Dead Zone, shelf blocked':go('dz',G,3),'own fan only, shelf blocked':None}
json.dump(o,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'rack_table.json'),'w'),indent=1)
for k,v in o.items():print(k,v)
