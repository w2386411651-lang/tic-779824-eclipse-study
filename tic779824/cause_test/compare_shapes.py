"""Compare spherical disk eclipse hypotheses using the published electron-rate profiles."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
ROOT=Path(__file__).resolve().parent
ROLES=['A_primary','A_secondary']
SECTORS=[34,61,88]

def overlap(d,k):
    u,v=1/(1+k),k/(1+k)
    dist=np.clip(d,abs(u-v)+1e-9,u+v-1e-9)
    f1=np.arccos(np.clip((dist**2+u*u-v*v)/(2*dist*u),-1,1))
    f2=np.arccos(np.clip((dist**2+v*v-u*u)/(2*dist*v),-1,1))
    area=u*u*f1+v*v*f2-.5*np.sqrt(np.maximum(0.,(-dist+u+v)*(dist+u-v)*(dist-u+v)*(dist+u+v)))
    return np.where(d>=1,0,np.where(d<=abs(u-v),1,area/(np.pi*v*v)))

def compare(d,k,model,fold):
    x,y=d.time.to_numpy(),d.flux.to_numpy()
    ids=d.event.astype('category').cat.codes.to_numpy()
    num=ids.max()+1
    phase=(d.role=='A_secondary').to_numpy().astype(int)
    ss=d.sector.map({34:0,61:1,88:2}).to_numpy()
    season_frac=d.sector.map({34:0.,61:(2984.-2235.)/(3703.-2235.),88:1.}).to_numpy()
    times=x[:,None]+d.exposure.to_numpy()[:,None]*(np.arange(7)/7-3/7)
    nc=6 if model=='fixed_geometry' else 2
    evolve=model=='changing_chord'
    # Each event has its own baseline and timing nuisance terms. The eclipsing disks
    # share radius ratio, projected orbital speed scale and eccentricity proxy.
    def prediction(z):
        b0,b1,speed,h=z[:4]
        impact=b0+(b1-b0)*season_frac if evolve else np.full(len(x),b0)
        f=1+(1-2*phase)*h
        base=4+nc
        centers=z[base:base+num][ids]
        sep=np.hypot((impact/f)[:,None],(speed*f)[:,None]*(times-centers[:,None]))
        amps=z[4:base][phase if evolve else ss*2+phase]
        return z[base+num:base+2*num][ids]+z[base+2*num:][ids]*x-amps*overlap(sep,k).mean(1)
    error=np.zeros(len(d))
    for i in range(num):
        ix=(ids==i)&(abs(x)>.155)
        resid=y[ix]-np.polyval(np.polyfit(x[ix],y[ix],1),x[ix])
        error[ids==i]=max(.85,np.median(abs(resid-np.median(resid)))*1.4826)
    wing=(abs(x)>.03)&(abs(x)<.135)
    held=wing&(((x>0).astype(int)+(ids%2))%2==fold) if fold>=0 else np.zeros(len(x),bool)
    train=~held
    def residual(z):
        return ((prediction(z)-y)/error)[train]
    lo=np.r_[.01,.01,1.8,-.35,np.ones(nc)*3,np.full(num,-.025),np.full(num,-40),np.full(num,-90)]
    hi=np.r_[.995,.995,15,.35,np.ones(nc)*420,np.full(num,.025),np.full(num,40),np.full(num,90)]
    solutions=[]
    for start in [.38,.73]:
        ini=np.r_[start,start+.06,6.,.01,np.full(nc,55.),np.zeros(3*num)]
        # In the fixed model omit the unused end impact from the optimizer.
        free=np.ones(len(ini),dtype=bool);free[1]=evolve
        def grow(q):
            z=ini.copy();z[free]=q
            return z
        result=least_squares(lambda q:residual(grow(q)),ini[free],bounds=(lo[free],hi[free]),loss='soft_l1',f_scale=1.75,max_nfev=170,ftol=3e-7,xtol=3e-7)
        solutions.append((result.cost,grow(result.x),result.success))
    cost,z,ok=min(solutions,key=lambda s:s[0])
    pred=prediction(z)
    keep=held if fold>=0 else wing
    err=pred[keep]-y[keep]
    return dict(model=model,radius_ratio=k,fold=fold,converged=ok,n_test=int(held.sum()),loss=cost,
        impact_start=z[0],impact_end=z[1] if evolve else z[0],speed=z[2],e_sin_omega=z[3],
        rmse=float(np.sqrt(np.mean(err**2))),standardized_rmse=float(np.sqrt(np.mean((err/error[keep])**2))),
        test_sse=np.sum(err**2),test_std_sse=np.sum((err/error[keep])**2)),pred

def main():
    d=pd.read_csv(ROOT/'profiles.csv')
    rows=[];predictions=d.copy()
    individual=[]
    for k in [.45,.7,1.]:
        for mode in ['fixed_geometry','changing_chord']:
            for fold in [-1,0,1]:
                r,p=compare(d,k,mode,fold)
                rows.append(r)
                if fold<0:predictions[f'{mode}_{k}']=p
                else:
                    raw=d.time.to_numpy()
                    ids=d.event.astype('category').cat.codes.to_numpy()
                    held=(abs(raw)>.03)&(abs(raw)<.135)&(((raw>0).astype(int)+(ids%2))%2==fold)
                    pred=d.loc[held,['event','sector','role']].copy()
                    pred['square_error']=(p[held]-d.flux.to_numpy()[held])**2
                    pred['model']=mode;pred['radius_ratio']=k
                    individual.append(pred)
    tab=pd.DataFrame(rows)
    tab.to_csv(ROOT/'model_fits.csv',index=False)
    predictions.to_csv(ROOT/'model_profiles.csv',index=False)
    g=tab[tab.fold>=0].groupby(['model','radius_ratio'])[['n_test','test_sse','test_std_sse']].sum().reset_index()
    g['held_wing_rmse_eps']=np.sqrt(g.test_sse/g.n_test)
    g['held_wing_rmse_scaled']=np.sqrt(g.test_std_sse/g.n_test)
    g.to_csv(ROOT/'wing_predictions.csv',index=False)
    event=pd.concat(individual).groupby(['radius_ratio','event','sector','role','model']).square_error.mean().unstack().pow(.5)
    event.to_csv(ROOT/'event_predictions.csv')
    print(g.round(3).to_string(index=False));print(tab[tab.fold==-1][['model','radius_ratio','converged','impact_start','impact_end','loss']].round(3).to_string(index=False))
if __name__=='__main__':main()
