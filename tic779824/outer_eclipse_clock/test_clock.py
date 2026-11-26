"""Test the four corrected eclipse times for a displacement at the fixed inner-binary phase."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import t as student
from scipy.stats import f as fisher

HERE = Path(__file__).resolve().parent
STAR = HERE.parent
CAL = STAR / "calibrated_depths"
TIMES = CAL / "target_times.csv"
CLOCKS = CAL / "target_ephemerides.csv"
VARIANTS = STAR / "timing_tests.csv"

def projected(phase, shift=0., eccentricity=0., omega_deg=0.):
    """Projected displacement in units of a, positive in the circular sine convention."""
    longitude = 2*np.pi*(phase+shift)
    if eccentricity == 0:
        return np.sin(longitude)
    w = np.deg2rad(omega_deg)
    e = eccentricity
    f0 = np.pi/2-w
    E0 = 2*np.arctan2(np.sqrt(1-e)*np.sin(f0/2),np.sqrt(1+e)*np.cos(f0/2))
    M = E0-e*np.sin(E0)+longitude
    E = M.copy()
    for _ in range(8):
        E -= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return -((np.cos(E)-e)*np.cos(w)-np.sqrt(1-e*e)*np.sin(E)*np.sin(w))

def fit(d, coord, err):
    n = d.cycle.to_numpy()
    tm = d.target_btjd.to_numpy()
    basic = np.column_stack([np.ones(len(n)),n])
    ref_epoch = 2234.91
    ref_period = 29.9715
    y = 1440*(tm-ref_epoch-n*ref_period)
    W = 1/np.square(err)
    def regression(X):
        A = X/err[:,None]
        b = np.linalg.lstsq(A,y/err,rcond=None)[0]
        r = y-X@b
        return b,r,float(np.sum(W*r*r)),np.linalg.inv(A.T@A)
    b0,r0,q0,_ = regression(basic)
    X = np.column_stack([basic,coord])
    b,r,q,C = regression(X)
    z = coord-basic@np.linalg.lstsq(basic/err[:,None],coord/err,rcond=None)[0]
    df = len(n)-3
    ks = np.sqrt(C[-1,-1])
    sigma = ks*np.sqrt(max(q/df,1)) if df else np.nan
    h = student.ppf(.975,df)*sigma if df else np.nan
    den = sum(W*(coord-np.average(coord,weights=W))**2)
    result = dict(K=b[-1],sigma_known=ks,known95_low=b[-1]-1.959964*ks,
               known95_high=b[-1]+1.959964*ks,dof=df,chi2=q,linear_chi2=q0,
               delta_chi2=q0-q,interval_low=b[-1]-h,interval_high=b[-1]+h,
               F_p=fisher.sf(max(q0-q,0)/(q/df),1,df) if df and q>0 else np.nan,
               epoch_btjd=ref_epoch+b[0]/1440,period_days=ref_period+b[1]/1440,
               coordinate_raw_span=np.ptp(coord),coordinate_residual_span=np.ptp(z),
               residualized_weighted_rms=np.sqrt(np.average(z*z,weights=W)),
               coordinate_power_retained=np.sum(W*z*z)/den)
    return result,r,r0,z

def run():
    d = pd.read_csv(TIMES).query("role=='B_primary'").reset_index(drop=True)
    clock = pd.read_csv(CLOCKS).query("role=='A_primary'").iloc[0]
    alt = pd.read_csv(VARIANTS)
    widths = alt.groupby('sector').t.agg(lambda x:np.ptp(x.to_numpy())*1440)
    spans = widths.reindex(d.sector).to_numpy()
    phase = ((d.target_btjd.to_numpy()-clock.epoch)/clock.period)%1
    s = projected(phase)
    e = np.maximum(5,spans)
    main,r,r0,z = fit(d,s,e)
    out=d.assign(inner_phase=phase,inner_sine=s,detrended_sine=z,
                 model_range_min=spans,adopted_error_min=e,linear_oc_min=r0,
                 phased_oc_min=r,information_fraction=(z/e)**2/np.sum((z/e)**2))
    out.to_csv(HERE/'four_events.csv',index=False)
    models=[]
    for kind,kw in [('fixed_sine',{}),('phase_minus',{'shift':-.05}),('phase_plus',{'shift':.05}),
                    ('e0.10_w0',{'eccentricity':.1}),('e0.10_w90',{'eccentricity':.1,'omega_deg':90})]:
        for name,errors in [('floor5',e),('floor2',np.maximum(2,spans)),
                ('floor10',np.maximum(10,spans)),('equal',np.ones(len(s))*5)]:
            result,*_ = fit(d,projected(phase,**kw),errors)
            models.append(dict(model=kind,errors=name,**result))
    pd.DataFrame(models).to_csv(HERE/'fits.csv',index=False)
    loo=[]
    for i in range(len(s)):
        keep = np.arange(len(s))!=i
        res,*_ = fit(d[keep],s[keep],e[keep])
        epoch,period=res['epoch_btjd'],res['period_days']
        predicted=epoch+d.cycle.iloc[i]*period+res['K']*s[i]/1440
        loo.append(dict(omitted_sector=d.sector.iloc[i],K_min=res['K'],
                held_out_oc_min=(d.target_btjd.iloc[i]-predicted)*1440,
                known_sigma_K_min=res['sigma_known'],residual_dof=res['dof']))
    pd.DataFrame(loo).to_csv(HERE/'leave_one_out.csv',index=False)
    reruns=[]
    for (ap,window),group in alt.groupby(['radius','half_window']):
        aligned=group.set_index('sector').t.reindex(d.sector).to_numpy()+d.correction_sec.to_numpy()/86400
        for name in ['all_sectors','s99_only']:
            d2=d.copy()
            take = np.ones(len(s),dtype=bool) if name=='all_sectors' else d.sector==99
            d2.loc[take,'target_btjd']=aligned[take]
            phase2=(d2.target_btjd.to_numpy()-clock.epoch)/clock.period
            result,*_=fit(d2,projected(phase2),e)
            reruns.append(dict(choice=name,radius=ap,half_window=window,**result))
    pd.DataFrame(reruns).to_csv(HERE/'aperture_sensitivity.csv',index=False)
    freeX=np.column_stack((np.ones(len(s)),d.cycle,s,np.cos(2*np.pi*phase)))
    free=np.linalg.solve(freeX,(d.target_btjd-2234.91-29.9715*d.cycle)*1440)
    result=dict(A_epoch=float(clock.epoch),A_period=float(clock.period),fit=main,
                free_phase=dict(rank=int(np.linalg.matrix_rank(freeX)),dof=0,
                                sine=free[2],cosine=free[3],amplitude=np.hypot(free[2],free[3])),
                input_hashes={str(p.relative_to(STAR)):hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in [TIMES,CLOCKS,VARIANTS]})
    (HERE/'summary.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print(json.dumps(result,indent=1));print(out.to_string(index=False))
    print(pd.DataFrame(loo).round(3).to_string(index=False))
    print(pd.DataFrame(models).query("errors=='floor5'")[['model','K','interval_low','interval_high','F_p']].round(2).to_string(index=False))
if __name__=='__main__':run()
