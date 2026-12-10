"""Shared data loading and weighted fixed-effects regression; preserved from original."""
import pathlib, zipfile, tempfile
import numpy as np
import pandas as pd
from scipy.linalg import solve


WEEKS=np.r_[np.arange(-52,0),np.arange(1,9)]
CONTROL='Placebo Control'

def load(archive):
    with zipfile.ZipFile(archive) as z, tempfile.TemporaryFile() as f:
        with z.open('Codes&Data/Data_April21.zip') as src:
            import shutil
            shutil.copyfileobj(src,f)
        f.seek(0)
        with zipfile.ZipFile(f) as zz:
            with zz.open('Data/StepUp Data/pptdata.csv') as s:
                a=pd.read_csv(s,usecols=['participant_id','week','visits','cohort','exp_condition','Lc','Ngc'])
            with zz.open('Data/Regression Output/main_coef.csv') as s:
                ref=pd.read_csv(s)
    return a[a.week<=8].copy(),ref

def prepare(a):
    arms=[CONTROL]+sorted(set(a.exp_condition)-{CONTROL}); names=np.array(arms)
    p=a[['participant_id','cohort','exp_condition','Lc','Ngc']].drop_duplicates('participant_id').sort_values('participant_id').reset_index(drop=True)
    p['arm']=pd.Categorical(p.exp_condition,categories=arms).codes
    y=a.pivot(index='participant_id',columns='week',values='visits').reindex(index=p.participant_id,columns=WEEKS).to_numpy(dtype=float)
    assert len(p)==61293 and len(arms)==54 and np.isfinite(y).sum()==2642901
    return p,y,names

class Cohort:
    def __init__(self,p,y,ids,post):
        self.ids=ids; self.arm=p.arm.to_numpy()[ids]; self.L=p.Lc.to_numpy()[ids]; self.ng=p.Ngc.to_numpy()[ids]
        self.y=y[ids,:] if post else y[ids,:-4]
        self.mask=np.isfinite(self.y); self.y=np.nan_to_num(self.y); self.T=self.mask.sum(1); self.post=post
        weeks=WEEKS if post else WEEKS[:-4]; self.phase=np.column_stack([(weeks>=1)&(weeks<=4)]+([(weeks>=5)&(weeks<=8)] if post else [])).astype(float)
        self.P=self.phase.shape[1]; self.K=53*self.P
        # Group participants with identical design and panel length within cohort and arm.
        keys=np.column_stack([self.arm,self.mask.astype(np.int8)])
        _, ix, self.g=np.unique(keys,axis=0,return_index=True,return_inverse=True)
        self.G=len(ix); self.A=self.mask[ix].astype(float); self.ga=self.arm[ix]; self.gt=self.T[ix]; self.gl=self.L[ix]; self.gng=self.ng[ix]
        self.Q=self.A[:,:,None]*(self.phase[None,:,:]-(self.A@self.phase/self.gt[:,None])[:,None,:]); self.Y=self.y-self.mask*(self.y.sum(1)/self.T)[:,None]
        self.cidx=np.maximum(self.ga-1,0); self.tr=self.ga>0
    def stats(self,keep,reweight):
        use=keep[self.ids]; n=np.bincount(self.g[use],minlength=self.G).astype(float)
        nc=np.bincount(self.arm[use],minlength=54)
        den=nc[self.ga] if reweight else self.gng
        w=self.gl/self.gt/np.maximum(den,1); v=n*w
        # Cohort-week FE normal equations after removing participant FE.
        H=np.diag(v@self.A)-(self.A.T*(v/self.gt))@self.A
        # Omit one active week per cohort; inactive weeks have zero columns.
        active=np.flatnonzero(np.diag(H)>1e-12); active=active[1:]
        dy=(self.Y[use]*(w[self.g[use],None])).sum(0)
        DX=np.zeros((self.A.shape[1],self.K)); XX=np.zeros((self.K,self.K)); xy=np.zeros(self.K)
        for j in range(self.P):
            ix=self.cidx[self.tr]+53*j
            np.add.at(DX.T,ix,self.Q[self.tr,:,j]*v[self.tr,None])
            for l in range(self.P):
                diag=np.sum(self.Q[self.tr,:,j]*self.Q[self.tr,:,l],axis=1)*v[self.tr]
                np.add.at(XX,(ix,self.cidx[self.tr]+53*l),diag)
            ixp=np.maximum(self.arm[use]-1,0)+53*j; trp=self.arm[use]>0
            zz=(self.Y[use]@self.phase[:,j])*w[self.g[use]]
            np.add.at(xy,ixp[trp],zz[trp])
        gamma=np.zeros_like(DX); eta=np.zeros(len(dy))
        if len(active):
            Hs=H[np.ix_(active,active)]
            vals=solve(Hs,np.column_stack([DX[active],dy[active]]),assume_a='pos')
            gamma[active]=vals[:,:self.K]; eta[active]=vals[:,-1]
        return XX-DX.T@gamma,xy-DX.T@eta,(use,w,gamma,eta,len(active))
    def residual_stats(self,b,aux):
        use,w,gamma,eta,df=aux; arm=self.arm[use]; mask=self.mask[use]; yy=self.Y[use]; ww=w[self.g[use]]; T=self.T[use]; tr=arm>0
        c=eta-gamma@b
        fit=np.broadcast_to(c,yy.shape).copy()
        for j in range(self.P):
            val=np.zeros(len(arm)); val[tr]=b[arm[tr]-1+53*j]
            fit+=val[:,None]*self.phase[:,j]
        fit=mask*(fit-(fit*mask).sum(1)[:,None]/T[:,None]); e=yy-fit
        score=-(e*ww[:,None])@gamma
        for j in range(self.P):
            score[np.flatnonzero(tr),arm[tr]-1+53*j]+=(e[tr]@self.phase[:,j])*ww[tr]
        return score.T@score,np.sum(ww[:,None]*e**2),np.sum(ww[:,None]*self.y[use]**2),np.sum(ww[:,None]*self.y[use]),np.sum(ww*T),int(T.sum()),int(use.sum()),df

def fit(cohorts,keep,reweight=False,se=False):
    stats=[c.stats(keep,reweight) for c in cohorts]; H=sum(x[0] for x in stats); b=solve(H,sum(x[1] for x in stats),assume_a='pos')
    if not se: return b
    m=[c.residual_stats(b,s[2]) for c,s in zip(cohorts,stats)]; meat=sum(x[0] for x in m); ss,yy,y,w,n,g,df=np.sum([x[1:] for x in m],axis=0); inv=np.linalg.inv(H)
    # Cluster finite-sample correction; participant FE are nested in clusters.
    k=len(b)+df+1; scale=g/(g-1)*(n-1)/(n-k)
    stderr=np.sqrt(np.diag(inv@meat@inv)*scale)
    r2=1-ss/(yy-y*y/w); adjusted_r2=1-(1-r2)*(n-1)/(n-g-df-len(b))
    return b,stderr,dict(n=int(n),participants=int(g),r2=r2,adjusted_r2=adjusted_r2,cluster_scale=scale)

def load_inputs(archive, local_data=None):
    """Load original OSF inputs, or an extracted Data/ directory."""
    if local_data:
        d = pathlib.Path(local_data)
        a = (pd.read_pickle(d/'data8.pkl') if (d/'data8.pkl').exists() else
             pd.read_csv(d/'Data/StepUp Data/pptdata.csv',
                         usecols=['participant_id','week','visits','cohort','exp_condition','Lc','Ngc']).query('week <= 8'))
        ref = pd.read_csv(d/'Data/Regression Output/main_coef.csv')
        return a, ref
    return load(archive)


def cohort_ids(p):
    return [np.array(x) for x in p.groupby('cohort', observed=True).indices.values()]
