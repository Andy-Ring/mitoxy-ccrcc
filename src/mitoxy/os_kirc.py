"""TCGA-KIRC survival endpoints and cohort-flow checks for Figure S1D."""
import numpy as np
import pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from .clinical import primary_diagnoses

MODELS = {
    'Unadjusted': ['mitoxy_sd'],
    'Age + sex': ['mitoxy_sd','age','male'],
    'Age + sex + grade + stage': ['mitoxy_sd','age','male','grade','stage'],
}

def latest(records, name):
    dated = pd.to_numeric(pd.Series([row.get(name) for row in records], dtype='object'), errors='coerce')
    return dated[np.isfinite(dated) & dated.ge(0)].max()

def endpoints(case):
    """Death requires a death date. Last-contact time is only used for a living patient."""
    demo = case.get('demographic') or {}
    status = str(demo.get('vital_status','')).strip().lower()
    death = {'alive':0.,'dead':1.}.get(status,np.nan)
    diagnosis = latest(primary_diagnoses(case),'days_to_last_follow_up')
    visits = case.get('follow_ups') or []
    follow = latest(visits,'days_to_follow_up')
    last = latest([v for v in visits if v.get('timepoint_category')=='Last Contact'],'days_to_follow_up')
    death_day = latest([demo],'days_to_death')
    def duration(value):
        if status=='dead':return death_day
        return value if status=='alive' else np.nan
    current=duration(np.fmax(diagnosis,follow))
    return dict(death=death,os_days=current,diagnosis_only=duration(diagnosis),
                last_contact=duration(np.fmax(diagnosis,last)),
                half_day=0.5 if current==0 else current)

def estimate(frame, cols):
    subset = frame[['time','death']+cols].replace([np.inf,-np.inf],np.nan).dropna()
    subset = subset[subset.time>0]
    if subset.empty or not subset.death.isin([0,1]).all() or not subset.death.sum():
        raise ValueError('Missing eligible risk set or invalid TCGA event indicator')
    if np.linalg.matrix_rank(subset[cols].values)!=len(cols):
        raise ValueError('Rank-deficient TCGA survival model')
    fit=PHReg(subset.time,subset[cols],status=subset.death.astype(int),ties='efron').fit(disp=False)
    i=cols.index('mitoxy_sd')
    beta,se=fit.params[i],fit.bse[i]
    if not np.isfinite([beta,se,fit.pvalues[i]]).all():
        raise ValueError('Nonfinite TCGA survival estimate')
    return dict(n=len(subset),events=int(subset.death.sum()),effect=float(np.exp(beta)),
                se=float(se),ci_low=float(np.exp(beta-1.96*se)),ci_high=float(np.exp(beta+1.96*se)),
                p_value=float(fit.pvalues[i]))

def fit_models(frame):
    if frame.sample_id.isna().any() or not frame.sample_id.is_unique:
        raise ValueError('One expression score per patient is required')
    rows=[]
    for time,analysis in [('os_days','Latest follow-up (primary)'),('diagnosis_only','Diagnosis only (superseded)'),
                          ('last_contact','Diagnosis or Last Contact only'),('half_day','Zero days assigned 0.5 day')]:
        use=frame.assign(time=frame[time])
        positive=use.time.gt(0)&use.death.notna()
        for name,cols in MODELS.items():
            result=estimate(use,cols)
            rows.append(dict(analysis=analysis,model=name,effect_type='hazard ratio',
                             effect_unit='per cohort SD',**result,censored=result['n']-result['events'],
                             reference_n=len(frame),no_usable_time_or_status=int((~positive).sum()),
                             zero_day_deaths=int((use.time.eq(0)&use.death.eq(1)).sum()),
                             zero_day_censored=int((use.time.eq(0)&use.death.eq(0)).sum()),
                             missing_covariates=int(positive.sum())-result['n'],
                             missing_grade=int((positive & use.grade.isna()).sum()) if 'grade' in cols else 0,
                             missing_stage=int((positive & use.stage.isna()).sum()) if 'stage' in cols else 0,
                             additional_censored_before_covariates=int((positive & use.death.eq(0)
                                                     & ~use.diagnosis_only.gt(0)).sum())))
    audit=pd.DataFrame(rows)
    fields = ['model','effect_type','effect_unit','n','events','effect','se','ci_low','ci_high','p_value']
    return audit.loc[audit.analysis.eq('Latest follow-up (primary)'), fields].copy(),audit
