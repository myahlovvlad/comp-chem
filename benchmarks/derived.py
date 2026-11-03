"""Unit-aware derived descriptors from supplied, attributed measurements.
These functions perform arithmetic/fitting; they do not simulate reactions,
catalyst surfaces or transition states.
"""
import json,math,hashlib
from pathlib import Path
import numpy as np
from benchmarks.properties import value,missing
ENERGY={'kJ/mol':1.0,'kcal/mol':4.184,'hartree':2625.49963948,'eV':96.4853321233}
def positive(x,name,allow_zero=False):
    x=float(x)
    if not math.isfinite(x) or (x<0 if allow_zero else x<=0):raise ValueError(f'{name} must be finite and positive')
    return x

def catalysis(product_mol,active_site_mol,time_sec,source):
    product_mol=positive(product_mol,'product mol',True);active_site_mol=positive(active_site_mol,'active-site mol');time_sec=positive(time_sec,'elapsed seconds')
    if not source:raise ValueError('Measurement source required')
    ton=product_mol/active_site_mol
    return dict(entity='catalysis',descriptors=dict(TON=value(ton,'','mol product / mol active sites',source),TOF_average=value(ton/time_sec,'s^-1','TON / elapsed time; average, not necessarily initial-rate TOF',source,dict(time_sec=time_sec)),adsorbate_binding_energy=missing('Requires attributed combined/surface/adsorbate energies at compatible levels of theory')),inputs=dict(product_mol=product_mol,active_site_mol=active_site_mol,time_sec=time_sec),interpretation=['Site count is an input assumption; this does not infer active sites or a mechanism. Catalyst deactivation/time dependence can make average TOF differ from instantaneous TOF.'])

def arrhenius(path):
    data=json.loads(Path(path).read_text(encoding='utf-8-sig'));rows=data['measurements'];source=data.get('source')
    if not source or not data.get('rate_unit'):raise ValueError('Rate unit and measurement source required')
    if len(rows)<3:raise ValueError('At least three temperature/rate measurements required')
    t=np.array([positive(r['temperature_K'],'temperature') for r in rows]);k=np.array([positive(r['rate_constant'],'rate') for r in rows])
    if len(set(t))<3:raise ValueError('At least three distinct temperatures required')
    x=1/t;y=np.log(k);slope,intercept=np.polyfit(x,y,1);fit=slope*x+intercept;variance=float(np.sum((y-y.mean())**2));r2=1-float(np.sum((y-fit)**2))/variance if variance>0 else None
    ea=-slope*8.31446261815324/1000
    return dict(entity='reaction_kinetics',descriptors=dict(activation_energy_Arrhenius=value(float(ea),'kJ/mol','linear fit ln(k)=ln(A)-Ea/(R*T)',source,dict(temperature_range_K=[float(t.min()),float(t.max())])),ln_preexponential_factor=value(float(intercept),f'ln({data["rate_unit"]})','Arrhenius fit intercept; log avoids overflow',source),R_squared=value(r2,'','fit diagnostic'),measurements=value(len(rows))),interpretation=['Apparent activation energy assumes Arrhenius behavior over the supplied range. It is not a computed transition-state barrier or proof of a reaction mechanism.'])

def reaction_energetics(path):
    data=json.loads(Path(path).read_text(encoding='utf-8-sig'));reactants=data['reactants'];products=data['products']
    if not reactants or not products:raise ValueError('Both stoichiometric sides required')
    components=reactants+products
    for c in components:
        if not all(k in c for k in ['entity_id','coefficient','unit','temperature_K','phase','source']):raise ValueError('Each component needs identity, coefficient, energy unit, temperature, phase and source')
        positive(c['coefficient'],'stoichiometric coefficient');positive(c['temperature_K'],'temperature',True)
        if c['unit'] not in ENERGY or not c['source']:raise ValueError('Unsupported energy unit or missing source')
    if max(float(c['temperature_K']) for c in components)-min(float(c['temperature_K']) for c in components)>1e-6:raise ValueError('Component temperatures differ')
    descriptors={}
    for field,name in [('enthalpy','delta_H_reaction'),('gibbs','delta_G_reaction'),('electronic_energy','delta_E_electronic')]:
        if not all(field in c for c in components):descriptors[name]=missing('Missing compatible component '+field);continue
        values=[float(c[field]) for c in components]
        if not all(math.isfinite(v) for v in values):raise ValueError('Nonfinite component energy')
        delta=sum(float(c['coefficient'])*float(c[field])*ENERGY[c['unit']] for c in products)-sum(float(c['coefficient'])*float(c[field])*ENERGY[c['unit']] for c in reactants)
        descriptors[name]=value(delta,'kJ/mol reaction','stoichiometric products minus reactants; compatible conventions are input responsibility',source=[c['source'] for c in components],conditions=dict(temperature_K=components[0]['temperature_K'],phases=[c['phase'] for c in components]))
    return dict(entity='reaction_thermochemistry',descriptors=descriptors,components=data,interpretation=['No missing enthalpy, entropy, solvation or standard-state correction is invented. Component identities, stoichiometry and energy reference conventions must be compatible.'])
