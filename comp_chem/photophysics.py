"""Explicit-state Jablonski networks; unknown rates are never replaced by zero."""
import math

PROCESSES={
 'absorption':('up','same'), 'stimulated_emission':('down','same'),
 'fluorescence':('down','same'), 'phosphorescence':('down','different'),
 'internal_conversion':('down','same'), 'intersystem_crossing':('any','different'),
 'reverse_intersystem_crossing':('up','different'), 'vibrational_relaxation':('down','same'),
 'energy_transfer':('any','any'), 'electron_transfer':('any','any')}

def network(states,transitions,*,source,simulation=None):
    if not isinstance(source,str) or not source.strip():raise ValueError('State/transition source is required')
    if not 2<=len(states)<=64 or len(transitions)>256:raise ValueError('Network limit: 2..64 states, <=256 transitions')
    by_id={};clean=[]
    for row in states:
        if set(row)-{'id','energy_ev','multiplicity','electronic_state','vibrational_level'}:raise ValueError('Unknown state field')
        name=row['id'];energy=float(row['energy_ev']);spin=row['multiplicity']
        if not isinstance(name,str) or not name or name in by_id or not math.isfinite(energy) or energy<0 or type(spin)!=int or spin<1:raise ValueError('Invalid/duplicate state')
        by_id[name]=dict(row,energy_ev=energy)
    if min(r['energy_ev'] for r in by_id.values())!=0:raise ValueError('State energies must be relative to ground=0 eV')
    for i,row in enumerate(transitions):
        if set(row)-{'from','to','process','rate_s_inverse','rate_source','oscillator_strength','status'}:raise ValueError('Unknown transition field')
        a,b=by_id[row['from']],by_id[row['to']];process=row['process']
        if a is b or process not in PROCESSES:raise ValueError('Invalid transition or unknown process')
        direction,spin=PROCESSES[process];delta=b['energy_ev']-a['energy_ev']
        if direction=='up' and delta<=0 or direction=='down' and delta>=0:raise ValueError('Process/energy direction mismatch')
        same=a['multiplicity']==b['multiplicity']
        if spin=='same' and not same or spin=='different' and same:raise ValueError('Process/spin mismatch')
        if process=='vibrational_relaxation' and (not a.get('electronic_state') or a.get('electronic_state')!=b.get('electronic_state')):raise ValueError('Vibrational relaxation needs a shared electronic_state identity')
        rate=row.get('rate_s_inverse')
        if rate is not None and (not math.isfinite(rate) or rate<0 or not row.get('rate_source')):raise ValueError('Finite nonnegative rate and explicit rate_source required')
        strength=row.get('oscillator_strength')
        if strength is not None and (not math.isfinite(strength) or strength<0):raise ValueError('Invalid oscillator strength')
        clean.append(dict(row,id=i,energy_ev=abs(delta),rate_status='provided' if rate is not None else 'unavailable'))
    result={'schema':'comp-chem.photophysics.v1','source':source,'energy_unit':'eV','rate_unit':'s^-1','states':list(by_id.values()),'transitions':clean,
            'process_catalog':list(PROCESSES),'simulation':None,'scope':'Explicit finite-state model. Missing channels and geometry relaxation are not predicted; orbital gaps are not optical transition energies.'}
    if simulation is not None:
        import numpy as np
        from scipy.linalg import expm
        if set(simulation)-{'initial_populations','times_s','closed_network_confirmed'}:raise ValueError('Unknown simulation field')
        if simulation.get('closed_network_confirmed') is not True:raise ValueError('Confirm closed network: all relevant channels must be included')
        if any(r.get('rate_s_inverse') is None for r in clean):raise ValueError('Cannot simulate a network containing unknown rates')
        names=list(by_id);initial=simulation['initial_populations'];times=np.asarray(simulation['times_s'],dtype=float)
        if set(initial)!=set(names):raise ValueError('Provide an initial population for every state')
        p=np.asarray([initial[k] for k in names],dtype=float)
        if not np.all(np.isfinite(p)) or np.min(p)<0 or abs(p.sum()-1)>1e-10:raise ValueError('Initial probabilities must be finite, nonnegative and sum to 1')
        if times.ndim!=1 or not 1<=len(times)<=1000 or not np.all(np.isfinite(times)) or times[0]<0 or np.any(np.diff(times)<0):raise ValueError('Supply 1..1000 ordered nonnegative times in seconds')
        matrix=np.zeros((len(names),len(names)))
        for row in clean:
            a,b=names.index(row['from']),names.index(row['to']);rate=row['rate_s_inverse']
            matrix[b,a]+=rate;matrix[a,a]-=rate
        if max(times)*np.max(abs(matrix))>1e12:raise ValueError('Rate/time scale exceeds supported numerical budget')
        values=np.asarray([expm(matrix*t)@p for t in times])
        if not np.all(np.isfinite(values)) or np.min(values)<-1e-9 or np.max(abs(values.sum(axis=1)-1))>1e-8:raise ValueError('Population conservation failed')
        result['simulation']={'method':'continuous-time linear rate equations, scipy.linalg.expm','times_s':times.tolist(),'state_ids':names,'populations':np.maximum(values,0).tolist(),'max_population_sum_error':float(np.max(abs(values.sum(axis=1)-1)))}
    return result

def from_electronic(result):
    states=[{'id':'S0','energy_ev':0,'multiplicity':1}]
    transitions=[]
    for row in result['excitations']:
        states.append({'id':row['id'],'energy_ev':row['energy_ev'],'multiplicity':row['multiplicity']})
        if row['multiplicity']==1:
            transitions.append({'from':'S0','to':row['id'],'process':'absorption','oscillator_strength':row['oscillator_strength'],'status':'calculated vertical CIS; rate unavailable'})
    if len(states)<2:return None
    return network(states,transitions,source='Hartree RHF/CIS vertical excitations at supplied ground-state geometry; no excited-state geometry optimization, SOC or rate calculation')
