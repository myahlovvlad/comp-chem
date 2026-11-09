"""QSAR/QSPR training, validation and prediction with scaffold isolation and safe artifacts.

No target is synthesized from descriptors. Labels, endpoint, units and provenance
must be supplied. Test labels never select a model or preprocessing parameters.
"""
import csv
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path

FEATURES=('MolWt','MolLogP','TPSA','NumHDonors','NumHAcceptors','NumRotatableBonds',
          'FractionCSP3','RingCount','HeavyAtomCount','NumHeteroatoms','LabuteASA','qed')
VERSION='morgan2-2048+rdkit12.v1'

def _hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def _json(path,value):
    Path(path).write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')

def _versions():
    return {name:importlib.metadata.version(name) for name in ['scikit-learn','rdkit','numpy','scipy','skops']}

def _structure(smiles):
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
    mol=Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms()==0 or mol.GetNumHeavyAtoms()>256:raise ValueError('Invalid/empty molecule or >256 heavy atoms')
    if len(Chem.GetMolFrags(mol))!=1:raise ValueError('Disconnected structures require an explicit salt/mixture curation step')
    canonical=Chem.MolToSmiles(mol,isomericSmiles=True)
    scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=mol,includeChirality=False)
    # Empty Murcko scaffolds remain one group: acyclic compounds are not split
    # across folds merely to obtain convenient dataset sizes or scores.
    return mol,canonical,scaffold or '<ACYCLIC>'

def features(smiles):
    import numpy as np
    from rdkit.Chem import rdFingerprintGenerator,Descriptors
    generator=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
    methods=dict(Descriptors._descList);rows=[];identities=[];groups=[];bits=[]
    for text in smiles:
        mol,canonical,scaffold=_structure(text)
        fingerprint=generator.GetFingerprint(mol)
        bitrow=generator.GetFingerprintAsNumPy(mol)
        values=[]
        for name in FEATURES:
            value=float(methods[name](mol));values.append(value if math.isfinite(value) else float('nan'))
        rows.append(np.concatenate([bitrow.astype(float),values]));identities.append(canonical);groups.append(scaffold);bits.append(fingerprint)
    return np.asarray(rows),identities,groups,bits

def load_dataset(dataset,*,task,smiles_column='smiles',target_column='target',duplicate_policy='reject'):
    path=Path(dataset)
    if path.stat().st_size>50*1024*1024:raise ValueError('Dataset exceeds 50 MiB')
    if task not in ['regression','classification']:raise ValueError('Task must be regression or classification')
    if duplicate_policy not in ['reject','aggregate']:raise ValueError('Unknown duplicate policy')
    records={};duplicates=[]
    with path.open(encoding='utf-8-sig',newline='') as stream:
        reader=csv.DictReader(stream)
        if not reader.fieldnames or not {smiles_column,target_column}<=set(reader.fieldnames):raise ValueError('Missing smiles/target columns')
        for index,row in enumerate(reader):
            if index>=20000:raise ValueError('Training limit: 20000 rows')
            try:
                _,canonical,group=_structure(row[smiles_column]);value=float(row[target_column])
                if not math.isfinite(value) or (task=='classification' and value not in [0,1]):raise ValueError('Invalid target')
            except Exception as error:raise ValueError(f'Invalid dataset row {index+2}: {error}') from error
            if canonical in records:duplicates.append(index+2);records[canonical]['values'].append(value)
            else:records[canonical]={'smiles':canonical,'group':group,'values':[value],'source_row':index+2}
    import numpy as np
    curated=[]
    for row in records.values():
        values=row.pop('values')
        if len(set(values))>1 and (duplicate_policy=='reject' or task=='classification'):raise ValueError('Conflicting labels for the same molecular identity; curate assay conditions before training')
        row['target']=float(np.median(values));row['replicate_count']=len(values);curated.append(row)
    if len(curated)<60:raise ValueError('At least 60 unique molecules are required for this workflow')
    return curated,{'source_rows':sum(r['replicate_count'] for r in curated),'unique_molecules':len(curated),'duplicate_rows':duplicates,'policy':duplicate_policy}

def _metrics(y,pred,task):
    from sklearn import metrics
    if task=='regression':return {'mae':float(metrics.mean_absolute_error(y,pred)),'rmse':float(metrics.root_mean_squared_error(y,pred)),'r2':float(metrics.r2_score(y,pred))}
    if len(set(y))!=2:raise ValueError('Both classes must be present for classification evaluation')
    return {'auroc':float(metrics.roc_auc_score(y,pred)),'average_precision':float(metrics.average_precision_score(y,pred)),'brier':float(metrics.brier_score_loss(y,pred)),'balanced_accuracy':float(metrics.balanced_accuracy_score(y,pred>=.5))}

def _predict(model,x,task):
    return model.predict(x) if task=='regression' else model.predict_proba(x)[:,1]

def _bootstrap(y,pred,baseline,task,seed):
    import numpy as np
    rng=np.random.default_rng(seed);scores=[]
    for _ in range(400):
        selected=rng.integers(0,len(y),len(y))
        if task=='classification' and len(set(y[selected]))<2:continue
        a=_metrics(y[selected],pred[selected],task);b=_metrics(y[selected],baseline[selected],task)
        scores.append(b['mae']-a['mae'] if task=='regression' else a['auroc']-b['auroc'])
    if len(scores)<100:raise ValueError('Insufficient valid bootstrap replicates')
    return {'method':'paired molecule bootstrap; descriptive under scaffold shift, not universal coverage','replicates':len(scores),'improvement_95ci':[float(np.quantile(scores,.025)),float(np.quantile(scores,.975))]}

def _split(y,groups,task,seed):
    import numpy as np
    from sklearn.model_selection import GroupShuffleSplit,StratifiedGroupKFold
    indices=np.arange(len(y));groups=np.asarray(groups)
    if len(set(groups))<10:raise ValueError('At least 10 distinct scaffold groups required')
    if task=='classification':
        folds=list(StratifiedGroupKFold(5,shuffle=True,random_state=seed).split(indices,y,groups))
        test=folds[0][1];cal=folds[1][1];train=np.setdiff1d(indices,np.concatenate([test,cal]))
    else:
        rest,test=next(GroupShuffleSplit(1,test_size=.2,random_state=seed).split(indices,y,groups))
        tr,ca=next(GroupShuffleSplit(1,test_size=.25,random_state=seed+1).split(rest,y[rest],groups[rest]));train=rest[tr];cal=rest[ca]
    parts={'train':train,'calibration':cal,'test':test}
    if any(len(v)<10 for v in parts.values()):raise ValueError('A scaffold split has fewer than 10 molecules; supply a larger/more diverse dataset')
    if task=='classification' and any(len(set(y[v]))!=2 for v in parts.values()):raise ValueError('Both classes required in every split; no automatic test-driven reseeding')
    for a,b in [('train','calibration'),('train','test'),('calibration','test')]:
        if set(groups[parts[a]]) & set(groups[parts[b]]):raise ValueError('Scaffold leakage detected')
    return parts

def train(dataset,output,*,task,endpoint,unit,dataset_source,dataset_license,smiles_column='smiles',target_column='target',seed=42,duplicate_policy='reject',ad_min_similarity=.3,alpha=.1):
    import numpy as np
    from sklearn.pipeline import Pipeline
    from sklearn.impute import SimpleImputer
    from sklearn.preprocessing import StandardScaler
    from sklearn.ensemble import RandomForestRegressor,RandomForestClassifier
    from sklearn.linear_model import Ridge,LogisticRegression
    from sklearn.dummy import DummyRegressor,DummyClassifier
    from sklearn.model_selection import GroupKFold,StratifiedGroupKFold,GridSearchCV,cross_val_score
    from sklearn.base import clone
    import skops.io as sio
    if not all(isinstance(v,str) and v.strip() for v in [endpoint,unit,dataset_source,dataset_license]):raise ValueError('Endpoint, unit, dataset source and license status must be explicit')
    if not (0<alpha<.5 and 0<=ad_min_similarity<=1):raise ValueError('Invalid alpha or applicability threshold')
    output=Path(output)
    if output.exists():raise ValueError('Refuse to overwrite an existing model directory')
    data,curation=load_dataset(dataset,task=task,smiles_column=smiles_column,target_column=target_column,duplicate_policy=duplicate_policy)
    x,canonical,groups,bits=features([r['smiles'] for r in data]);y=np.asarray([r['target'] for r in data]);parts=_split(y,groups,task,seed)
    tr,cal,te=(parts[k] for k in ['train','calibration','test']);groups=np.asarray(groups)
    estimator=RandomForestRegressor(n_estimators=128,n_jobs=1,random_state=seed) if task=='regression' else RandomForestClassifier(n_estimators=128,class_weight='balanced',n_jobs=1,random_state=seed)
    linear=Ridge() if task=='regression' else LogisticRegression(max_iter=3000,class_weight='balanced',random_state=seed)
    cv=GroupKFold(3) if task=='regression' else StratifiedGroupKFold(3,shuffle=True,random_state=seed)
    pipeline=Pipeline([('impute',SimpleImputer(strategy='median',keep_empty_features=True)),('scale',StandardScaler()),('model',estimator)])
    grids=[{'model':[estimator],'model__min_samples_leaf':[1,3],'model__max_features':['sqrt',.5]}, {'model':[linear],('model__alpha' if task=='regression' else 'model__C'):[1.0,10.0]}]
    scoring='neg_mean_absolute_error' if task=='regression' else 'roc_auc'
    search=GridSearchCV(pipeline,grids,cv=cv,scoring=scoring,n_jobs=2,error_score='raise',return_train_score=False)
    search.fit(x[tr],y[tr],groups=groups[tr]);model=search.best_estimator_
    # Negative control is evaluated on training CV only, never used to reseed or
    # choose a different model after observing held-out test performance.
    shuffled=np.random.default_rng(seed).permutation(y[tr])
    scramble=cross_val_score(clone(model),x[tr],shuffled,groups=groups[tr],cv=cv,scoring=scoring,n_jobs=2,error_score='raise')
    dummy=(DummyRegressor(strategy='mean') if task=='regression' else DummyClassifier(strategy='prior')).fit(x[tr],y[tr])
    prediction=_predict(model,x[te],task);baseline=_predict(dummy,x[te],task)
    score=_metrics(y[te],prediction,task);baseline_score=_metrics(y[te],baseline,task);ci=_bootstrap(y[te],prediction,baseline,task,seed)
    calibration=_predict(model,x[cal],task)
    nonconformity=np.abs(y[cal]-calibration) if task=='regression' else 1-np.where(y[cal]==1,calibration,1-calibration)
    rank=math.ceil((len(cal)+1)*(1-alpha))
    if rank>len(cal):raise ValueError('Calibration partition too small for the requested conformal alpha')
    q=float(np.sort(nonconformity)[rank-1])
    coverage=float(np.mean(np.abs(y[te]-prediction)<=q)) if task=='regression' else float(np.mean(1-np.where(y[te]==1,prediction,1-prediction)<=q))
    passed=ci['improvement_95ci'][0]>0 and (score['r2']>0 if task=='regression' else score['auroc']>.5 and score['average_precision']>float(y[te].mean()))
    split_report={name:[{'canonical_smiles':canonical[i],'scaffold':str(groups[i]),'source_row':data[i]['source_row']} for i in idx] for name,idx in parts.items()}
    card={'schema':'comp-chem.qsar-model.v1','endpoint':endpoint,'unit':unit,'task':task,'status':'validated' if passed else 'validation_failed','acceptance_rule':'paired bootstrap 95% improvement CI lower > 0 and R2>0 (regression), or AUROC>0.5 and AP>test prevalence (classification); fixed before test',
          'dataset':{'sha256':_hash(dataset),'source':dataset_source,'license_status':dataset_license,'smiles_column':smiles_column,'target_column':target_column,'curation':curation},'seed':seed,'features':{'recipe':VERSION,'radius':2,'bits':2048,'descriptors':list(FEATURES)},
          'versions':_versions(),'implementation_sha256':_hash(__file__),'model_type':type(model.named_steps['model']).__name__,'split':{'method':'scaffold-disjoint; acyclic group kept intact','counts':{k:len(v) for k,v in parts.items()},'scaffold_overlap':False},
          'selection':{'cv_folds':3,'candidate_count':len(search.cv_results_['params']),'best_cv_score':float(search.best_score_),'best_parameters':{k:str(v) for k,v in search.best_params_.items()},'test_used_for_selection':False},
          'test_metrics':score,'dummy_test_metrics':baseline_score,'bootstrap':ci,'y_scrambling':{'training_cv_scores':[float(v) for v in scramble],'scope':'negative control; not an independent test'},
          'uncertainty':{'method':'split conformal residual interval or class set','alpha':alpha,'quantile':q,'test_empirical_coverage':coverage,'coverage_guarantee':'No guarantee under scaffold or assay distribution shift'},
          'applicability':{'method':'maximum Morgan Tanimoto to training molecules','minimum_similarity':ad_min_similarity,'reference':'training partition only'},
          'limitations':['One endpoint/assay definition per model','Predictions are model estimates, not experimental observations','Scaffold-disjoint test is not prospective experimental validation','Probability calibration is assessed by Brier; conformal class sets are not calibrated event probabilities'],
          'training_identities':[canonical[i] for i in tr]}
    output.mkdir(parents=True)
    try:
        sio.dump(model,output/'model.skops');_json(output/'splits.json',split_report)
        _json(output/'test-predictions.json',[{'smiles':canonical[i],'observed':float(y[i]),'predicted':float(prediction[j]),'baseline':float(baseline[j])} for j,i in enumerate(te)])
        _json(output/'model-card.json',card)
        _json(output/'manifest.json',{'schema':'comp-chem.qsar-artifact.v1','files':{name:_hash(output/name) for name in ['model.skops','model-card.json','splits.json','test-predictions.json']}})
    except BaseException:
        # Incomplete artifacts are left with no success receipt, never accepted
        # as usable models or silently retried with a different test partition.
        raise
    return {'schema':'comp-chem.qsar-training.v1','model_dir':str(output),'status':'ok' if passed else 'partial','validation_status':card['status'],'metrics':score,'baseline':baseline_score,'counts':card['split']['counts'],'model_card_sha256':_hash(output/'model-card.json')}

def _load(model_dir,allow_unvalidated=False):
    import skops.io as sio
    root=Path(model_dir);manifest=json.loads((root/'manifest.json').read_text(encoding='utf-8'))
    if manifest.get('schema')!='comp-chem.qsar-artifact.v1' or set(manifest['files'])!={'model.skops','model-card.json','splits.json','test-predictions.json'}:raise ValueError('Unknown artifact schema or file set')
    for name,digest in manifest['files'].items():
        if _hash(root/name)!=digest:raise ValueError('Model artifact checksum mismatch: '+name)
    card=json.loads((root/'model-card.json').read_text(encoding='utf-8'))
    if card['versions']!=_versions() or card['features']['recipe']!=VERSION or card['implementation_sha256']!=_hash(__file__):raise ValueError('Model feature/runtime version mismatch; retrain or use the recorded environment')
    if card['status']!='validated' and not allow_unvalidated:raise ValueError('Model failed its acceptance gate; explicit allow_unvalidated is required for research use')
    untrusted=sio.get_untrusted_types(file=root/'model.skops')
    allowed={'numpy.dtype','sklearn.tree._tree.Tree'}
    if set(untrusted)-allowed:raise ValueError('Model contains untrusted serialized types: '+', '.join(sorted(set(untrusted)-allowed)))
    return sio.load(root/'model.skops',trusted=sorted(allowed)),card

def predict(model_dir,smiles,*,allow_extrapolation=False,allow_unvalidated=False):
    import numpy as np
    from rdkit import DataStructs,Chem
    from rdkit.Chem import rdFingerprintGenerator
    model,card=_load(model_dir,allow_unvalidated);generator=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
    train_bits=[generator.GetFingerprint(Chem.MolFromSmiles(s)) for s in card['training_identities']]
    if not isinstance(smiles,list) or not 1<=len(smiles)<=10000:raise ValueError('Supply 1..10000 SMILES strings')
    records=[]
    for i,text in enumerate(smiles):
        try:
            x,identity,_,bits=features([text]);similarity=float(max(DataStructs.BulkTanimotoSimilarity(bits[0],train_bits)))
            inside=similarity>=card['applicability']['minimum_similarity'];value=float(_predict(model,x,card['task'])[0]);q=card['uncertainty']['quantile']
            uncertainty={'interval':[value-q,value+q],'unit':card['unit']} if card['task']=='regression' else {'prediction_set':[c for c,p in [(0,1-value),(1,value)] if 1-p<=q]}
            available=inside or allow_extrapolation
            records.append({'id':i,'smiles':text,'canonical_smiles':identity[0],'status':'available' if available else 'unavailable','value':value if available else None,'unit':card['unit'],'method':card['model_type'],'endpoint':card['endpoint'],'reason':None if available else 'Outside training applicability domain','applicability':{'inside':inside,'maximum_training_tanimoto':similarity,'seen_in_training':identity[0] in card['training_identities']},'uncertainty':uncertainty if available else None,'model_validation_status':card['status'],'model_card_sha256':_hash(Path(model_dir)/'model-card.json')})
        except (ValueError,RuntimeError) as error:records.append({'id':i,'smiles':text,'status':'unavailable','value':None,'unit':card['unit'],'reason':str(error)})
    return {'schema':'comp-chem.qsar-predictions.v1','status':'partial' if any(r['status']=='unavailable' for r in records) else 'ok','records':records,'endpoint':card['endpoint'],'model_card_sha256':_hash(Path(model_dir)/'model-card.json')}

def validate(model_dir,dataset,*,dataset_source,dataset_license):
    import numpy as np
    model,card=_load(model_dir,allow_unvalidated=True)
    data,curation=load_dataset(dataset,task=card['task'],smiles_column=card['dataset']['smiles_column'],target_column=card['dataset']['target_column'])
    old=json.loads((Path(model_dir)/'splits.json').read_text(encoding='utf-8'))
    known={r['canonical_smiles'] for values in old.values() for r in values}
    if known & {r['smiles'] for r in data}:raise ValueError('External validation overlaps model development identities; it is not independent')
    x,_,_,_=features([r['smiles'] for r in data]);y=np.asarray([r['target'] for r in data])
    return {'schema':'comp-chem.qsar-external-validation.v1','endpoint':card['endpoint'],'metrics':_metrics(y,_predict(model,x,card['task']),card['task']),'dataset_sha256':_hash(dataset),'source':dataset_source,'license_status':dataset_license,'curation':curation,'identity_overlap':False,'scope':'External identities; assay/domain equivalence must be evaluated separately'}
