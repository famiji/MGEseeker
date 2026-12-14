#!/usr/bin/env python3
"""PhiSpy wrapper: reuse a locally saved RandomForest model instead of retraining
500 trees for every genome (train once with fixed seed, save to disk).

Model path: environment variable PHISPY_RF_MODEL (joblib file, ~444 MB).
If missing it is trained with random_state=42 and saved (atomic rename).
Only the default 5 metrics without --phmms are supported.
"""
import os

import joblib
import numpy as np
from importlib.resources import files, as_file
from sklearn.ensemble import RandomForestClassifier

import PhiSpyModules

DEFAULT_METRICS = {'orf_length_med', 'shannon_slope', 'at_skew', 'gc_skew', 'max_direction'}
MODEL = os.environ.get('PHISPY_RF_MODEL', '')


def cached_randomforest(**kwargs):
    if kwargs['phmms'] or set(kwargs['metrics']) != DEFAULT_METRICS:
        raise RuntimeError('phispy_cached supports only the default 5 metrics without phmms')
    test_data = np.delete(np.asarray(kwargs['test_data']), [5], axis=1)
    if MODEL and os.path.exists(MODEL):
        clf = joblib.load(MODEL)
    else:
        data_file = files('PhiSpyModules').joinpath(kwargs['training_set'])
        with as_file(data_file) as path, open(path, 'r') as handle:
            train_data = np.genfromtxt(handle, delimiter='\t', skip_header=1, filling_values=1)
        train_data = np.delete(train_data, [5], axis=1)
        clf = RandomForestClassifier(
            n_estimators=kwargs['randomforest_trees'],
            n_jobs=kwargs['threads'],
            random_state=42)
        clf.fit(train_data[:, :-1], train_data[:, -1].astype('int'))
        if MODEL:
            d = os.path.dirname(MODEL)
            if d:
                os.makedirs(d, exist_ok=True)
            tmp = f'{MODEL}.tmp.{os.getpid()}'
            joblib.dump(clf, tmp, compress=0)
            os.replace(tmp, MODEL)
    return clf.predict_proba(test_data)[:, 1]


PhiSpyModules.call_randomforest = cached_randomforest
PhiSpyModules.run()
