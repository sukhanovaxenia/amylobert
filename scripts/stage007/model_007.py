"""Small native-NaN classifiers with train-only categorical vocabularies."""
import math
import numpy as np
from sklearn.tree import DecisionTreeClassifier
from common_007 import digest

FORBIDDEN = {'case_id', 'group_id', 'group_primary', 'group_conservative_ig', 'legacy_fold',
             'pmid', 'PMID', 'source', 'source_key', 'outcome', 'model_label', 'label',
             'endpoint', 'endpoint_type', 'observation_id', 'homology_group_id', 'split_id'}


def validate_feature_contract(config, schema):
    if any(config[k] for k in ['hyperparameter_tuning', 'threshold_tuning', 'calibration']):
        raise ValueError('This fixed pilot has no tuning implementation; grouped inner CV is required before enabling tuning')
    if config['imputation'] != 'none_native_nan':
        raise ValueError('This pilot does not implement imputation')
    allowed = set(schema['feature_columns']) - FORBIDDEN
    for spec in config['features']:
        if spec['source'] not in allowed or spec['name'] in FORBIDDEN:
            raise ValueError('Forbidden or unapproved predictor')
        if spec['missing_source'] and spec['missing_source'] not in allowed:
            raise ValueError('Unapproved missingness indicator')
        if spec['derive'] not in (None, 'length'):
            raise ValueError('Unapproved feature transformation')
    for flags in config['extra_missing_flags'].values():
        if set(flags) - allowed:
            raise ValueError('Unapproved extra missing flags')


class Encoder:
    """No scaler, imputer or fitted feature selection; category levels use train only."""
    def __init__(self, config, view):
        if view not in config['views']:
            raise ValueError('Unknown ablation view')
        self.view = view
        selected = config['features']
        if view in ['chemistry_sequence', 'conditions']:
            selected = [s for s in selected if s['group'] == view]
        self.specs = [] if view == 'missing_only' else selected
        groups = [view] if view in ['chemistry_sequence', 'conditions'] else ['chemistry_sequence', 'conditions']
        flags = {s['missing_source'] for s in selected if s['missing_source']}
        flags.update(k for group in groups for k in config['extra_missing_flags'].get(group, []))
        self.flags = [] if view == 'values_without_explicit_missing_flags' else sorted(flags)
        self.categories = None

    @staticmethod
    def value(row, spec):
        value = row[spec['source']]
        if spec['derive'] == 'length':
            if not isinstance(value, str) or not value:
                raise ValueError('Sequence is missing')
            return float(len(value))
        if spec['kind'] == 'numeric':
            if value is None:
                return float('nan')
            value = float(value)
            if not math.isfinite(value):
                raise ValueError('Unexpected nonfinite source number')
            return value
        if not isinstance(value, str):
            raise ValueError('Expected an explicit categorical level, including unknown')
        return value

    def fit(self, train_rows):
        if not train_rows:
            raise ValueError('Empty training data')
        self.categories = {s['name']: sorted({self.value(r, s) for r in train_rows})
                           for s in self.specs if s['kind'] == 'categorical'}
        names, groups = [], []
        for s in self.specs:
            cols = [s['name']] if s['kind'] == 'numeric' else [s['name'] + '=' + v for v in self.categories[s['name']]]
            names.extend(cols); groups.extend([s['group']] * len(cols))
        names.extend('missing::' + k for k in self.flags)
        groups.extend(['missing_indicators'] * len(self.flags))
        if len(set(names)) != len(names):
            raise ValueError('Duplicate encoded features')
        self.names = names; self.groups = groups
        return self

    def transform(self, rows):
        if self.categories is None:
            raise ValueError('Encoder is not fitted')
        output, audit = [], []
        for row in rows:
            values, unseen = [], []
            for s in self.specs:
                value = self.value(row, s)
                if s['kind'] == 'numeric':
                    values.append(value)
                else:
                    levels = self.categories[s['name']]
                    values.extend(float(value == level) for level in levels)
                    if value not in levels:
                        unseen.append({'feature': s['name'], 'level': value})
            for flag in self.flags:
                if not isinstance(row[flag], bool):
                    raise ValueError('Missingness flag must be an explicit Boolean')
                values.append(float(row[flag]))
            output.append(values); audit.append(unseen)
        return np.asarray(output, dtype=float), audit

    def state(self):
        return {'view': self.view, 'specifications': self.specs, 'missing_flags': self.flags,
                'categories': self.categories, 'encoded_features': self.names, 'feature_groups': self.groups,
                'numeric_missing_policy': 'preserve NaN; never fill',
                'unseen_categorical_policy': 'all-zero one-hot block; record unseen level'}


def matrix_payload(matrix):
    return [[None if math.isnan(v) else float(v) for v in row] for row in matrix]


class PilotModel:
    def __init__(self, config, model, view):
        self.config = config; self.model_name = model; self.view = view
        self.encoder = None; self.estimator = None; self.artifact = None

    def fit(self, train_rows, train_y, train_ids):
        if len(train_rows) != len(train_y) or len(train_y) != len(train_ids) or len(set(train_ids)) != len(train_ids):
            raise ValueError('Invalid training population')
        if set(train_y) != {0, 1}:
            raise ValueError('Both training classes required')
        if self.model_name == 'constant_positive':
            self.artifact = {'model': self.model_name, 'view': 'none', 'train_case_ids': list(train_ids),
                             'constant_score': 1.0, 'estimator_fitted': False, 'encoder': None, 'nodes': [],
                             'train_matrix_sha256': None, 'numeric_nan_count': None}
            return self
        if self.model_name not in self.config['models']:
            raise ValueError('Unknown model')
        self.encoder = Encoder(self.config, self.view).fit(train_rows)
        matrix, _ = self.encoder.transform(train_rows)
        self.estimator = DecisionTreeClassifier(**self.config['models'][self.model_name]).fit(matrix, train_y)
        tree = self.estimator.tree_
        positive_index = list(self.estimator.classes_).index(1)
        nodes = []
        for i in range(tree.node_count):
            leaf = bool(tree.children_left[i] == -1)
            threshold = float(tree.threshold[i])
            if not leaf and math.isinf(threshold) and threshold < 0:
                raise ValueError('Unsupported negative infinite tree threshold')
            nodes.append({'node': i, 'left': int(tree.children_left[i]), 'right': int(tree.children_right[i]),
                          'feature_index': None if leaf else int(tree.feature[i]),
                          'feature': None if leaf else self.encoder.names[tree.feature[i]],
                          'threshold': threshold if not leaf and math.isfinite(threshold) else None,
                          'missingness_only_split': not leaf and math.isinf(threshold),
                          'missing_go_to_left': bool(tree.missing_go_to_left[i]),
                          'n_train_samples': int(tree.n_node_samples[i]),
                          'p_positive': float(tree.value[i, 0, positive_index]), 'is_leaf': leaf})
        self.artifact = {'model': self.model_name, 'view': self.view, 'train_case_ids': list(train_ids),
                         'parameters': self.config['models'][self.model_name], 'encoder': self.encoder.state(),
                         'nodes': nodes, 'estimator_fitted': True,
                         'train_matrix_sha256': digest(matrix_payload(matrix)),
                         'numeric_nan_count': int(np.isnan(matrix).sum()),
                         'n_encoded_features': len(self.encoder.names),
                         'actual_depth': int(tree.max_depth),
                         'feature_importances': self.estimator.feature_importances_.tolist(),
                         'train_positive': int(sum(train_y)), 'train_conditional_negative': len(train_y) - int(sum(train_y))}
        return self

    def predict(self, rows):
        if self.artifact is None:
            raise ValueError('Model has not been fitted')
        if self.model_name == 'constant_positive':
            return np.ones(len(rows)), [[] for _ in rows]
        before = digest(self.encoder.state())
        matrix, unseen = self.encoder.transform(rows)
        scores = self.estimator.predict_proba(matrix)[:, list(self.estimator.classes_).index(1)]
        if before != digest(self.encoder.state()):
            raise ValueError('Test transform mutated the fitted encoder')
        return scores, unseen


def predict_from_artifact(artifact, rows):
    """Independent portable scoring of stored trees, without pickle or refitting."""
    if artifact['model'] == 'constant_positive':
        return [1.0] * len(rows)
    state = artifact['encoder']
    encoder = Encoder.__new__(Encoder)
    encoder.view = state['view']; encoder.specs = state['specifications']; encoder.flags = state['missing_flags']
    encoder.categories = state['categories']; encoder.names = state['encoded_features']; encoder.groups = state['feature_groups']
    matrix, _ = encoder.transform(rows)
    # sklearn's tree predictor uses float32 internally.
    matrix = matrix.astype(np.float32)
    scores = []
    for row in matrix:
        node = artifact['nodes'][0]
        while not node['is_leaf']:
            value = row[node['feature_index']]
            if math.isnan(float(value)):
                go_left = node['missing_go_to_left']
            else:
                go_left = node['missingness_only_split'] or value <= node['threshold']
            node = artifact['nodes'][node['left'] if go_left else node['right']]
        scores.append(node['p_positive'])
    return scores
