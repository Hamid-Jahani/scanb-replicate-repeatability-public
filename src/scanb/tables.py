"""Generate manuscript tables and traceable cross-task summaries."""

import json
from math import isfinite
from numbers import Real

import pandas as pd

from .numbers import NumberRegistry, slug


FAMILY_LABELS = {'single_gene': 'Single gene', 'ridge': 'Ridge', 'elastic_net': 'Elastic net',
                 'gbt': 'GBT', 'ktsp': 'kTSP', 'permuted_ridge': 'Permuted ridge',
                 'norm_matched_random': 'Random weights', 'majority': 'Majority'}
MAIN_MODELS = ('single_gene', 'ridge', 'elastic_net', 'gbt', 'ktsp')
PERCENT = {'err', 'flip_rate', 'gray_zone_occupancy', 'discordant_occupancy', 'concordant_occupancy',
           'discordant_flip_above', 'predicted_pair_flip_rate', 'prevalence'}
COUNT = {'n_flips', 'flips_up', 'flips_down'}


def tex_escape(text):
    substitutions = {'&': r'\&', '%': r'\%', '$': r'\$', '#': r'\#', '_': r'\_', '{': r'\{',
                     '}': r'\}', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}', '\\': r'\textbackslash{}'}
    return ''.join(substitutions.get(character, character) for character in str(text))


def _read(root, name):
    return pd.read_csv(root / f'results/tables/{name}.csv')


def _format(metric):
    if metric in PERCENT:
        return 'percent'
    if metric in COUNT:
        return 'count'
    return 'decimal'


def _value(registry, key, n, source, form):
    return registry.add(key, n, source, format=form) if pd.notna(n) and isfinite(n) else 'NA'


def estimate(registry, key, row, source, form, *, stacked=False, point_prefix=''):
    point = point_prefix + _value(registry, key, row.estimate, source, form)
    if pd.notna(row.lower) and pd.notna(row.upper):
        lower = _value(registry, key + '_lower', row.lower, source, form)
        upper = _value(registry, key + '_upper', row.upper, source, form)
        if stacked:
            return rf'\shortstack[r]{{{point} \\ ({lower}, {upper})}}'
        return f'{point} ({lower}, {upper})'
    return point


def _save_table(path, columns, heading, rows, *, long=False):
    tag = 'longtable' if long else 'tabular'
    quote = r' \\'
    lines = [f'\\begin{{{tag}}}{{{columns}}}', r'\toprule',
             ' & '.join(heading) + quote, r'\midrule']
    if long:
        lines += [r'\endfirsthead', r'\toprule', ' & '.join(heading) + quote, r'\midrule', r'\endhead']
    lines += [' & '.join(cells) + quote for cells in rows]
    lines += [r'\bottomrule', f'\\end{{{tag}}}']
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')


def _cohort_table(frame, registry, generated):
    column_order = ['replicated', 'non_replicated']
    filters = {'tumors': ['all'], 'age at diagnosis': ['median'], 'tumor size': ['median'], 'er status': ['1'],
               'pgr status': ['1'], 'her2 status': ['1'], 'ki67 status': ['1'], 'nhg': ['G3']}
    names = {'tumors': 'Tumors', 'age at diagnosis': 'Age at diagnosis, years', 'tumor size': 'Tumor size, mm',
             'er status': 'ER positive', 'pgr status': 'PgR positive', 'her2 status': 'HER2 positive',
             'ki67 status': 'Ki67 high', 'nhg': 'Grade 3'}
    rows = [
        ['GEO accession', 'GSE81538', 'GSE96058'],
        ['Tumors', r'\res{development_n}', r'\res{validation_primary_n}'],
        ['Technical replicate profiles', '---', r'\res{pairs_total_n}'],
        ['Reference genome', 'hg19', 'hg38'],
        ['Tissue preservation', 'Snap-frozen', 'RNAlater'],
        ['Pathology reference', 'Consensus assessments', 'Routine pathology'],
        [r'\addlinespace\textbf{Validation characteristics}', r'\textbf{Replicated}', r'\textbf{Non-replicated}'],
    ]
    mapping = frame.set_index(['characteristic', 'value', 'group'])
    for characteristic, values in filters.items():
        for value in values:
            cells = []
            for group in column_order:
                row = mapping.loc[(characteristic, value, group)]
                form = 'count' if value == 'all' else 'decimal' if value == 'median' else 'percent'
                key = slug('t1', group, characteristic, value)
                cells.append(estimate(registry, key, row, 'representativeness.csv', form))
            rows.append([names[characteristic], *cells])
        if characteristic == 'ki67 status':
            missing = frame.loc[frame['characteristic'].eq(characteristic) & frame['value'].fillna('NA').eq('NA')]
            missing = missing.set_index('group').reindex(column_order, fill_value=0)
            cells = []
            for group, row in missing.iterrows():
                key = slug('t1', group, 'ki67_missing')
                count = _value(registry, key + '_n', row['count'], 'representativeness.csv', 'count')
                rate = _value(registry, key + '_proportion', row['estimate'], 'representativeness.csv', 'percent')
                cells.append(f'{count} ({rate})')
            rows.append(['Ki67 missing', *cells])
    _save_table(generated / 't1_cohorts.tex', 'lrr', ['Characteristic', 'Development', 'Validation'], rows)


def _accuracy_reliability(accuracy, reliability, registry, generated, config):
    acc = accuracy.set_index(['task', 'model', 'estimand'])
    rep = reliability.set_index(['task', 'model', 'estimand'])
    acc_metrics = ('auc', 'kappa', 'calibration_intercept', 'calibration_slope')
    rep_metrics = ('sigma_w', 'q95_abs_d', 'icc_pop', 'flip_rate', 'err')
    accuracy_rows, repeatability_rows = [], []
    for task in config['tasks']:
        for model in MAIN_MODELS:
            prefix = slug('t2', task, model)
            n = _value(registry, prefix + '_labeled_n', acc.loc[(task, model, 'auc'), 'n'], 'accuracy.csv', 'count')
            label = [task, FAMILY_LABELS[model]]
            accuracy_estimates = [*label, n]
            for metric in acc_metrics:
                accuracy_estimates.append(estimate(registry, prefix + '_' + metric, acc.loc[(task, model, metric)],
                                                   'accuracy.csv', 'decimal', stacked=True))
            accuracy_rows.append(accuracy_estimates)
            repeatability_estimates = label.copy()
            for metric in rep_metrics:
                row = rep.loc[(task, model, metric)]
                point_prefix = ''
                if metric == 'flip_rate':
                    count = rep.loc[(task, model, 'n_flips'), 'estimate']
                    point_prefix = _value(registry, prefix + '_flip_count', count, 'reliability.csv', 'count') + ', '
                repeatability_estimates.append(estimate(registry, prefix + '_' + metric, row, 'reliability.csv',
                                                        _format(metric), stacked=True, point_prefix=point_prefix))
            repeatability_rows.append(repeatability_estimates)
    columns = '@{}llrrrrr@{}'
    _save_table(generated / 't2_accuracy.tex', columns,
                ['Task', 'Model', r'Labeled $n$', 'AUC', r'$\kappa$', 'Intercept', 'Slope'], accuracy_rows)
    _save_table(generated / 't2_reliability.tex', columns,
                ['Task', 'Model', r'$\sigma_w$', r'$q_{95}$', r'ICC$_{\mathrm{pop}}$', 'Flips', 'ERR'], repeatability_rows)


def _gray_zone(reliability, discordance, registry, generated, config):
    rel = reliability.loc[reliability['model'].eq('ridge')].set_index(['task', 'estimand'])
    ds = discordance.set_index(['task', 'estimand'])
    rows = []
    names = ('gray_zone_width', 'gray_zone_occupancy', 'discordant_occupancy', 'concordant_occupancy',
             'occupancy_ratio', 'discordant_flip_above')
    for task in config['tasks']:
        entries = [task]
        for metric in names:
            frame, source = (rel, 'reliability.csv') if metric.startswith('gray') else (ds, 'discordance.csv')
            entries.append(estimate(registry, slug('t3', task, metric), frame.loc[(task, metric)],
                                    source, _format(metric), stacked=True))
        rows.append(entries)
    cutoff = registry.add('discordance_flip_probability', config['estimands']['discordance_flip_probability'],
                          'config/analysis.yaml', format='percent')
    _save_table(generated / 't3_gray_zone.tex', '@{}lrrrrrr@{}',
                ['Task', 'Full width', 'Occupancy', 'Discordant', 'Concordant', 'Ratio',
                 rf'\shortstack[r]{{Discordant with \\ flip probability $\geq$ {cutoff}}}'], rows)


def _register_ranges(registry, prefix, frame, source, metrics):
    for metric, form in metrics.items():
        entries = frame.loc[frame['estimand'].eq(metric), 'estimate'].dropna()
        if not len(entries):
            raise ValueError(f'Cannot write a cross-task range for {metric}')
        registry.add(slug(prefix, metric, 'min'), entries.min(), source, format=form)
        registry.add(slug(prefix, metric, 'max'), entries.max(), source, format=form)


def _long_estimates(frame, registry, generated):
    source = 'reliability.csv'
    fields = ('task', 'model', 'representation', 'analysis', 'scenario', 'estimand')
    labels = FAMILY_LABELS | {'er_pgr_one_percent': 'ER/PgR sensitivity',
                              'recalibrated_not_frozen': 'Recalibrated (not frozen)'}
    rows = []
    for row in frame.itertuples(index=False):
        values = [getattr(row, field) for field in fields]
        key = slug('supplement', *values)
        descriptors = [tex_escape(labels.get(value, str(value).replace('_', ' '))) for value in values]
        pairs = _value(registry, key + '_n', row.n_pairs, source, 'count')
        primaries = _value(registry, key + '_n_primaries', row.n_primaries, source, 'count')
        rows.append([*descriptors, pairs, primaries, estimate(registry, key, row, source, _format(row.estimand))])
    columns = r'@{}lL{.09\linewidth}lL{.11\linewidth}L{.13\linewidth}L{.15\linewidth}rrr@{}'
    _save_table(generated / 's1_reliability.tex', columns,
                ['Task', 'Model', 'Input', 'Analysis', 'Set', 'Estimand', 'Pairs', 'Primaries', 'Estimate (interval)'],
                rows, long=True)


def _supplementary_tables(root, registry, generated):
    sections = (
        ('accuracy', 'Complete accuracy and calibration', ('task', 'model', 'representation', 'analysis', 'estimand'), ('n', 'positive', 'negative', 'estimate')),
        ('explanation_reliability', 'Explanation agreement and its comparison groups', ('task', 'model', 'representation', 'analysis', 'scenario', 'comparison', 'estimand'), ('n_pairs', 'estimate')),
        ('representativeness', 'Cohort characteristics', ('group', 'characteristic', 'value'), ('n', 'count', 'estimate')),
        ('model_contrasts', 'Paired model contrasts', ('task', 'representation', 'model_a', 'model_b', 'estimand'), ('n_pairs', 'n_primaries', 'estimate')),
        ('ridge_path', 'Ridge regularization path', ('task', 'representation', 'c', 'estimand'), ('n', 'n_pairs', 'estimate')),
        ('discordance', 'RNA and pathology discordance', ('task', 'estimand'), ('n', 'n_discordant', 'n_concordant', 'estimate')),
        ('run_order', 'Run-order quality proxies and paired score bias', ('task', 'model', 'estimand'), ('n', 'p', 'estimate')),
        ('reader_context', 'Pathology reader and PAM50 context', ('task', 'reader_a', 'reader_b', 'estimand'), ('n', 'estimate')),
        ('training_refits', 'Technical and training-sample variability', ('task', 'model', 'estimand'), ('n', 'n_refits', 'estimate')),
        ('noise_coverage', 'Held-out predictive coverage', ('task', 'model', 'generator', 'estimand', 'nominal', 'margin'), ('n', 'estimate')),
        ('noise_pinball', 'Paired pinball-loss differences, G3 minus comparator', ('task', 'model', 'estimand', 'comparator'), ('n', 'estimate')),
        ('noise_flip_validation', 'Observed and simulated held-out flips', ('task', 'model', 'generator'), ('n', 'actual_flips', 'predicted_flips')),
        ('variance_ratio', 'Variance-ratio tests', ('task', 'model'), ('n', 'n_g2_draws', 'n_g2_finite', 'estimate', 'null_lower', 'null_upper', 'p')),
        ('gene_level_err', 'Gene- and score-level reclassification', ('task', 'model'), ('n', 'n_donors', 'estimate', 'score_level_err')),
        ('dose_response', 'Dose-response estimates', ('task', 'dose', 'estimand'), ('n', 'n_donors', 'estimate')),
        ('dose_checks', 'Empirical dose monotonicity', ('task', 'estimand'), ('monotone',)),
    )
    held_out_headings = {
        'noise_coverage': ['Coverage (interval)'],
        'noise_flip_validation': ['Observed flips', 'Expected flips (interval)'],
    }
    donor_and_target_types = {
        'all': ['All types', 'All types'],
        'new_library': ['New library', 'Resequenced'],
        'resequenced': ['Resequenced', 'New library'],
    }
    section_notes = {
        'explanation_reliability': (
            'Only the modeled gene can have a nonzero attribution in a single-gene model. '
            'Leading lists are filled out with unused genes in a fixed order. '
            'Perfect overlap in these rows can follow from this zero padding and tie rule.'
        ),
        'noise_coverage': (
            'The target count refers to held-out pairs in the indicated margin set. In pooled analyses, '
            'each deposited pair is a target once, and all other pairs are eligible donors for that target. '
            'Mixed pairs enter this pooled analysis and are excluded as both donors and targets in cross-type transfer. '
            'Intervals resample target pairs while holding their simulations and heavily reused donor pools fixed. '
            'The percentile interval collapses to the observed boundary when every target is covered or when none is covered.'
        ),
        'noise_flip_validation': (
            'The target count refers to held-out pairs. Mixed pairs enter the pooled analysis and are excluded '
            'from both roles in cross-type transfer. Intervals describe uncertainty in the sum of the '
            'simulated flip probabilities conditional on the existing donor pools. The observed column gives realized counts.'
        ),
    }
    includes = []
    for name, title, fields, quantities in sections:
        data = _read(root, name)
        source = f'{name}.csv'
        rows = []
        for index, row in enumerate(data.itertuples(index=False)):
            prefix = slug('sup', name, index)
            descriptors = []
            for field in fields:
                value = getattr(row, field)
                if pd.isna(value):
                    continue
                if isinstance(value, Real):
                    fmt = 'count' if field == 'margin' else 'scientific' if field == 'c' else 'decimal'
                    descriptors.append(_value(registry, prefix + '_' + field, value, source, fmt))
                else:
                    label = ('ERR difference (percentage points)'
                             if name == 'model_contrasts' and field == 'estimand' and value == 'err'
                             else FAMILY_LABELS.get(value, str(value).replace('_', ' ')))
                    descriptors.append(tex_escape(label))
            outputs = []
            for field in quantities:
                value = getattr(row, field)
                key = prefix + '_' + field
                if field == 'monotone':
                    outputs.append('yes' if value else 'no')
                    continue
                if field.startswith('n') and field != 'null_lower' and field != 'null_upper' or field in ('count', 'positive', 'negative', 'actual_flips'):
                    outputs.append(_value(registry, key, value, source, 'count'))
                    continue
                metric = getattr(row, 'estimand', None)
                if field == 'p':
                    fmt = 'probability'
                elif name == 'model_contrasts' and metric == 'err':
                    fmt = 'percentage_points'
                elif name == 'noise_pinball' or (name == 'run_order' and metric in ('floor_fraction', 'centroid_correlation')):
                    fmt = 'scientific'
                elif name in ('noise_coverage', 'gene_level_err') or metric in PERCENT:
                    fmt = 'percent'
                else:
                    fmt = 'decimal'
                if field == 'estimate' and hasattr(row, 'lower') and hasattr(row, 'upper'):
                    outputs.append(estimate(registry, key, row, source, fmt))
                elif field == 'predicted_flips':
                    point = _value(registry, key, value, source, fmt)
                    lo = _value(registry, key + '_lower', row.predicted_lower, source, fmt)
                    hi = _value(registry, key + '_upper', row.predicted_upper, source, fmt)
                    outputs.append(f'{point} ({lo}, {hi})')
                else:
                    outputs.append(_value(registry, key, value, source, fmt))
            cohorts = donor_and_target_types[row.donor_type] if name in held_out_headings else []
            rows.append([', '.join(descriptors), *cohorts, *outputs])
        output = f'supp_{name}.tex'
        columns = r'p{.36\linewidth}' if len(quantities) > 4 else r'p{.45\linewidth}'
        heading = ['Comparison', *(tex_escape(value.replace('_', ' ')) for value in quantities)]
        if name in held_out_headings:
            columns = r'p{.32\linewidth}ll'
            heading = ['Comparison', 'Donor type', 'Target type', 'Target pairs', *held_out_headings[name]]
        _save_table(generated / output, columns + 'r' * len(quantities), heading, rows, long=True)
        includes.append(f'\\subsection{{{tex_escape(title)}}}')
        if name in section_notes:
            includes.append(section_notes[name] + '\n')
        includes.append(f'{{\\scriptsize\\setlength{{\\tabcolsep}}{{2.5pt}}\\input{{generated/{output}}}}}')
    (generated / 'supplementary_results.tex').write_text('\n'.join(includes) + '\n', encoding='utf-8')


def _scoring_diagnostics(registry, checks, config):
    for key, setting in (
        ('scoring_clip_probability', 'clip_probability'),
        ('linear_additivity_tolerance', 'linear_additivity_tol'),
        ('gbt_additivity_tolerance', 'gbt_additivity_tol'),
    ):
        registry.add(key, config['scoring'][setting], 'config/analysis.yaml', format='scientific')
    primary = checks.query("representation == 'R-rank' and analysis == 'primary'")
    for model in ('ridge', 'gbt'):
        bundle_checks = primary.loc[primary['model'].eq(model)]
        prefix = f'primary_rank_{model}'
        for field, key in (('n', 'scored_n'), ('n_clipped', 'clipped_n'), ('attribution_n', 'attribution_n')):
            registry.add(f'{prefix}_{key}', bundle_checks[field].sum(), 'score_checks.csv', format='count')
        registry.add(f'{prefix}_max_additivity_error', bundle_checks['max_additivity_error'].max(),
                     'score_checks.csv', format='scientific')


def run_tables(root, config):
    generated = root / 'manuscript/generated'
    generated.mkdir(parents=True, exist_ok=True)
    registry = NumberRegistry()
    read = lambda name: _read(root, name)
    metadata = json.loads((root / 'work/ingest.json').read_text(encoding='utf-8'))
    pairs = read('pair_qc')
    upper_coverage = max(config['noise']['predictive_bounds'])
    registry.add('g3_coverage_nominal', 100 * upper_coverage, 'config/analysis.yaml', format='count')
    registry.add('validation_accrual_start_year', 2010, 'literature/claims_map.csv', format='year')
    registry.add('validation_accrual_end_year', 2015, 'literature/claims_map.csv', format='year')
    sizes = {
        'development_n': metadata['development_input_shape'][1],
        'validation_n': metadata['validation_input_shape'][1],
        'validation_primary_n': metadata['validation_input_shape'][1] - len(pairs),
        'no_replicate_n': metadata['validation_input_shape'][1] - 2 * len(pairs),
        'pairs_total_n': len(pairs), 'pairs_qc_n': int(pairs['passes_qc'].sum()),
        'pairs_failed_n': int((~pairs['passes_qc']).sum()), 'shared_genes_n': metadata['shared_genes'],
        'panel_genes_n': config['features']['panel_size'], 'tasks_n': len(config['tasks']),
        'confidence_level': 100 * config['estimands']['confidence'], 'score_bootstrap_n': config['estimands']['score_bootstrap'],
        'gene_bootstrap_n': config['estimands']['gene_bootstrap'], 'err_bootstrap_n': config['estimands']['err_bootstrap'],
        'random_primaries_n': config['scoring']['fixed_random_primaries'], 'attribution_top_k': config['estimands']['top_k'],
    }
    for key, value in sizes.items():
        source = 'pair_qc.csv' if key.startswith('pairs') else 'config/analysis.yaml' if key.endswith('bootstrap_n') or key in (
            'confidence_level', 'panel_genes_n', 'tasks_n', 'random_primaries_n', 'attribution_top_k') else 'work/ingest.json'
        registry.add(key, value, source, format='count')
    for kind, group in pairs.assign(kind=pairs['type'].where(~pairs['mixed'], 'mixed')).groupby('kind'):
        registry.add(slug('pairs', kind, 'n'), len(group), 'pair_qc.csv', format='count')
        registry.add(slug('pairs', kind, 'qc_n'), int(group['passes_qc'].sum()), 'pair_qc.csv', format='count')
    for platform, group in pairs.groupby('platform'):
        registry.add(slug('pairs', platform, 'platform_n'), len(group), 'pair_qc.csv', format='count')
    for task, row in config['tasks'].items():
        for label in ('positive', 'negative'):
            registry.add(slug('development', task, label, 'n'), row[label], 'config/analysis.yaml', format='count')
    all_reliability = read('reliability')
    all_accuracy = read('accuracy')
    reliability = all_reliability.query("scenario == 'qc' and representation == 'R-rank' and analysis == 'primary'")
    accuracy = all_accuracy.query("representation == 'R-rank' and analysis == 'primary'")
    ridge = reliability.loc[reliability['model'].eq('ridge')]
    _register_ranges(registry, 'ridge', ridge, 'reliability.csv', {
        'sigma_w_over_sd_t': 'decimal', 'q95_abs_d': 'decimal', 'n_flips': 'count', 'err': 'percent',
        'icc_pop': 'decimal', 'gray_zone_occupancy': 'percent', 'predicted_pair_flip_rate': 'percent',
        'tail_index': 'decimal',
    })
    contrasts = read('model_contrasts').query("representation == 'R-rank'")
    _register_ranges(registry, 'model_contrast', contrasts, 'model_contrasts.csv', {
        'sigma_w_over_sd_t': 'decimal', 'err': 'percentage_points',
    })
    explain = read('explanation_reliability').query("scenario == 'qc' and representation == 'R-rank' and analysis == 'primary'")
    for comparison in ('replicate', 'matched', 'paired_contrast'):
        _register_ranges(registry, f'ridge_{comparison}', explain.loc[explain['model'].eq('ridge') & explain['comparison'].eq(comparison)],
                         'explanation_reliability.csv', {'top_10_overlap': 'decimal', 'cosine': 'decimal'})
    for name, frame, measure, form, source in [('vr', read('variance_ratio'), 'estimate', 'decimal', 'variance_ratio.csv'),
                                                ('refit_ratio', read('training_refits').query("model == 'ridge' and estimand == 'training_to_technical_variance'"), 'estimate', 'decimal', 'training_refits.csv'),
                                                ('g3_coverage', read('noise_coverage').query("generator == 'G3' and donor_type == 'all' and model == 'ridge' and estimand == 'abs_score_difference' and nominal == @upper_coverage and margin == 'overall'"), 'estimate', 'percent', 'noise_coverage.csv')]:
        values = frame[measure].dropna()
        if not len(values):
            raise ValueError(f'No records available to summarize {name}')
        registry.add(name + '_min', values.min(), source, format=form)
        registry.add(name + '_max', values.max(), source, format=form)
    _cohort_table(read('representativeness'), registry, generated)
    _accuracy_reliability(accuracy, reliability, registry, generated, config)
    discordance = read('discordance')
    _register_ranges(registry, 'discordance', discordance, 'discordance.csv', {
        'discordant_occupancy': 'percent', 'concordant_occupancy': 'percent', 'discordant_flip_above': 'percent',
    })
    boundary = config['wording']['discordance_gray_zone']
    registry.add('discordance_convention', boundary, 'config/analysis.yaml', format='percent')
    registry.add('discordance_tasks_below_convention',
                 int((discordance.loc[discordance['estimand'].eq('discordant_occupancy'), 'estimate'] < boundary).sum()),
                 'discordance.csv', format='count')
    _gray_zone(reliability, discordance, registry, generated, config)
    _scoring_diagnostics(registry, read('score_checks'), config)
    _long_estimates(all_reliability, registry, generated)
    _supplementary_tables(root, registry, generated)
    external = json.loads((root / 'results/external_confirmation.json').read_text(encoding='utf-8'))
    if external['reason'] == 'frozen_universe_not_mapped':
        count = registry.add('external_unmapped_genes', external['unmapped_gene_count'],
                             'external_confirmation.json', format='count')
        note = f'External confirmation was deferred because the candidate annotation left {count} frozen rank-universe gene symbols unmapped.'
    else:
        note = 'External confirmation was deferred because the external metadata required for the compatibility check were unavailable.'
    (generated / 'external_status.tex').write_text(note + '\n', encoding='utf-8')
    return registry
