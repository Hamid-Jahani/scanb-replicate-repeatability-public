"""Publish the six prespecified vector figures and their PNG previews."""

import numpy as np
import pandas as pd

from ..tables import FAMILY_LABELS, MAIN_MODELS


COLORS = {'single_gene': '#E69F00', 'ridge': '#0072B2', 'elastic_net': '#009E73', 'gbt': '#D55E00',
          'ktsp': '#CC79A7', 'permuted_ridge': '#000000', 'G1': '#E69F00', 'G2': '#56B4E9', 'G3': '#009E73'}
SHAPES = ('o', 's', '^', 'D', 'v')
WIDTH = 178 / 25.4


def _letter(axis, value):
    axis.text(-.045, 1.065, value, transform=axis.transAxes, fontweight='bold', va='bottom', ha='left')


def _point(axis, x, y, lo, hi, *, color='black', marker='o', horizontal=False):
    if np.isfinite(x) and np.isfinite(y):
        if np.isfinite(lo) and np.isfinite(hi):
            if horizontal:
                axis.hlines(y, lo, hi, color=color, linewidth=.75)
            else:
                axis.vlines(x, lo, hi, color=color, linewidth=.75)
        axis.plot(x, y, marker=marker, color=color, markersize=3.2, linestyle='none')


def _rows(path, table):
    return pd.read_csv(path / f'{table}.csv')


def _layout(figure, height):
    figure.set_size_inches(WIDTH, height / 25.4)
    figure.set_layout_engine('constrained')


def _study_design(figure, context):
    _layout(figure, 75)
    a, b = figure.subplots(1, 2, gridspec_kw={'width_ratios': [1.15, 1]})
    a.set_axis_off()
    _letter(a, 'A')
    stages = [(.25, .86, f"GSE81538\n{context['n_development']:,} development tumors"),
              (.75, .86, f"GSE96058\n{context['n_primaries']:,} primary profiles\n{len(context['pairs'])} replicate profiles"),
              (.25, .52, 'Frozen models\nFive pathology endpoints'),
              (.75, .52, 'Frozen scoring\nAll validation profiles'),
              (.75, .16, f"Primary pair analysis\n{len(context['passed'])} pairs passing identity QC")]
    for x, y, label in stages:
        a.text(x, y, label, ha='center', va='center', transform=a.transAxes,
               bbox={'boxstyle': 'square,pad=.42', 'facecolor': 'white', 'edgecolor': '#444444', 'linewidth': .6})
    for start, stop in [((.25, .78), (.25, .60)), ((.75, .75), (.75, .60)),
                        ((.46, .52), (.57, .52)), ((.75, .44), (.75, .24))]:
        a.annotate('', stop, start, xycoords='axes fraction', arrowprops={'arrowstyle': '->', 'linewidth': .7})
    _letter(b, 'B')
    pairs = context['pairs']
    group = pairs['type'].where(~pairs['mixed'], 'mixed')
    categories = ('new_library', 'resequenced', 'mixed')
    labels = ('New library', 'Resequenced', 'Mixed')
    for i, category in enumerate(categories):
        left = 0
        for platform, tint in [('same', '#56B4E9'), ('cross', '#E69F00')]:
            for later, hatch in [(True, '' if platform == 'same' else '...'), (False, '///' if platform == 'same' else 'xxx')]:
                n = int((group.eq(category) & pairs['platform'].eq(platform) & pairs['primary_is_later'].eq(later)).sum())
                if n:
                    b.barh(i, n, left=left, color=tint, hatch=hatch, edgecolor='#333333', linewidth=.4)
                    if n >= 5:
                        b.text(left + n / 2, i, str(n), va='center', ha='center',
                               bbox=dict(facecolor='white', edgecolor='none', boxstyle='square,pad=.12'))
                    left += n
        b.text(left + 1, i, str(left), va='center')
    b.set_yticks(range(len(labels)), labels)
    b.set_xlabel('Tumor pairs')
    b.invert_yaxis()
    b.set_xlim(0, max(group.value_counts()) + 12)


def _paired_differences(figure, context):
    from matplotlib.ticker import MaxNLocator

    _layout(figure, 108)
    axes = figure.subplots(2, 3).ravel()
    reliability = context['ridge']
    for i, task in enumerate(context['tasks']):
        axis = axes[i]
        _letter(axis, chr(ord('A') + i))
        pairs = context['passed']
        frame = context['ridge_scores'][task]
        low = frame.loc[pairs['earlier'], 'score'].to_numpy()
        high = frame.loc[pairs['later'], 'score'].to_numpy()
        left, right = (low + high) / 2, high - low
        tau = frame['threshold'].iat[0]
        flip = (low >= tau) != (high >= tau)
        axis.axhline(0, color='.55', linewidth=.5)
        for metric in ('loa_lower', 'loa_upper'):
            row = reliability.loc[(task, metric)]
            axis.axhline(row.estimate, color='.25', linestyle='--', linewidth=.6)
            axis.axhspan(row.lower, row.upper, color='.5', alpha=.12, linewidth=0)
        axis.scatter(left[~flip], right[~flip], s=8, color=COLORS['ridge'], alpha=.65)
        axis.scatter(left[flip], right[flip], s=15, marker='x', color=COLORS['gbt'])
        axis.set_xlabel('Mean pair score, log-odds')
        axis.set_ylabel(f'{task} difference')
        axis.xaxis.set_major_locator(MaxNLocator(4))
        axis.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3), useOffset=True)
    inset = axes[-1]
    _letter(inset, 'F')
    for i, task in enumerate(context['tasks']):
        row = reliability.loc[(task, 'q95_abs_d')]
        _point(inset, row.estimate, i, row.lower, row.upper, color=COLORS['ridge'], marker=SHAPES[i], horizontal=True)
    inset.set_yticks(range(len(context['tasks'])), context['tasks'])
    inset.invert_yaxis()
    inset.set_xlabel('Absolute difference\n95th percentile')


def _gray_and_reclassification(figure, context):
    from matplotlib.ticker import PercentFormatter

    _layout(figure, 116)
    grid = figure.add_gridspec(2, 5, height_ratios=[1, 2.1])
    margins = []
    for task in context['tasks']:
        frame = context['ridge_scores'][task]
        primaries = frame.loc[~frame.index.str.endswith('repl'), 'score']
        margins.append(primaries.to_numpy() - frame['threshold'].iat[0])
    bins = np.linspace(min(data.min() for data in margins), max(data.max() for data in margins), 36)
    counts_axis = figure.add_subplot(grid[0, 0])
    _letter(counts_axis, 'A')
    counts_axis.set_ylabel('Tumor profiles')
    for i, (task, data) in enumerate(zip(context['tasks'], margins, strict=True)):
        axis = counts_axis if i == 0 else figure.add_subplot(grid[0, i], sharex=counts_axis, sharey=counts_axis)
        width = context['ridge'].loc[(task, 'gray_zone_half_width'), 'estimate']
        axis.axvspan(-width, width, color='#E69F00', alpha=.28)
        axis.axvline(0, color='.35', linestyle=':')
        axis.hist(data, bins=bins, histtype='step', color=COLORS['ridge'], linewidth=.8)
        axis.set_xlabel(task)
        if i:
            axis.tick_params(axis='y', labelleft=False)
    forest = figure.add_subplot(grid[1, :3])
    calibration = figure.add_subplot(grid[1, 3:])
    _letter(forest, 'B')
    _letter(calibration, 'C')
    metrics = context['main_metrics'].set_index(['task', 'model', 'estimand'])
    for i, task in enumerate(context['tasks']):
        for j, model in enumerate(MAIN_MODELS):
            row = metrics.loc[(task, model, 'err')]
            _point(forest, row.estimate, i + (j - 2) / 8, row.lower, row.upper,
                   color=COLORS[model], marker=SHAPES[j], horizontal=True)
        obs = context['ridge'].loc[(task, 'flip_rate')]
        pred = context['ridge'].loc[(task, 'predicted_pair_flip_rate')]
        _point(calibration, obs.estimate, i - .14, obs.lower, obs.upper,
               color=COLORS['ridge'], marker='o', horizontal=True)
        _point(calibration, pred.estimate, i + .14, pred.lower, pred.upper,
               color=COLORS['single_gene'], marker='s', horizontal=True)
    forest.set_yticks(range(len(context['tasks'])), context['tasks'])
    forest.invert_yaxis()
    forest.xaxis.set_major_formatter(PercentFormatter(1))
    forest.set_xlabel('Expected reclassification rate')
    calibration.set(yticks=range(len(context['tasks'])), yticklabels=context['tasks'], xlabel='Pair flip rate')
    calibration.invert_yaxis()
    calibration.xaxis.set_major_formatter(PercentFormatter(1))


def _model_accuracy(figure, context):
    _layout(figure, 92)
    a, b, c = figure.subplots(1, 3)
    for axis, letter in zip((a, b, c), 'ABC', strict=True):
        _letter(axis, letter)
    path = _rows(context['tables'], 'ridge_path').query("representation == 'R-rank'")
    for i, task in enumerate(context['tasks']):
        selected = path.loc[path['task'].eq(task)]
        auc = selected.loc[selected['estimand'].eq('validation_auc')].sort_values('c')
        y = selected.loc[selected['estimand'].eq('sigma_w_over_sd_t')].sort_values('c')
        a.plot(auc.estimate, y.estimate, linewidth=.58, alpha=.62, color=COLORS['ridge'])
        for xrow, yrow in zip(auc.itertuples(), y.itertuples(), strict=True):
            _point(a, xrow.estimate, yrow.estimate, yrow.lower, yrow.upper, color=COLORS['ridge'], marker=SHAPES[i])
            a.hlines(yrow.estimate, xrow.lower, xrow.upper, color=COLORS['ridge'], linewidth=.35, alpha=.45)
    accu = _rows(context['tables'], 'accuracy').query("representation == 'R-rank' and analysis == 'primary' and estimand == 'auc'").set_index(['task', 'model'])
    repeat = context['main_metrics'].query("estimand == 'sigma_w_over_sd_t'").set_index(['task', 'model'])
    raw = _rows(context['tables'], 'reliability').query("scenario == 'qc' and analysis == 'primary' and representation == 'R-log' and estimand == 'sigma_w_over_sd_t'").set_index(['task', 'model'])
    for task in context['tasks']:
        for j, model in enumerate(MAIN_MODELS):
            rank = repeat.loc[(task, model)]
            auc = accu.loc[(task, model)]
            logged = raw.loc[(task, model)]
            _point(b, auc.estimate, rank.estimate, rank.lower, rank.upper, color=COLORS[model], marker=SHAPES[j])
            b.hlines(rank.estimate, auc.lower, auc.upper, color=COLORS[model], linewidth=.4)
            _point(c, rank.estimate, logged.estimate, logged.lower, logged.upper, color=COLORS[model], marker=SHAPES[j])
            c.hlines(logged.estimate, rank.lower, rank.upper, color=COLORS[model], linewidth=.4)
    for axis in (a, b):
        axis.set(xlabel='Validation AUC', ylabel='Within-tumor SD / cohort SD')
    c.set(xlabel='R-rank SD ratio', ylabel='R-log SD ratio')
    bound = max(c.get_xlim()[1], c.get_ylim()[1])
    c.plot([0, bound], [0, bound], color='.5', linestyle=':', linewidth=.6)


def _explanations(figure, context):
    _layout(figure, 96)
    a, b, c = figure.subplots(1, 3)
    for axis, letter in zip((a, b, c), 'ABC', strict=True):
        _letter(axis, letter)
    explain = _rows(context['tables'], 'explanation_reliability').query(
        "scenario == 'qc' and representation == 'R-rank' and analysis == 'primary'"
    ).set_index(['task', 'model', 'comparison', 'estimand'])
    share = _rows(context['tables'], 'gene_noise_share').query("model == 'ridge' and representation == 'R-rank' and analysis == 'primary'")
    labels = []
    for i, task in enumerate(context['tasks']):
        for offset, model, comparison, marker in [(-.2, 'ridge', 'replicate', 'o'),
                                                  (0, 'ridge', 'matched', 's'),
                                                  (.2, 'permuted_ridge', 'replicate', '^')]:
            row = explain.loc[(task, model, comparison, 'top_10_overlap')]
            _point(a, row.estimate, i + offset, row.lower, row.upper, color=COLORS[model], marker=marker, horizontal=True)
        for offset, comparison, marker in [(-.13, 'replicate', 'o'), (.13, 'matched', 's')]:
            row = explain.loc[(task, 'ktsp', comparison, 'rule_agreement')]
            _point(b, row.estimate, i + offset, row.lower, row.upper, color=COLORS['ktsp'], marker=marker, horizontal=True)
        genes = share.loc[share['task'].eq(task)].dropna(subset=['estimate'])
        if not genes.empty:
            row = genes.iloc[np.argmax(np.abs(genes.estimate))]
            _point(c, row.estimate, i, row.lower, row.upper, color=COLORS['ridge'], marker=SHAPES[i], horizontal=True)
            labels.append(f'{task} {row.gene}')
        else:
            labels.append(task)
    for axis, label, names in [(a, 'Median top-ten overlap', context['tasks']), (b, 'Median kTSP rule agreement', context['tasks']),
                               (c, 'Signed share of largest-\nmagnitude gene', labels)]:
        axis.set_yticks(range(len(names)), names)
        axis.invert_yaxis()
        axis.set_xlabel(label)
    c.axvline(0, linestyle=':', color='.5', linewidth=.6)


def _noise_and_refit(figure, context):
    from matplotlib.ticker import PercentFormatter

    _layout(figure, 125)
    a, b, c, d = figure.subplots(2, 2).ravel()
    for axis, letter in zip((a, b, c, d), 'ABCD', strict=True):
        _letter(axis, letter)
    coverage = _rows(context['tables'], 'noise_coverage').query(
        "model == 'ridge' and estimand == 'abs_score_difference' and donor_type == 'all' and margin == 'overall'"
    )
    generators = ('G1', 'G2', 'G3')
    levels = sorted(coverage['nominal'].unique())
    group_step = len(context['tasks']) + 1
    level_step = len(generators) * group_step + 1
    level_starts = {level: k * level_step for k, level in enumerate(levels)}
    for j, gen in enumerate(generators):
        rows = coverage.loc[coverage['generator'].eq(gen)]
        for i, task in enumerate(context['tasks']):
            for row in rows.loc[rows['task'].eq(task)].itertuples(index=False):
                position = level_starts[row.nominal] + j * group_step + i
                _point(a, position, row.estimate, row.lower, row.upper,
                       color=COLORS[gen], marker=SHAPES[j])
    group_end = len(generators) * group_step - 2
    for level, start in level_starts.items():
        a.hlines(level, start - .5, start + group_end + .5, color='.55', linewidth=.7, linestyles=':')
    a.set_xticks([start + group_end / 2 for start in level_starts.values()], [f'{level:.0%}' for level in levels])
    a.set(xlabel='Nominal predictive coverage', ylabel='Observed coverage')
    a.yaxis.set_major_formatter(PercentFormatter(1))
    vr = _rows(context['tables'], 'variance_ratio').set_index(['task', 'model'])
    training = _rows(context['tables'], 'training_refits').set_index(['task', 'model', 'estimand'])
    refit_labels = {'ridge': [], 'gbt': []}
    for i, task in enumerate(context['tasks']):
        for j, model in enumerate(('ridge', 'gbt')):
            row = vr.loc[(task, model)]
            y = i + (j - .5) / 4
            b.hlines(y + .07, row.null_lower, row.null_upper, color='.52', linewidth=.65, linestyles='dashed')
            _point(b, row.estimate, y, row.lower, row.upper,
                   color=COLORS[model], marker=SHAPES[j], horizontal=True)
            tech = training.loc[(task, model, 'technical_sd')]
            refit = training.loc[(task, model, 'median_training_sd')]
            _point(d, tech.estimate, refit.estimate, refit.lower, refit.upper, color=COLORS[model], marker=SHAPES[j])
            d.hlines(refit.estimate, tech.lower, tech.upper, color=COLORS[model], linewidth=.6)
            interval_edge = tech.lower if model == 'ridge' else tech.upper
            refit_labels[model].append((task, interval_edge, refit.estimate))
    b.set(yticks=range(len(context['tasks'])), yticklabels=context['tasks'], xlabel='Variance ratio')
    b.invert_yaxis()
    dose = _rows(context['tables'], 'dose_response').query("estimand == 'err'")
    for i, task in enumerate(context['tasks']):
        lines = dose.loc[dose['task'].eq(task)].sort_values('dose')
        c.plot(lines.dose, lines.estimate, color=COLORS['ridge'], alpha=.55, linewidth=.6)
        for row in lines.itertuples():
            _point(c, row.dose, row.estimate, row.lower, row.upper, color=COLORS['ridge'], marker=SHAPES[i])
    c.set(xlabel='Difference multiplier', ylabel='Gene-level ERR')
    c.yaxis.set_major_formatter(PercentFormatter(1))
    d.set(xlabel='Technical SD', ylabel='Median training-refit SD')
    bound = max(d.get_xlim()[1], d.get_ylim()[1])
    d.plot([0, bound], [0, bound], color='.5', linestyle=':', linewidth=.6)
    ridge_label_x = min(edge for _, edge, _ in refit_labels['ridge']) - .015
    gbt_label_x = max(edge for _, edge, _ in refit_labels['gbt']) + .018
    d.set_xlim(left=min(d.get_xlim()[0], ridge_label_x - .09))
    for model, label_x, alignment in [('ridge', ridge_label_x, 'right'), ('gbt', gbt_label_x, 'left')]:
        labels = sorted(refit_labels[model], key=lambda label: label[2])
        y = np.array([estimate for _, _, estimate in labels])
        # Space adjacent labels and center them around their interval endpoints.
        spacing = np.arange(len(y)) * .055
        label_y = np.maximum.accumulate(y - spacing) + spacing
        label_y -= np.mean(label_y - y)
        for (task, edge, estimate), label_center in zip(labels, label_y, strict=True):
            d.annotate(task, (edge, estimate), xytext=(label_x, label_center), ha=alignment, va='center',
                       arrowprops=dict(arrowstyle='-', color='.5', linewidth=.5))


def run_figures(root, config):
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    plt.rcParams.update({'font.size': 7.1, 'axes.labelsize': 7.4, 'xtick.labelsize': 7.1,
                        'ytick.labelsize': 7.1, 'axes.spines.top': False, 'axes.spines.right': False,
                        'pdf.fonttype': 42, 'figure.dpi': 140, 'savefig.dpi': 225})
    results = root / 'results'
    tables = results / 'tables'
    output = results / 'figures'
    output.mkdir(exist_ok=True)
    pairs = _rows(tables, 'pair_qc')
    scores = pd.read_parquet(results / 'scores.parquet')
    ridge = scores.query("model == 'ridge' and representation == 'R-rank' and analysis == 'primary'")
    main = _rows(tables, 'reliability').query("scenario == 'qc' and representation == 'R-rank' and analysis == 'primary'")
    ctx = dict(tables=tables, pairs=pairs, passed=pairs.loc[pairs['passes_qc']], tasks=tuple(config['tasks']),
               n_development=config['sets']['development'], n_primaries=config['sets']['primaries'], main_metrics=main,
               ridge=main.loc[main['model'].eq('ridge')].set_index(['task', 'estimand']),
               ridge_scores={task: group.set_index('sample') for task, group in ridge.groupby('task')})
    builders = (_study_design, _paired_differences, _gray_and_reclassification,
                _model_accuracy, _explanations, _noise_and_refit)
    for index, build in enumerate(builders, start=1):
        fig = plt.figure()
        build(fig, ctx)
        for extension in ('pdf', 'png'):
            fig.savefig(output / f'fig{index}.{extension}', metadata={'Creator': 'SCAN-B analysis'})
        plt.close(fig)
    return len(builders)
