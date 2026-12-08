"""Ratio-slice analysis for 2-marker (single-axis) co-transfection data.

`cytoflow_cotransfection.py`'s `run_cotransfection_analysis` requires three
marker channels (x/y/z) and an external ratio design grid, built for a
designed titration series. This module covers the simpler, common case: two
markers, a single already-fitted co-transfection ratio (from
`process_two_color_controls`), and stochastic (not designed-grid) per-cell
marker ratios -- e.g. a poly-transfection.

Usage (paste in a new cell after the core workflow's clean_data step and
after calling `process_two_color_controls` to get a fitted slope):

    from ratio_slice_from_fit import run_ratio_slice_from_fit

    result = run_ratio_slice_from_fit(
        output_folder=OUTPUT_FOLDER,
        clean_data_path=clean_data_path,
        sample_metadata=utp_metadata,
        binning_channels=BINNING_CHANNELS,
        response_channel=RESPONSE_CHANNEL,
        fitted_slope=utp_slope,  # from process_two_color_controls's 'linear_slope' column
        calibration_label='UTP',
    )

`fitted_slope` is the fitted `channel_y = slope * channel_x` value from
`process_two_color_controls`, where `channel_x`/`channel_y` correspond to
`binning_channels[0]`/`binning_channels[1]`.

Returns a dict with keys:
    'summary'        -- one row per (replicate, ratio slice): cell counts,
                        escaper fraction, bimodality coefficient, fold change
    'per_replicate'  -- dict of {replicate_name: {'exp': df, 'ctrl': df}}
                        with a 'log_ratio' column added
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import skew, kurtosis

DEFAULT_RATIO_SLICES = ((1, 5), (1, 3), (1, 1), (3, 1), (5, 1))

# Validated categorical palette (see dataviz skill references/palette.md) --
# fixed hue-per-entity assignment, not cycled.
_SERIES_COLORS = {'UTP': '#2a78d6', 'pseudoUTP': '#eb6834'}
_SERIES_FALLBACK = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#4a3aa7', '#e34948']
_INK_PRIMARY = '#0b0b0b'
_INK_SECONDARY = '#52514e'
_INK_MUTED = '#898781'
_GRIDLINE = '#e1e0d9'
_BASELINE = '#c3c2b7'
_SURFACE = '#fcfcfb'


def _add_log_ratio(df, m1, m2, fitted_slope):
    # fitted_slope is channel_y/channel_x (= m2/m1) at the calibration tube's
    # reference point, so the reference log10(m1/m2) is -log10(fitted_slope).
    pos = (df[f'{m1}_comp'] > 0) & (df[f'{m2}_comp'] > 0)
    out = df.copy()
    out['log_ratio'] = np.nan
    out.loc[pos, 'log_ratio'] = (
        np.log10(out.loc[pos, f'{m1}_comp']) - np.log10(out.loc[pos, f'{m2}_comp'])
        + np.log10(fitted_slope)
    )
    return out


def _bimodality_coefficient(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 4:
        return np.nan
    g1 = skew(x)
    g2 = kurtosis(x, fisher=False)
    return (g1 ** 2 + 1) / g2


def _plot_output_distributions(slice_data, rep_name, resp_logicle, out_dir):
    n_r = len(slice_data)
    fig, axes = plt.subplots(n_r, 1, figsize=(5, 2.3 * n_r), squeeze=False)
    edges = np.linspace(0.0, 1.0, 60)
    for r, (num, den, exp_sel, ctrl_sel) in enumerate(slice_data):
        ax = axes[r, 0]
        for data, color, label in ((exp_sel, 'tab:blue', 'EXP'), (ctrl_sel, 'tab:orange', 'CTRL')):
            vals = data[resp_logicle].dropna().to_numpy()
            if len(vals) == 0:
                continue
            ax.hist(vals, bins=edges, density=True, histtype='step', linewidth=1.8, color=color, label=label)
        ax.set_yscale('log')
        ax.set_ylabel(f'{num}:{den}\ndensity', fontsize=8)
        if r == 0:
            ax.legend(fontsize=8)
            ax.set_title(f'{rep_name}: output distribution per ratio slice')
    fig.tight_layout()
    fig.savefig(out_dir / f'{rep_name}_output_distributions.jpg', dpi=200, bbox_inches='tight')
    plt.close(fig)


def _plot_ratio_histogram(log_ratios, ratio_slices, calibration_label, out_dir):
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.hist(log_ratios, bins=80, color='0.4')
    for num, den in ratio_slices:
        ax.axvline(np.log10(num / den), color='tab:red', linestyle='--', linewidth=1)
        ax.text(np.log10(num / den), ax.get_ylim()[1], f'{num}:{den}', rotation=90,
                ha='center', va='top', fontsize=7, color='tab:red')
    ax.set_xlabel('log10(marker1/marker2), calibrated to fitted two-color slope')
    ax.set_ylabel('EXP cells (all replicates pooled)')
    ax.set_title(f'{calibration_label}: marker-ratio distribution')
    fig.savefig(out_dir / f'ratio_histogram_{calibration_label}.jpg', dpi=200, bbox_inches='tight')
    plt.close(fig)


def plot_ratio_slice_overlay(combined_summary, output_folder, ratio_slices=DEFAULT_RATIO_SLICES,
                              filename='ratio_slice_overlay.jpg'):
    """Overlay fold change / escaper fraction / bimodality / cell counts across
    calibrations (e.g. UTP vs pseudoUTP) from a combined summary table (the
    concatenation of two or more `run_ratio_slice_from_fit` summaries with a
    shared 'calibration' column).

    The cell-count panel is included deliberately, not as an afterthought:
    fold_change/escaper_fraction/bimodality here are all pooled across the
    full dose range within a ratio slice, so a shape difference between two
    calibrations can come from how cells happen to be distributed across dose
    within that slice, not from a real ratio-dependent effect. Read the top
    three panels together with the bottom-right density panel, not alone.
    """
    output_folder = Path(output_folder)
    out_dir = output_folder / 'ratio_slice_analysis'
    out_dir.mkdir(parents=True, exist_ok=True)

    order = [f'{num}:{den}' for num, den in ratio_slices]
    x_pos = {ratio: i for i, ratio in enumerate(order)}
    combined_summary = combined_summary.copy()
    combined_summary['x'] = combined_summary['ratio'].map(x_pos)

    calibrations = list(combined_summary['calibration'].unique())
    colors = dict(zip(calibrations, plt.cm.tab10.colors))

    metrics = [
        ('fold_change', 'fold change\n(geomean CTRL / geomean EXP)', 'log'),
        ('escaper_fraction_exp', 'escaper fraction (EXP)', 'linear'),
        ('bimodality_coefficient_exp', 'bimodality coefficient (EXP)', 'linear'),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    axes = axes.flatten()

    for ax, (col, ylabel, yscale) in zip(axes[:3], metrics):
        for calibration in calibrations:
            sub = combined_summary[combined_summary['calibration'] == calibration]
            grouped = sub.groupby('x')[col].agg(['mean', 'std'])
            ax.errorbar(grouped.index, grouped['mean'], yerr=grouped['std'],
                        marker='o', capsize=3, label=calibration, color=colors[calibration])
            ax.scatter(sub['x'], sub[col], alpha=0.4, s=20, color=colors[calibration])
        if yscale == 'log':
            ax.set_yscale('log')
        if col == 'bimodality_coefficient_exp':
            ax.axhline(0.555, color='0.5', linestyle='--', linewidth=1, label='BC=0.555 cutoff')
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(order, rotation=45)
        ax.set_xlabel('marker ratio slice')
        ax.set_ylabel(ylabel)
        ax.legend(fontsize=8)

    ax = axes[3]
    for calibration in calibrations:
        sub = combined_summary[combined_summary['calibration'] == calibration]
        grouped = sub.groupby('x')[['n_exp', 'n_ctrl']].mean()
        ax.plot(grouped.index, grouped['n_exp'], marker='o', linestyle='-',
                label=f'{calibration} n_exp', color=colors[calibration])
        ax.plot(grouped.index, grouped['n_ctrl'], marker='s', linestyle='--',
                label=f'{calibration} n_ctrl', color=colors[calibration])
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=45)
    ax.set_xlabel('marker ratio slice')
    ax.set_ylabel('mean cell count per slice (across replicates)')
    ax.set_title('Density check -- read alongside the panels above')
    ax.legend(fontsize=7)

    fig.suptitle('Ratio-slice comparison across calibrations', y=1.02)
    fig.tight_layout()
    out_path = out_dir / filename
    fig.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved ratio-slice overlay to {out_path}')
    return out_path


def plot_fold_change_only(combined_summary, output_folder, ratio_slices=DEFAULT_RATIO_SLICES,
                           filename='ratio_slice_foldchange.jpg', figsize=(6, 7.5)):
    """Fold-change-only panel: mean+/-SD per ratio slice as a bold line, with
    individual replicates as a lighter wash of the same color, styled per the
    dataviz skill (fixed categorical hues, hairline gridlines, no legend box
    for a single series, ink tokens for all text -- never the series color).
    """
    output_folder = Path(output_folder)
    out_dir = output_folder / 'ratio_slice_analysis'
    out_dir.mkdir(parents=True, exist_ok=True)

    order = [f'{num}:{den}' for num, den in ratio_slices]
    x_pos = {ratio: i for i, ratio in enumerate(order)}
    combined_summary = combined_summary.copy()
    combined_summary['x'] = combined_summary['ratio'].map(x_pos)

    calibrations = list(combined_summary['calibration'].unique())
    colors = {c: _SERIES_COLORS.get(c, _SERIES_FALLBACK[i % len(_SERIES_FALLBACK)])
              for i, c in enumerate(calibrations)}

    fig, ax = plt.subplots(figsize=figsize)
    fig.patch.set_facecolor(_SURFACE)
    ax.set_facecolor(_SURFACE)

    for calibration in calibrations:
        sub = combined_summary[combined_summary['calibration'] == calibration]
        color = colors[calibration]
        grouped = sub.groupby('x')['fold_change'].agg(['mean', 'std'])
        # Individual replicates: a light wash of the series color, behind the mean.
        ax.scatter(sub['x'], sub['fold_change'], s=26, color=color, alpha=0.3,
                   linewidths=0, zorder=2)
        # Mean +/- SD: full-strength color, thin line, >=8px marker with a surface ring.
        ax.errorbar(grouped.index, grouped['mean'], yerr=grouped['std'],
                    color=color, linewidth=2, elinewidth=1.2, capsize=0,
                    marker='o', markersize=9, markerfacecolor=color,
                    markeredgecolor=_SURFACE, markeredgewidth=1.5,
                    label=calibration, zorder=3)

    ax.yaxis.grid(True, color=_GRIDLINE, linewidth=1, zorder=0)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(_BASELINE)
        ax.spines[side].set_linewidth(1)
    ax.tick_params(colors=_INK_MUTED, length=0)

    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, color=_INK_SECONDARY)
    ax.set_xlabel('marker ratio slice', color=_INK_SECONDARY)
    ax.set_ylabel('fold change\n(geomean CTRL / geomean EXP)', color=_INK_SECONDARY)
    y_max = combined_summary['fold_change'].max()
    ax.set_ylim(0, np.ceil(y_max) + 0.5)
    ax.set_yticks(range(0, int(np.ceil(y_max)) + 1))

    title = ' vs '.join(calibrations) if len(calibrations) > 1 else calibrations[0]
    ax.set_title(f'{title}: fold change by ratio slice', color=_INK_PRIMARY,
                 fontsize=13, loc='left', pad=12)
    if len(calibrations) > 1:
        ax.legend(frameon=False, fontsize=9, labelcolor=_INK_SECONDARY)

    fig.tight_layout()
    out_path = out_dir / filename
    fig.savefig(out_path, dpi=200, bbox_inches='tight', facecolor=_SURFACE)
    plt.close(fig)
    print(f'Saved fold-change-only plot to {out_path}')
    return out_path


def plot_ratio_trajectory_figure(
    exp_df, m1, m2, response_channel, fitted_slope, *, ratio_slices=DEFAULT_RATIO_SLICES,
    band_halfwidth=0.2, title='', output_folder=None, filename='ratio_trajectory.jpg',
    max_points_scatter=8000, n_trend_bins=25,
):
    """Reproduce the classic 'trajectory selection' figure: the two-marker
    scatter with each ratio slice highlighted as a smoothed trend line, plus
    the matching output-channel histograms colored the same way.

    `exp_df` should already have a 'log_ratio' column from `_add_log_ratio`
    (or be run through it here) -- pass the pooled EXP cells for one round
    (concatenate replicates first) to match the reference figure's single
    population panel.
    """
    if 'log_ratio' not in exp_df.columns:
        exp_df = _add_log_ratio(exp_df, m1, m2, fitted_slope)

    resp_comp = f'{response_channel}_comp'
    colors = plt.cm.turbo(np.linspace(0.05, 0.95, len(ratio_slices)))

    fig, (ax_scatter, ax_hist) = plt.subplots(2, 1, figsize=(5.5, 9))

    plot_df = exp_df if len(exp_df) <= max_points_scatter else exp_df.sample(max_points_scatter, random_state=0)
    pos = (plot_df[f'{m1}_comp'] > 0) & (plot_df[f'{m2}_comp'] > 0)
    ax_scatter.scatter(plot_df.loc[pos, f'{m1}_comp'], plot_df.loc[pos, f'{m2}_comp'],
                        s=3, alpha=0.15, color='0.6', linewidths=0)

    for (num, den), color in zip(ratio_slices, colors):
        target_lr = np.log10(num / den)
        sel = exp_df[np.abs(exp_df['log_ratio'] - target_lr) <= band_halfwidth]
        sel = sel[(sel[f'{m1}_comp'] > 0) & (sel[f'{m2}_comp'] > 0)]
        if len(sel) < n_trend_bins:
            continue
        # Smoothed trend + spread ribbon: bin by m1 (log-spaced), take the
        # median and IQR of m2 per bin, matching the reference figure's
        # smoothed ratio-line-with-ribbon look rather than a raw math line.
        log_x = np.log10(sel[f'{m1}_comp'])
        bins = np.linspace(log_x.min(), log_x.max(), n_trend_bins)
        bin_idx = np.digitize(log_x, bins)
        xs, med, lo, hi = [], [], [], []
        for b in range(1, len(bins)):
            in_bin = sel[f'{m2}_comp'][bin_idx == b]
            if len(in_bin) < 3:
                continue
            xs.append(10 ** ((bins[b - 1] + bins[b]) / 2))
            med.append(in_bin.median())
            lo.append(in_bin.quantile(0.25))
            hi.append(in_bin.quantile(0.75))
        if len(xs) < 2:
            continue
        ax_scatter.plot(xs, med, color=color, linewidth=2, label=f'{num}:{den}')
        ax_scatter.fill_between(xs, lo, hi, color=color, alpha=0.25, linewidth=0)

        out = sel[resp_comp][sel[resp_comp] > 0]
        if len(out) < n_trend_bins:
            continue
        log_out = np.log10(out)
        edges = np.linspace(log_out.min() - 0.2, log_out.max() + 0.2, 60)
        counts, _ = np.histogram(log_out, bins=edges, density=True)
        centers = 10 ** ((edges[:-1] + edges[1:]) / 2)
        ax_hist.plot(centers, counts, color=color, linewidth=1.8, label=f'{num}:{den}')
        ax_hist.fill_between(centers, counts, color=color, alpha=0.15)

    ax_scatter.set_xscale('log')
    ax_scatter.set_yscale('log')
    ax_scatter.set_xlabel(f'{m1} (AU)')
    ax_scatter.set_ylabel(f'{m2} (AU)')
    ax_scatter.set_title(title or 'Trajectory/ratio selection')
    ax_scatter.legend(fontsize=8, title='ratio slice')

    ax_hist.set_xscale('log')
    ax_hist.set_yscale('log')
    ax_hist.set_xlabel(f'{response_channel} output (AU)')
    ax_hist.set_ylabel('density')
    ax_hist.legend(fontsize=8, title='ratio slice')

    fig.tight_layout()
    if output_folder is not None:
        out_dir = Path(output_folder) / 'ratio_slice_analysis'
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / filename
        fig.savefig(out_path, dpi=200, bbox_inches='tight')
        print(f'Saved trajectory figure to {out_path}')
    plt.close(fig)
    return fig


def plot_ratio_demo_figure(fcs_path, m1, m2, output_folder, *, demo_ratios=((1, 1), (1, 5)),
                            title='', filename='ratio_demo.jpg', max_points=4500,
                            axis_range=(1e3, 1e6), band_halfwidth=0.2, band_layers=6):
    """Simple illustrative ratio-selection scatter: raw FCS data (no
    gating/compensation -- this is for demonstration, not quantitative use).
    Each ratio is drawn as a soft gradient band (densest at the ratio line,
    fading toward +/-band_halfwidth log10 units) rather than a hard line,
    since the actual slicing samples a window around the ratio, not the
    line itself.
    """
    from fcsparser.fcsparser.api import parse

    meta, data = parse(str(fcs_path), reformat_meta=True)
    if len(data) > max_points:
        data = data.sample(max_points, random_state=0)
    pos = (data[m1] > 0) & (data[m2] > 0)
    x = data.loc[pos, m1]
    y = data.loc[pos, m2]

    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(x, y, s=8, alpha=0.4, color='0.45', linewidths=0)

    x_line = np.logspace(np.log10(axis_range[0]), np.log10(axis_range[1]), 200)
    colors = ['tab:red', 'tab:blue', 'tab:green', 'tab:orange']
    for (num, den), color in zip(demo_ratios, colors):
        ratio = num / den
        for layer in range(band_layers, 0, -1):
            frac = layer / band_layers
            y_upper = x_line * ratio * 10 ** (band_halfwidth * frac)
            y_lower = x_line * ratio * 10 ** (-band_halfwidth * frac)
            ax.fill_between(x_line, y_lower, y_upper, color=color, alpha=0.55 / band_layers, linewidth=0)
        label = f'y = {num}x' if den == 1 else f'y = {num}/{den} x'
        ax.plot(x_line, x_line * ratio, color=color, linewidth=1.2, alpha=0.9, label=label)

    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(*axis_range)
    ax.set_ylim(*axis_range)
    ax.set_xlabel(f'{m1} (AU)')
    ax.set_ylabel(f'{m2} (AU)')
    ax.set_title(title or 'Trajectory/ratio selection (demo)')
    ax.legend(fontsize=10)
    fig.tight_layout()
    out_dir = Path(output_folder) / 'ratio_slice_analysis'
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / filename
    fig.savefig(out_path, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved demo ratio figure to {out_path}')
    return out_path


def run_ratio_slice_from_fit(
    *,
    output_folder,
    clean_data_path,
    sample_metadata,
    binning_channels,
    response_channel,
    fitted_slope,
    calibration_label='',
    ratio_slices=DEFAULT_RATIO_SLICES,
    band_halfwidth=0.2,
    escaper_percentile=10,
):
    output_folder = Path(output_folder)
    clean_data_path = Path(clean_data_path)
    out_dir = output_folder / 'ratio_slice_analysis'
    out_dir.mkdir(parents=True, exist_ok=True)

    m1, m2 = binning_channels
    resp_comp = f'{response_channel}_comp'
    resp_logicle = f'{response_channel}_comp_logicle'

    per_replicate = {}
    summary_rows = []
    all_log_ratios = []

    for _, row in sample_metadata.iterrows():
        rep_name = row['sample_name']
        exp_stem = Path(row['experiment']).stem
        ctrl_stem = Path(row['control']).stem
        exp_df = _add_log_ratio(pd.read_excel(clean_data_path / f'{exp_stem}_clean_data.xlsx'), m1, m2, fitted_slope)
        ctrl_df = _add_log_ratio(pd.read_excel(clean_data_path / f'{ctrl_stem}_clean_data.xlsx'), m1, m2, fitted_slope)
        per_replicate[rep_name] = {'exp': exp_df, 'ctrl': ctrl_df}
        all_log_ratios.append(exp_df['log_ratio'].dropna())

        slice_data = []
        for num, den in ratio_slices:
            target_lr = np.log10(num / den)
            exp_sel = exp_df[np.abs(exp_df['log_ratio'] - target_lr) <= band_halfwidth]
            ctrl_sel = ctrl_df[np.abs(ctrl_df['log_ratio'] - target_lr) <= band_halfwidth]
            slice_data.append((num, den, exp_sel, ctrl_sel))

            exp_out = exp_sel[resp_comp].to_numpy()
            ctrl_out = ctrl_sel[resp_comp].to_numpy()
            n_exp, n_ctrl = len(exp_out), len(ctrl_out)
            if n_exp == 0 or n_ctrl == 0:
                summary_rows.append({
                    'calibration': calibration_label, 'replicate': rep_name, 'ratio': f'{num}:{den}',
                    'n_exp': n_exp, 'n_ctrl': n_ctrl,
                    'escaper_threshold': np.nan, 'escaper_fraction_exp': np.nan,
                    'bimodality_coefficient_exp': np.nan,
                    'geomean_exp': np.nan, 'geomean_ctrl': np.nan, 'fold_change': np.nan,
                })
                continue
            escaper_threshold = np.percentile(ctrl_out, escaper_percentile)
            escaper_fraction_exp = float(np.mean(exp_out >= escaper_threshold))
            bc = _bimodality_coefficient(exp_sel[resp_logicle].to_numpy())
            geomean_exp = float(np.exp(np.mean(np.log(exp_out[exp_out > 0]))))
            geomean_ctrl = float(np.exp(np.mean(np.log(ctrl_out[ctrl_out > 0]))))
            summary_rows.append({
                'calibration': calibration_label, 'replicate': rep_name, 'ratio': f'{num}:{den}',
                'n_exp': n_exp, 'n_ctrl': n_ctrl,
                'escaper_threshold': escaper_threshold,
                'escaper_fraction_exp': escaper_fraction_exp,
                'bimodality_coefficient_exp': bc,
                'geomean_exp': geomean_exp, 'geomean_ctrl': geomean_ctrl,
                'fold_change': geomean_ctrl / geomean_exp,
            })

        _plot_output_distributions(slice_data, f'{calibration_label}_{rep_name}', resp_logicle, out_dir)

    summary = pd.DataFrame(summary_rows)
    summary_path = out_dir / f'ratio_slice_summary_{calibration_label}.xlsx'
    summary.to_excel(summary_path, index=False)

    if all_log_ratios:
        _plot_ratio_histogram(pd.concat(all_log_ratios), ratio_slices, calibration_label, out_dir)

    print(f'\n[{calibration_label}] Escaper fraction = fraction of EXP cells (per slice) with output >= the '
          f'{escaper_percentile}th percentile of matched CTRL output in that slice.')
    print(summary.to_string(index=False, float_format=lambda v: f'{v:.3g}'))
    print(f'Saved summary + figures to {out_dir}')

    return {'summary': summary, 'per_replicate': per_replicate}
