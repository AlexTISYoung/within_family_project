from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts/analysis'))
import run_structure_selection_ascertainment as simulation


def test_founder_frequency_target_and_unstructured_control():
    rng = np.random.default_rng(12)
    p = rng.uniform(.05, .5, 1000)
    p0, p1, _ = simulation.structured_frequencies(p, rng.normal(size=1000), .001)
    np.testing.assert_allclose(simulation.realized_fst(p0, p1), .001, atol=1e-12)
    assert ((p0 > 0) & (p0 < 1) & (p1 > 0) & (p1 < 1)).all()
    assert simulation.realized_fst(p, p) == 0


def test_environment_calibration_preserves_chance_group_covariance():
    rng = np.random.default_rng(13)
    groups = np.repeat([0, 1], 1000)
    base = rng.normal(size=2000) + .1 * groups
    original = base.copy()
    phenotype, coefficient, fraction = simulation.calibrate_group_effect(base, groups, .20)
    np.testing.assert_array_equal(base, original)
    np.testing.assert_allclose(phenotype - base, coefficient * (groups - .5))
    np.testing.assert_allclose(fraction, .20)
    assert np.cov(base, groups)[0, 1] > 0


def test_random_within_group_pairing_preserves_groups_and_parent_uniqueness():
    rng = np.random.default_rng(14)
    groups = np.repeat([0, 1], 1000)
    y = [rng.normal(size=2000) for _ in range(2)]
    father, mother = simulation.choose_parents(rng, y, groups, [100, 100], 30., True)
    np.testing.assert_array_equal(groups[father], np.repeat([0, 1], 100))
    np.testing.assert_array_equal(groups[mother], groups[father])
    assert len(set(father)) == len(set(mother)) == 200
    assert np.all(father != mother)


def test_all_design_worlds_are_ige_free():
    assert len(simulation.WORLDS) == 4
    assert {(x['stratification'], x['selection']) for x in simulation.WORLDS.values()} == {
        (False, False), (False, True), (True, False), (True, True)}


def test_completed_pilot_paired_monte_carlo_uncertainty():
    from compile_stratification_only_pilot import collect
    from run_stratification_only_pilot import OUT
    if not (OUT / 'stratification/replicate_05/status.json').exists():
        pytest.skip('Completed pilot unavailable')
    results, summary, contrasts, audit = collect(OUT)
    assert len(results) == 140 and len(audit) == 10
    data = results[results.metric == 'r_direct_population'].pivot(index='replicate', columns='scenario', values='estimate')
    difference = data.stratification - data.control
    row = contrasts.set_index('metric').loc['r_direct_population']
    np.testing.assert_allclose(row.mean_stratification_minus_control, difference.mean())
    np.testing.assert_allclose(row.paired_monte_carlo_se, difference.std(ddof=1) / np.sqrt(5))
    row = summary.set_index(['scenario', 'metric']).loc[('stratification', 'r_direct_population')]
    np.testing.assert_allclose(row.monte_carlo_se, data.stratification.std(ddof=1) / np.sqrt(5))
    assert audit.all_SEs_verified.all() and audit.covariance_closure_verified.all()


def test_factorial_interactions_use_within_replicate_differences():
    from compile_structure_selection_ascertainment import paired_contrasts
    rows = []
    for replicate in range(1, 6):
        for p in (0, 1):
            for s in (0, 1):
                for a in (0, 1):
                    value = 100 * replicate + p + 2*s + 3*a + 4*p*s + 5*p*a + 6*s*a + (7+replicate)*p*s*a
                    for metric in ('r_direct_population', 'r_direct_avg_NTC'):
                        rows.append(dict(scenario=f'p{p}_s{s}_a{a}', replicate=replicate, metric=metric, estimate=value))
    summary, paired = paired_contrasts(pd.DataFrame(rows))
    primary = summary[summary.metric == 'r_direct_population']
    assert len(primary) == 19
    row = primary[(primary.contrast == 'stratification x selection') & (primary.condition == 'ascertainment=0')].iloc[0]
    np.testing.assert_allclose(row.mean_change, 4)
    np.testing.assert_allclose(row.paired_monte_carlo_se, 0)
    row = primary[primary.order == 3].iloc[0]
    np.testing.assert_allclose(row.mean_change, 10)
    np.testing.assert_allclose(row.paired_monte_carlo_se, np.std(np.arange(1, 6), ddof=1) / np.sqrt(5))
    assert row.n_pairs == 5
    assert not summary[summary.metric == 'r_direct_avg_NTC'].formula.str.contains('p0_s0_a0').any()
    np.testing.assert_allclose(paired[(paired.order == 3) & (paired.metric == 'r_direct_population')].change, np.arange(8, 13))


def test_partial_factorial_does_not_treat_missing_conditions_as_zero():
    from compile_structure_selection_ascertainment import paired_contrasts
    data = pd.DataFrame([
        dict(scenario='p0_s0_a0', replicate=1, metric='r_direct_population', estimate=.9),
        dict(scenario='p1_s0_a0', replicate=1, metric='r_direct_population', estimate=.7),
        dict(scenario='p0_s0_a0', replicate=2, metric='r_direct_population', estimate=.8),
    ])
    summary, paired = paired_contrasts(data)
    assert len(summary) == len(paired) == 1
    assert summary.iloc[0].n_pairs == 1 and np.isnan(summary.iloc[0].paired_monte_carlo_se)
    np.testing.assert_allclose(summary.iloc[0].mean_change, -.2)
