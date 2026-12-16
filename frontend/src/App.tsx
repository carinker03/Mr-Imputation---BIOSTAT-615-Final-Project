import { useState } from "react";

type Population = "A" | "B" | "C";
type OptionalAllele = 0 | 1 | null;
type ExplorerMode = "viterbi" | "forward" | "backward" | "posterior";

interface ExperimentSettings {
  seed: number;
  site_count: number;
  panel_size: number;
  target_count: number;
  target_population: Population;
  target_representation: number;
  observed_fraction: number;
  masking_mode: "shared" | "independent";
  block_recombination_probability: number;
}

interface ExperimentResponse {
  experiment_id: string;
  input_id: string;
  seed: number;
  mask_seed: number;
  target_population: Population;
  target_count: number;
  target_population_labels: Population[];
  site_count: number;
  panel_size: number;
  target_representation: number;
  observed_fraction: number;
  block_recombination_probability: number;
  target_truth: number[];
  target_truths: number[][];
  observed_target: OptionalAllele[];
  observed_targets: OptionalAllele[][];
  observed_mask: boolean[];
  observed_masks: boolean[][];
  masking_mode: string;
  reference_haplotypes: number[][];
  reference_population_labels: Population[];
  reference_ids: string[];
  population_counts: Record<Population, number>;
  site_alleles: [string, string][];
}

interface ImputeResponse {
  alpha: number[][];
  beta: number[][];
  gamma: number[][];
  viterbi_path: number[];
  marginal_state_modes: number[];
  trace_sample_index: number;
  allele_probabilities: [number, number][];
  allele_calls: number[];
  sample_predictions: {
    allele_probabilities: [number, number][];
    allele_calls: number[];
  }[];
  metrics: {
    aggregate: {
      evaluated_count: number;
      accuracy: number | null;
      mean_confidence: number | null;
      high_confidence_threshold: number;
      high_confidence_prediction_count: number;
      high_confidence_incorrect_count: number;
    };
    sample_metrics: {
      sample_index: number;
      target_population: string;
      accuracy: number | null;
      evaluated_count: number;
    }[];
    locus_metrics: {
      empirical_dosage_r2: number | null;
      estimated_quality_r2: number | null;
      n_evaluable_samples: number;
      empirical_dosage_r2_status: string;
      estimated_quality_r2_status: string;
      minimum_evaluable_samples_for_empirical_r2: number;
      minimum_evaluable_samples_for_estimated_quality: number;
    }[];
    quality_estimation_error_summary: {
      defined_locus_count: number;
      mean_signed_error: number | null;
      mean_absolute_error: number | null;
    };
  };
}

const initialSettings: ExperimentSettings = {
  seed: 615,
  site_count: 40,
  panel_size: 40,
  target_count: 1,
  target_population: "A",
  target_representation: 0.5,
  observed_fraction: 0.4,
  masking_mode: "shared",
  block_recombination_probability: 1.0,
};
const API_BASE_URL = (import.meta.env.VITE_API_BASE_URL ?? "/api").replace(
  /\/$/,
  "",
);

function baseLabel(
  allele: number | null,
  site: number,
  siteAlleles: [string, string][],
): string {
  return allele === null ? "?" : siteAlleles[site][allele];
}

function normalizeProbabilities(values: number[]): number[] {
  const total = values.reduce((sum, value) => sum + value, 0);
  return total > 0 ? values.map((value) => value / total) : values;
}

function App() {
  const [settings, setSettings] = useState(initialSettings);
  const [experiment, setExperiment] = useState<ExperimentResponse | null>(null);
  const [imputation, setImputation] = useState<ImputeResponse | null>(null);
  const [selectedSample, setSelectedSample] = useState(0);
  const [selectedSite, setSelectedSite] = useState(0);
  const [explorerMode, setExplorerMode] = useState<ExplorerMode>("posterior");
  const [loading, setLoading] = useState<"generate" | "impute" | null>(null);
  const [error, setError] = useState<string | null>(null);

  function updateSetting<K extends keyof ExperimentSettings>(
    key: K,
    value: ExperimentSettings[K],
  ) {
    setSettings((current) => ({ ...current, [key]: value }));
  }

  async function generateExperiment() {
    setLoading("generate");
    setError(null);
    setImputation(null);
    try {
      const response = await fetch(`${API_BASE_URL}/experiments`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(settings),
      });
      if (!response.ok) {
        throw new Error(await response.text());
      }
      setExperiment((await response.json()) as ExperimentResponse);
      setSelectedSample(0);
      setSelectedSite(0);
    } catch (requestError) {
      setError(
        requestError instanceof Error
          ? requestError.message
          : "Experiment generation failed.",
      );
      setExperiment(null);
    } finally {
      setLoading(null);
    }
  }

  async function runImputation(traceSampleIndex = selectedSample) {
    if (!experiment) return;
    setLoading("impute");
    setError(null);
    try {
      const response = await fetch(`${API_BASE_URL}/impute`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          observed_targets: experiment.observed_targets,
          reference_haplotypes: experiment.reference_haplotypes,
          evaluation_truth: experiment.target_truths,
          observed_masks: experiment.observed_masks,
          target_populations: experiment.target_population_labels,
          trace_sample_index: traceSampleIndex,
        }),
      });
      if (!response.ok) {
        throw new Error(await response.text());
      }
      setImputation((await response.json()) as ImputeResponse);
    } catch (requestError) {
      setError(
        requestError instanceof Error
          ? requestError.message
          : "Imputation failed.",
      );
    } finally {
      setLoading(null);
    }
  }

  const traceStates =
    imputation && imputation.gamma.length > 0
      ? [
          ...new Set([
            ...imputation.gamma[0]
              .map((_, state) => ({
                state,
                mass: imputation.gamma.reduce(
                  (total, probabilities) => total + probabilities[state],
                  0,
                ),
              }))
              .sort((left, right) => right.mass - left.mass)
              .slice(0, 20)
              .map(({ state }) => state),
            ...imputation.viterbi_path,
          ]),
        ]
      : [];
  const traceDistribution =
    imputation === null
      ? []
      : explorerMode === "forward"
        ? imputation.alpha
        : explorerMode === "backward"
          ? imputation.beta.map(normalizeProbabilities)
          : imputation.gamma;
  const samplePrediction = imputation?.sample_predictions[selectedSample];
  const imputedGenotypes =
    experiment && samplePrediction
      ? experiment.observed_targets[selectedSample].map(
          (allele, site) => allele ?? samplePrediction.allele_calls[site],
        )
      : [];
  const selectedViterbiState = imputation?.viterbi_path[selectedSite];
  const selectedViterbiAllele =
    selectedViterbiState === undefined || !experiment
      ? null
      : experiment.reference_haplotypes[selectedViterbiState][selectedSite];
  const selectedSitePosterior = imputation?.gamma[selectedSite] ?? [];
  const selectedSiteStateOrder = selectedSitePosterior
    .map((probability, state) => ({ probability, state }))
    .sort((left, right) => right.probability - left.probability)
    .slice(0, 12)
    .map(({ state }) => state);
  const lociWithMaskedSamples =
    imputation?.metrics.locus_metrics
      .map((metric, site) => ({ metric, site }))
      .filter(({ metric }) => metric.n_evaluable_samples > 0) ?? [];

  return (
    <main className="app-shell">
      <header className="app-header">
        <h1>Mr. Imputation</h1>
        <p>
          Learn how geneticists use patterns in known DNA variants to predict
          variants that were not measured.
        </p>
        <p className="info-copy">
          Create fictional chromosome samples, choose which SNPs are observed,
          and use a hidden Markov model to estimate the missing alleles from a
          reference panel. Compare predictions with simulated truth, see how
          certain each prediction is, and explore how sample populations,
          observation patterns, and copying assumptions affect the results.
          This is a learning simulator, not a medical or production genetics
          tool.
        </p>
      </header>

      <section className="settings-panel" aria-labelledby="settings-heading">
        <div>
          <p className="eyebrow">Experiment setup</p>
          <h2 id="settings-heading">Experiment settings</h2>
          <p className="info-copy">
            Set up the simulated data and the information available to the
            model. These controls change the next simulation; press Generate
            Experiment to apply them.
          </p>
        </div>
        <div className="settings-grid">
          <label>
            Target population
            <select
              value={settings.target_population}
              onChange={(event) =>
                updateSetting("target_population", event.target.value as Population)
              }
            >
              <option value="A">Synthetic population A</option>
              <option value="B">Synthetic population B</option>
              <option value="C">Synthetic population C</option>
            </select>
            <small className="field-help">
              Choose which fictional population the target chromosomes come
              from. A, B, and C have different but overlapping founder-pattern
              frequencies; they do not represent real ancestry groups.
            </small>
          </label>
          <label>
            SNP region length
            <input
              type="number"
              min="1"
              max="400"
              value={settings.site_count}
              onChange={(event) =>
                updateSetting("site_count", Number(event.target.value))
              }
            />
            <small className="field-help">
              Number of focal SNP loci in the simulated region (1–400). Each
              locus is a selected variable position, not one consecutive DNA
              base.
            </small>
          </label>
          <label>
            Number of target samples
            <input
              type="number"
              min="1"
              max="100"
              value={settings.target_count}
              onChange={(event) =>
                updateSetting("target_count", Number(event.target.value))
              }
            />
            <small className="field-help">
              Number of independently simulated haploid target chromosomes
              (1–100). More targets make across-sample statistics such as
              empirical dosage r² more likely to be estimable.
            </small>
          </label>
          <label>
            Reference panel size
            <input
              type="number"
              min="1"
              max="300"
              value={settings.panel_size}
              onChange={(event) =>
                updateSetting("panel_size", Number(event.target.value))
              }
            />
            <small className="field-help">
              Number of reference haplotypes the HMM can copy from. This is
              separate from the number of target samples.
            </small>
          </label>
          <label>
            Target-population representation
            <input
              type="range"
              min="0"
              max="1"
              step="0.1"
              value={settings.target_representation}
              onChange={(event) =>
                updateSetting("target_representation", Number(event.target.value))
              }
            />
            <span>{Math.round(settings.target_representation * 100)}%</span>
            <small className="field-help">
              Percent of reference haplotypes sampled from the chosen target
              population. The remaining panel is split across the other two
              fictional populations; the total panel size stays fixed.
            </small>
          </label>
          <label>
            Observation density
            <input
              type="range"
              min="0"
              max="1"
              step="0.1"
              value={settings.observed_fraction}
              onChange={(event) =>
                updateSetting("observed_fraction", Number(event.target.value))
              }
            />
            <span>{Math.round(settings.observed_fraction * 100)}%</span>
            <small className="field-help">
              Percent of SNPs the target sample provides to the HMM. The rest
              are hidden for prediction. Increasing this reveals more input
              markers; it does not change the underlying target truth.
            </small>
          </label>
          <label>
            Observation-mask mode
            <select
              value={settings.masking_mode}
              onChange={(event) =>
                updateSetting(
                  "masking_mode",
                  event.target.value as ExperimentSettings["masking_mode"],
                )
              }
            >
              <option value="shared">Shared SNP-array mask</option>
              <option value="independent">Independent per sample</option>
            </select>
            <small className="field-help">
            Shared uses the same observed SNP positions for every target.
            Independent gives each target its own reproducible mask.
            </small>
          </label>
          <label>
            Random seed
            <input
              type="number"
              value={settings.seed}
              onChange={(event) => updateSetting("seed", Number(event.target.value))}
            />
            <small className="field-help">
              Starting number for the simulator’s random-number streams. Reuse
              a seed and settings to reproduce the same fictional data and
              masks.
            </small>
          </label>
          <label>
            Founder-block recombination / redraw probability
            <input
              type="range"
              min="0"
              max="1"
              step="0.05"
              value={settings.block_recombination_probability}
              onChange={(event) =>
                updateSetting(
                  "block_recombination_probability",
                  Number(event.target.value),
                )
              }
            />
            <span>
              {Math.round(settings.block_recombination_probability * 100)}%
            </span>
            <small className="field-help">
              Probability of drawing a new founder pattern at each simulated
              block boundary. Higher values tend to break up long shared
              haplotype patterns. This is a simplified simulation control, not
              a measured biological recombination rate or genetic map.
            </small>
          </label>
        </div>
        <button onClick={generateExperiment} disabled={loading !== null}>
          {loading === "generate" ? "Generating…" : "Generate Experiment"}
        </button>
        <p className="helper-text">
          The simulator creates shared founder-block patterns, samples target
          and reference haplotypes independently, and applies the selected
          observation mask afterward. Changing settings does not change an
          already generated experiment.
        </p>
      </section>

      {error && <p className="error-banner" role="alert">{error}</p>}

      {!experiment && !loading && (
        <section className="empty-state">
          <h2>No experiment generated yet</h2>
          <p>Choose settings above to create a reproducible synthetic region.</p>
        </section>
      )}

      {experiment && (
        <>
          <section className="metadata-card">
            <div>
              <span className="eyebrow">Generated experiment</span>
              <strong>{experiment.experiment_id}</strong>
            </div>
            <div>
              <span className="eyebrow">Target</span>
              <strong>
                {experiment.target_count} sample
                {experiment.target_count === 1 ? "" : "s"} · Population{" "}
                {experiment.target_population}
              </strong>
            </div>
            <div>
              <span className="eyebrow">Seeds</span>
              <strong>{experiment.seed} / mask {experiment.mask_seed}</strong>
            </div>
            <div>
              <span className="eyebrow">Observation mask</span>
              <strong>
                {experiment.masking_mode} · sample 1:{" "}
                {experiment.observed_masks[0].filter(Boolean).length}/
                {experiment.site_count} observed
              </strong>
            </div>
            <div>
              <span className="eyebrow">Founder-block redraw</span>
              <strong>
                {Math.round(
                  experiment.block_recombination_probability * 100,
                )}
                % per block boundary
              </strong>
            </div>
          </section>

          <section className="visual-panel workflow-panel">
            <div className="section-heading">
              <div>
                <p className="eyebrow">1. DNA sequence</p>
                <h2>Simulated target chromosome</h2>
                <p className="info-copy">
                  A DNA sequence is an ordered string of nucleotide bases
                  (A, C, G, and T). A genotype describes the allele or alleles
                  an individual carries at a variable site. Here, each column
                  is a focal SNP locus selected from a chromosome—not a claim
                  that these SNPs sit side by side or are consecutive DNA
                  bases. The physical space between loci can differ; exact
                  base-pair positions are not simulated in this view.
                </p>
              </div>
              <span>{experiment.site_count} sites</span>
            </div>
            <label className="sample-picker">
              Target chromosome
              <select
                value={selectedSample}
                onChange={(event) =>
                  setSelectedSample(Number(event.target.value))
                }
              >
                {experiment.target_truths.map((_, sample) => (
                  <option value={sample} key={sample}>
                    Sample {sample + 1} · Synthetic population{" "}
                    {experiment.target_population_labels[sample]}
                  </option>
                ))}
              </select>
            </label>
            <SequenceTrack
              label="DNA sequence"
              values={experiment.target_truths[selectedSample]}
              siteAlleles={experiment.site_alleles}
              selectedSite={selectedSite}
              onSelectSite={setSelectedSite}
            />
          </section>

          <section className="visual-panel workflow-panel">
            <div className="section-heading">
              <div>
                <p className="eyebrow">2. Encode haplotypes and genotypes</p>
                <h2>Binary allele representation</h2>
                <p className="info-copy">
                  At each simulated SNP, 0 labels the chosen reference
                  nucleotide and 1 labels its alternative nucleotide. These
                  are allele codes, not statements about which allele is
                  common or rare. A diploid genotype counts alternative copies
                  across two homologous chromosomes (0, 1, or 2). This
                  simulator follows one chromosome copy—a haplotype—so its
                  value is only 0 or 1 and is not a full diploid genotype.
                </p>
              </div>
              <span>Haploid model · binary alleles</span>
            </div>
            <AlleleTrack
              label="Target haplotype alleles"
              values={experiment.target_truths[selectedSample]}
              selectedSite={selectedSite}
              onSelectSite={setSelectedSite}
            />
            <div className="legend">
              <span><i className="allele-0">0</i> simulated reference allele</span>
              <span><i className="allele-1">1</i> simulated alternative allele</span>
            </div>
          </section>

          <section className="visual-panel">
            <div className="section-heading">
              <div>
                <p className="eyebrow">3. Observe and impute</p>
                <h2>Fill the missing target alleles</h2>
                <p className="info-copy">
                  The HMM receives the target’s observed 0/1 alleles (with
                  missing sites marked as unknown) and the reference
                  haplotypes. It uses patterns across the observed sites to
                  estimate which alleles are most plausible at hidden sites.
                  The goal is to predict the unobserved SNP alleles, not to
                  reconstruct every DNA base.
                </p>
              </div>
              <button onClick={() => runImputation()} disabled={loading !== null}>
                {loading === "impute"
                  ? "Running…"
                  : imputation &&
                      imputation.trace_sample_index !== selectedSample
                    ? `Update HMM explorer for sample ${selectedSample + 1}`
                    : "Run imputation"}
              </button>
            </div>
            <AlleleTrack
              label="Observed input (0/1)"
              values={experiment.observed_targets[selectedSample]}
              selectedSite={selectedSite}
              onSelectSite={setSelectedSite}
            />
            <div className="legend">
              <span><i className="missing">?</i> not observed</span>
            </div>
            <div className="model-explanation">
              <h3>What does the hidden Markov model do?</h3>
              <p>
                A hidden Markov model (HMM) is a probability model for a
                sequence of observations linked by an unobserved sequence of
                states. Here, a hidden state means “which reference haplotype
                is being copied at this SNP.” The state is not the allele.
                Observed target alleles provide evidence about states, and the
                model favors persistence in the same reference row between
                nearby steps according to its reset setting.
              </p>
              <ul>
                <li>
                  <strong>Viterbi:</strong> finds the single most probable
                  whole sequence of copying states.
                </li>
                <li>
                  <strong>Forward:</strong> combines evidence from the start
                  through each SNP to calculate state probabilities given
                  observations so far.
                </li>
                <li>
                  <strong>Backward:</strong> summarizes how evidence after a
                  SNP supports each possible state there.
                </li>
                <li>
                  <strong>Forward + backward (posterior):</strong> combines
                  evidence on both sides to estimate each state’s probability
                  using the full observed sequence. Allele probabilities sum
                  this support over reference states carrying that allele.
                </li>
              </ul>
            </div>
          </section>

          <section className="visual-panel">
            <div className="section-heading">
              <div>
                <p className="eyebrow">Imputation results</p>
                <h2>Posterior predictions and HMM path</h2>
                <p className="info-copy">
                  A posterior probability is the model’s updated probability
                  after considering the observed target alleles, reference
                  haplotypes, and copying-state transitions. At each SNP, the
                  HMM weights possible reference copying states using
                  evidence from the whole observed region, then adds the
                  weights of states carrying allele 1 to get P(1).
                  Imputation chooses the more probable allele as a 0/1
                  haploid call. Dosage is the expected number of alternative
                  alleles: in this one-chromosome model it equals P(1), from 0
                  to 1, and is not a hard genotype.
                </p>
              </div>
            </div>
            {!imputation && (
              <p className="empty-inline">
                Run the HMM to see binary genotype predictions and posterior
                probabilities.
              </p>
            )}
            {imputation && samplePrediction && (
              <>
                <p className="info-copy">
                  Batch results evaluate only masked alleles. The detailed HMM
                  trace is for sample {imputation.trace_sample_index + 1}.
                  Confidence describes how concentrated the allele
                  probabilities are; it is not the same as empirical
                  accuracy.
                </p>
                <div className="metric-summary">
                  <strong>
                    Overall accuracy:{" "}
                    {imputation.metrics.aggregate.accuracy === null
                      ? "N/A"
                      : `${(imputation.metrics.aggregate.accuracy * 100).toFixed(1)}%`}
                  </strong>
                  <span>
                    {imputation.metrics.aggregate.evaluated_count} masked alleles
                  </span>
                  <span>
                    Mean posterior confidence:{" "}
                    {imputation.metrics.aggregate.mean_confidence?.toFixed(3) ??
                      "N/A"}
                  </span>
                  <span>
                    High-confidence errors (&ge;
                    {imputation.metrics.aggregate.high_confidence_threshold.toFixed(
                      2,
                    )}
                    ):{" "}
                    {
                      imputation.metrics.aggregate
                        .high_confidence_incorrect_count
                    }{" "}
                    /{" "}
                    {
                      imputation.metrics.aggregate
                        .high_confidence_prediction_count
                    }
                  </span>
                  <span>
                    Empirical dosage r² defined at{" "}
                    {
                      lociWithMaskedSamples.filter(
                        ({ metric }) => metric.empirical_dosage_r2 !== null,
                      ).length
                    }{" "}
                    of {lociWithMaskedSamples.length} masked loci
                  </span>
                </div>
                <p className="sample-size-flag" role="note">
                  <strong>Sample-size check for per-locus dosage r²:</strong>{" "}
                  empirical r² requires at least{" "}
                  {
                    imputation.metrics.locus_metrics[0]
                      .minimum_evaluable_samples_for_empirical_r2
                  }{" "}
                  masked target samples at a locus, with variation in both
                  true alleles and predicted dosages. Estimated quality r²
                  requires at least{" "}
                  {
                    imputation.metrics.locus_metrics[0]
                      .minimum_evaluable_samples_for_estimated_quality
                  }{" "}
                  predictions and non-degenerate dosages. A locus that does
                  not meet its conditions is shown as N/A, not zero.
                </p>
                <p className="interpretation-copy">
                  Empirical dosage r² is the squared correlation between true
                  alleles and predicted dosages across masked target samples
                  at one SNP. Estimated quality r² is a model-based
                  variance-ratio approximation using dosages without truth;
                  it is the variance of dosage divided by the product of mean
                  dosage and one minus mean dosage. It is not equivalent to a
                  production imputation-quality metric.
                </p>
                <div className="sample-metrics">
                  <strong>Accuracy by target sample</strong>
                  {imputation.metrics.sample_metrics.map((metric) => (
                    <span key={metric.sample_index}>
                      Sample {metric.sample_index + 1} ({metric.target_population}):{" "}
                      {metric.accuracy === null
                        ? "N/A"
                        : `${(metric.accuracy * 100).toFixed(1)}%`}{" "}
                      · {metric.evaluated_count} masked
                    </span>
                  ))}
                </div>
                <p className="result-note">
                  The imputed row preserves observed alleles and fills only
                  sites that were missing from the input.
                </p>
                <p className="interpretation-copy">
                  Expected dosage is the posterior probability of allele 1 in
                  this haploid model. Confidence is the larger of P(0) and
                  P(1), so it describes certainty in this prediction, not
                  empirical accuracy. A confident prediction can still be
                  wrong when the selected panel lacks useful support.
                </p>
                <AlleleTrack
                  label="Imputed haploid allele call (0/1)"
                  values={imputedGenotypes}
                  selectedSite={selectedSite}
                  onSelectSite={setSelectedSite}
                />
                <ProbabilityTrack
                  label="Dosage · posterior P(1)"
                  values={samplePrediction.allele_probabilities.map(
                    ([, probabilityOne]) => probabilityOne,
                  )}
                  selectedSite={selectedSite}
                  onSelectSite={setSelectedSite}
                />
                <section className="locus-quality-panel">
                  <h3>Dosage r² at imputed SNPs</h3>
                  <p className="helper-text">
                    Only SNPs masked in at least one target sample are listed.
                    Empirical r² uses truth and dosage across masked samples
                    at that SNP. Estimated quality r² uses predicted dosages
                    only. Select a row to inspect that SNP; N/A includes the
                    reason a statistic could not be calculated.
                  </p>
                  <div className="locus-quality-scroll">
                    <table>
                      <thead>
                        <tr>
                          <th scope="col">SNP</th>
                          <th scope="col">Masked samples</th>
                          <th scope="col">Empirical dosage r²</th>
                          <th scope="col">Estimated quality r²</th>
                        </tr>
                      </thead>
                      <tbody>
                        {lociWithMaskedSamples.length === 0 ? (
                          <tr>
                            <td colSpan={4}>No SNPs were masked.</td>
                          </tr>
                        ) : (
                          lociWithMaskedSamples.map(({ metric, site }) => (
                            <tr
                              key={site}
                              className={
                                site === selectedSite ? "selected-locus-row" : ""
                              }
                            >
                              <th scope="row">
                                <button
                                  type="button"
                                  onClick={() => setSelectedSite(site)}
                                >
                                  SNP {site + 1}
                                </button>
                              </th>
                              <td>{metric.n_evaluable_samples}</td>
                              <td>
                                {metric.empirical_dosage_r2?.toFixed(3) ??
                                  `N/A · ${metric.empirical_dosage_r2_status}`}
                                {metric.empirical_dosage_r2 === null && (
                                  <small>
                                    {" "}
                                    (needs ≥
                                    {
                                      metric.minimum_evaluable_samples_for_empirical_r2
                                    }
                                    )
                                  </small>
                                )}
                              </td>
                              <td>
                                {metric.estimated_quality_r2?.toFixed(3) ??
                                  `N/A · ${metric.estimated_quality_r2_status}`}
                                {metric.estimated_quality_r2 === null && (
                                  <small>
                                    {" "}
                                    (needs ≥
                                    {
                                      metric.minimum_evaluable_samples_for_estimated_quality
                                    }
                                    )
                                  </small>
                                )}
                              </td>
                            </tr>
                          ))
                        )}
                      </tbody>
                    </table>
                  </div>
                </section>
                <div className="legend">
                  <span>
                    <i className="allele-0">0</i> reference allele
                  </span>
                  <span>
                    <i className="allele-1">1</i> alternate allele
                  </span>
                  <span>Dosage is a probability, not a hard genotype call.</span>
                </div>
                {imputation.trace_sample_index === selectedSample && (
                  <section className="trace-panel">
                    <div className="trace-heading">
                      <div>
                        <p className="eyebrow">3. Explore the hidden states</p>
                        <h3>HMM path explorer</h3>
                      </div>
                      <span>
                        {experiment.panel_size} reference haplotypes in model ·
                        showing {traceStates.length}
                      </span>
                    </div>
                    <p className="info-copy">
                      Each row is a reference haplotype and each column is a
                      SNP. Choose a view to see a different calculation:
                      Viterbi highlights the single most likely complete
                      copying path; Forward shows state support using
                      observations up to each SNP; Backward shows support from
                      observations after each SNP; Posterior combines both
                      directions to show state probabilities given all
                      observations. The allele dosage combines posterior
                      support across states—it does not just read the
                      Viterbi-selected row.
                    </p>
                    <div className="explorer-toolbar">
                      <div className="mode-tabs" role="tablist" aria-label="HMM display">
                        {(
                          [
                            ["viterbi", "Viterbi path"],
                            ["forward", "Forward α"],
                            ["backward", "Backward β"],
                            ["posterior", "Posterior γ"],
                          ] as const
                        ).map(([mode, label]) => (
                          <button
                            type="button"
                            role="tab"
                            aria-selected={explorerMode === mode}
                            className={explorerMode === mode ? "active" : ""}
                            key={mode}
                            onClick={() => setExplorerMode(mode)}
                          >
                            {label}
                          </button>
                        ))}
                      </div>
                      <div className="site-stepper">
                        <button
                          type="button"
                          aria-label="Previous SNP"
                          disabled={selectedSite === 0}
                          onClick={() =>
                            setSelectedSite((site) => Math.max(0, site - 1))
                          }
                        >
                          ←
                        </button>
                        <label>
                          Inspect SNP {selectedSite + 1} of {experiment.site_count}
                          <input
                            type="range"
                            min="0"
                            max={experiment.site_count - 1}
                            value={selectedSite}
                            onChange={(event) =>
                              setSelectedSite(Number(event.target.value))
                            }
                          />
                        </label>
                        <button
                          type="button"
                          aria-label="Next SNP"
                          disabled={selectedSite === experiment.site_count - 1}
                          onClick={() =>
                            setSelectedSite((site) =>
                              Math.min(experiment.site_count - 1, site + 1),
                            )
                          }
                        >
                          →
                        </button>
                      </div>
                    </div>

                    <p className="helper-text">
                      {explorerMode === "viterbi"
                        ? "Each reference row shows its 0/1 allele; the outlined cell marks the state selected by the most likely joint path."
                        : explorerMode === "backward"
                          ? "Cell values show backward likelihoods normalized across states at each site for display; the Viterbi path remains outlined."
                          : explorerMode === "forward"
                            ? "Cell values show normalized forward state probabilities using observations up to each site; the Viterbi path remains outlined."
                            : "Cell values show smoothed posterior state probabilities using observations across the sequence; the Viterbi path remains outlined."}
                      {" "}Rows are the 20 states with greatest total posterior mass,
                      plus any additional states on the Viterbi path. The HMM
                      always uses the full panel.
                    </p>

                    <div className="matrix-scroll">
                      <div className="trace-matrix">
                        <div
                          className="matrix-row matrix-header"
                          style={{
                            gridTemplateColumns: `minmax(9rem, 11rem) repeat(${experiment.site_count}, 2.8rem)`,
                          }}
                        >
                          <span>Reference state</span>
                          {experiment.target_truths[selectedSample].map(
                            (_, site) => (
                              <button
                                type="button"
                                className={
                                  site === selectedSite ? "selected-site" : ""
                                }
                                key={site}
                                onClick={() => setSelectedSite(site)}
                              >
                                S{site + 1}
                              </button>
                            ),
                          )}
                        </div>
                        <div
                          className="matrix-row target-matrix-row"
                          style={{
                            gridTemplateColumns: `minmax(9rem, 11rem) repeat(${experiment.site_count}, 2.8rem)`,
                          }}
                        >
                          <strong>Target input</strong>
                          {experiment.observed_targets[selectedSample].map(
                            (allele, site) => (
                              <button
                                type="button"
                                className={`matrix-cell ${allele === null ? "missing" : `allele-${allele}`} ${site === selectedSite ? "selected-site" : ""}`}
                                key={site}
                                onClick={() => setSelectedSite(site)}
                                title={`SNP ${site + 1}: ${allele === null ? "not observed" : `allele ${allele}`}`}
                              >
                                {allele === null ? "?" : allele}
                              </button>
                            ),
                          )}
                        </div>
                        {traceStates.map((state) => (
                          <div
                            className="matrix-row"
                            key={state}
                            style={{
                              gridTemplateColumns: `minmax(9rem, 11rem) repeat(${experiment.site_count}, 2.8rem)`,
                            }}
                          >
                            <span className="matrix-state-label">
                              H{state + 1} · {experiment.reference_ids[state]}
                              <small>
                                Population{" "}
                                {experiment.reference_population_labels[state]}
                              </small>
                            </span>
                            {experiment.reference_haplotypes[state].map(
                              (allele, site) => {
                                const isPathState =
                                  imputation.viterbi_path[site] === state;
                                const probability =
                                  traceDistribution[site]?.[state] ?? 0;
                                const showProbability =
                                  explorerMode !== "viterbi";
                                return (
                                  <button
                                    type="button"
                                    className={`matrix-cell ${showProbability ? "probability-cell" : `allele-${allele}`} ${isPathState ? "path-cell" : ""} ${site === selectedSite ? "selected-site" : ""}`}
                                    style={
                                      showProbability
                                        ? {
                                            backgroundColor: `rgba(63, 165, 151, ${Math.max(0.08, probability)})`,
                                          }
                                        : undefined
                                    }
                                    key={site}
                                    onClick={() => setSelectedSite(site)}
                                    title={`SNP ${site + 1} · ${experiment.reference_ids[state]} · allele ${allele} · ${explorerMode === "viterbi" ? (isPathState ? "on Viterbi path" : "not on Viterbi path") : `${explorerMode} value ${probability.toFixed(4)}`}`}
                                  >
                                    {showProbability ? (
                                      <>
                                        <strong>{probability.toFixed(2)}</strong>
                                        <small>{allele}</small>
                                      </>
                                    ) : (
                                      allele
                                    )}
                                  </button>
                                );
                              },
                            )}
                          </div>
                        ))}
                        <div
                          className="matrix-row path-matrix-row"
                          style={{
                            gridTemplateColumns: `minmax(9rem, 11rem) repeat(${experiment.site_count}, 2.8rem)`,
                          }}
                        >
                          <strong>Viterbi state</strong>
                          {imputation.viterbi_path.map((state, site) => (
                            <button
                              type="button"
                              key={site}
                              className={site === selectedSite ? "selected-site" : ""}
                              onClick={() => setSelectedSite(site)}
                              title={`SNP ${site + 1}: H${state + 1}`}
                            >
                              H{state + 1}
                            </button>
                          ))}
                        </div>
                      </div>
                    </div>

                    <div className="locus-inspector">
                      <div className="inspector-heading">
                        <div>
                          <p className="eyebrow">Selected locus</p>
                          <h4>SNP {selectedSite + 1}</h4>
                        </div>
                        <span>
                          DNA base{" "}
                          {experiment.site_alleles[selectedSite][
                            experiment.target_truths[selectedSample][selectedSite]
                          ]}{" "}
                          · truth genotype{" "}
                          {experiment.target_truths[selectedSample][selectedSite]}
                        </span>
                      </div>
                      <div className="inspector-summary">
                        <div>
                          <small>Observed input</small>
                          <strong>
                            {experiment.observed_targets[selectedSample][
                              selectedSite
                            ] ?? "Missing"}
                          </strong>
                        </div>
                        <div>
                          <small>Imputed haploid allele call (0/1)</small>
                          <strong>
                            {imputedGenotypes[selectedSite]}
                          </strong>
                        </div>
                        <div>
                          <small>Posterior dosage P(1)</small>
                          <strong>
                            {samplePrediction.allele_probabilities[
                              selectedSite
                            ][1].toFixed(3)}
                          </strong>
                        </div>
                        <div>
                          <small>Viterbi copying state</small>
                          <strong>
                            H{(selectedViterbiState ?? 0) + 1} · allele{" "}
                            {selectedViterbiAllele}
                          </strong>
                        </div>
                      </div>
                      <h4>Posterior copying-state support at this SNP</h4>
                      <div className="state-support-list">
                        {selectedSiteStateOrder.map((state) => {
                          const probability = selectedSitePosterior[state];
                          const allele =
                            experiment.reference_haplotypes[state][selectedSite];
                          return (
                            <div className="state-support-row" key={state}>
                              <span>H{state + 1}</span>
                              <span className={`mini-allele allele-${allele}`}>
                                {allele}
                              </span>
                              <div className="support-track">
                                <span
                                  style={{ width: `${probability * 100}%` }}
                                />
                              </div>
                              <strong>{(probability * 100).toFixed(1)}%</strong>
                            </div>
                          );
                        })}
                      </div>
                      <p className="helper-text">
                        The allele probability sums posterior support from all
                        reference states carrying that allele. The Viterbi
                        state is one best whole-sequence path and may not be
                        the most probable state at this SNP.
                      </p>
                    </div>
                  </section>
                )}
              </>
            )}
          </section>
        </>
      )}
    </main>
  );
}

function SequenceTrack({
  label,
  values,
  siteAlleles,
  selectedSite,
  onSelectSite,
}: {
  label: string;
  values: number[];
  siteAlleles: [string, string][];
  selectedSite: number;
  onSelectSite: (site: number) => void;
}) {
  return (
    <div className="site-track-row">
      <strong className="site-track-label">{label}</strong>
      <div className="site-track-scroll">
        <div className="site-track">
          <div className="site-index-row">
            {values.map((_, site) => (
              <button
                type="button"
                className={site === selectedSite ? "selected-site" : ""}
                key={site}
                onClick={() => onSelectSite(site)}
              >
                S{site + 1}
              </button>
            ))}
          </div>
          <div className="site-value-row">
            {values.map((allele, site) => (
              <button
                type="button"
                className={`sequence-cell ${site === selectedSite ? "selected-site" : ""}`}
              key={site}
                onClick={() => onSelectSite(site)}
                title={`SNP ${site + 1}: base ${baseLabel(allele, site, siteAlleles)}, allele ${allele}`}
            >
                {baseLabel(allele, site, siteAlleles)}
              </button>
            ))}
          </div>
        </div>
      </div>
    </div>
  );
}

function AlleleTrack({
  label,
  values,
  selectedSite,
  onSelectSite,
}: {
  label: string;
  values: Array<number | null>;
  selectedSite: number;
  onSelectSite: (site: number) => void;
}) {
  return (
    <div className="site-track-row">
      <strong className="site-track-label">{label}</strong>
      <div className="site-track-scroll">
        <div className="site-track">
          <div className="site-index-row">
            {values.map((_, site) => (
              <button
                type="button"
                className={site === selectedSite ? "selected-site" : ""}
                key={site}
                onClick={() => onSelectSite(site)}
              >
                S{site + 1}
              </button>
            ))}
          </div>
          <div className="site-value-row">
            {values.map((allele, site) => (
              <button
                type="button"
                className={`binary-cell ${allele === null ? "missing" : `allele-${allele}`} ${site === selectedSite ? "selected-site" : ""}`}
                key={site}
                onClick={() => onSelectSite(site)}
                title={`SNP ${site + 1}: ${allele === null ? "not observed" : `allele ${allele}`}`}
              >
                {allele === null ? "?" : allele}
              </button>
            ))}
          </div>
        </div>
      </div>
    </div>
  );
}

function ProbabilityTrack({
  label,
  values,
  selectedSite,
  onSelectSite,
}: {
  label: string;
  values: number[];
  selectedSite: number;
  onSelectSite: (site: number) => void;
}) {
  return (
    <div className="site-track-row">
      <strong className="site-track-label">{label}</strong>
      <div className="site-track-scroll">
        <div className="site-track">
          <div className="site-index-row">
            {values.map((_, site) => (
              <button
                type="button"
                className={site === selectedSite ? "selected-site" : ""}
                key={site}
                onClick={() => onSelectSite(site)}
              >
                S{site + 1}
              </button>
            ))}
          </div>
          <div className="site-value-row">
            {values.map((probability, site) => (
              <button
                type="button"
                className={`dosage-cell ${site === selectedSite ? "selected-site" : ""}`}
                style={{ opacity: 0.3 + probability * 0.7 }}
                key={site}
                onClick={() => onSelectSite(site)}
                title={`SNP ${site + 1}: posterior P(1) ${probability.toFixed(3)}`}
              >
                {probability.toFixed(2)}
              </button>
            ))}
          </div>
        </div>
      </div>
    </div>
  );
}

export default App;
