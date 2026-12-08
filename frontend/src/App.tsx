import { useState } from "react";

type Population = "A" | "B" | "C";
type OptionalAllele = 0 | 1 | null;

interface ExperimentSettings {
  seed: number;
  site_count: number;
  panel_size: number;
  target_count: number;
  target_population: Population;
  target_representation: number;
  observed_fraction: number;
  masking_mode: "shared" | "independent";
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
      brier_score: number | null;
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
};
const REFERENCE_DISPLAY_LIMIT = 50;

const API_BASE_URL = (import.meta.env.VITE_API_BASE_URL ?? "/api").replace(
  /\/$/,
  "",
);

function alleleLabel(allele: number | null): string {
  return allele === null ? "missing" : String(allele);
}

function baseLabel(
  allele: number | null,
  site: number,
  siteAlleles: [string, string][],
): string {
  return allele === null ? "?" : siteAlleles[site][allele];
}

function App() {
  const [settings, setSettings] = useState(initialSettings);
  const [experiment, setExperiment] = useState<ExperimentResponse | null>(null);
  const [imputation, setImputation] = useState<ImputeResponse | null>(null);
  const [selectedSample, setSelectedSample] = useState(0);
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
  const referenceRowIndices =
    imputation &&
    imputation.trace_sample_index === selectedSample &&
    imputation.gamma.length > 0
      ? imputation.gamma[0]
          .map((_, state) => ({
            state,
            mass: imputation.gamma.reduce(
              (total, probabilities) => total + probabilities[state],
              0,
            ),
          }))
          .sort((left, right) => right.mass - left.mass)
          .slice(0, REFERENCE_DISPLAY_LIMIT)
          .map(({ state }) => state)
      : Array.from(
          { length: experiment?.reference_haplotypes.length ?? 0 },
          (_, index) => index,
        ).slice(0, REFERENCE_DISPLAY_LIMIT);

  return (
    <main className="app-shell">
      <header className="app-header">
        <p className="eyebrow">Synthetic statistical genetics lab</p>
        <h1>Mr. Imputation</h1>
        <p>
          Explore how synthetic reference panels and observed SNPs influence
          haploid imputation.
        </p>
        <p className="info-copy">
          This educational simulator creates a fictional target chromosome,
          hides some of its alleles, and uses a reference panel to make
          probabilistic predictions. Because this is synthetic data, the
          hidden truth is available for visual comparison and learning.
        </p>
      </header>

      <section className="settings-panel" aria-labelledby="settings-heading">
        <div>
          <p className="eyebrow">1. Create an experiment</p>
          <h2 id="settings-heading">Experiment settings</h2>
          <p className="info-copy">
            Choose the target population, region size, panel composition, and
            observation density. These controls prepare an experiment; the
            model runs only when you press the button, so slider changes do not
            silently create new results.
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
          </label>
          <label>
            Random seed
            <input
              type="number"
              value={settings.seed}
              onChange={(event) => updateSetting("seed", Number(event.target.value))}
            />
          </label>
        </div>
        <button onClick={generateExperiment} disabled={loading !== null}>
          {loading === "generate" ? "Generating…" : "Generate Experiment"}
        </button>
        <p className="helper-text">
          Changing settings prepares a new request only. Nothing runs until you
          click the button.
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
          </section>

          <section className="visual-panel">
            <div className="section-heading">
              <div>
                <p className="eyebrow">2. Inspect the input</p>
                <h2>Aligned synthetic SNP tracks</h2>
                <p className="info-copy">
                  Truth is the complete simulated chromosome. Observed is the
                  information given to the model. A missing tile means that no
                  allele was measured at that SNP; it does not mean DNA was
                  deleted.
                </p>
              </div>
              <span>{experiment.site_count} sites</span>
            </div>
            <label className="sample-picker">
              Detailed target sample
              <select
                value={selectedSample}
                onChange={(event) =>
                  setSelectedSample(Number(event.target.value))
                }
              >
                {experiment.target_truths.map((_, sample) => (
                  <option value={sample} key={sample}>
                    Sample {sample + 1} · Population{" "}
                    {experiment.target_population_labels[sample]}
                  </option>
                ))}
              </select>
            </label>
            <Track
              label="Truth"
              values={experiment.target_truths[selectedSample]}
              siteAlleles={experiment.site_alleles}
            />
            <Track
              label="Observed"
              values={experiment.observed_targets[selectedSample]}
              siteAlleles={experiment.site_alleles}
            />
            <div className="legend">
              <span><i className="allele-zero">0</i> first synthetic base / allele 0</span>
              <span><i className="allele-one">1</i> second synthetic base / allele 1</span>
              <span><i className="missing">?</i> missing</span>
            </div>
          </section>

          <section className="visual-panel">
            <div className="section-heading">
              <div>
                <p className="eyebrow">Reference evidence</p>
                <h2>Reference panel</h2>
                <p className="info-copy">
                  Each row is one synthetic haplotype the HMM may copy locally.
                  Population labels describe how rows were sampled; they are
                  not bonuses applied by the inference algorithm.
                </p>
              </div>
              <span>
                {experiment.panel_size} haplotypes · showing{" "}
                {referenceRowIndices.length} · shared across targets
              </span>
            </div>
            <p className="helper-text">
              Before tracing, the first {REFERENCE_DISPLAY_LIMIT} rows are
              shown. After tracing, rows are ranked by posterior state mass.
              The HMM always uses the full reference panel.
            </p>
            <div className="reference-grid">
              {referenceRowIndices.map((index) => {
                const haplotype = experiment.reference_haplotypes[index];
                return (
                  <div
                    className="reference-row"
                    key={experiment.reference_ids[index]}
                  >
                    <span className="reference-label">
                      {experiment.reference_population_labels[index]} ·{" "}
                      {experiment.reference_ids[index]}
                    </span>
                    <div className="snp-row">
                      {haplotype.map((allele, site) => (
                        <span
                          className={`snp-tile allele-${allele}`}
                          key={site}
                        >
                          <strong>
                            {experiment.site_alleles[site][allele]}
                          </strong>
                          <small>{allele}</small>
                        </span>
                      ))}
                    </div>
                  </div>
                );
              })}
            </div>
          </section>

          <section className="visual-panel">
            <div className="section-heading">
              <div>
                <p className="eyebrow">3. Run the model</p>
                <h2>Imputation</h2>
                <p className="info-copy">
                  The forward-backward HMM combines observed alleles with
                  linkage patterns in the reference panel. It returns
                  probabilities for each allele, then chooses the more
                  probable allele at each site; exact ties resolve to allele 0.
                </p>
              </div>
              <button onClick={() => runImputation()} disabled={loading !== null}>
                {loading === "impute"
                  ? "Running…"
                  : imputation &&
                      imputation.trace_sample_index !== selectedSample
                    ? `Update trace for sample ${selectedSample + 1}`
                    : "Run Imputation"}
              </button>
            </div>
            {!imputation && <p className="empty-inline">Run the HMM to see posterior allele probabilities.</p>}
            {imputation && (
              <>
                <p className="info-copy">
                  Batch results evaluate only masked alleles. Hidden-state trace
                  below is for sample {imputation.trace_sample_index + 1}; select
                  another sample and update the trace to inspect its HMM path.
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
                    Brier score:{" "}
                    {imputation.metrics.aggregate.brier_score?.toFixed(3) ??
                      "N/A"}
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
                    )}:{" "}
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
                    {imputation.metrics.locus_metrics.filter(
                      (locus) => locus.empirical_dosage_r2 !== null,
                    ).length}{" "}
                    of {experiment.site_count} loci
                  </span>
                </div>
                <p className="interpretation-copy">
                  Confidence is not empirical accuracy. Per-locus empirical
                  dosage r² is calculated across samples and is undefined when
                  too few masked samples or insufficient variation are
                  available. Estimated quality is a simplified haploid
                  variance-ratio analogue, not a production software metric.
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
                <Track
                  label="Truth"
                  values={experiment.target_truths[selectedSample]}
                  siteAlleles={experiment.site_alleles}
                />
                <Track
                  label="Imputed"
                  values={experiment.observed_targets[selectedSample].map(
                    (allele, site) =>
                      allele ??
                      imputation.sample_predictions[selectedSample]
                        .allele_calls[site],
                  )}
                  siteAlleles={experiment.site_alleles}
                />
                <div className="probability-grid">
                  {imputation.sample_predictions[
                    selectedSample
                  ].allele_probabilities.map(
                    ([probabilityZero, probabilityOne], site) => {
                      const confidence = Math.max(
                        probabilityZero,
                        probabilityOne,
                      );
                      const wasObserved =
                        experiment.observed_masks[selectedSample][site];
                      const alleleCall =
                        imputation.sample_predictions[selectedSample]
                          .allele_calls[site];
                      const locusMetrics =
                        imputation.metrics.locus_metrics[site];
                      return (
                        <div className="probability-cell" key={site}>
                          <span className="site-label">SNP {site}</span>
                          <strong>
                            {wasObserved ? "Observed" : "Imputed"} · Call:{" "}
                            {experiment.site_alleles[site][alleleCall]}{" "}
                            <small>({alleleCall})</small>
                          </strong>
                          <span>
                            Expected dosage: {probabilityOne.toFixed(3)}
                          </span>
                          <span>Confidence: {confidence.toFixed(3)}</span>
                          <div className="probability-bar">
                            <span
                              style={{ width: `${confidence * 100}%` }}
                            />
                          </div>
                          <small>
                            P(0): {probabilityZero.toFixed(3)} · P(1):{" "}
                            {probabilityOne.toFixed(3)}
                          </small>
                          <small>
                            Empirical dosage r²:{" "}
                            {locusMetrics.empirical_dosage_r2?.toFixed(3) ??
                              "N/A"}{" "}
                            · n={locusMetrics.n_evaluable_samples}
                          </small>
                        </div>
                      );
                    },
                  )}
                </div>
                {imputation.trace_sample_index === selectedSample && (
                  <section className="trace-panel">
                    <h3>Copying-state posterior and Viterbi path</h3>
                    <p className="info-copy">
                      Rows are reference haplotypes; columns are SNPs. Cell
                      intensity is the posterior probability of copying that
                      haplotype. The outlined cell is the Viterbi state. This
                      joint path can differ from each locus's marginal state
                      mode, and imputed alleles combine posterior support across
                      states. Missing target sites have a neutral emission and
                      do not directly favor a copying state.
                    </p>
                    <div className="trace-grid">
                      <div className="trace-row">
                        <span>Target input</span>
                        <div className="trace-cells">
                          {experiment.observed_targets[selectedSample].map(
                            (allele, site) => (
                              <span
                                key={site}
                                className={
                                  allele === null
                                    ? "trace-input trace-input-missing"
                                    : "trace-input trace-input-observed"
                                }
                                title={
                                  allele === null
                                    ? `SNP ${site}: missing observation`
                                    : `SNP ${site}: observed allele ${experiment.site_alleles[site][allele]}`
                                }
                              >
                                {allele === null
                                  ? "?"
                                  : experiment.site_alleles[site][allele]}
                              </span>
                            ),
                          )}
                        </div>
                      </div>
                      {traceStates.map((state) => (
                        <div className="trace-row" key={state}>
                          <span>
                            Ref {state + 1} · {experiment.reference_ids[state]}
                          </span>
                          <div className="trace-cells">
                            {imputation.gamma.map((probabilities, site) => (
                              <span
                                key={site}
                                className={
                                  imputation.viterbi_path[site] === state
                                    ? "trace-cell viterbi-cell"
                                    : "trace-cell"
                                }
                                style={{
                                  opacity: probabilities[state],
                                }}
                                title={`SNP ${site}, reference ${state + 1}: posterior ${probabilities[state].toFixed(4)}${imputation.viterbi_path[site] === state ? ", on Viterbi path" : ""}`}
                              />
                            ))}
                          </div>
                        </div>
                      ))}
                      <div className="trace-row">
                        <span>Marginal mode</span>
                        <div className="trace-cells">
                          {imputation.marginal_state_modes.map(
                            (state, site) => (
                              <span
                                className="state-mode-cell"
                                key={site}
                                title={`SNP ${site}: marginal posterior mode is reference haplotype ${state + 1}`}
                              >
                                {state + 1}
                              </span>
                            ),
                          )}
                        </div>
                      </div>
                    </div>
                    <p className="helper-text">
                      Showing the 20 states with greatest total posterior mass,
                      plus any additional states on the Viterbi path;
                      probabilities are not renormalized. The Viterbi path is
                      marked with an outline. Marginal state modes are returned
                      separately by the API.
                    </p>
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

function Track({
  label,
  values,
  siteAlleles,
}: {
  label: string;
  values: Array<number | null>;
  siteAlleles: [string, string][];
}) {
  return (
    <div className="track">
      <strong className="track-label">{label}</strong>
      <div className="track-content">
        <div className="snp-row">
          {values.map((allele, site) => (
            <span
              className={`snp-tile ${allele === null ? "missing" : `allele-${allele}`}`}
              key={site}
              title={`SNP ${site}: ${alleleLabel(allele)}`}
            >
              <strong>{baseLabel(allele, site, siteAlleles)}</strong>
              <small>{allele === null ? "—" : allele}</small>
            </span>
          ))}
        </div>
        <div className="position-row" aria-label={`${label} SNP positions`}>
          {values.map((_, site) => (
            <span key={site}>{site}</span>
          ))}
        </div>
      </div>
    </div>
  );
}

export default App;
