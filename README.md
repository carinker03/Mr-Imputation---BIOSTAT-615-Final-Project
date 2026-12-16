# Mr. Imputation

Mr. Imputation is an educational synthetic genotype-imputation explorer.
The frontend is React/TypeScript/Vite, and the statistical backend is
Python/FastAPI.

## Local development

Start the backend from the project root:

```bash
PYTHONPATH=. python3 -m uvicorn backend.app.api:app --reload
```

In another terminal, start the frontend:

```bash
cd frontend
npm install
npm run dev
```

The Vite development proxy sends `/api` requests to
`http://127.0.0.1:8000`. The browser application is available at
`http://localhost:5173`.

## Free public deployment

The application uses two services:

1. A Render free web service for FastAPI.
2. A Cloudflare Pages static site for the built React frontend.

### Backend on Render

Create a web service from this repository, using:

- Build command: `pip install -r backend/requirements.txt`
- Start command: `uvicorn backend.app.api:app --host 0.0.0.0 --port $PORT`
- Health check path: `/health`

Set `FRONTEND_ORIGIN` to the final Cloudflare Pages URL, for example
`https://mr-imputation.pages.dev`.

The included `render.yaml` contains the service definition. Render free
services can sleep when idle, so the first request after inactivity may be
slower.

### Frontend on Cloudflare Pages

Create a Pages project from the same repository with:

- Root directory: `frontend`
- Build command: `npm run build`
- Output directory: `dist`
- Environment variable:
  - `VITE_API_BASE_URL=https://<your-render-service>.onrender.com`

The frontend falls back to the local `/api` Vite proxy when this variable is
unset. Do not put credentials in frontend environment variables.

After both services are deployed, open the Cloudflare Pages URL. The browser
will call the Render API rather than a `127.0.0.1` address.

## Backend tests

From the project root, run:

```bash
python3 -m unittest discover -s backend/tests
```

## Multisample model and current limitations

The simulator represents each target and reference chromosome copy as a
binary haplotype. Target arrays are oriented `N × L` (samples by SNP sites),
and the shared reference panel is `K × L` (reference haplotypes by sites).
Targets and reference candidates are generated independently from shared
founder-block structure with overlapping fictional population weights. This
creates linkage patterns without inserting target chromosomes into the
reference panel. The historical `target_haplotype` simulation field continues
to hold the first generated target for compatibility.

`POST /experiments` accepts `target_count`, optional per-target
`target_populations`, `masking_mode` (`shared` or `independent`), and a
`block_recombination_probability` between 0 and 1. This last control is the
chance of drawing a new founder at each simulated founder-block boundary:
lower settings retain founder patterns across more blocks, while higher
settings tend to break up long shared patterns. It is an educational
simulation probability, not an empirically measured crossover rate or
genetic map.
`POST /impute` accepts a batch of observed targets and one reference panel,
then returns per-sample allele probabilities and hard calls, masked-only
evaluation metrics, and detailed forward/backward/posterior arrays for one
selected sample. The HMM recurrence remains O(LK). A Viterbi path is returned
separately from marginal posterior modes and posterior allele predictions.
The frontend presents the target as simulated DNA bases, binary haploid
genotypes, observed alleles, and imputed calls/dosages. Its HMM path explorer
steps through loci and switches between the Viterbi path and forward,
backward, or smoothed posterior state views.

The HMM's existing `redraw_probability` is a copying-state reset probability:
a reset may select the same reference row, so it is not the probability of
switching to a different row or a biological recombination rate. The API can
also accept per-interval reset probabilities or supplied nondecreasing genetic
positions with a reset rate, using `q = 1 - exp(-rate × distance)`. These
coordinates and rates must be supplied by the caller; the simulator does not
yet generate genomic or genetic positions.

Evaluation excludes observed alleles. It includes hard-call and
alternative-allele metrics, posterior confidence, a major-allele baseline,
calibration bins, per-sample and per-locus results, empirical dosage r² across
masked target samples at each locus, and a documented estimated quality r²
haploid variance-ratio analogue at each locus. Empirical r² is undefined
unless at least three masked samples and nonzero truth and dosage variation
are available. Estimated quality r² requires at least two predictions and a
non-monomorphic mean dosage. Undefined statistics are returned as `null` with
a reason, not coerced to zero. The variance-ratio estimate is not asserted to
match Minimac Rsq, IMPUTE INFO, or another production metric.

## Reproducible pilot sweeps

The backend runner pairs conditions within each replicate using the same
target samples, candidate pools, and fixed held-out evaluation loci. Density
conditions use nested random observation sets; marker conditions compare
random, evenly spaced, higher-reference-MAF, and lower-reference-MAF site
selection at a fixed density; reference conditions hold panel size fixed and
cross target-population representation with observation density.

Run a small density pilot from the project root:

```bash
PYTHONPATH=. python3 -m backend.app.experiments \
  --experiment density --seed 615 --replicates 2 --targets 12 \
  --sites 80 --panel-size 40 --output-prefix results/density-pilot
```

Use `--experiment markers` or `--experiment reference` for the other
conditions. Each run writes a versioned JSON record containing seeds,
realized synthetic inputs, settings, per-run metrics, and prediction rows,
plus condition-summary, replicate-level, and prediction-level CSV files. The
condition summary reports means and standard deviations across simulation
replicates plus paired differences from the first condition. The command
reports execution time. These pilot outputs do not calculate inferential
confidence intervals; replicates, not individual correlated predictions, are
the independent simulation units.

A local backend-only benchmark of 100 targets × 400 loci × 300 reference
haplotypes, retaining a detailed trace for one target, took 19.2 seconds and
peaked at 43.2 MB process RSS. This included synthetic-data generation and
HMM calls, but not HTTP serialization or frontend rendering. A default-sized
density pilot (2 replicates, 12 targets, 80 loci, 40 references) completed 10
condition-runs and produced 9,600 prediction rows in 0.7 seconds. These are
single-machine measurements, not deployment guarantees.

Still outside this implementation slice: a frontend experiment laboratory,
manual-mask UI, generated physical/genetic positions, LD visualizations,
LD-informed marker selection, diploid inference, and automated uncertainty
summaries beyond replicate means/standard deviations. The reference-grid UI
displays at most 50 rows (posterior-ranked after tracing) while inference uses
the full panel. The simulator and HMM remain educational approximations and
are not production imputation software.
