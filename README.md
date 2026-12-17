# Mr. Imputation

**Try the production application:** [mr-imputation---biostat-615-final-project.pages.dev](https://mr-imputation---biostat-615-final-project.pages.dev/)

Mr. Imputation is a **BIOSTAT 615 final project**: a free, browser-based educational tool for students and researchers interested in understanding and exploring genotype imputation. Genotype imputation uses observed genetic variants and a reference panel to estimate variants that were not measured. This project makes that process tangible with a small synthetic chromosome, an inspectable hidden Markov model (HMM), and comparisons against known simulated truth.

The application is an accessible, small-scale experimentation and learning tool—not a production imputation platform. Its fictional populations and generated data are not biologically representative. Synthetic experiments can help users develop questions and hypotheses for later literature review and real-data research, but they are not evidence for biological conclusions.

## Features

- Simulates haploid, biallelic chromosome copies with linked patterns inherited from shared synthetic founders.
- Creates three fictional populations with different, overlapping founder-selection probabilities.
- Supports one or multiple target samples, and a shared reference panel.
- Lets users adjust the region length (1–400 SNPs), panel size (1–300 haplotypes), target count (1–100), target-population representation, observation density, masking mode, random seed, and founder-block redraw probability.
- Applies reproducible shared or per-target independent observation masks. With the same seed, observation sets are nested as observation density increases.
- Imputes missing alleles with a haploid reference-copying HMM.
- Visualizes the Viterbi path and forward, backward, and posterior state probabilities; the trace is for one selected sample and the model uses the full reference panel.
- Displays posterior allele probabilities (dosage), hard allele calls, aggregate and per-target accuracy, and per-locus empirical dosage \(r^2\) and estimated quality \(r^2\).
- Includes a backend command-line runner for paired, reproducible density, marker-selection, and reference-representation experiments. This is separate from the interactive app; the app does not provide a side-by-side experiment laboratory.

## Application architecture

The React/Vite frontend collects simulation settings and displays the returned synthetic sequences and results. The Python/FastAPI backend generates the experiment, creates masks, runs inference, and evaluates predictions. In the interactive workflow:

1. `POST /experiments` generates target truth and a reference panel from a shared founder structure, then applies the requested mask.
2. The frontend displays the observed targets and submits them with the reference panel to `POST /impute`.
3. The backend runs forward-backward inference and Viterbi for the selected trace. If truth and masks are supplied for evaluation, it computes metrics using masked alleles only.
4. The frontend renders the predicted alleles, dosages, metrics, and HMM state views.

The target truth is provided to this synthetic educational client so predictions can be compared with ground truth; it is not used as an HMM observation. No real genetic data is required.

The public frontend is hosted on Cloudflare Pages and calls the FastAPI service on Render. For local development, Vite proxies `/api` requests to the local backend.

```text
backend/
  app/
    api.py                 FastAPI endpoints and request workflow
    schemas.py             Validated API request and response models
    simulation.py          Founder blocks, targets, and reference candidates
    masking.py             Reproducible shared and independent masks
    hmm.py                 Forward-backward, Viterbi, and allele predictions
    metrics.py             Masked-only prediction and quality metrics
    experiments.py         Paired, seeded CLI experiments and exports
  tests/                   Backend unit and API integration tests
frontend/
  src/
    App.tsx                Settings, workflow, result views, and HMM explorer
    main.tsx               React application entry point
    styles.css             Application styling
  package.json             Frontend scripts and direct dependencies
  package-lock.json        Locked frontend dependency tree
  vite.config.ts           Development server and local API proxy
render.yaml                Render backend service definition
README.md                  Project guide
SPEC.md                    Original project planning specification
AI_USAGE.md                AI-assisted development workflow
```

## Statistical and computational methodology

### Synthetic haplotypes and populations

The simulator creates six shared founder haplotypes. For each founder and each 20-site block, it draws a binary block allele with probability \(0.5\), then independently flips each site's allele with probability \(0.02\). These blocks create within-block correlation as a toy stand-in for linkage disequilibrium (LD), not an estimate of LD from real populations.

Each chromosome copy samples a founder at the first block. At later block boundaries it draws a new founder with the user-selected probability \(p_b\); otherwise it retains its current founder. This **founder-block redraw probability** controls the simulator's long shared patterns. It is not the HMM's copying-state reset probability and is not a measured biological recombination rate.

Founder choices use overlapping population weights:

| Synthetic population | Founder 1 | Founder 2 | Founder 3 | Founder 4 | Founder 5 | Founder 6 |
|---|---:|---:|---:|---:|---:|---:|
| A | 0.35 | 0.25 | 0.15 | 0.10 | 0.10 | 0.05 |
| B | 0.10 | 0.20 | 0.30 | 0.20 | 0.15 | 0.05 |
| C | 0.15 | 0.10 | 0.10 | 0.20 | 0.30 | 0.15 |

Targets and reference candidates are sampled independently, conditional on the same founder patterns and population-specific weights; target chromosomes are not inserted into the reference panel. The requested target-population representation sets that population's share of the panel, and the remainder is split across the other two populations. In the UI, one selected target population is used for the target batch; the backend API also accepts per-target population labels.

Allele **0** denotes the simulated reference allele and allele **1** the alternate allele. The interface assigns illustrative nucleotide pairs to SNPs, but these are focal SNP sites—not a continuous sequence of adjacent DNA bases. Physical positions and realistic genetic distances are not generated by the interactive simulator.

### Seeds and observation masks

The simulation uses separate child random-number streams for founder generation, target sampling, reference sampling, and candidate ordering. A mask seed is derived from the experiment seed unless supplied separately. Independent target masks use separate child streams. Reusing the same seed and settings reproduces the same synthetic experiment and masks with the same implementation and dependency behavior.

For each site, an automatic mask assigns a fixed random priority and reveals the requested number of highest-priority sites. Raising the observation density with the same mask seed therefore retains previously observed sites and adds more. In shared mode, every target has the same observed positions; in independent mode, each target receives its own reproducible mask.

### HMM and predictions

The HMM hidden state \(z_t\) is the index of a reference haplotype being copied at site \(t\)—**not the allele**. The initial state is uniform over \(K\) reference haplotypes. With copying-state reset probability \(q_t\), the transition is

\[
P(z_t=k\mid z_{t-1}=j)=(1-q_t)\mathbf{1}(k=j)+\frac{q_t}{K}.
\]

Thus, a reset can select the same haplotype again. The interactive simulator uses a constant HMM reset probability of \(0.03\), separate from the adjustable founder-block redraw probability. The backend also accepts per-interval reset probabilities or supplied nondecreasing genetic positions and a reset rate \(\rho\), converted as \(q_t=1-\exp(-\rho\,\Delta g_t)\). Those positions must be supplied by an API caller; the interactive simulator does not generate them.

For observed allele \(x_t\) and reference-haplotype allele \(h_{k,t}\), the emission likelihood is \(1-\epsilon\) for a match and \(\epsilon\) for a mismatch. A missing observation has likelihood 1 for every state. The default \(\epsilon\) is \(0.01\). The interactive controls do not expose \(\epsilon\) or the HMM reset probability; both can be supplied through the backend API.

Forward-backward computes scaled state probabilities and combines them into marginal posterior state probabilities \(\gamma_t(k)\). Let \(a_t\) be the target allele at site \(t\), and \(\mathbf{x}\) the observed input. The alternative-allele probability and haploid dosage are

\[
P(a_t=1\mid\mathbf{x})=\sum_{k:h_{k,t}=1}\gamma_t(k),\qquad d_t=P(a_t=1\mid\mathbf{x}),
\]

The hard call is the more probable of alleles 0 and 1 (an exact tie resolves to 0). Viterbi separately finds the most probable **joint path** of copying states. It is shown for interpretation; it does not determine the final allele probability or hard call, which use forward-backward marginal probabilities.

The optimized forward-backward recurrence uses the uniform-reset transition structure to update each site in \(O(K)\), for \(O(LK)\) time per target over \(L\) sites and \(K\) reference haplotypes, rather than a general \(O(LK^2)\) transition update. Forward-backward uses per-site scaling in probability space; Viterbi uses log probabilities. The tests include a straightforward \(O(LK^2)\) reference implementation for comparison. No runtime improvement is claimed from those complexity differences; no direct runtime comparison is documented.

### Evaluation metrics

Evaluation is restricted to **masked alleles**; observed target alleles do not count as imputation predictions. Overall metrics pool all masked target-site cells. Per-target metrics summarize the masked sites for one target; per-locus metrics summarize masked target samples at one SNP.

- **Hard-call accuracy** is the fraction of evaluated masked alleles whose predicted 0/1 call matches the known synthetic truth.
- **Posterior confidence** is \(\max(p,1-p)\) for an allele-1 probability \(p\). The app reports mean confidence and high-confidence errors. Calibration bins compare mean confidence with empirical accuracy among masked predictions in each bin; confidence is not accuracy or a guarantee of correctness.
- **Empirical dosage \(r^2\)** at a locus is the squared correlation between masked true alleles and posterior dosages across targets: \(r^2=\mathrm{cor}(y_i,d_i)^2\). It requires at least three masked samples and nonzero variation in both truth and dosage.
- **Estimated quality \(r^2\)** is the simplified haploid variance-ratio analogue \(\mathrm{Var}(d_i)/[\bar d(1-\bar d)]\). It requires at least two predictions and a non-monomorphic mean dosage. It is **not equivalent** to production metrics such as Minimac Rsq or IMPUTE INFO.

Undefined statistics are returned as `null` with a status/reason, not treated as zero. Per-locus values are available in addition to aggregate and per-target accuracy. The CLI experiment runner summarizes replicate means and standard deviations and paired differences; replicates, not individual correlated predictions, are the independent simulation units.

## How to use the application

1. Open the [production application](https://mr-imputation---biostat-615-final-project.pages.dev/).
2. Configure the target population, number of sites and samples, reference-panel size and representation, observation density and mask mode, seed, and founder-block redraw probability.
3. Select **Generate Experiment**. The settings apply to a new experiment only; changing them requires regenerating.
4. Inspect the simulated target sequence and its 0/1 haploid alleles. `?` marks an unobserved SNP.
5. Select **Run imputation** to calculate posterior predictions and evaluation metrics.
6. Explore the imputed calls, \(P(1)\) dosage, confidence, aggregate/per-target accuracy, and per-locus quality statistics.
7. In the HMM path explorer, switch among Viterbi, forward, backward, and posterior views; use the SNP selector to inspect state support at a locus. The displayed rows are a posterior-ranked subset plus Viterbi-path states; inference uses the full panel.
8. For a controlled comparison, keep the seed and other settings fixed and change one parameter at a time. Generate the new experiment and rerun imputation. The frontend does not retain runs for side-by-side comparison; use the backend CLI experiment runner for paired sweeps.

**Reproducible starting example:** use the defaults (seed `615`, 40 SNPs, 40 reference haplotypes, one population-A target, 50% target-population representation in the reference panel, 40% observation density, shared mask, and 100% founder-block redraw). Generate the experiment and run imputation. This yields 16 observed sites out of 40. Keeping the same settings and seed reproduces the synthetic data and mask; the resulting predictions and metrics are calculated from that generated experiment.

For paired density experiments outside the UI, run this from the repository root after installing backend dependencies:

```bash
PYTHONPATH=. python -m backend.app.experiments \
  --experiment density --seed 615 --replicates 2 --targets 12 \
  --sites 80 --panel-size 40 --output-prefix results/density-pilot
```

The runner writes a JSON experiment record and replicate- and prediction-level CSV exports. It pairs conditions on the same replicate data and reports summary means, standard deviations, and paired differences; these pilot summaries are not inferential confidence intervals.

## Local installation and execution

### Requirements

- Python 3.9 or newer; the repository does not pin a Python runtime version. The pinned NumPy 2.0.2 dependency requires Python 3.9 or newer.
- Node.js 18, 20, or 22 or newer, as allowed by the pinned Vite 6.3.3 package. The repository does not pin a Node.js runtime version.
- Git and npm.

The backend dependencies are pinned in `backend/requirements.txt`: FastAPI 0.115.12, NumPy 2.0.2, Pydantic 2.11.5, and Uvicorn 0.34.3. The frontend dependencies and lockfile are in `frontend/package.json` and `frontend/package-lock.json`.

### Clone and start the backend

```bash
git clone https://github.com/carinker03/Mr-Imputation---BIOSTAT-615-Final-Project.git
cd Mr-Imputation---BIOSTAT-615-Final-Project

python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r backend/requirements.txt

PYTHONPATH=. python -m uvicorn backend.app.api:app --reload
```

On Windows PowerShell, activate the environment with `.venv\Scripts\Activate.ps1`. The API is available at `http://127.0.0.1:8000`; its health endpoint is `http://127.0.0.1:8000/health`.

### Start the frontend

In a second terminal, from the repository root:

```bash
cd frontend
npm ci
npm run dev
```

Open `http://localhost:5173`. No local environment variable is required: when `VITE_API_BASE_URL` is unset, the frontend uses `/api` and Vite proxies those requests to `http://127.0.0.1:8000`.

### Environment variables and deployment

- `VITE_API_BASE_URL` sets the API base URL embedded in the frontend build. For a deployed frontend, set it to the public FastAPI service URL. It is not a secret. The example is in `frontend/.env.example`.
- `FRONTEND_ORIGIN` sets the one browser origin allowed by the backend CORS configuration. It defaults to `http://localhost:5173` for local development; set it to the deployed Pages origin on Render.

The production frontend is deployed to Cloudflare Pages and the backend to Render. The root `render.yaml` defines the backend build command, start command, and health check configuration. In Cloudflare Pages, use `frontend` as the root directory, `npm run build` as the build command, and `dist` as the output directory. Set the two environment variables on their respective services as described above. Do not place credentials in frontend variables.

### Tests and build

Run the backend unit and API integration suite from the repository root, with the Python environment activated:

```bash
python -m unittest discover -s backend/tests
```

The frontend has no automated test script. Its available `npm run build` command runs the TypeScript project build and Vite production build:

```bash
cd frontend
npm ci
npm run build
```

## Correctness and verification

The backend tests use multiple independent checks rather than relying only on end-to-end accuracy:

- Compare optimized and straightforward forward-backward calculations and check numerical agreement within test tolerances.
- Enumerate small HMM state paths and compare their probabilities with forward-backward and Viterbi results.
- Cover all-observed and all-missing targets, transition edge cases, and posterior probability normalization.
- Check deterministic simulations and masks for identical seeds, and verify that increasing observation density with the same seed preserves previously observed sites.
- Exercise shared and independent masks and multisample API requests.
- Test masked-only metric calculations, known synthetic truth, and undefined dosage-\(r^2\) cases from insufficient samples or zero variation.

The project includes backend API integration tests, but no automated browser test or automated local-versus-production equivalence test. A manual deployment smoke check confirmed the deployed page and API were reachable, the production CORS preflight succeeded, and a two-target generate/impute API workflow returned results. These smoke checks do not establish biological plausibility or replace real-data validation.

## Limitations and future directions

- All chromosomes and observations are synthetic; populations A, B, and C are fictional and must not be interpreted as real ancestry groups.
- The representation is haploid and biallelic, not diploid genotype data.
- Founder blocks are a toy source of linkage, mutation, and population structure. The block redraw parameter is not a biological recombination map.
- The interactive simulator does not generate physical/genetic positions. Although the API supports caller-supplied distance-dependent resets, the UI's default per-site transition does not reflect varying genetic distances.
- The data are small and the HMM uses a simplified reference-copying model. The public `/impute` endpoint is intended for educational inputs and does not impose an explicit application-level size cap on arbitrary array payloads.
- Accuracy is measured only at masked sites. Empirical dosage \(r^2\) depends on having enough masked targets and variation at a locus; estimated quality \(r^2\) is a simplified analogue. Neither replaces validation with real genotypes or established production pipelines.
- The UI does not support manual masking, SNP-specific informativeness, realistic genetic maps, or side-by-side experiments. Further directions could include these features and more sophisticated population and imputation models.

Use the simulator to explore model behavior and formulate questions—not to make clinical, ancestry, or population-genetic claims. Real-data validation and appropriate scientific review are required before drawing biological conclusions.

## License

The project's original code and documentation are licensed under the [MIT License](./LICENSE). Third-party dependencies and their data remain under their respective licenses; retain their copyright and license notices when redistributing them. The project license does not relicense those components.

## References and acknowledgments

- Carlson, J. C., Krishnan, M., Liu, S., et al. (2026). “The Soifua Manuia reference panel with 2,570 Samoan haplotypes improves genotype imputation quality among Samoans.” *Communications Biology*, 9, 1191. [https://doi.org/10.1038/s42003-026-10788-7](https://doi.org/10.1038/s42003-026-10788-7). This reference is already listed in the project specification as background on reference-panel representation; it is not the source of the simulator's fictional data or model assumptions.
- BIOSTAT 615 course materials on HMMs and dynamic programming informed the educational context. **Course citation to supply:** add the instructor/author, exact material or lecture title, institution, year, and URL (if applicable) before final submission.
- The application uses React, React DOM, Vite, TypeScript, FastAPI, NumPy, Pydantic, and Uvicorn; versions are listed in the dependency manifests. No separate third-party image or asset source is identified in the tracked project files.
- Development was AI-assisted. See [AI_USAGE.md](./AI_USAGE.md) for the tools, workflow, human review responsibilities, and examples.
