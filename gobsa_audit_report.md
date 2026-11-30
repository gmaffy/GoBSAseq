# GoBSAseq Technical Audit Report (v2.1.0)

**Date:** 2026-11-30  
**Scope:** Independent ground-truth code, mathematical, biological, and runtime audit of `GoBSAseq` (`commit 1d50ca1`, `v2.1.0`), including its coupled `github.com/gmaffy/genome-whisperer` dependency for variant annotation and gene-space analysis.

---

## 1. Executive Scorecard

Ratings are on a **0–10** scale based on direct source inspection, mathematical verification of estimators/variance formulas, static analysis (`go vet ./...`), unit test execution (`go test ./...`), and live plant-level Monte Carlo calibration (`GOBSASEQ_CALIBRATION=1 go test -v ./stats -run TestHMMLODCalibration`).

| Pipeline Module | Biological Correctness | Code Cleanliness | Accurateness | Speed | Module Average | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **1. VCF Filtering** (`filter/`) | **8.5** | **9.5** | **9.0** | **9.8** | **9.2 / 10** | Best-in-class streaming BSA filter; minor parent-purity & cohort-INFO caveats |
| **2. Raw Statistics & Pool-HMM** (`stats.go`, `hmm.go`, `population.go`) | **9.0** | **9.2** | **9.2** | **9.3** | **9.2 / 10** | Rigorous polarity, mapping-bias `p₀`, and distortion-proof 2-bulk HMM; `BCnF2`/`BCn` map expansion & HMM `ρ` nuances |
| **3. Smoothing** (`smoothing.go`) | **9.0** | **9.3** | **9.5** | **9.8** | **9.4 / 10** | Statistic-matched kernels, local-linear edge de-biasing, exact read-variance propagation, $O(L/\text{step})$ speed |
| **4. Normalising & Consensus** (`dsigconsensus.go`, `hmmnull.go`, `nullcache.go`) | **9.0** | **9.5** | **9.4** | **9.2** | **9.3 / 10** | Null-standardized `DsiGconsensusZ` fixes legacy `CompositeZ`; core-count-invariant RNG + GEV thresholds |
| **5. QTL Detection** (`brm.go`, `detect.go`, `scan.go`, `qtlmerge.go`, `consensus.go`) | **9.2** | **9.6** | **9.4** | **9.9** | **9.5 / 10** | Genome-wide FWER control, direction-preserving merges, 1.5-LOD support intervals; strict 3-way consensus can drop `HMM+BRM` hits |
| **6. Gene Space Analysis** (`genespace.go`, `run.go`, `genome-whisperer`) | **3.5** | **4.5** | **3.8** | **5.5** | **4.3 / 10** | **Critical bugs**: diploid homozygote check on pools, `hphb` 0-SNP bug, `"superfamily"`/`"organelle"` keyword collisions, GFF truncation, blocking `stdin` prompt |

> [!IMPORTANT]
> **Two-Tier Codebase Split:** Stages 1–5 (`filter/` and core `stats/`) represent **publication-grade statistical genomics engineering (~9.3/10)**—outperforming standard BSA tools (`QTLseqr`, `MMAPPR`, `MULTIPOOL`, original `BRM`) in family-wise error control, finite-pool + beta-binomial overdispersion calibration, boundary-bias removal, and raw throughput. By contrast, **Stage 6 (`gene_space`) and parts of the CLI/orchestration wrapper (`run/run.go`, `cmd/root.go`) are research-prototype code (~4.3/10)** with severe biological and software bugs that require remediation before production use.

---

## 2. Pipeline Architecture & Live Empirical Verification

```mermaid
flowchart LR
    VCF["Input VCF / VCF.GZ"] --> F["1. Streaming Hard + BSA Filter<br/>(BGZF + Tabix, ~1.28M rec/s)"]
    F --> R["2. Raw Stats + Pool-HMM LOD<br/>(SI, ΔSI, G, ED⁴, bias-corrected p₀)"]
    R --> N["3. Linked Beta-Binomial Null<br/>(ρ estimator, GEV quantiles, gob cache)"]
    R --> S["4. Multi-Kernel Smoother<br/>(Gauss+EdgeLin, Tricube G′, LOESS ED⁴)"]
    N --> S
    S --> D["4b. Null Standardisation<br/>(NZ_* + Stouffer DsiGconsensusZ)"]
    D --> Q["5. QTL Calling<br/>(BRM + Individual + Final Consensus)"]
    Q --> P["Plots (RDP-simplified ECharts)"]
    Q --> G["6. Gene Space Analysis<br/>(SnpEff + GATK + GFF/PRG Excel)"]
```

### Live Test & Plant-Level Monte Carlo Calibration Results
Executed directly in the workspace (`go vet ./...` → 0 warnings; `go test ./...` → all unit tests pass; `GOBSASEQ_CALIBRATION=1 go test -v ./stats -run TestHMMLODCalibration` → **PASS in 21.40s** across >1,200 simulated 3-chromosome, 30,000-marker plant-level F2 genomes):

| Scenario (`n=20` plants/bulk, 100 fresh null test genomes) | True $\rho$ | Estimated $\hat{\rho}$ | HMM LOD Null FPR (p95 / p99) | `DsiGconsensusZ` Null FPR (p95 / p99) | BRM ($\alpha=0.05$) Null FPR | Final Consensus Null FPR | True QTL Detected? | Null Sim Throughput |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`2p2b` (`--ref-parent high`)** | `0.000` | `0.0000` | `1%` / `0%` | `2%` / `0%` | `2%` (`|z|≥2.93`) | `0%` | **Yes** (`LOD=24.1`, `Z=13.6`) | **178** genomes/s |
| **`2p2b` (`--ref-parent high`, overdispersed)** | `0.010` | `0.0095` | `4%` / `1%` | `4%` / `2%` | `4%` (`|z|≥2.95`) | `1%` | **Yes** (`LOD=24.1`, `Z=11.4`) | **171** genomes/s |
| **`2b` (`--ref-parent none`, random phase)** | `0.000` | `0.0000` | N/A (skipped) | `4%` / `2%` | `2%` (`|z|≥3.01`) | `2%`* | **Yes** (`Z=9.8`) | **377** genomes/s |

*\*In `TestHMMLODCalibration`, `--brm-alpha` is set to `0.05` rather than the CLI default `0.01`.*

---

## 3. Stage-by-Stage Audit

### 3.1 VCF Filtering
**Ratings:** Biological Correctness **8.5** | Code Cleanliness **9.5** | Accurateness **9.0** | Speed **9.8**

#### What Is Strong
* **Pool-safe quality gating ([filter/fastfilter.go](filter/fastfilter.go#L270-L310)):** `MinGQ` is applied strictly to *parents* and omitted on *bulks*. In pooled sequencing, diploid `GQ` reflects distance from `0/0`, `0/1`, or `1/1` expectations and varies systematically with allele frequency; filtering bulks on `GQ` biases the SNP-index.
* **Informative depth vs repeat-collapse depth ([filter/fastfilter.go](filter/fastfilter.go#L273-L285)):** Minimum bulk depth checks `Ref + Alt` (the exact denominator of `SI`), whereas `--bulks-max-depth` checks `max(Ref+Alt+Other, DP)` to catch paralogous pileups with uncounted reads.
* **Multi-allelic decomposition without silent read loss ([filter/record.go](filter/record.go#L241-L267), [filter/fastfilter.go](filter/fastfilter.go#L281)):** Splitting (`bcftools norm -m-` style) retains `Other` ALT reads on `SampleAD`, rejecting views where `Other > 5%` of allele depth and preventing a `2/2` parent from masquerading as `0/0` after `GT` remapping.
* **Mode-aware segregation floor ([filter/fastfilter.go](filter/fastfilter.go#L396-L401)):** Automatically enforces pooled bulk `MAF >= 0.4 * min(p0, 1-p0)` when two informative parents are unavailable (`2b`, `hp2b`, `lp2b`), removing fixed differences from the reference and cohort-only variants.
* **Streaming & parallel I/O ([filter/fastfilter.go](filter/fastfilter.go#L839-L956), [filter/bgzfwriter.go](filter/bgzfwriter.go#L57-L191), [filter/tabix.go](filter/tabix.go#L54-L163)):** Multi-threaded BGZF decompression, 8 MiB arena line batching, early column termination past `maxCol`, parallel BGZF block compression with exact virtual offsets (`vpos`), and single-pass `.tbi` generation achieved **1.28M records/s** (`80,000` records filtered, double-BGZF compressed, indexed, and queried in **0.15s**).

#### Findings & Limitations
1. **Permissive parent homozygosity rule ([filter/fastfilter.go](filter/fastfilter.go#L23), [filter/fastfilter.go](filter/fastfilter.go#L317-L330)):** `parentAllelePurity = 0.85` (plus the low-depth rescue `s.Alt+s.Other <= 1 && s.Ref > s.Alt+s.Other`) accepts a parent with 15% alternate reads (e.g., `85:15` at 100×, or `2:1` at `--parents-depth 3`) as homozygous. Residual parental heterozygosity or sample contamination can pass and invert allele polarity at those sites.
2. **Inconsistent `Other`-ALT check on two parents ([filter/fastfilter.go](filter/fastfilter.go#L303)):** `secondAltMaxFraction` (`5%`) is checked on `lone` parents, but skipped when `twoParents == true` (allowing up to 15% third-allele reads in both parents).
3. **Cohort-wide GATK `INFO` annotations ([filter/fastfilter.go](filter/fastfilter.go#L205-L230)):** `QD`, `FS`, `SOR`, and `MQ` reflect all samples in a multi-sample VCF rather than just the kept BSA samples, and same-length MNPs (`len(alt) == len(ref)`) use SNP thresholds.
4. **Escaped quotes in VCF header `Description` ([filter/vcfheader.go](filter/vcfheader.go#L90-L98)):** `parseFieldDef` toggles `inQuote` on every `"` without checking `\"`, so an escaped quote inside `Description="..."` can misparse `Number`/`Type` on that header line.
5. **Repo hygiene:** Unused `github.com/brentp/vcfgo` remains in [go.mod](go.mod#L7), and legacy backup files ([filter/filter.go.og](filter/filter.go.og), `oldcode/`) remain in the tree.

---

### 3.2 Raw Statistics & Pool-HMM LOD
**Ratings:** Biological Correctness **9.0** | Code Cleanliness **9.2** | Accurateness **9.2** | Speed **9.3**

#### What Is Strong
* **Exact single-site formulations ([stats/stats.go](stats/stats.go#L528-L603)):** `SI`, `ΔSI` (or `|ΔSI|` in `2b` without `--ref-parent`), Magwene's 2×2 likelihood-ratio `G` (no pseudo-counts, `0 ln 0 = 0`), `ED⁴ = 4·ΔSI⁴`, and harmonic effective depth `2·dH·dL/(dH+dL)` are mathematically exact and kept at full `float64` precision in memory.
* **Reference mapping bias cancels QTLs in one-bulk modes ([stats/stats.go](stats/stats.go#L364-L398)):** `oneBulkP0ByPolarity` estimates mapping bias $b$ as half the difference between interquartile means of `HighIsAlt == false` vs `HighIsAlt == true` segregating sites ($\ge 2$ reads per allele, $\ge 200$ sites per class), setting $p_0 = \text{theory} \pm b$. Genuine QTLs shift both polarity classes in the same direction and cancel out of $b$.
* **Segregation-distortion-proof two-bulk Pool-HMM ([stats/hmm.go](stats/hmm.go#L430-L454)):** Models finite pool sampling ($U = \text{round}(c \cdot n)$) and Haldane linkage along each chromosome, while testing whether the two bulks differ against a **free shared allele frequency $f$** maximized over a 41-point grid with parabolic refinement. Viability selection or lethal alleles distorting both bulks to $0.75$ yield the same null baseline as $0.50$ (`TestHMMTwoBulkDifferential`: `1.31` vs `1.32`, QTL `4.11`).

#### Findings & Limitations
1. **Genetic map expansion overestimated in `BCn` ($n \ge 2$) and `BCnF2` ([utils/population.go](utils/population.go#L62-L66)):**
   - `ParsePopulation` sets `MapExpansion = n` for `BCn` and `n + 1` for `BCnF2`.
   - In `BCn`, recurrent backcrossing halves heterozygosity each generation; two linked loci at recombination fraction $r$ are both heterozygous in $BC_n$ with probability $2^{-n}(1-r)^n$. For `BC2`, effective map expansion is $4/3 \approx 1.333$ (not $2.0$), and as $n \to \infty$ it approaches $n/2$ (not $n$). Similarly, in `BC1F2`, selfing only recombines the $50\%$ heterozygous `BC1` segments, giving effective expansion $< 2.0$ (`~1.67`, not `2.0`). Overstating `MapExpansion` makes the HMM assume looser linkage than exists in `BC2+`/`BCnF2`.
2. **Default recombination rate `--cm-per-mb 0` assumes 1 Morgan per contig ([stats/hmmnull.go](stats/hmmnull.go#L666-L680)):** Every chromosome/scaffold with $\ge 2$ markers is assigned `1 / span` Morgans/bp regardless of physical size, inflating recombination rates on short contigs/scaffolds by orders of magnitude unless `--cm-per-mb` is passed.
3. **HMM read emission ignores estimated overdispersion $\rho$ ([stats/hmm.go](stats/hmm.go#L254-L295)):** Although genome-wide HMM thresholds are calibrated on $\rho$-overdispersed simulated reads (preserving null FWER), `binEmission` uses unweighted binomial log-likelihoods (`fh*logP + fl*log1mP`). When $\rho > 0$ and read depth varies widely, ultra-deep sites (`d = 400`) exert excessive pull on the hidden pool state relative to their true beta-binomial effective depth $d / [1 + (d-1)\rho]$.
4. **Broken `BenchmarkRawStats` ([stats/rawbench_test.go](stats/rawbench_test.go#L26-L47)):** Fails immediately under `go test ./stats -bench .` with `high bulk size must be > 0 for 2p2b` because `HighBulkSize` and `LowBulkSize` were omitted from its `AnalysisConfig`.
5. **Minor loop redundancy ([stats/hmm.go](stats/hmm.go#L119-L124)) and large-pool scaling ([stats/hmm.go](stats/hmm.go#L194-L238)):** `binomPMF` recomputes `math.Lgamma(float64(n+1))` on every `k` iteration; `forwardStep`/`backwardStep` scale super-linearly in pool units $U$ (fast for plant bulks $n \le 200$, slower for microbial/yeast pools $n \ge 1000$).

---

### 3.3 Smoothing
**Ratings:** Biological Correctness **9.0** | Code Cleanliness **9.3** | Accurateness **9.5** | Speed **9.8**

#### What Is Strong
* **Statistic-appropriate kernels ([stats/smoothing.go](stats/smoothing.go#L315-L404)):**
  - `SI`, `ΔSI`, `AFDev`, `ΔSI²c`: Precision-weighted Gaussian ($\sigma = W/2$, $\pm 3\sigma$ support) smoothly blended over $2\sigma\text{–}3\sigma$ into **local linear regression** near chromosome ends (on chromosomes $\ge 6\sigma$) to eliminate boundary attenuation bias.
  - `G`, `G1` (`G′`): **Unweighted** tricube kernel over $\pm W$ (Magwene et al. 2011; `QTLseqr`), avoiding double-weighting by depth since raw `G` already scales linearly with depth.
  - `ED⁴`: Tricube **local quadratic LOESS** clamped at $\ge 0$ (Hill et al. 2013; `MMAPPR`).
  - `HMMLOD`: Carried unsmoothed.
* **Exact smoothed read-variance propagation ([stats/smoothing.go](stats/smoothing.go#L693-L702), [stats/smoothing.go](stats/smoothing.go#L744-L760)):** Propagates per-marker beta-binomial variance $r_0 + \rho r_1$ through *both* interior kernel weights and local-linear boundary weights $l_m = w_m(a + b d_m)$, matching empirical Monte Carlo variance to within `0.3%` in the interior and `3.2%` at chromosome ends (`TestReadVarMatchesSmoothedVariance`).
* **$O(L/\text{step})$ grid + $\sigma/100$ centroid binning ([stats/smoothing.go](stats/smoothing.go#L951-L1069)):** Evaluates dense chromosomes on a $\le \sigma/20$ grid over $\sigma/100$ weighted-centroid bins (cancelling first-order spatial error) while evaluating sparse intervals ($\le 4$ markers) *exactly*. Reduces 2M-variant smoothing from `~114s` to `~1s` with $<1\%$ worst-case deviation on pure white noise.

#### Findings & Limitations
1. **`markerWeight` ignores overdispersion $\rho$ ([stats/smoothing.go](stats/smoothing.go#L245-L267)):** Even though `CalculateThresholds` estimates `th.Rho` *before* `SmoothAndNormalise` runs, `markerWeight` uses binomial read variance $1/d$ rather than $(1 + (d-1)\rho)/d$, slightly overweighting coverage spikes when both bulk size $n$ and $\rho$ are large.
2. **Polarity-free `deltaSI2c` bias subtraction assumes $\rho = 0$ ([stats/smoothing.go](stats/smoothing.go#L411-L421)):** Subtracts $\hat{p}(1-\hat{p})/(d-1)$ instead of $\frac{\hat{p}(1-\hat{p})}{d-1}\frac{1+(d-1)\rho}{1-\rho}$. Under beta-binomial overdispersion $\rho > 0$, $E[\text{deltaSI2c}] = (f_H - f_L)^2 + \rho[E[f_H(1-f_H)] + E[f_L(1-f_L)]]$, leaving an unsubtracted positive baseline in `2b --ref-parent none` mode when $\rho > 0$.

---

### 3.4 Normalising and Consensus (`DsiGconsensusZ` & Null Engine)
**Ratings:** Biological Correctness **9.0** | Code Cleanliness **9.5** | Accurateness **9.4** | Speed **9.2**

#### What Is Strong
* **Replaces flawed genome-MAD `CompositeZ` with null-simulated standardisation ([stats/dsigconsensus.go](stats/dsigconsensus.go#L13-L45)):** Standardises the $\Delta\text{SI}$ family via BRM's $z/\text{RMS}_0(z)$ and $G'$ via per-position null mean/SD (`GMoments`), maps both to $N(0,1)$ via empirical 990-knot CDFs + exponential upper tails (`NullCDF`) using Wichura's AS 241 `normalQuantile` + Mills-ratio `normalUpperLog`, and combines them via correlation-corrected Stouffer $(s_1 + s_2)/\sqrt{2 + 2r}$ using **disjoint** moment-fitting (`nullSeed+1`) and threshold-calibration (`nullSeed`) null replicates!
* **QTL-immune overdispersion $\rho$ estimator ([stats/hmmnull.go](stats/hmmnull.go#L431-L541)):** Estimates $\rho$ from differences of tightly linked neighbours ($\le 0.1\text{ cM}$) via `median(D²/V(ρ)) = median(χ²₁)`, cancelling both QTL shifts and pool variance (`true 0.010` $\to$ `estimated 0.0095`).
* **Core-count-invariant parallel null + SHA-256 cache ([stats/hmmnull.go](stats/hmmnull.go#L258-L351), [stats/nullcache.go](stats/nullcache.go#L32-L114)):** Per-`(replicate, chromosome)` `SplitMix64` streams guarantee bit-identical thresholds regardless of thread count (`TestNullThresholdsIndependentOfWorkers`), and atomic `null_cache.gob` skips simulation on downstream re-runs.

#### Findings & Limitations
1. **Unclamped Hosking GEV shape $k$ in `extremeQuantile` ([stats/hmmnull.go](stats/hmmnull.go#L394-L405)):** If an extreme outlier replicate produces $3 b_2 - b_0 \le 0$ or $k \le -1$, `math.Gamma(1 + k)` evaluates at a pole/negative argument and returns `NaN` or negative quantiles. Clamping $k \in [-0.45, 0.5]$ (or falling back to empirical quantile when $|k| \ge 0.45$) prevents numerical failure on pathological inputs.
2. **Gaussian clamping approximation for beta-binomial reads ([stats/hmmnull.go](stats/hmmnull.go#L754-L768)):** `p + sqrt(ρ p(1-p)) * N(0,1)` clamped to `[1e-6, 1-1e-6]` is fast and accurate near $p_0 = 0.5$ with small $\rho$, but truncates skewness and variance when $p_0$ is near 0 or 1 (e.g., `BC2H` $p_0 = 0.875$, `BC3H` $p_0 = 0.9375$) and $\rho \gtrsim 0.10$.
3. **Intrinsic redundancy of $\Delta\text{SI}^2$ and $G'$ ($r \approx 0.90$):** Because $G'$ is unweighted while `NZDeltaSI` is precision-weighted, equal `1:1` Stouffer weighting adds little power over `NZDeltaSI` alone and can slightly increase variance under heterogeneous coverage (the code rightly logs a warning whenever $r > 0.9$).

---

### 3.5 QTL Detection
**Ratings:** Biological Correctness **9.2** | Code Cleanliness **9.6** | Accurateness **9.4** | Speed **9.9**

#### What Is Strong
* **True genome-wide FWER across all tracks ([stats/hmmnull.go](stats/hmmnull.go#L114-L121), [stats/detect.go](stats/detect.go#L108-L125), [stats/brm.go](stats/brm.go#L139-L185)):** Two-tailed statistics split $\alpha$ across upper/lower extremes (`0.995`/`0.975`), suggestive `p95` fallback only triggers when a statistic has *zero* `p99` regions across the entire genome, and BRM calibrates $|z| \ge u$ genome-wide rather than relying on Huang et al. (2020)'s uniform-coverage OU approximation.
* **Direction-preserving consolidation & 1.5-LOD support lead ([stats/qtlmerge.go](stats/qtlmerge.go#L115-L151), [stats/consensus.go](stats/consensus.go#L203-L264)):** Opposite-direction (`+` vs `−`) QTLs on the same chromosome are never merged into a single interval; `FinalQTL` reports core intersection, union span, independent `Evidence` (`HMM` vs `ΔSI-family`), and uses the 1.5-LOD support interval midpoint as `Lead_Pos`.
* **Clean, unified primitives ([stats/scan.go](stats/scan.go#L21-L63), [stats/qtlmerge.go](stats/qtlmerge.go#L18-L40), [stats/chroms.go](stats/chroms.go#L20-L60)):** Generic `mergeRuns[T]`, sub-marker linear crossing interpolation `scanCrossings`, and zero-copy `byChromosome` execute in milliseconds.

#### Findings & Limitations
1. **Strict 3-method `Consensus` gate can veto `HMM + BRM` loci ([stats/consensus.go](stats/consensus.go#L185-L192), [stats/genespace.go](stats/genespace.go#L168)):** A locus supported by *both* independent lines of evidence (`HMMLOD` above p99 + `BRM` at $\alpha = 0.01$, `Evidence = "HMM+ΔSI-family"`) is marked `Consensus = false` if `DsiGconsensusZ` falls just below p99 (e.g., due to noisy unweighted $G'$ under uneven depth), which also excludes it from `GeneSpaceFromFinal`.
2. **Closely linked same-direction peaks above threshold are not split ([stats/scan.go](stats/scan.go#L21-L63), [stats/consensus.go](stats/consensus.go#L250-L264)):** Two linked QTLs whose valley remains above threshold (or within `--merge-distance`, default $\sigma = 1\text{ Mb}$) coalesce into one locus without saddle/2-LOD-drop peak splitting.

---

### 3.6 Gene Space Analysis & Orchestration
**Ratings:** Biological Correctness **3.5** | Code Cleanliness **4.5** | Accurateness **3.8** | Speed **5.5**

Audited across [stats/genespace.go](stats/genespace.go), [run/run.go](run/run.go), [cmd/root.go](cmd/root.go), and `github.com/gmaffy/genome-whisperer` (`genespace/genespace.go`, `annotation/annotation.go`).

> [!CAUTION]
> **Critical Biological & Software Bugs in Gene Space Analysis:**
> 1. **Diploid homozygote `resNotSus` check applied to pooled bulks ([stats/genespace.go](stats/genespace.go#L43-L73) + `genome-whisperer/genespace/genespace.go:206-238`):** `geneSpaceGTLines` places bulk `.GT` columns (`HighBulk.GT`, `LowBulk.GT`) into `resLines`/`susLines`. `resNotSus` requires all `susLines` to carry the **exact same homozygous diploid genotype** (`a == b`, e.g., `A/A`) and all `resLines` to differ. Because pooled bulks contain segregating/recombinant individuals, variant callers routinely call bulks `0/1` (`A/T`) even at strong QTLs—causing `LowBulk.GT` to fail `a == b` (or disagree with `LowParent.GT`), zeroing `# ResNotSus SNPs` and preventing **Priority 4 ("STRONG candidate")** from firing!
> 2. **All SNP counts forced to `0` in `hphb` mode ([stats/genespace.go](stats/genespace.go#L62-L63) + `genome-whisperer/genespace/genespace.go:544`):** `geneSpaceGTLines` returns `susLines = nil` for `hphb`. Inside `genome-whisperer`, `numOfSnps++` and `sigSnps++` sit inside `if len(resLines) > 0 && len(susLines) > 0`, so **every gene in `hphb` mode outputs `# SNPs = 0` and `# Sig SNPs = 0`**.
> 3. **Inverted sample roles in `lplb` & ignored QTL `Direction` ([stats/genespace.go](stats/genespace.go#L68-L69)):** `lplb` assigns `LowParent` to `res` and `LowBulk` to `sus` (comparing low against low!), and `geneSpaceGTLines` ignores `FinalQTL.Direction` (`−` QTLs have inverted parental enrichment).
> 4. **Naive substring keyword matching promotes housekeeping genes & 0-SNP TFs to top priority (`genome-whisperer/genespace/genespace.go:265-416`):**
>    - `ClassifyPriority` ranks *any* Transcription Factor (`Priority 5`) **above** `"STRONG candidate"` (`Priority 4`), **even when `# SNPs == 0`**.
>    - Case-insensitive `strings.Contains` matches `"ERF"` inside **`"superfamily"`** (`sup-erf-amily`), `"interface"`, and `"perforin"`; matches `"RGA"` inside **`"organelle"`** (`o-rga-nelle`), `"organic"`, and `"organization"`; and matches `"RPS"` inside **`"ribosomal protein S..."` (`RPS`)**!
> 5. **GFF interval boundary truncation (`genome-whisperer/genespace/genespace.go:41`):** `genePosFromGffMap` checks `fields[2] == "mRNA" && pos >= start && pos < stop` using *only* `fields[3]` (`geneStart`), **dropping any gene that starts left of `start` and extends into or completely across a narrow QTL core** (proper overlap is `geneStart <= stop && geneStop >= start`). It also panics (`index out of range`) if the first GFF9 attribute lacks `=`.
> 6. **SnpEff row double-counting & `INTERGENIC`/UTR misclassification (`genome-whisperer/genespace/genespace.go:485,537-549`):** `_SUPER_VCF.tsv` has one row per SnpEff transcript/flanking effect, and `GeneSpace` counts rows by `POS` overlap without filtering `SNPEFF_GENE_NAME == gene`—counting one SNP multiple times per gene and counting `INTERGENIC`, `UTR_5_PRIME`, `UTR_3_PRIME` (and all SnpEff 5.x `ANN` terms) as `# Sig SNPs`.

#### Additional CLI, Orchestration, and Speed Issues in Stage 6 & `run/`
* **Headless pipeline blocker ([run/run.go](run/run.go#L451-L465)):** Even though Gene Space is documented as optional, omitting `--snpEffDB`/`--gff`/`--gene-descriptions`/`--prg` triggers an interactive `fmt.Scan(&answer)` prompt (`Continue without gene space analysis? [y/N]:`), which **aborts with `EOF` in non-interactive Slurm/Docker/CI jobs**.
* **Unquoted shell execution & SnpEff layout assumptions (`genome-whisperer/annotation/annotation.go:20,73-75,127,135`):** Passes unquoted paths into `bash -c` (`snpEff`, `gatk VariantsToTable`), breaks on spaces/metacharacters, hardcodes `../../snpEff.config` relative to `snpEff` on `PATH` (fails on Bioconda/apt symlinks), and silently skips gene space if input VCF already contains `INFO/EFF` ([stats/genespace.go](stats/genespace.go#L94-L100)).
* **$O(K \times \text{filesize})$ redundant re-parsing ([stats/genespace.go](stats/genespace.go#L128-L148)):** Re-reads the entire genome GFF3, gene descriptions, PRG BLAST table, and genome-wide `_SUPER_VCF.tsv` from disk on *every* QTL interval, and swallows interval errors while returning `nil`.
* **Ancillary CLI/Run bugs ([run/run.go](run/run.go#L399-L420), [run/run.go](run/run.go#L484-L487), [cmd/root.go](cmd/root.go#L81-L130)):**
  - `runType == "reads"` (`--hp-reads`, etc.) prints `"Running BSAseq with read-based analysis"` and **returns `nil` as a no-op**.
  - `GetBamName` returns `@RG ID` (`rg.Name()`) for `.bam` files instead of `@RG SM` (used by `.cram` and VCF headers).
  - `--config` parser ignores `OutputDir`, `cds`, `proteins`, `snpEffDB`, `parents`, and `bulks` keys generated by `CreateTemplate`, and invalid depth/size flags in `cmd/root.go` return with exit code `0` instead of `os.Exit(1)`.

---

## 4. Prioritized Remediation Roadmap

1. **P0 — Fix `gene_space` correctness & decouple optional annotation (`stats/genespace.go`, `run/run.go`):**
   - Remove the blocking `fmt.Scan` prompt in [run/run.go](run/run.go#L451-L465); skip gene space cleanly when `--gff` is unset, and allow pure-Go GFF3 + variant-table gene overlap when `--gff` is provided without requiring `--prg`/`--snpEffDB`/`gatk`.
   - Replace diploid bulk `.GT` `resNotSus` logic with **allele-frequency / ΔSI-aware** and **`q.Direction`-aware** variant prioritization (comparing parents on homozygosity and bulks on `HighSI`/`LowSI` shift), fix `hphb` SNP counting when `susLines` is empty, fix `lplb` polarity, fix GFF interval overlap to `geneStart <= stop && geneStop >= start`, match variants by gene/transcript ID rather than raw coordinate row count, and use word-boundary regexes (`\bERF\b`, `\bRGA\b`, `\bRPS\d*\b` excluded or R-gene specific) while requiring $\ge 1$ variant before ranking TFs above strong causal candidates.
2. **P1 — Clamp GEV shape & fix broken benchmark (`stats/hmmnull.go`, `stats/rawbench_test.go`):**
   - Clamp Hosking shape $k \in [-0.45, 0.5]$ (or fall back to empirical quantile) in [extremeQuantile](stats/hmmnull.go#L394-L405) so `math.Gamma(1 + k)` can never hit `NaN`.
   - Add `HighBulkSize: 20, LowBulkSize: 20` to [BenchmarkRawStats](stats/rawbench_test.go#L37).
3. **P2 — Refine statistical & genetic edge cases (`utils/population.go`, `stats/smoothing.go`, `stats/hmm.go`, `stats/consensus.go`):**
   - Correct `MapExpansion` for `BCn` ($n \ge 2$) and `BCnF2` in [utils/population.go](utils/population.go#L62-L66), and scale default `--cm-per-mb 0` by physical length (e.g., median chromosome rate or ~1–2 cM/Mb fallback on short contigs).
   - Pass `th.Rho` into `markerWeight` and `deltaSI2c` in [stats/smoothing.go](stats/smoothing.go#L245-L267), and scale HMM log-emissions by $1 / [1 + (d-1)\rho]$ in [stats/hmm.go](stats/hmm.go#L271-L295).
   - Consider promoting loci with `Evidence == "HMM+ΔSI-family"` (`HMMLOD + BRM`) to `Consensus = true` even when unweighted $G'$ pulls `DsiGconsensusZ` slightly below `p99`.
4. **P3 — CLI & repository polish (`cmd/root.go`, `run/run.go`, `filter/`, `go.mod`):**
   - Fix `GetBamName` to read `@RG SM`, fail explicitly (or implement alignment) for `runType == "reads"`, complete `--config` key parsing, use `os.Exit(1)` on all CLI validation errors, tighten parent homozygosity purity at high depth, and prune unused `vcfgo` / `oldcode/` / `filter.go.og`.
