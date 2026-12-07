# GoBSAseq Stage-by-Stage Technical Audit

**Audit Date:** 2026-12-07 (revised twice the same day: after the P0 remediation, then after the "reach ≥ 9" pass)  
**Workspace State:** `36cf438` + local unstaged changes; `go.mod` pins `github.com/gmaffy/genome-whisperer v0.0.0-20261207110947-038181921b65` (`0381819`)

> [!IMPORTANT]
> **The build needs one more `genome-whisperer` release.** Stage 10 now uses `genespace.LoadReference` / `Options.Reference`, added in the local `../genome-whisperer` checkout and not yet committed. Until it is pushed and `go.mod` is bumped, GoBSAseq builds only with the local (git-ignored) `go.work`; `GOWORK=off go build ./...` fails in `genespace/`. With `go.work`, `go build`, `go vet`, `go test` and `go test -race` pass for every package. See [§3 Remediation Log](#3-remediation-log-2026-12-07) and [§4 Open Issues](#4-open-issues).

---

## 1. Executive Scorecard (0–10 Scale)

Each stage in [run/run.go](run/run.go#L331-L503) (plus Stage 0 CLI/pre-VCF orchestration) is rated across **Biological Correctness**, **Code Cleanliness & Correctness**, and **Speed**. Scores changed by the remediation show the previous value in parentheses.

| Stage | Module / Files | Biological Correctness | Code Cleanliness & Correctness | Speed | Stage Mean | Summary Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **0. CLI, Config & Pre-VCF** | [cmd/root.go](cmd/root.go), [run/run.go](run/run.go), [utils/population.go](utils/population.go) | **9.2** (7.6) | **9.2** (5.5) | **9.0** | **9.1** (7.4) | Errors exit 1 (`RunE`), working `--config` (any flag name + per-sample keys), `@RG SM` sample names, derived `BCn`/`BCnF2` map expansion, mode-aware polarity warning; end-to-end `run.Run` tests on simulated F2s |
| **1. VCF Hard & BSA Filtering** | [filter/fastfilter.go](filter/fastfilter.go), [filter/record.go](filter/record.go), [filter/bgzfwriter.go](filter/bgzfwriter.go), [filter/tabix.go](filter/tabix.go) | **9.4** | **9.4** | **9.8** | **9.5** | Production-grade streaming parser, `PL`/`GQ`-aware `./.` bulk rescue, parent IBS/Mendelian QC, parallel BGZF + single-pass `.tbi`/`.csi` |
| **2. Raw Stats & Pool-HMM LOD** | [stats/stats.go](stats/stats.go), [stats/hmm.go](stats/hmm.go) | **9.2** | **9.5** (9.3) | **9.3** | **9.3** | Exact single-site stats, QTL-immune 1-bulk mapping-bias correction, distortion-proof & underflow-safe MULTIPOOL HMM; benchmark fixed |
| **3. Null Simulation & Thresholds** | [stats/thresholds.go](stats/thresholds.go), [stats/hmmnull.go](stats/hmmnull.go), [stats/nullcache.go](stats/nullcache.go) | **9.3** | **9.5** | **9.3** | **9.4** | Linked 2-stage depth-matched genome-wide FWER null, neighbour-diff $\hat{\rho}$ estimator, core-invariant `SplitMix64`, `gob` cache; unclamped GEV $k$ |
| **4. Smoothing & Normalisation** | [stats/smoothing.go](stats/smoothing.go), [stats/dsigconsensus.go](stats/dsigconsensus.go) | **9.2** | **9.4** | **9.8** | **9.5** | Statistic-matched kernels, local-linear edge de-biasing, smooth half-normal `DsiGconsensusZ`, $O(L/\text{step})$ centroid-binned grid (~1 s / 2M SNPs) |
| **5. BRM Block Detection** | [stats/brm.go](stats/brm.go), [stats/scan.go](stats/scan.go) | **9.3** | **9.6** | **9.9** | **9.6** | Exact kernel read-variance + pool-variance $\sigma^2$, genome-wide null $|z| \ge u$, polarity-free $\sqrt{\Delta\text{SI}^2_c}$ for `2b` |
| **6. Individual-Stat QTLs** | [stats/detect.go](stats/detect.go), [stats/qtlmerge.go](stats/qtlmerge.go), [stats/qtlwrite.go](stats/qtlwrite.go) | **9.3** | **9.6** | **9.9** | **9.6** | Genome-wide-only `p95` fallback, direction-preserving consolidation (`+` never merges with `−`), 1.5-LOD midpoint lead positions |
| **7. `DsiGconsensusZ` QTLs** | [stats/detect.go](stats/detect.go#L281-L285) | **9.2** | **9.6** | **9.9** | **9.6** | Clean genome-wide FWER interval scan; unsigned merge can join adjacent opposite-phase peaks within `mergeGap` |
| **8. Final Consensus QTLs** | [stats/consensus.go](stats/consensus.go) | **9.1** | **9.6** | **9.9** | **9.5** | Reports Core + Span + 1.5-LOD interval + independent evidence lines (`HMM` vs `ΔSI-family`); strict 3-way gate can veto `HMM+BRM` QTLs |
| **9. Interactive HTML Plots** | [plots/plots.go](plots/plots.go) | **9.3** | **9.3** | **9.4** | **9.3** | True physical-bp axis, piecewise-linear tracks, `yMin=0` clamps, 0.1% RDP track simplification (~25× smaller HTML); lexicographic chrom order |
| **10. Candidate VCF & Gene Space** | [genespace/](genespace/genespace.go), [filter/fastfilter.go](filter/fastfilter.go#L1193-L1426), [filter/regions.go](filter/regions.go) | **9.1** (8.0) | **9.2** (8.0) | **9.3** (6.8) | **9.2** (7.6) | Own package; whole (unsplit) candidate records without stale `ANN`/`EFF`; read-count scoring with per-polarity one-bulk $p_0$; `--trait`/`--min-concordance`; tabix region reads, counts from the same pass, GFF loaded once. Needs the `genome-whisperer` release (P0) |

```mermaid
flowchart LR
    CLI["0. CLI & Orchestration<br/>(9.1/10)"] --> S1["1. VCF Hard + BSA Filter<br/>(9.5/10)"]
    S1 --> S2["2. Raw Stats + Pool-HMM<br/>(9.3/10)"]
    S2 --> S3["3. Linked Beta-Binom Null<br/>(9.4/10)"]
    S2 --> S4["4. Multi-Kernel Smoother + DsiG<br/>(9.5/10)"]
    S3 --> S4
    S4 --> S5["5. BRM Blocks<br/>(9.6/10)"]
    S4 --> S6["6. Individual QTLs<br/>(9.6/10)"]
    S4 --> S7["7. DsiGconsensusZ QTLs<br/>(9.6/10)"]
    S5 --> S8["8. Final Consensus QTLs<br/>(9.5/10)"]
    S6 --> S8
    S7 --> S8
    S8 --> S9["9. ECharts HTML Plots<br/>(9.3/10)"]
    S8 --> S10["10. Candidate VCF + GeneSpace<br/>(9.2/10)"]
```

---

## 2. Detailed Stage-by-Stage Audit

Items marked ✅ were fixed in the 2026-12-07 remediation passes; items marked 🆕 were found during them.

### Stage 0: CLI, Config, Population Genetics & Pre-VCF Orchestration
* **Files:** [main.go](main.go), [cmd/root.go](cmd/root.go), [cmd/CreateTemplate.go](cmd/CreateTemplate.go), [run/run.go](run/run.go), [utils/config.go](utils/config.go), [utils/population.go](utils/population.go), [utils/utils.go](utils/utils.go)
* **Ratings:** Biological Correctness **9.2** | Code Cleanliness & Correctness **9.2** | Speed **9.0**

#### Biological Correctness
* **Strengths:**
  * Exact expected allele frequency $p_0$ and finite-pool genotype-dosage variance scaling `VarScale` ($c$ in $\text{Var}(f_{\text{pool}}) = p_0(1-p_0)/(c \cdot n)$) in [utils/population.go](utils/population.go#L38-L73) across `F2` ($2$), `F3` ($4/3$), `F4` ($8/7$), `RIL` ($1$), `BCnH`/`BCnL` ($2(1 - q/2)/(1 - q)$ with $q = 0.5^n$), and `BCnF2H`/`BCnF2L` ($(4 - q')/(3 - q')$ with $q' = 0.5^{n-1}$).
  * Deliberately applies `--min-GQ` to **parents only**, avoiding allele-frequency-correlated filtering bias in pooled bulks.
* **Fixed:**
  * ✅ **`MapExpansion` for `BCn` and `BCnF2`** ([utils/population.go](utils/population.go#L75-L80)): now $n/(2(1 - 0.5^n))$ for `BCn` (`BC1` 1, `BC2` 4/3, `BC3` 12/7, `BC4` 2.13) and, since selfing a `BCn` plant makes each chromosome a `BC(n+1)` gamete, $(n+1)/(2(1 - 0.5^{n+1}))$ for `BCnF2` (`BC1F2` 4/3). This is the breakpoint density per chromosome relative to one F1 meiosis, the convention the existing `F3` 1.5 / `F4` 1.75 / `RIL` 2 values follow. The HMM ([stats/hmm.go](stats/hmm.go)) and the null simulator read it from `Population`, so advanced backcrosses no longer assume looser linkage than exists. `TestParsePopulation` checks `BC2`, `BC3`, `BC1F2`, `BC2F2`.
  * ✅ **Polarity warning is mode-aware** ([run/run.go](run/run.go#L493-L531)): in low-bulk-only modes (`2plb`/`hplb`/`lplb`) an ordinary QTL is `−` (`AFDev` of the low bulk), so the warning fires only when every consensus QTL is `+`, with one-bulk wording. The simulated `2plb` run no longer warns.
* **Open:** the default `-b 40,40` bulk depth floor drops most sites at ~40× coverage (P3).

#### Code Cleanliness & Correctness
* **Fixed:**
  * ✅ **BAM workflow** uses `variants.RunPipeline(variantOptions(...))`; FASTQ input returns an error; headless sample selection (`resolveAllSamples`).
  * ✅ **Errors exit 1** ([cmd/root.go](cmd/root.go#L20-L44), [cmd/root.go](cmd/root.go#L328-L333)): the command is `RunE`; flag parsing (`configFromFlags`, [cmd/root.go](cmd/root.go#L151-L311)) returns errors instead of 13 bare `return`s and four `os.Exit`s, and `Execute` prints them to stderr and exits 1. `SilenceUsage` keeps runtime errors from printing the usage text.
  * ✅ **`--config` works** ([cmd/root.go](cmd/root.go#L72-L149)): every line is `flag-name: value` (any long flag), plus the template's per-sample keys (`HighParentBam`, `LowBulkReads fwd rev name`, …) and old aliases (`Reference`, `VCF`, `OutputDir`, `proteins`). Command-line flags override the file; unknown keys, malformed lines and a pair flag given both ways are errors; unfilled `<placeholders>` are ignored, so the untouched template leaves the defaults. `CreateTemplate` ([cmd/CreateTemplate.go](cmd/CreateTemplate.go)) writes a documented template (`-f`, never overwrites).
  * ✅ **`GetBamName`** ([run/run.go](run/run.go#L538-L611)) reads `@RG SM` for `.bam` (via the header text) and `.cram`, requires one sample per file, and returns `""` with every error.
  * ✅ Removed `--no-merging` (and `NoMerging`), the dead `openVCF` and the unused `VCFInfoIDs`. `--min-SOR-SNP`/`--min-FS-SNP` became `--max-SOR-SNP`/`--max-FS-SNP` (old names kept as deprecated aliases). The filter log prints the kept range (`SOR ≤ 3`, not `SOR > 3`). README: no timestamped results folder, step-size, BAM/config usage, `--max-*` names.
  * ✅ **Tests:** `cmd` coverage 20.7% → 92.4% (`TestApplyConfigFile`, `TestConfigTemplate`, `TestConfigFromFlags`, `TestCreateTemplate`); `run` 22.8% → 55.1% with `TestRunEndToEnd` (simulated F2, one QTL, `2p2b` and `2plb`: one consensus QTL spanning the true position with the expected direction, no polarity warning) and `TestRunEndToEndNull` (no QTL), 0.9 s together; `TestHeaderSampleName`.
* **Open:** the BAM path (`variants.RunPipeline`) has no test without GATK/DeepVariant; `--cds`/`--protein` are accepted but unused; `<out>/goBSAseqResults` is overwritten by a re-run (now documented).

#### Speed
* Header-only streaming check (`filter.ReadVCFHeader`) resolves samples in <1 ms without scanning VCF records.

---

### Stage 1 (`STEP 1/10`): VCF Parsing, Hard Filtering & Indexing
* **Files:** [filter/fastfilter.go](filter/fastfilter.go), [filter/record.go](filter/record.go), [filter/vcfheader.go](filter/vcfheader.go), [filter/bgzfwriter.go](filter/bgzfwriter.go), [filter/tabix.go](filter/tabix.go)
* **Ratings:** Biological Correctness **9.4** | Code Cleanliness & Correctness **9.4** | Speed **9.8**

#### Biological Correctness
* **Strengths:**
  * GATK `VariantFiltration` semantics (absent annotations pass; `--light-filtering` drops `MQRankSum`/`ReadPosRankSum` near pool fixation while retaining strand bias `FS`/`SOR`).
  * Multi-allelic decomposition (`SplitMultiallelic`) preserves off-target ALT read counts in `SampleAD.Other` and enforces a 5% cap (`secondAltMaxFraction = 0.05`) so split views never mask tri-allelic noise.
  * `PL`/`GQ`-aware missing-bulk-`GT` (`./.`) rescue ([filter/fastfilter.go](filter/fastfilter.go#L273-L315)): rejects GATK uncalled/spanning-deletion `PL=0,0,0` blocks while rescuing pooled bulks whose diploid `GT` was masked to `./.` despite informative `PL` or `GQ > 0`; `--allow-missing-bulk-gt` covers VCFs with neither.
  * Strict parent homozygosity (`GT` must be homozygous and match `AD`) plus zero-extra-pass **Parent QC** reporting two-parent IBS at segregating bulk sites and parent-vs-pure-bulk Mendelian incompatibility rates.
  * Automatic pooled-MAF segregation floor (`0.4 * min(p0, 1-p0)`) in `2b`/`hp2b`/`lp2b`.
* **Issues:**
  * `parentCheck` skips the 5% `Other`-ALT read check in two-parent modes (`lone == false` at [filter/fastfilter.go](filter/fastfilter.go#L337)), allowing up to 15% third-allele reads in a parent.
  * Low-depth parent rule `s.Alt+s.Other <= 1 && s.Ref > s.Alt+s.Other` accepts `2:1` reads (33% contaminant allele) if `-p <= 3`.
  * `remapGTString` ([filter/record.go](filter/record.go#L318-L343)) maps non-target ALTs (`2`) to `0` (`REF`) in written split VCFs (`bcftools norm -m-` convention); a `2/2` sample at `A -> C,G` is written as `0/0` on the `A -> C` row of the hard-filtered marker VCF, misleading `.GT`-only downstream tools. ✅ `qtl_candidates.vcf.gz` (Stage 10) now writes whole records, so gene space no longer sees it.

#### Code Cleanliness & Correctness
* **Strengths:** Allocation-free byte-slice record scanner, per-worker scratch buffers + bounded string interning (`1<<16`), deterministic batch resequencing, custom spec-compliant `.tbi` writer ([filter/tabix.go](filter/tabix.go)), and $O(1)$-RAM fallback to `.csi` (`tabix -C`) past $2^{29}$ bp (~536.8 Mb).
* **Minor Nits:** `parseFieldDef` ([filter/vcfheader.go](filter/vcfheader.go#L89-L99)) does not unescape `\"` inside `Description`; `defer hfFile.Close()` ignores final close errors (though `bgzfWriter` and `bufio` flushes are checked); the `.csi` fallback shells out to `tabix` and only warns if it is missing; legacy [filter/filter.go.og](filter/filter.go.og) remains in the package directory.

#### Speed
* **Strengths:** Streams >1M records/s via 8-goroutine BGZF input decompression, 8 MiB `ReadSlice` arenas, early sample-column stopping past `maxCol`, parallel `flate` BGZF block compression with deferred virtual-offset resolution (`vpos`), and single-pass in-memory `.tbi` generation.

---

### Stage 2 (`STEP 2/10`): Raw Per-Site Statistics & Pool-HMM LOD
* **Files:** [stats/stats.go](stats/stats.go), [stats/hmm.go](stats/hmm.go)
* **Ratings:** Biological Correctness **9.2** | Code Cleanliness & Correctness **9.5** | Speed **9.3**

#### Biological Correctness
* **Strengths:**
  * Full-precision `SI`, `ΔSI` (or `|ΔSI|` in unpolarized `2b`), 2×2 Magwene `G`-statistic without pseudo-counts, `ED⁴ = 4·ΔSI⁴`, and harmonic effective depth $2 d_H d_L / (d_H + d_L)$.
  * QTL-immune one-bulk empirical mapping-bias estimator `oneBulkP0ByPolarity` ([stats/stats.go](stats/stats.go#L364-L398)): uses half the interquartile-mean gap between `HighIsAlt=false` and `HighIsAlt=true` polymorphic sites so true QTL shifts cancel out.
  * MULTIPOOL-style **Pool-HMM LOD** ([stats/hmm.go](stats/hmm.go)): models finite pool size $U = \text{round}(c \cdot n)$ and Haldane crossover transitions; maximizes the two-bulk null denominator over a free shared frequency $f$ (41-point grid + parabolic refinement) so segregation distortion affecting both bulks is not miscalled as a QTL; deduplicates split multi-allelic views (`order.rep`); hardened against float underflow via `hmmEmisFloor = 1e-30` and stationary prior jump `hmmJumpProb = 1e-35`.
* **Issues:**
  * Default `--cm-per-mb 0` assigns **1 Morgan across every contig's marker span** ([stats/hmmnull.go](stats/hmmnull.go#L665-L680)), severely overestimating recombination rates on short scaffolds/unplaced contigs.
  * `binEmission` ([stats/hmm.go](stats/hmm.go#L295-L319)) uses pure binomial read log-likelihoods without beta-binomial overdispersion $\rho$, slightly overweighting high-depth outliers when $\rho > 0$.

#### Code Cleanliness & Correctness
* **Strengths:** Clean parallel chunking, allocation-free `appendRawRow` TSV formatter with `2*workers` token backpressure, full write/flush/close error propagation.
* ✅ [stats/rawbench_test.go](stats/rawbench_test.go#L37) (`BenchmarkRawStats`) now sets `HighBulkSize`/`LowBulkSize` and runs (2p2b ≈ 0.63 s, hphb ≈ 0.36 s per 2M sites).

#### Speed
* **Strengths:** 8192-site atomic chunk parallelism; 0.05 cM HMM binning (~3× speedup), `logCache` per-shift lookup, `float32` forward/emission storage with 2 GiB `hmmMemBudget` worker throttling, and `1e-15` binomial transition tail truncation.
* **Minor Nits:** `binomPMF` ([stats/hmm.go](stats/hmm.go#L131)) recomputes `math.Lgamma(float64(n+1))` inside its `k` loop; $O(U^2)$ transition step becomes heavy only for microbial pools ($U \ge 10{,}000$).

---

### Stage 3 (`STEP 3/10`): Genome-Wide Null Simulation & Thresholds
* **Files:** [stats/thresholds.go](stats/thresholds.go), [stats/hmmnull.go](stats/hmmnull.go), [stats/nullcache.go](stats/nullcache.go)
* **Ratings:** Biological Correctness **9.3** | Code Cleanliness & Correctness **9.5** | Speed **9.3**

#### Biological Correctness
* **Strengths:**
  * Simulates full linked no-QTL chromosomes at exact marker coordinates and per-bulk read depths, passing replicates through the identical HMM and kernel smoother to control genome-wide FWER (properly splitting $\alpha/2$ at 99.5%/97.5% on two-tailed tracks).
  * **Neighbour-difference read overdispersion estimator `estimateRho` ([stats/hmmnull.go](stats/hmmnull.go#L431-L541)):** Uses tightly linked marker pairs ($\le 0.1\text{ cM}$) where both pool and QTL variance cancel, solving $\text{median}(D^2 / V(\rho)) = \text{median}(\chi^2_1)$.
  * Uses dedicated out-of-sample replicates (`max(50, reps/2)`) to fit `DsiGconsensusZ` moments/CDFs before running `--null-reps` threshold replicates.
* **Issues:**
  * **Unclamped GEV shape $k$ in `extremeQuantile` ([stats/hmmnull.go](stats/hmmnull.go#L394-L404)):** Hosking's PWM approximation $k = 7.8590 c + 2.9554 c^2$ is passed directly to `math.Gamma(1 + k)` without clamping $k$. An extreme outlier replicate pushing $k \le -1$ (or heavy-tailed $k < -0.5$) risks `NaN` or unstable extrapolated thresholds.
  * `simReads` ([stats/hmmnull.go](stats/hmmnull.go#L754-L768)) approximates beta-binomial dispersion via clamped normal perturbation of $p$, truncating variance/skewness when $p_0$ is near 0 or 1 (e.g. `BC2`/`BC3`) and $\rho$ is large.

#### Code Cleanliness & Correctness
* **Strengths:** Core-count-invariant deterministic `SplitMix64` RNG seeded per `(replicate, chromosome)`; atomic temp-file-and-rename SHA-256 `gob` cache (`nullCacheVersion = 2`) hashing every parameter and per-site input.

#### Speed
* **Strengths:** Two-tier `outer × inner` worker pool bounded to 2 GiB (`nullMemBudget`), $\sigma/10$ marker subsampling (`nullEvery`), `lodUpper` 8× coarse-grid bound skipping ~95% of two-bulk HMM bin maximizations, and allocation-free chunked inversion binomial draws (~190–405 30k-SNP genomes/s).

---

### Stage 4 (`STEP 4/10`): Multi-Kernel Smoothing & `DsiGconsensusZ` Normalisation
* **Files:** [stats/smoothing.go](stats/smoothing.go), [stats/dsigconsensus.go](stats/dsigconsensus.go)
* **Ratings:** Biological Correctness **9.2** | Code Cleanliness & Correctness **9.4** | Speed **9.8**

#### Biological Correctness
* **Strengths:**
  * **Statistic-matched kernels ([stats/smoothing.go](stats/smoothing.go#L314-L404)):** Total-precision-weighted ($1/\sum[1/(cn) + 1/d]$) Gaussian smoothing with $2\sigma\text{–}3\sigma$ **local-linear boundary de-biasing** for `SI`/`ΔSI`/`AFDev`/`ΔSI²c`; unweighted tricube kernel ($G'$) for `G`/`G1` (avoiding double depth weighting); unweighted tricube local-quadratic LOESS for `ED⁴`; unsmoothed `HMMLOD`.
  * Drops sparse/isolated markers with $N_{\text{eff}} = (\sum w)^2/\sum w^2 < 5$ and propagates exact beta-binomial kernel read variance (`ReadVar0 + ρ·ReadVar1`) through interior and local-linear weights.
  * **Null-standardized `DsiGconsensusZ` ([stats/dsigconsensus.go](stats/dsigconsensus.go)):** Gaussian-smooths per-knot null $G'$ moments (`smoothMomentsByChrom`), transforms both components to smooth non-negative half-normal scores $\Phi^{-1}((1 + F_0(v))/2) \ge 0$ (eliminating $\Delta\text{SI}=0$ V-cusps), combines via correlation-corrected Stouffer $(s_1^+ + s_2^+)/\sqrt{2+2r}$, and logs $r$.
* **Issues:**
  * `markerWeight` ([stats/smoothing.go](stats/smoothing.go#L245-L267)) uses binomial read variance $1/d$ instead of $(1 + (d-1)\hat{\rho})/d$ despite `th.Rho` already being computed in Stage 3.
  * `deltaSI2c` ([stats/smoothing.go](stats/smoothing.go#L411-L421)) subtracts binomial sampling variance $\text{SI}(1-\text{SI})/(d-1)$ without the $(1 + (d-1)\hat{\rho})$ beta-binomial factor.

#### Code Cleanliness & Correctness
* **Strengths:** Unified single-pass moment evaluator (`kernelSpec.eval`), Cramer's-rule quadratic LOESS with singular fallbacks, Wichura AS 241 `normalQuantile` + asymptotic Mills-ratio `normalUpperLog` for $L \ge 700$, and chromosome-at-a-time memory lifecycle.
* **Minor Nit:** `hasBothBulks`/`hasOneBulk` parameters at [stats/smoothing.go](stats/smoothing.go#L484) are unused.

#### Speed
* **Strengths:** Hybrid exact/grid evaluation ($\le \sigma/20$ grid spacing, exact evaluation in intervals with $\le 4$ markers, and $\sigma/100$ weighted-centroid neighbour aggregation canceling first-order error) reduces complexity to $O(L/\text{step})$, smoothing 2M markers in ~1 s.

---

### Stage 5 (`STEP 5/10`): Block Regression Mapping (BRM)
* **Files:** [stats/brm.go](stats/brm.go), [stats/scan.go](stats/scan.go)
* **Ratings:** Biological Correctness **9.3** | Code Cleanliness & Correctness **9.6** | Speed **9.9**

* **Biological Correctness:** Combines population-aware pool variance with exact beta-binomial smoothed read variance (`ReadVar0 + ρ·ReadVar1`), calibrated against genome-wide null maxima (`|z| >= th.BRMU`), plus a polarity-free $\sqrt{\max(\text{Sm\_DeltaSI2c}, 0)}$ test for `2b --ref-parent none`. Does not output analytical BRM peak confidence intervals (delegating localization to HMM 1.5-LOD intervals in Stage 8). One-bulk modes use the raw `SmAFDev` sign, so the reported direction of an ordinary QTL depends on which bulk is present (`+` for a high bulk, `−` for a low bulk); downstream consumers must account for this (see Stage 0 and Stage 10).
* **Code Cleanliness & Correctness:** Compact (224 lines), reuses generic `scanCrossings` (with linear crossing interpolation) and `mergeRuns` (preserving sign), and checks all I/O errors.
* **Speed:** Single $O(N)$ pass per chromosome (<1 ms).

---

### Stage 6 (`STEP 6/10`): Individual-Statistic QTL Detection
* **Files:** [stats/detect.go](stats/detect.go), [stats/qtlmerge.go](stats/qtlmerge.go), [stats/qtlwrite.go](stats/qtlwrite.go), [stats/chroms.go](stats/chroms.go)
* **Ratings:** Biological Correctness **9.3** | Code Cleanliness & Correctness **9.6** | Speed **9.9**

* **Biological Correctness:** Genome-wide `p99`-first scanning with **genome-wide-only** fallback to `p95 (suggestive)` preserves FWER; `ConsolidateQTLs` never merges opposite-direction (`+` vs `−`) QTLs even when overlapping, assigns unsigned tracks by maximum overlap, and uses the HMM 1.5-LOD support-interval midpoint as `Lead_Pos`. Closely linked same-direction peaks whose valley remains above threshold coalesce without peak splitting.
* **Code Cleanliness & Correctness:** Declarative `statTrack` tables, generic `mergeRuns[T]`, zero-copy `byChromosome` sub-slicing for already-sorted chromosomes, and clean dual `.xlsx`/`.tsv` output. *Minor nit:* string concatenation inside `WriteString` at [stats/qtlwrite.go](stats/qtlwrite.go#L152).
* **Speed:** In-memory $O(N)$ linear scans taking milliseconds.

---

### Stage 7 (`STEP 7/10`): `DsiGconsensusZ` QTL Detection
* **Files:** [stats/detect.go](stats/detect.go#L281-L285), [stats/qtlwrite.go](stats/qtlwrite.go#L40-L49)
* **Ratings:** Biological Correctness **9.2** | Code Cleanliness & Correctness **9.6** | Speed **9.9**

* **Biological Correctness:** Applies genome-wide `p99` (and genome-wide-only `p95` suggestive fallback) with `--min-qtl-markers` and `mergeGap`. Because `DsiGconsensusZ` is non-negative, `mergePeakIntersections` can merge adjacent opposite-direction QTLs separated by $\le \text{mergeGap}$ without checking `NZDeltaSI` sign, and the output table omits a `Direction` column.
* **Code Cleanliness & Correctness:** 5-line composition of `scanGenome`, `mergePeakIntersections`, and `writeTable`.
* **Speed:** Sub-millisecond $O(N)$ scan.

---

### Stage 8 (`STEP 8/10`): Final Consensus QTL Calling
* **Files:** [stats/consensus.go](stats/consensus.go)
* **Ratings:** Biological Correctness **9.1** | Code Cleanliness & Correctness **9.6** | Speed **9.9**

* **Biological Correctness:**
  * Properly separates supporting **methods** (`HMMLOD`, `BRM`, `DsiGconsensusZ`) from independent **lines of evidence** (`HMM` vs `ΔSI-family`), reports both intersection **Core** (`Start`–`Stop`) and union **Span** (`Span_Start`–`Span_Stop`), and anchors `Lead_Pos` on the 1.5-LOD support-interval midpoint.
  * **Two nuances:**
    1. **Strict 3-method `Consensus` gate ([stats/consensus.go](stats/consensus.go#L183-L190)):** Requires *all three* methods simultaneously. Because `BRM` and `DsiGconsensusZ` test the same `ΔSI-family` contrast ($r \approx 0.90$), a genuine QTL backed by **both independent lines of evidence** (`HMMLOD` > p99 and `BRM` at $\alpha = 0.01$) is demoted to `Consensus = false` if `DsiGconsensusZ` peaks just shy of `p99`, excluding it from Stage 10 gene-space annotation.
    2. Locus clustering ([stats/consensus.go](stats/consensus.go#L152)) merges regions within `mergeGap` without checking `BRM` sign (`Direction = "mixed"` if opposite-sign blocks sit within `mergeGap`).
* **Code Cleanliness & Correctness:** Clear, well-tested interval intersection (`locusCore`) and locus builder (`buildLocus`). ✅ The unused `FinalQTL.geneSpaceRegion` method was removed.
* **Speed:** Sub-millisecond.

---

### Stage 9 (`STEP 9/10`): Interactive HTML Visualization
* **Files:** [plots/plots.go](plots/plots.go)
* **Ratings:** Biological Correctness **9.3** | Code Cleanliness & Correctness **9.3** | Speed **9.4**

* **Biological Correctness:** Linear physical-bp X-axis (`Type: "value"`), straight-segment rendering without spline artifacts, `yMin = 0` lower bound on non-negative tracks, both upper and lower ("valley") thresholds, BRM block shading, and explicit removal of QTL thresholds from unpolarized `2b` REF-fraction charts. *Minor gaps:* Lexicographic chromosome ordering (`chr1, chr10, chr2`, [plots/plots.go](plots/plots.go#L102)), no whole-genome Manhattan summary chart, and final consensus QTL cores/1.5-LOD intervals are not shaded alongside BRM blocks.
* **Code Cleanliness & Correctness:** Iterative stack-based Ramer–Douglas–Peucker vertical simplifier (`simplify`, 0.1% range tolerance preserving exact min/max extremes) and `MarkLine` thresholds cut HTML size ~25×. Relies on external CDN for `echarts.min.js` when viewed offline.
* **Speed:** Fast simplification and compact HTML serialization across dense whole-genome datasets.

---

### Stage 10 (`STEP 10/10`): QTL Candidate VCF Extraction & Gene Space Analysis
* **Files:** [genespace/genespace.go](genespace/genespace.go), [genespace/tester.go](genespace/tester.go), [run/run.go](run/run.go#L460-L490), [filter/fastfilter.go](filter/fastfilter.go#L1155-L1426), [filter/regions.go](filter/regions.go), `github.com/gmaffy/genome-whisperer/genespace` & `annotation`
* **Ratings:** Biological Correctness **9.1** | Code Cleanliness & Correctness **9.2** | Speed **9.3**

#### Biological Correctness
* **Strengths:**
  * `ExtractCandidateVCF` rescues site-quality-passing causal indels/SNPs inside consensus QTLs that the BSA marker filter drops (missing bulk `GT`, low parent depth).
  * ✅ **Pooled bulks scored on read counts** ([genespace/tester.go](genespace/tester.go)): each variant's ΔSI (or one-bulk AFDev) is compared with the nearest smoothed marker's BRM signal; the concordance is the posterior, with equal priors, that it follows that signal rather than being an unlinked segregating variant. Scored only where BRM is significant; parents' homozygous calls fix polarity; variants both parents carry score 0.
  * ✅ **Direction-aware high/low groups** (`gtLines`, [genespace/genespace.go](genespace/genespace.go#L259-L285)), including the low-bulk-only `AFDev` convention; intervals without both groups are skipped before SnpEff.
  * ✅ **Whole candidate records** ([filter/fastfilter.go](filter/fastfilter.go#L1195-L1426)): a record is written once, unsplit, when any ALT passes, so a `2/2` parent stays `2/2` and SnpEff annotates every ALT; the tester scores each ALT. Before, split rows rewrote `2/2` to `0/0`.
  * ✅ **Stale annotations removed**: `ANN`/`EFF`/`LOF`/`NMD` INFO fields and header lines are stripped from the candidate VCF, so a pre-annotated input is re-annotated instead of skipping gene space (before: skipped on `EFF`, `ANN` unchecked).
  * ✅ 🆕 **One-bulk $p_0$ by polarity**: one-bulk deviations are centred on the bias-corrected $p_0$ RawStats used for the high allele's polarity (`stats.OneBulkP0`), not the theoretical value, so REF mapping bias is not read as a QTL signal (`TestBulkTesterOneBulkP0`).
  * ✅ 🆕 **Promoter windows complete**: candidate regions are the QTLs ± 2 kb (`Regions`), matching the window `GeneSpace` attributes to genes; before, edge-gene promoters were missing from the candidate VCF.
  * ✅ **`--trait`** (validated against genome-whisperer's profiles) **and `--min-concordance`** (0, 1] are plumbed into `genespace.Options`.
* **Open:** `mixed`-direction loci show the ordinary parent grouping in the report's genotype columns (scoring unaffected). Read counts separate linked from unlinked variants, not causal from linked ones: in a QTL every linked variant follows the signal (in the simulated run 296 of 314 genes with variants had a concordant one), so functional annotation does the within-QTL ranking. A multi-ALT record is scored on its best ALT, including an ALT that failed its own (SNP vs indel) hard filter.

#### Code Cleanliness & Correctness
* ✅ **Own package** `genespace` ([genespace/genespace.go](genespace/genespace.go)): `stats` no longer imports SnpEff/`genome-whisperer`; it exports only `BRMScorer` and `OneBulkP0`. `Run` annotates, then `score` ranks, so scoring is tested without SnpEff (`TestScore`: the variant that follows the signal ranks its gene first, the unlinked one is not concordant, genotype fallback, missing GFF), plus `TestRunSkips`, `TestIntervalsAndRegions`, `TestGTLines`, `TestBulkTester`, `TestBulkTesterOneBulkP0`, `TestTrackPosterior`. Coverage 84.4%.
* ✅ `ExtractCandidateVCF` returns the counts (`map[SiteKey]SiteCounts`, slots `SlotHP…SlotLB`), leaves no file when nothing qualifies, checks the output close error, and the "Stage 6" comment is fixed. `ReadSiteCounts` is gone.
* ✅ Tests: `TestExtractCandidateVCFRecords` (unsplit `2/2`, `ANN` stripped, counts by slot, indexed = streamed, no empty output) and `TestOpenVCFRegions` (the `.tbi` is used, reads < ¼ of the file, no record twice, header intact; streams without it).
* **Open:** depends on the unreleased `genome-whisperer` `Reference` API (P0).

#### Speed
* ✅ **Index-aware region reads** ([filter/regions.go](filter/regions.go)): a bgzipped input with a `.tbi` is read through it (header + only the BGZF chunks of the QTL regions, merged in file order) with `biogo/hts`; without an index the whole file streams as before.
* ✅ **One pass**: the bulk counts come from the candidate extraction itself, so the second VCF read is gone.
* ✅ **GFF, descriptions and PRG read once per run** (`genespace.LoadReference` + `Options.Reference` upstream) instead of once per QTL.
* Measured: the full pipeline with real SnpEff (`Moschatav1`) on the simulated 3 × 10 Mb F2 took 4.2 s end to end, reading the QTL region through the index (616 candidates, 602 genes ranked).
* **Open:** a `.csi`-only or unindexed input still streams the whole VCF.

---

## 3. Remediation Log (2026-12-07)

| # | Change | Where | Verified by |
| :--- | :--- | :--- | :--- |
| 1 | Migrated gene space to `genespace.GeneSpace(genespace.Options{...})` (`MinConcordance` 0.9, `PromoterLength` 2000) | [stats/genespace.go](stats/genespace.go#L103-L200) | `go build ./...` |
| 2 | Direction-aware high/low groups, including the low-bulk-only `AFDev` sign convention; fixes `lplb` | [stats/genespace.go](stats/genespace.go#L75-L101) | `TestGeneSpaceGTLines` (19 cases) |
| 3 | Skip intervals without both a high and a low group (`hphb`, `lplb`, …) before SnpEff | [stats/genespace.go](stats/genespace.go#L121-L140) | `TestGeneSpaceGTLines` |
| 4 | `--prg`/`--gene-descriptions` optional; given files must exist; README updated | [run/run.go](run/run.go#L70-L103), [README.md](README.md#L144-L145) | `TestValidateGeneSpaceSetup` |
| 5 | BAM path migrated to `variants.RunPipeline` via `variantOptions` | [run/run.go](run/run.go#L607-L627) | `TestVariantOptionsNaming` |
| 6 | FASTQ (`--*-reads`) input returns an error instead of exiting 0 | [run/run.go](run/run.go#L642-L644) | build |
| 7 | `BenchmarkRawStats` sets bulk sizes | [stats/rawbench_test.go](stats/rawbench_test.go#L37) | benchmark run |
| 8 | Removed dead `GeneSpaceFromBRM`, `GeneSpaceInterval` interface and `FinalQTL.geneSpaceRegion` | [stats/genespace.go](stats/genespace.go), [stats/consensus.go](stats/consensus.go) | build |
| 9 | `genome-whisperer`: optional `genespace.Options.Tester` hook (replaces genotype concordance) and `SNPTest.SusAllele` for multiallelic annotation credit | `../genome-whisperer/genespace/genespace.go` | 3 new upstream tests; full upstream suite |
| 10 | `filter.ReadSiteCounts`: allele depths and genotypes of the mode's samples for candidate sites (AD or RO/AO) | [filter/sitecounts.go](filter/sitecounts.go) | `TestReadSiteCounts` |
| 11 | Read-count gene-space scoring (`bulkTester`) wired into `RunGeneSpace`; `modeSamples` shared with `geneSpaceGTLines` | now [genespace/tester.go](genespace/tester.go) | `TestBulkTester` (13 cases), `TestTrackPosterior` |
| 12 | `BCn`/`BCnF2` `MapExpansion` = $n/(2(1-0.5^n))$ / $(n+1)/(2(1-0.5^{n+1}))$ | [utils/population.go](utils/population.go#L75-L80), [stats/hmm.go](stats/hmm.go) doc | `TestParsePopulation` |
| 13 | Polarity warning expects `−` in low-bulk-only modes | [run/run.go](run/run.go#L493-L531) | `TestInvertedPolarityWarning`, simulated `2plb` |
| 14 | `RunE`; flag parsing returns errors; errors to stderr, exit 1 | [cmd/root.go](cmd/root.go) | `TestConfigFromFlags`, CLI run (exit 1) |
| 15 | `--config` = flag names + per-sample keys, CLI wins; new `CreateTemplate` | [cmd/root.go](cmd/root.go#L72-L149), [cmd/CreateTemplate.go](cmd/CreateTemplate.go) | `TestApplyConfigFile`, `TestConfigTemplate`, `TestCreateTemplate`, CLI run |
| 16 | `GetBamName` reads `@RG SM`, one sample per file, no errors in the name | [run/run.go](run/run.go#L538-L611) | `TestHeaderSampleName` |
| 17 | Removed `--no-merging`, `openVCF`, `VCFInfoIDs`; `--max-SOR-SNP`/`--max-FS-SNP` (old names deprecated); README fixes | [cmd/root.go](cmd/root.go), [run/run.go](run/run.go), [README.md](README.md) | `TestConfigFromFlags` |
| 18 | End-to-end `run.Run` tests on a Go-simulated F2 (QTL and null) | [run/e2e_test.go](run/e2e_test.go) | 20 QTL seeds and 6 null seeds pass |
| 19 | Gene space moved to package `genespace`; `stats.BRMScorer`, `stats.OneBulkP0` exported; annotate/score split | [genespace/](genespace/genespace.go), [stats/brm.go](stats/brm.go#L95-L110), [stats/stats.go](stats/stats.go#L400-L418) | `TestScore`, `TestRunSkips`, `TestIntervalsAndRegions` |
| 20 | Candidate VCF: whole records, `ANN`/`EFF`/`LOF`/`NMD` stripped, counts returned, ± 2 kb promoter regions, no empty output | [filter/fastfilter.go](filter/fastfilter.go#L1193-L1426) | `TestExtractCandidateVCF`, `TestExtractCandidateVCFRecords` |
| 21 | Tabix (`.tbi`) region reads via `biogo/hts` | [filter/regions.go](filter/regions.go) | `TestOpenVCFRegions`, indexed = streamed |
| 22 | One-bulk tester uses the per-polarity $p_0$ | [genespace/tester.go](genespace/tester.go#L59-L101) | `TestBulkTesterOneBulkP0` |
| 23 | `--trait`, `--min-concordance` | [cmd/root.go](cmd/root.go), [genespace/genespace.go](genespace/genespace.go#L156-L200) | `TestConfigFromFlags` |
| 24 | `genome-whisperer`: `LoadReference` / `Options.Reference` (GFF, descriptions, PRG loaded once; genes keyed by chromosome + ID) | `../genome-whisperer/genespace/genespace.go` (uncommitted) | `TestGeneSpaceReference`; upstream `genespace` suite |
| 25 | `gofmt` on `filter/fastfilter.go`, `main.go`, `stats/dsigconsensus.go`; `go mod tidy` (`pflag` direct) | — | `gofmt -l` clean |

**Second pass (2026-12-07, "reach ≥ 9"):** with the local `go.work`, `go build`, `go vet`, `go test` and `go test -race` pass for every package and `gofmt -l` is clean. Coverage: `stats` 90.7%, `cmd` 92.4%, `filter` 85.9%, `genespace` 84.4%, `plots` 91.6%, `run` 55.1%, `utils` 52.8%. The CLI on the 3 × 10 Mb simulation found the chr2 QTL in `2p2b` (+), `2plb` (−, no polarity warning) and `2b`, nothing on the null genome; a bad flag and a missing VCF exit 1; a `CreateTemplate` config run reproduced the `2p2b` result. With `--snpEffDB Moschatav1 --gff …/genes.gff` (chromosomes renamed to `Cmo_Chr0*`, bgzipped and indexed) the whole run including SnpEff took 4.2 s.

**First re-audit (2026-12-07, after the `genome-whisperer` release):** `go build`, `go vet`, `go test` and `go test -race` pass for every package. Coverage: `stats` 88.5%, `filter` 85.6%, `plots` 91.6%, `utils` 51.9%, `run` 22.8%, `cmd` 20.7%; `run.bsaseq`/`run.Run`, `RunGeneSpace` and `geneSpaceTester` have no test. An end-to-end run of the binary on a simulated F2 (3 × 10 Mb chromosomes, 4,500 SNPs, 20-plant bulks at ~40×, one QTL at chr2:5 Mb) took 0.4 s and found exactly that QTL in `2p2b`, `2plb` and `2b`, each with all available methods agreeing. The HMM 1.5-LOD support intervals (2p2b 4.00–5.02 Mb, 2plb 3.99–5.74 Mb) contain the true position, and a matched no-QTL genome gave no QTL. The run also confirmed the `2plb` polarity-warning misfire (P1 item 3) and that the default 40× bulk minimum depth (`-b`) discarded 75% of sites at ~40× coverage.

Already in the working tree before this pass (reviewed, no defects found beyond those listed in §4): `parseSamplePair` and `resolveAllSamples` headless sample selection, `PL`/`GQ`-aware `./.` bulk rescue with `--allow-missing-bulk-gt`, `ExtractCandidateVCF`, and the `.csi` fallback for >2^29 bp contigs.

---

## 4. Open Issues

🆕 = found during the remediation; the rest carry over from the original audit.

**P0 — Release**

1. ✅ Released: `genome-whisperer` `0381819` (`v0.0.0-20261207110947-038181921b65`) is pinned in `go.mod`.
1a. 🆕 Commit and push the `genome-whisperer` `LoadReference`/`Options.Reference` change (`genespace/genespace.go`, `genespace/genespace_test.go`), then `GOWORK=off go get github.com/gmaffy/genome-whisperer@<commit> && go mod tidy` and delete the local `go.work`/`go.work.sum`. Until then GoBSAseq builds only with `go.work`.

**P1 — Biology / results**

2. ✅ `qtl_candidates.vcf.gz` writes whole records (no `2/2 → 0/0`). The hard-filtered marker VCF keeps the `bcftools norm -m-` convention (Stage 1 note).
3. ✅ `invertedPolarityWarning` is mode-aware. Stage 0.
4. ✅ `BCn`/`BCnF2` `MapExpansion` corrected. Stage 0.
5. `--cm-per-mb 0` assigns 1 Morgan to every contig, including tiny scaffolds ([stats/hmmnull.go](stats/hmmnull.go#L665-L680)). Stage 2.
6. Consider promoting two-evidence `HMMLOD + BRM` loci to `Consensus = true` ([stats/consensus.go](stats/consensus.go#L183-L190)). Stage 8.
7. 🆕 `mixed`-direction loci show a guessed parent grouping in the gene-space genotype columns (scoring unaffected) ([genespace/genespace.go](genespace/genespace.go#L259-L285)). Stage 10.
8. Consensus locus clustering and `DsiGconsensusZ` merging join opposite-sign peaks within `mergeGap` ([stats/consensus.go](stats/consensus.go#L152), [stats/detect.go](stats/detect.go#L281-L285)). Stages 7 & 8.

**P2 — Statistical & numerical hardening**

9. Clamp Hosking GEV shape $k \in [-0.45, 0.5]$ (with empirical-quantile fallback) in `extremeQuantile` ([stats/hmmnull.go](stats/hmmnull.go#L394-L404)). Stage 3.
10. Pass `th.Rho` into `markerWeight` and `deltaSI2c` ([stats/smoothing.go](stats/smoothing.go#L245-L267), [stats/smoothing.go](stats/smoothing.go#L411-L421)). Stage 4.
11. Beta-binomial `binEmission` ([stats/hmm.go](stats/hmm.go#L295-L319)) and `simReads` near-fixation truncation ([stats/hmmnull.go](stats/hmmnull.go#L754-L768)). Stages 2 & 3.
12. Parent third-allele check skipped in two-parent modes; `2:1` low-depth parent rule ([filter/fastfilter.go](filter/fastfilter.go#L322-L381)). Stage 1.

**P3 — CLI correctness & polish**

13. ✅ `RunE`; invalid flags exit 1. Stage 0.
14. ✅ `--config` takes any flag name plus per-sample keys; new `CreateTemplate`. Stage 0.
15. ✅ `GetBamName` reads `@RG SM`. Stage 0.
16. ✅ `--no-merging` removed. Stage 0.
17. ✅ `--trait`/`--min-concordance`. Stage 10.
18. ✅ Gene space in its own package; stale `ANN`/`EFF` stripped instead of aborting; `.tbi` region reads. Stage 10.
19. ✅ No empty candidate VCF; close error checked; comment fixed. Stage 10.
20. ✅ `--max-SOR-SNP`/`--max-FS-SNP` (old names deprecated); the filter log prints what is kept (`SOR ≤ 3`, `FS ≤ 60`, `QD ≥ 2`, …). Stage 0.
21. ✅ Dead `openVCF` removed; README now says the results folder is reused (no timestamp). Stage 0.
22. Natural-sort chromosome names in plots ([plots/plots.go](plots/plots.go#L102)); bundle `echarts.min.js` for offline viewing. Stage 9.
23. Minor: `binomPMF` `Lgamma` hoist ([stats/hmm.go](stats/hmm.go#L131)), unused `smoothing.go` parameters ([stats/smoothing.go](stats/smoothing.go#L484)), `parseFieldDef` escape handling, `qtlwrite.go` string concatenation. Stages 2, 4, 1, 6.
24. Clean up `oldcode/` and [filter/filter.go.og](filter/filter.go.og).
25. 🆕 Repository hygiene: most working-tree files have CRLF line endings while `HEAD` is LF, so `git status` lists ~80 modified files that only differ in line endings (`git diff --ignore-all-space` shows the ~20 real changes). Add a `.gitattributes` (`*.go text eol=lf`) and run `git add --renormalize .` before committing.
26. ✅ End-to-end `run.Run` tests and gene-space scoring tests added. Still open: a lower default `-b` or a warning when the depth floor drops most sites. Stage 0.
27. 🆕 `.csi`-indexed inputs (contigs > 2^29 bp) still stream the whole VCF in `ExtractCandidateVCF`; `biogo/hts/csi` could read them too. Stage 10.
28. 🆕 `--cds`/`--protein` are accepted but unused. Stage 0.
