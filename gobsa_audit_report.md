# GoBSAseq Technical Audit Report

**Date:** 2026-12-04  
**Baseline:** `v2.1.0` (`1d50ca1`) → `36cf438` (2026-12-02 bug fixes) + 2026-12-04 `filter/` & `run/` updates  
**Scope:** End-to-end biological, mathematical, code, runtime, and documentation audit of `GoBSAseq` and its coupled `github.com/gmaffy/genome-whisperer` annotation/gene-space dependency.

---

## 1. Executive Scorecard

Ratings are on a **0–10** scale backed by direct source review, `go vet ./...` (0 warnings), `go build ./...`, full unit tests (`go test -count=1 ./...`), and live plant-level Monte Carlo calibration (`GOBSASEQ_CALIBRATION=1 go test -v ./stats -run TestHMMLODCalibration`).

| Pipeline Module | Biology | Code | Accuracy | Speed | Average | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **1. VCF Filtering** (`filter/`) | **9.4** | **9.4** | **9.4** | **9.8** | **9.5 / 10** | Production-grade streaming BSA filter (`PL`/`GQ`-aware `./.` bulk rescue, parent `GT`+`AD` consistency, parental IBS/Mendelian QC, QTL candidate extraction, O(1)-RAM `>2^29` bp `.csi` fallback) |
| **2. Raw Statistics & Pool-HMM** (`stats.go`, `hmm.go`, `population.go`) | **9.2** | **9.3** | **9.5** | **9.3** | **9.3 / 10** | Exact single-site stats, bias-corrected one-bulk `p₀`, underflow-proof 2-bulk Pool-HMM; `BCn`/`BCnF2` map expansion & HMM `ρ` nuances remain |
| **3. Smoothing** (`smoothing.go`) | **9.0** | **9.3** | **9.5** | **9.8** | **9.4 / 10** | Statistic-matched kernels, local-linear edge de-biasing, exact read-variance propagation, $O(L/\text{step})$ speed |
| **4. Normalising, Consensus & Plots** (`dsigconsensus.go`, `hmmnull.go`, `nullcache.go`, `plots.go`) | **9.3** | **9.5** | **9.6** | **9.2** | **9.4 / 10** | Smooth non-negative half-normal `DsiGconsensusZ`, Gaussian-smoothed `GMoments`, `yMin=0` plots, core-invariant RNG + cache v2; GEV shape `k` guard still needed |
| **5. QTL Detection** (`brm.go`, `detect.go`, `scan.go`, `qtlmerge.go`, `consensus.go`) | **9.2** | **9.6** | **9.4** | **9.9** | **9.5 / 10** | Genome-wide FWER across all tracks, direction-preserving merges, 1.5-LOD support intervals; strict 3-way consensus can veto `HMM+BRM` hits |
| **6. Gene Space & CLI Orchestration** (`genespace.go`, `run.go`, `cmd/root.go`, `genome-whisperer`) | **3.5** | **4.5** | **3.8** | **5.5** | **4.3 / 10** | **Critical bugs still open:** diploid homozygote `resNotSus` on pooled bulks, `hphb` 0-SNP bug, keyword collisions, GFF left-truncation, blocking `stdin` prompts (`gene_space` & `-P None`) |

> [!IMPORTANT]
> **Two-Tier Codebase Split:** Stages 1–5 (`filter/`, core `stats/`, `plots/`) are **publication-grade (~9.4/10)**. All three real-world bugs from the *C. moschata* run (GATK `./.:N,0` leak, `HMMLOD = 300/600` underflow, `DsiGconsensusZ` V-cusp / `GMoments` jitter) plus the missing-bulk-`GT` edge cases and giant-genome `.csi` fallback are now resolved. **Stage 6 (`gene_space`) and CLI orchestration (`run/run.go`, `cmd/root.go`) remain prototype-grade (~4.3/10)** and are the top priority.

---

## 2. Pipeline Architecture & Live Calibration

```mermaid
flowchart LR
    VCF["Input VCF / VCF.GZ"] --> F["1. Streaming Hard + BSA Filter<br/>(BGZF + .tbi/.csi + PL-aware ./. rescue + Parent QC)"]
    F --> R["2. Raw Stats + Pool-HMM LOD<br/>(SI, ΔSI, G, ED⁴, bias-corrected p₀, underflow-safe HMM)"]
    R --> N["3. Linked Beta-Binomial Null<br/>(ρ estimator, GEV quantiles, gob cache v2)"]
    R --> S["4. Multi-Kernel Smoother<br/>(Gauss+EdgeLin, Tricube G′, LOESS ED⁴)"]
    N --> S
    S --> D["4b. Null Standardisation<br/>(Smoothed GMoments + Half-Normal DsiGconsensusZ ≥ 0)"]
    D --> Q["5. QTL Calling<br/>(BRM + Individual + Final Consensus + Polarity Check)"]
    Q --> P["Plots (RDP-simplified ECharts, yMin=0 DsiG)"]
    Q --> C["5b. QTL Candidate Extraction<br/>(ExtractCandidateVCF → qtl_candidates.vcf.gz)"]
    C --> G["6. Gene Space Analysis<br/>(SnpEff + GATK + GFF/PRG Excel)"]
```

### Live Plant-Level Monte Carlo Calibration (`TestHMMLODCalibration` — PASS in 21.01s)
Across >1,200 simulated 3-chromosome, 30,000-marker plant-level F2 genomes (`n=20` plants/bulk, 100 fresh null test genomes per scenario):

| Scenario | True $\rho$ | Estimated $\hat{\rho}$ | HMM LOD Null FPR (p95/p99) | `DsiGconsensusZ` Null FPR (p95/p99) | BRM ($\alpha=0.05$) Null FPR | Final Consensus Null FPR | True QTL Detected? | Null Sim Speed |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`2p2b` (`--ref-parent high`)** | `0.000` | `0.0000` | `1%` / `0%` | `2%` / `0%` | `2%` (`\|z\|≥2.93`) | `0%` | **Yes** (`LOD=24.1`, `Z=13.2`) | **190** gen/s |
| **`2p2b` (`--ref-parent high`, overdispersed)** | `0.010` | `0.0095` | `4%` / `1%` | `4%` / `1%` | `4%` (`\|z\|≥2.95`) | `1%` | **Yes** (`LOD=24.1`, `Z=11.3`) | **186** gen/s |
| **`2b` (`--ref-parent none`, random phase)** | `0.000` | `0.0000` | N/A (skipped) | `3%` / `2%` | `2%` (`\|z\|≥3.01`) | `2%`* | **Yes** (`Z=9.8`) | **405** gen/s |

*\*`TestHMMLODCalibration` uses `--brm-alpha 0.05` rather than the CLI default `0.01`.*

---

## 3. Stage-by-Stage Audit

### 3.1 VCF Filtering (`filter/`) — **9.5 / 10**

#### Strengths (Including `36cf438` & 2026-12-04 Updates)
* **Smart missing-`GT` (`./.`) handling ([fastfilter.go](filter/fastfilter.go#L283-L345), [record.go](filter/record.go#L157-L295)):** `parentCheck` strictly rejects all `GTMissing > 0` (`./.`, `.`). `bulkCheck` always rejects GATK uncalled/spanning-deletion `PL=0,0,0` artifacts (and `GQ <= 0` without `PL`), while **automatically rescuing** `./.` bulks backed by informative `PL` (any `PL > 0`, e.g., upstream diploid-`GQ`-masked skewed pools or tied `0/0`-vs-`0/1` `PL=0,0,1800`) or `GQ > 0`, plus opt-in `--allow-missing-bulk-gt` for VCFs lacking `PL`/`GQ`.
* **GT-consistent homozygous parent calling ([fastfilter.go](filter/fastfilter.go#L355-L395)):** When `GT` is present, parents must be called homozygous REF or target ALT and match the `AD`-supported allele (rejecting skewed `0/1` heterozygotes).
* **Zero-extra-pass parental QC ([fastfilter.go](filter/fastfilter.go#L400-L540), [fastfilter.go](filter/fastfilter.go#L1405-L1472)):** Computes two-parent IBS and parent-vs-bulk Mendelian incompatibility during streaming, warning on swapped/duplicated/mislabeled parents.
* **QTL candidate VCF extraction ([fastfilter.go](filter/fastfilter.go#L1196-L1385), [run.go](run/run.go#L382-L418)):** `ExtractCandidateVCF` extracts all site-quality-passing, kept-sample-polymorphic variants inside consensus QTL intervals into `gene_space/GoBSAseq.<mode>.qtl_candidates.vcf.gz` so causal SNPs/indels aren't lost to strict BSA-marker filters.
* **High-speed BGZF + giant-genome indexing ([bgzfwriter.go](filter/bgzfwriter.go), [tabix.go](filter/tabix.go), [fastfilter.go](filter/fastfilter.go#L1080-L1135), [fastfilter.go](filter/fastfilter.go#L1387-L1402)):** Parallel BGZF in/out, single-pass `.tbi` indexing (~1.28M rec/s), and O(1)-RAM short-circuit past `2^29` bp (~536.8 Mb, e.g. onion) with automatic `tabix -f -C -p vcf` `.csi` fallback.

#### Remaining Findings
1. **Multi-allelic `remapGTString` maps other ALTs to `0` (`REF`) in written split VCFs ([record.go](filter/record.go#L318-L343)):** Safe for GoBSAseq's own stats (which read `SampleAD.Other`/`GTOther` before splitting) and mostly safe in `hardfiltered.vcf.gz` (where `2/2` parents are rejected). However, in `qtl_candidates.vcf.gz` (which relaxes parent checks), a `2/2` sample at `A -> C,G` is written as `0/0` (with `AD=0,0`) in the `A -> C` split record, which downstream `.GT`-only tools could misread as homozygous REF.
2. **`ExtractCandidateVCF` empty-file & full-scan behavior ([fastfilter.go](filter/fastfilter.go#L1196-L1385)):** Creates `outPath` before scanning (leaving a header-only `.vcf.gz` if `kept == 0`), and scans single-threaded from line 1 even when `cfg.VCF + ".tbi"` exists.
3. **Asymmetric 5% `Other`-ALT check on parents ([fastfilter.go](filter/fastfilter.go#L336)):** Checked only when `lone == true` (`hp2b`/`lp2b`/1-bulk), skipped in 2-parent modes (allowing up to 15% third-allele reads in `2p2b` parents).
4. **Permissive parent purity & low-depth 1-read rescue ([fastfilter.go](filter/fastfilter.go#L25), [fastfilter.go](filter/fastfilter.go#L378-L380)):** `parentAllelePurity = 0.85` accepts `85:15` at 100× (when `GT` is `0/0` or absent), and `s.Alt+s.Other <= 1 && s.Ref > s.Alt+s.Other` accepts `2:1` (33% alt) at `--parents-depth 3`.
5. **Minor parsing & hygiene items:** `parsePLInformative` ([record.go](filter/record.go#L157-L185)) checks record-wide PL rather than strictly `(0/0, 0/a, a/a)` on multi-allelics; `parseFieldDef` ([vcfheader.go](filter/vcfheader.go#L89-L99)) doesn't skip escaped `\"` inside `Description`; `reportActiveFilters` does not log `--allow-missing-bulk-gt`; `defer` file closes ignore close errors; cohort-wide GATK `INFO` tags reflect all cohort samples; unused `vcfgo` in [go.mod](go.mod#L7), legacy [filter/filter.go.og](filter/filter.go.og), `oldcode/`, and untracked `stats.test` remain.

---

### 3.2 Raw Statistics & Pool-HMM LOD (`stats.go`, `hmm.go`, `population.go`) — **9.3 / 10**

#### Strengths
* **Underflow-proof two-bulk Pool-HMM ([stats/hmm.go](stats/hmm.go#L61-L72), [stats/hmm.go](stats/hmm.go#L205-L520)):** `hmmEmisFloor = 1e-30`, stationary-prior teleportation `hmmJumpProb = 1e-35` (exact stationarity & adjointness verified in `hmm_test.go`), forward/backward non-zero guards, and `hasPositive` zero-likelihood guards eliminate spurious `HMMLOD = 300.854 / 600.0` spikes.
* **Exact single-site stats & one-bulk mapping-bias correction ([stats/stats.go](stats/stats.go#L364-L398), [stats/stats.go](stats/stats.go#L528-L603)):** Full `float64` precision for `SI`, `ΔSI`/`|ΔSI|`, Magwene 2×2 `G` (no pseudo-counts), `ED⁴ = 4·ΔSI⁴`, harmonic effective depth, and QTL-immune `oneBulkP0ByPolarity`.

#### Remaining Findings
1. **`MapExpansion` overestimated in `BCn` ($n \ge 2$) and `BCnF2` ([utils/population.go](utils/population.go#L61-L67)):** Sets `n` for `BCn` and `n + 1` for `BCnF2` instead of accounting for halving heterozygosity (`BC2` ≈ `1.333`, `BC1F2` ≈ `1.5–1.67`), assuming looser linkage than exists.
2. **Default `--cm-per-mb 0` assigns 1 Morgan per contig ([stats/hmmnull.go](stats/hmmnull.go#L666-L680)):** Inflates recombination rates on short scaffolds/contigs unless `--cm-per-mb` is passed.
3. **HMM read emission ignores overdispersion $\rho$ ([stats/hmm.go](stats/hmm.go#L295-L318)):** Unweighted binomial log-likelihoods overweight ultra-deep sites (`d = 400`) relative to beta-binomial effective depth $d / [1 + (d-1)\rho]$ when $\rho > 0$.
4. **Broken `BenchmarkRawStats` ([stats/rawbench_test.go](stats/rawbench_test.go#L26-L47)):** Fails immediately (`HighBulkSize`/`LowBulkSize` omitted from `AnalysisConfig`).
5. **Minor performance nits:** `binomPMF` ([stats/hmm.go](stats/hmm.go#L119-L124)) recomputes `Lgamma(n+1)` inside its loop; `forwardStep`/`backwardStep` scale super-linearly for microbial pools ($n \ge 1000$).

---

### 3.3 Smoothing (`smoothing.go`) — **9.4 / 10**

#### Strengths
* Statistic-matched kernels (precision-weighted Gaussian + $2\sigma\text{–}3\sigma$ local-linear edge de-biasing for `SI`/`ΔSI`/`AFDev`/`ΔSI²c`; unweighted tricube `G′`; tricube local-quadratic LOESS `ED⁴`; unsmoothed `HMMLOD`), exact read-variance propagation (`ReadVar0 + ρ·ReadVar1`), and $O(L/\text{step})$ grid + $\sigma/100$ centroid binning (~1s for 2M markers).

#### Remaining Findings
1. **`markerWeight` ignores $\rho$ ([stats/smoothing.go](stats/smoothing.go#L245-L267)):** Uses binomial read variance $1/d$ instead of $(1+(d-1)\rho)/d$.
2. **`deltaSI2c` bias subtraction assumes $\rho = 0$ ([stats/smoothing.go](stats/smoothing.go#L411-L421)):** Leaves a small unsubtracted positive baseline in `2b --ref-parent none` when $\rho > 0$.

---

### 3.4 Normalising, Consensus & Plots (`dsigconsensus.go`, `hmmnull.go`, `nullcache.go`, `plots.go`) — **9.4 / 10**

#### Strengths
* Non-negative half-normal `DsiGconsensusZ` (`scoreHalfNormal`, eliminating $\Phi^{-1}(F(z^2))$ zero-crossing V-cusps), Gaussian-smoothed `GMoments` (`smoothMomentsByChrom`, removing 100-kb MC knot ripples), `yMin = 0` (`bidirectional = false`) consensus plots with physical-bp axes and RDP simplification, QTL-immune $\rho$ estimator, core-count-invariant `SplitMix64` RNG, and `nullCacheVersion = 2`.

#### Remaining Findings
1. **Unclamped Hosking GEV shape $k$ ([stats/hmmnull.go](stats/hmmnull.go#L394-L405)):** An extreme outlier replicate can push $k \le -1$, causing `math.Gamma(1 + k)` to return `NaN` or negative quantiles; clamp $k \in [-0.45, 0.5]$ or fall back to empirical quantile.
2. **Gaussian-clamping beta-binomial approximation ([stats/hmmnull.go](stats/hmmnull.go#L754-L768)):** Truncates skewness/variance when $p_0$ is near 0/1 (e.g., `BC2H`/`BC3H`) and $\rho \gtrsim 0.10$.
3. **Intrinsic $\Delta\text{SI}^2$/$G'$ redundancy ($r \approx 0.90$):** Properly warned when $r > 0.9$.
4. **Future plot nice-to-haves:** Genome-wide Manhattan overview, offline embedded ECharts (`go:embed`), natural chromosome ordering (`chr1, chr2, ..., chr10`), and shading final consensus QTL bands alongside BRM blocks.

---

### 3.5 QTL Detection (`brm.go`, `detect.go`, `scan.go`, `qtlmerge.go`, `consensus.go`) — **9.5 / 10**

#### Strengths
* Genome-wide FWER across all tracks (two-tailed $\alpha$ split, genome-wide-only suggestive `p95` fallback, genome-wide BRM $|z| \ge u$), direction-preserving consolidation, 1.5-LOD support interval midpoint `Lead_Pos`, and `invertedPolarityWarning` in [run/run.go](run/run.go#L420-L444).

#### Remaining Findings
1. **Strict 3-method `Consensus` gate can veto `HMM + BRM` loci ([stats/consensus.go](stats/consensus.go#L185-L192), [stats/genespace.go](stats/genespace.go#L168)):** A locus backed by both independent lines (`HMMLOD + BRM`) is marked `Consensus = false` if `DsiGconsensusZ` falls slightly below `p99`, excluding it from `GeneSpaceFromFinal`.
2. **No peak splitting for closely linked same-direction peaks ([stats/scan.go](stats/scan.go#L21-L63), [stats/consensus.go](stats/consensus.go#L250-L264)):** Adjacent peaks whose valley stays above threshold coalesce into one locus.
3. **Future BRM nice-to-haves:** Effective pool-size inflation estimation (unequal plant DNA) and BRM 95% position confidence intervals.

---

### 3.6 Gene Space Analysis & CLI Orchestration (`genespace.go`, `run.go`, `cmd/root.go`, `genome-whisperer`) — **4.3 / 10**

> [!CAUTION]
> **Critical Bugs Still Open in Stage 6 & CLI:**
> 1. ~~**Blocking `stdin` prompts**~~ — **FIXED:** Removed blocking `fmt.Scan` gene-space prompt ([run/run.go](run/run.go#L86-L109)), added `term.IsTerminal` check & explicit `"None"` handling (including `-P None`, `-P None,lp`, `-P hp,None`, `-P None,None`) plus duplicate-role rejection ([cmd/root.go](cmd/root.go#L180-L197), [run/run.go](run/run.go#L111-L176)).
> 2. **Diploid homozygote `resNotSus` check on pooled bulks ([stats/genespace.go](stats/genespace.go#L43-L73) + `genome-whisperer/genespace/genespace.go:206-238`):** Bulk `.GT` columns routinely call `0/1`, failing `a == b` and zeroing `# ResNotSus SNPs` / blocking Priority 4 ("STRONG candidate").
> 3. **All SNP counts forced to `0` in `hphb` mode ([stats/genespace.go](stats/genespace.go#L62-L63) + `genome-whisperer/genespace/genespace.go:544`):** `susLines == nil` skips counting entirely.
> 4. **Inverted `lplb` roles & ignored `FinalQTL.Direction` ([stats/genespace.go](stats/genespace.go#L68-L69)):** `lplb` compares `LowParent` vs. `LowBulk`; `−` QTLs have inverted enrichment.
> 5. **Naive substring keyword collisions (`genome-whisperer/genespace/genespace.go:265-416`):** Promotes 0-SNP TFs above strong candidates and matches `"ERF"` in `"superfamily"`, `"RGA"` in `"organelle"`, and `"RPS"` in ribosomal proteins.
> 6. **GFF left-boundary truncation & SnpEff double-counting (`genome-whisperer/genespace/genespace.go:41,485,537-549`):** Drops genes starting left of `start`, panics if GFF9 lacks `=`, counts multi-transcript rows multiple times without matching `SNPEFF_GENE_NAME`, and counts `INTERGENIC`/UTRs as `# Sig SNPs`.
> 7. **External execution & speed:** Unquoted `bash -c`, hardcoded `../../snpEff.config`, silent skip if VCF has `INFO/EFF` ([stats/genespace.go](stats/genespace.go#L94-L100)), and full GFF/PRG/TSV re-parsing per QTL interval.
> 8. **Ancillary CLI bugs ([run/run.go](run/run.go#L453-L501), [run/run.go](run/run.go#L538-L541), [cmd/root.go](cmd/root.go#L81-L130), [cmd/root.go](cmd/root.go#L289-L377), [cmd/root.go](cmd/root.go#L556-L557)):** `runType == "reads"` returns `nil` (exit 0 no-op); `GetBamName` returns `@RG ID` instead of `SM` for `.bam`; `--config` ignores `OutputDir`, `cds`, `proteins`, `snpEffDB`, `parents`, `bulks`; invalid depth/size flags exit `0`; `--min-FS-SNP`/`--min-SOR-SNP` enforce maximums.

---

## 4. Documentation Status (Cleaned 2026-12-04)

13 obsolete pre-v2.1 review/to-do `.md` files were removed on 2026-12-04 (`copilotfusion_review.md`, `gemini_review.md`, `grokreview.md`, `claude_review.md`, `so_far.md`, `raw_statistics_todo.md`, `smoothing_todo.md`, `smoothing_algorithms.md`, `brm_todo.md`, `qtl_detection_todo.md`, `nomalising_ideas.md`, `GoBSAseq_audit.md`, `plotting_todo.md`).

Remaining root `.md` files (3):
* **[README.md](README.md):** Active user docs — needs minor updates for half-normal `DsiGconsensusZ`, `PL`/`GQ`-aware `./.` bulk rescue & `--allow-missing-bulk-gt`, `.csi` fallback, misplaced `--min-ReadPosRankSum-INDEL` row (L132), `MC Thresholds` (L299), `Project Structure` (`filter/filter.go`), `Go 1.26.4`, and Magwene 2011 *PLoS Comput Biol* citation.
* **[moschata_bsaseq_report.md](moschata_bsaseq_report.md):** Active *C. moschata* case-study report (`CmAPRR2 p.Trp401*`), updated with `36cf438` fix-status notes.
* **[gobsa_audit_report.md](gobsa_audit_report.md):** Current ground-truth audit report (this document).

---

## 5. Prioritized Remediation Roadmap

1. **P0 — Fix `gene_space` (`stats/genespace.go`, `genome-whisperer`):**
   - ~~Remove the blocking `fmt.Scan` prompt and recognize `"None"` as a skipped sample~~ (**FIXED** in [cmd/root.go](cmd/root.go) & [run/run.go](run/run.go)).
   - Replace diploid bulk `.GT` `resNotSus` logic with allele-frequency / $\Delta\text{SI}$-aware and `q.Direction`-aware prioritization, fix `hphb` SNP counting and `lplb` polarity, fix GFF overlap (`geneStart <= stop && geneStop >= start`), match SnpEff variants by gene ID, and replace substring keyword checks with word-boundary regexes requiring $\ge 1$ variant.
2. **P1 — Numerical safety & broken benchmark (`stats/hmmnull.go`, `stats/rawbench_test.go`):**
   - Clamp Hosking GEV shape $k \in [-0.45, 0.5]$ (or empirical fallback) in [extremeQuantile](stats/hmmnull.go#L394-L405).
   - Set `HighBulkSize: 20, LowBulkSize: 20` in [BenchmarkRawStats](stats/rawbench_test.go#L37).
3. **P2 — Statistical, genetic & `filter/` refinements (`utils/population.go`, `stats/`, `filter/`):**
   - Correct `BCn` ($n \ge 2$) / `BCnF2` `MapExpansion`, scale `--cm-per-mb 0` sensibly on short contigs, propagate `th.Rho` into `markerWeight`, `deltaSI2c`, and HMM `binEmission`, and consider promoting `Evidence == "HMM+ΔSI-family"` (`HMMLOD + BRM`) loci to `Consensus = true`.
   - In `filter/`: remap other ALTs in [remapGTString](filter/record.go#L318-L343) safely for split candidate VCFs (e.g. `.` instead of `0` when allele is non-target ALT, or preserve AD check), avoid writing empty `qtl_candidates.vcf.gz` on 0 hits (and use `.tbi` seek when present) in [ExtractCandidateVCF](filter/fastfilter.go#L1196-L1385), apply 5% `Other`-ALT check consistently to 2-parent modes, tighten `2:1` low-depth parent rescue, and skip `\"` escapes in [parseFieldDef](filter/vcfheader.go#L89-L99).
4. **P3 — CLI, docs & repo hygiene (`cmd/root.go`, `run/run.go`, `README.md`, `go.mod`):**
   - Fix `GetBamName` to read `@RG SM`, fail explicitly for `runType == "reads"`, complete `--config` key parsing, use `os.Exit(1)` on all CLI validation errors, add `--max-FS-SNP`/`--max-SOR-SNP` aliases, refresh [README.md](README.md), and prune unused `vcfgo`, `oldcode/`, `filter/filter.go.og`, and untracked `stats.test`.
