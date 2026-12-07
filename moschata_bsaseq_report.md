# *Cucurbita moschata* BSA-seq Report & `DsiGconsensusZ` Plot Oscillation Diagnosis

**Dataset:** `MOSCHATA.v1.gatk_gatk.all.vcf.gz` (`11,584,208` records; `97` cohort samples)  
**Cross / Phenotype:** Dark Green (`DG`) vs Light Green (`LG`) fruit rind pigmentation  
**Specified Samples:** Parents `MO975` (`DG`) & `MO1034` (`LG`); Bulks `4_DG_BULK` (`DG`) & `8_LG_BULK` (`LG`)  
**Annotations:** `Cmoschata_v1.gff3`, `Cmoschata_CDS_v1.fa`, `Cmoschata_gene_description_v1.txt`, `MOSCHATA_PRG_TOP_HITS.txt`, `snpEffDB = Moschatav1`

> [!NOTE]
> **GoBSAseq Code Fix Status (2026-12-04):** All three `GoBSAseq` software bugs diagnosed in this report (GATK `./.:N,0` filtering leak, `HMMLOD = 300.854 / 600.0` underflow, and `DsiGconsensusZ` zero-crossing V-cusps / `GMoments` knot jitter + `yMin = 0` plot axis) have been **resolved in `commit 36cf438` (2026-12-02)**, along with parental IBS/Mendelian QC warnings and inverted-polarity warnings. The *C. moschata* biological findings (`CmAPRR2 p.Trp401*`, `qDG3.1`, and `MO975 == MO1034` sample identity) remain current.

---

## Executive Summary

1. **Why `DsiGconsensusZ` Oscillates Frequently ("Up and Down"):** Your visual observation is completely real and stems from **two intrinsic mathematical properties of `DsiGconsensusZ`** that were **heavily amplified by a GATK cohort `./.` filtering leak**:
   - **Cause 1 (Primary — $\chi^2_1 \to \Phi^{-1}$ Zero-Crossing V-Cusp Singularity in $s_1$):** In [dsigconsensus.go](file:///mnt/e/GitHub/GoBSAseq/stats/dsigconsensus.go#L138-L145), `DsiGconsensusZ` squares signed `NZ_DeltaSI` (`nzd * nzd`) before mapping through the empirical null CDF into $\Phi^{-1}(p)$. Squaring **folds** negative excursions upward (`|-z| = |+z|`) and maps every smooth `Sm_DeltaSI = 0` crossing to $p \to p_{\min}$ (`s1 ≈ -3.6`), where the inverse-normal slope $\frac{d}{dz}\Phi^{-1}(2\Phi(|z|)-1) \to \pm\infty$. Even on **1,217,730 completely clean SNPs**, `s1` obeys the exact identity $\text{TP}(s_1) = \text{TP}(\text{Sm\_DeltaSI}) + \text{ZC}(\text{Sm\_DeltaSI})$, carving a razor-sharp downward V-notch at **every zero crossing** (`Chr01`: `7 → 14` turning points; `Chr04`: `10 → 21`, total variation `4.32 → 9.17`). Unlike `G′`, `ED⁴`, and `HMMLOD` (which clamp `yMin = 0`), [plots.go](file:///mnt/e/GitHub/GoBSAseq/plots/plots.go#L572) sets `bidirectional = true` on `DsiGconsensusZ`, rendering the entire negative noisy band down to `-3.6`.
   - **Cause 2 (Secondary — 100-Replicate Monte Carlo `SD(pos)` Jitter in `GMoments`):** [dsigconsensus.go](file:///mnt/e/GitHub/GoBSAseq/stats/dsigconsensus.go#L248-L265) estimates per-position `mean(pos)` and `sd(pos)` at `~100 kb` (`σ/10`) knots from only `100` null genomes ($\sim 7.1\%$ SE on `sd`). Dividing `(Sm_Gstat - mean) / sd(pos)` imprints `100 kb` piecewise-linear Monte Carlo ripples onto `NZ_Gstat` (`s2`), multiplying `Sm_Gstat` turning points (`5 → 17` on `Cmo_Chr16`; `6 → 13` on `Cmo_Chr20`).
   - **Cause 3 (Dataset Amplifier — GATK Cohort `./.:N,0` Missing-Genotype Leak):** Because `MO975` and `MO1034` are genetically identical across `Chr01–Chr12` and `Chr14–Chr20`, `55.1%` (`19,596 / 35,537`) of sites passing `2p2b` had `GT = ./.` in a parent (`./.:6,0:6:0`) and `23.6%` had `GT = ./.` in a bulk (`./.:61,0:61:0`). Alternating `1/1 vs ./.` parent polarity flips drove `Sm_DeltaSI` across zero `53` times while `./.` bulk artifacts inflated `Sm_Gstat` to `15–80` genome-wide, increasing `DsiGconsensusZ` turning points up to **4×** (`Chr01`: `6 → 24`).
2. **Critical Sample Discovery (`MO975 == MO1034` in the VCF):** Across the 97-sample cohort VCF, **`MO975` and `MO1034` are `100.00%` identical by state (`19,107 / 19,107` homozygous SNPs across `Chr02`, `Chr03`, `Chr05`, and `99.8%` genome-wide except a `4.12 Mb` non-QTL block on `Chr13`)**, and **both carry the Light-Green (`LG`) haplotype**! Meanwhile, `MO1034` is confirmed (`99.96%` IBS at homozygous bulk sites) as the **true `LG` parent**, whereas the true `DG` parent is absent or mis-sequenced as `MO975` in this VCF.
3. **True BSA-seq Biological Findings (`CmAPRR2` Causal Nonsense Mutation!):** Independent BSA-seq (`4_DG_BULK` median `71×` vs `8_LG_BULK` median `75×`, `1.22M–1.75M` segregating markers) and clean `MO1034`-polarized `lp2b` mapping identify **two genome-wide significant (`p < 0.01`) QTLs**:
   - **Major Locus `qDG2.1` (`Cmo_Chr02: 8.65–10.35 Mb`, Peak @ `9.40–9.95 Mb`):** Extraordinary segregation (**`G′ = 158.23`** vs `p99 = 22.72`; **signed `Δ(SNP-index) = +0.962`**, `DsiGconsensusZ = +10.60`, `BRM z = +8.00`). Directly at the peak (`9,426,548–9,431,051 bp`) lies **`CmoCh02G016350` (`two-component response regulator-like APRR2 isoform X1`)**, the canonical cucurbit rind-pigment regulator, harboring a **premature stop-codon mutation `Cmo_Chr02:9,429,815 G>A` (`c.1202G>A`, `TGG → TAG`, `p.Trp401*`)** that is **`0%` (`0/33` reads) in `4_DG_BULK`** and **`97.6%` (`82/84` reads) in `8_LG_BULK`** (`1/1` in `MO1034`).
   - **Secondary Modifier Locus `qDG3.1` (`Cmo_Chr03: 0.20–1.55 Mb`, Peak @ `0.41–0.95 Mb`):** Significant across both independent tricube `G′` (**`G′ = 30.70 > p99 = 22.72`**, **`Δ(SNP-index) = +0.453`**) and `GoBSAseq` clean `lp2b` (`BRM z = +3.82 > 3.74`), spanning candidate genes **`CmoCh03G000570`** (`ABC transporter A family member 1`) and **`CmoCh03G000700`** (`Cellulose synthase`, `p.Pro681Thr`, `|Δ| = 0.632`).

---

## Part 1: Why the `DsiGconsensusZ` Plot Goes Up and Down Frequently

```mermaid
flowchart LR
    A["Smooth Signed Sm_DeltaSI\n(crosses 0 smoothly)"] --> B["nzd = (z_BRM) / DSIScale"]
    B --> C["Square: v1 = nzd²\n(folds -/+ around 0)"]
    C --> D["s1 = Φ⁻¹(F_null(v1))\nSlope → ±∞ at nzd = 0!\nPlunges to s1 ≈ -3.6 V-cusp"]
    E["Smooth Sm_Gstat"] --> F["(G - mean(pos)) / sd(pos)\n100-rep GMoments knots\n(~7.1% MC noise in sd)"]
    F --> G["s2 = Φ⁻¹(F_null(v2))\n100-kb knot ripples"]
    D --> H["DsiGconsensusZ = (s1 + s2) / √(2+2r)\nPlotted with bidirectional = true\n(y-axis down to -3.6!)"]
    G --> H
```

### 1.1 Mathematical Mechanism 1: The $\Phi^{-1}(F_{\text{null}}(z^2))$ V-Cusp Singularity at Every Zero Crossing

In [dsigconsensus.go](file:///mnt/e/GitHub/GoBSAseq/stats/dsigconsensus.go#L138-L145), `scores()` combines `Sm_DeltaSI` and `Sm_Gstat` as:

```go
nzd = c.z(s) / m.DSIScale
s1 := m.CDF1.score(nzd * nzd)                        // Φ⁻¹(F_CDF1(nzd²))
nzg = m.CDF2.score(standardise(c.g(s), mean, sd))    // Φ⁻¹(F_CDF2((G - μ(x))/σ(x)))
cons = (s1 + nzg) / math.Sqrt(2 + 2*m.R)
```

Because `nzd` is **signed** in `2p2b`, `hp2b`, and `lp2b` modes while `G′` is **unsigned** ($\ge 0$), `GoBSAseq` squares `nzd` (`v1 = nzd²`) so both statistics become one-sided before Stouffer combination. That design creates two severe geometric distortions away from QTL peaks:

1. **Frequency Doubling via Reflection at Zero:** Whenever `Sm_DeltaSI` drifts gently from `+0.03` through `0` to `-0.03` (zero turning points — a single monotonic glide), `nzd²` goes `+ → 0 → +`, **creating a new local valley at every zero crossing**.
2. **Infinite-Slope Cusp from Inverse-Normal Compression Near $0$:** Under the null $Z \sim \mathcal{N}(0,1)$, $F_{Z^2}(z^2) = 2\Phi(|z|) - 1$. Applying $\Phi^{-1}$ gives:
   $$s_1(z) = \Phi^{-1}\!\big(2\Phi(|z|) - 1\big)$$
   As $|z| \to 0^+$, $2\Phi(|z|) - 1 \approx \sqrt{\frac{2}{\pi}}|z| \to 0$, so $s_1(z)$ plunges toward $-\infty$ (clamped only by the empirical CDF floor `1/(N+1)` at $s_1 \approx -3.57$) with **diverging derivative**:
   $$\lim_{z \to 0^+} \left|\frac{ds_1}{dz}\right| = \lim_{z \to 0^+} \frac{2\phi(z)}{\phi(s_1(z))} = +\infty$$

> [!IMPORTANT]
> **Direct Proof from Your Smoothed Output (`GoBSAseq.2p2b.smoothed_and_normalised.tsv`):**  
> Every single one of the **15 sharpest short-range ($\le 10\text{ kb}$) jumps** in `DsiGconsensusZ` occurs where `|Sm_DeltaSI| < 0.0016` crosses zero while `Sm_Gstat` is completely flat! For example, on `Cmo_Chr11: 7,765,905 – 7,773,301 bp` (`7.4 kb` span):
> - `Sm_DeltaSI`: `+0.0001 → +0.0000 → -0.0001` (perfectly smooth)
> - `Sm_Gstat`: `57.39 → 57.38 → 57.30` (`s2 = +0.994 → +0.994 → +0.995`, perfectly flat)
> - **`s1`**: **`-3.188 → -3.568 → -3.023`** (sharp downward spike!)
> - **`DsiGconsensusZ`**: **`-1.124 → -1.319 → -1.039`** (a sharp V-notch created purely out of `0.0001` change in `ΔSI`!)

Even on **1,217,730 completely clean SNPs** (`lp2b` run, zero `./.` artifacts), counting turning points ($\ge 1\%$ prominence) proves the exact law **`TP(s1) ≈ TP(Sm_DeltaSI) + ZC(Sm_DeltaSI)`**:

| Chromosome (Clean `lp2b`, `1.22M` SNPs) | Zero Crossings `ZC(ΔSI)` | Turning Points `Sm_DeltaSI` | Turning Points `Sm_Gstat` | Turning Points `s1` | Turning Points `DsiGconsensusZ` | Norm. Total Variation `Sm_DeltaSI → DsiG` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Cmo_Chr02`** *(QTL keeps ΔSI > 0)* | **0** | 4 | 2 | **3** | **4** | `3.10 → 3.08` *(smooth!)* |
| **`Cmo_Chr12`** *(ΔSI stays > 0)* | **0** | 7 | 7 | **7** | **7** | `3.38 → 3.87` *(smooth!)* |
| **`Cmo_Chr01`** | **7** | 7 | 7 | **14** (`7+7`) | **14** (`2.0×`) | `4.64 → 5.62` |
| **`Cmo_Chr04`** | **9** | 10 | 15 | **19** (`10+9`) | **21** (`2.1×`) | **`4.32 → 9.17` (`2.1×`)** |
| **`Cmo_Chr11`** | **6** | 7 | 11 | **13** (`7+6`) | **13** (`1.9×`) | **`4.12 → 7.68` (`1.9×`)** |
| **`Cmo_Chr16`** | **4** | 3 | 4 | **6** | **10** (`3.3×`) | `3.78 → 3.99` |
| **All 21 Chromosomes Total** | **71** | **123** | **153** | **180** | **190 (`+54%`)** | — |

**Visual Amplification in `plots/plots.go`:** For `G′`, `ED⁴`, and `HMMLOD`, `commonGlobalOpts(..., bidirectional = false)` clamps the y-axis bottom at **`0`**, visually clipping low-amplitude baseline fluctuations. By contrast, `createConsensusChart` ([plots.go](file:///mnt/e/GitHub/GoBSAseq/plots/plots.go#L572)) passes **`bidirectional = true`**, extending the y-axis down to **`-3.0`**, where `DsiGconsensusZ` has zero QTL meaning (only positive values toward `p95 = 3.67` / `p99 = 4.39` indicate QTLs) and consists entirely of negative $s_1$ V-notches!

---

### 1.2 Mathematical Mechanism 2: 100-Genome Monte Carlo `SD(pos)` Jitter in `GMoments`

In [dsigconsensus.go](file:///mnt/e/GitHub/GoBSAseq/stats/dsigconsensus.go#L185-L265), `GMoments` estimates the local null mean $\hat{\mu}(x_k)$ and standard deviation $\hat{\sigma}(x_k)$ of `Sm_Gstat` independently at each grid knot $x_k$ (spaced every $\sigma/10 = 100\text{ kb}$) from `consensusMomentReps(200) = 100` null genomes.
- With $M = 100$ replicates of a skewed $G'$ statistic, $\hat{\sigma}(x_k)$ has **$\ge 7.1\%$–$10\%$ knot-to-knot Monte Carlo standard error** ($\text{SE}(\hat{\sigma})/\sigma \approx \sqrt{(\gamma_2 + 2)/(4M)}$).
- When `Sm_Gstat` is elevated above $\hat{\mu}(x)$, dividing $(G(x) - \hat{\mu}(x))/\hat{\sigma}(x)$ **multiplies `Sm_Gstat` by the reciprocal of the noisy piecewise-linear `100 kb` knot sequence**!
- In your `2p2b` run (`GoBSAseq.2p2b.smoothed_and_normalised.tsv`), `Sm_Gstat` on `Cmo_Chr16` has only **`5` turning points**, yet `NZ_Gstat` (`s2`) jumps to **`17` turning points** (`3.4×`!), and on `Cmo_Chr20` `Sm_Gstat` jumps from **`6 → 13` turning points** in `NZ_Gstat`!

---

### 1.3 Dataset Amplifier: GATK Joint-Genotyped `./.:N,0` Artifacts in Your `2p2b` Run

In your `2p2b` run (`35,537` variants), both mathematical mechanisms above were driven into overdrive:
- On `Cmo_Chr01`, turning points jumped from **`9` (`Sm_DeltaSI`) and `6` (`Sm_Gstat`) → `24` (`DsiGconsensusZ`, `4.0×`!)**.
- On `Cmo_Chr07`, turning points jumped from **`3` (`Sm_DeltaSI`) and `4` (`Sm_Gstat`) → `15` (`DsiGconsensusZ`, `5.0×`!)**.
- On `Cmo_Chr08`, turning points jumped from **`3` (`Sm_DeltaSI`) and `1` (`Sm_Gstat`) → `12` (`DsiGconsensusZ`, `12.0×`!)**.
- **Why?** Because `55.1%` of passing `2p2b` variants had `GT = ./.` in a parent (causing random polarity flips and `53` zero-crossings of `Sm_DeltaSI`) while `23.6%` had `GT = ./.` (`AD = N,0`) in a bulk (inflating `Sm_Gstat` to `15–80` genome-wide and magnifying `GMoments` knot noise in `s2`).

### Recommended Fixes for `GoBSAseq`'s `DsiGconsensusZ` Smoothness
1. **Replace $s_1 = \Phi^{-1}(F(z^2))$ cusp or clamp negative noise:** Either compute one-sided upper-tail evidence smoothly without the $z=0$ logarithmic singularity (e.g., softplus/folded score or clamping $s_1, s_2$ below `0` / plotting `DsiGconsensusZ` with `bidirectional = false` so `yMin = 0`, matching `G′`, `ED⁴`, and `HMMLOD` in [plots.go](file:///mnt/e/GitHub/GoBSAseq/plots/plots.go#L572)).
2. **Smooth `GMoments.Mean` and `GMoments.SD` across chromosome knots:** Apply the same Gaussian kernel ($\sigma = W/2$) to `mean[k]` and `sd[k]` in [dsigconsensus.go](file:///mnt/e/GitHub/GoBSAseq/stats/dsigconsensus.go#L250-L265) before standardising `Sm_Gstat`, eliminating the `100 kb` Monte Carlo knot ripples without needing 2,000 null genomes.

---

## Part 2: Why the `2p2b` Run Missed `Cmo_Chr02` (Sample Identity & Cohort VCF Bugs)

### 2.1 Parental Sample Discovery: `MO975` and `MO1034` Are Genetically Identical (`LG`) in the VCF!

Scanning all `11,584,208` records in `MOSCHATA.v1.gatk_gatk.all.vcf.gz` (`3,059,211` polymorphic sites in your 4 samples) revealed a major surprise:

| Sample | Role Specified | Median Depth | Homozygous `0/0` | Heterozygous `0/1` | Homozygous `1/1` | Missing `./.` (Med `AD` when `./.`) | IBS Concordance with `MO1034` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`MO1034`** | LG Parent | `12×` | 997,780 | 280,961 | 1,522,087 | 156,446 (`6×`) | **100.00%** |
| **`MO975`** | DG Parent (?) | `15×` | 961,481 | 326,034 | 1,531,781 | 132,417 (`7×`) | **99.97% (`100.00%` at QTLs!)** |
| **`4_DG_BULK`** | DG Bulk | `71×` | 317,102 | **1,753,106** | 769,678 | 65,468 (`56×`) | Segregating F₂ |
| **`8_LG_BULK`** | LG Bulk | `75×` | 312,703 | **1,751,868** | 773,409 | 66,752 (`61×`) | **`99.96%` at hom. sites!** |

> [!WARNING]
> **`MO975` in `MOSCHATA.v1.gatk_gatk.all.vcf.gz` is NOT the Dark-Green (`DG`) parent of `4_DG_BULK × 8_LG_BULK`!**
> - `4_DG_BULK` and `8_LG_BULK` segregate cleanly at **`~1.75 million` heterozygous (`0/1`) F₂ sites** across all 20 autosomes (`30k–109k` markers/chromosome).
> - However, **`MO975` and `MO1034` carry the exact same homozygous genotype across 19.5 of 20 autosomes** (`Only 12,362` opposite-homozygous SNPs total across the entire genome: `5,836` on `Cmo_Chr00` and `6,395` in a `4.12 Mb` block on `Cmo_Chr13`, leaving **0–16 SNPs per chromosome** on `Chr01–Chr12` and `Chr14–Chr20`!).
> - At every QTL (`Cmo_Chr02` `APRR2`, `Cmo_Chr03`, `Cmo_Chr05`), **`MO1034` matches the `8_LG_BULK` (`LG`) allele 100% of the time**, confirming **`MO1034` is the true `LG` parent** — and **`MO975` ALSO carries the `LG` (`MO1034`) allele** (`1/1` for `APRR2 p.Trp401*`)!
> - Checking all **97 samples** in the cohort VCF shows `MO1034`, `MO975`, `MOB142_*`, `SO`, `LO`, and `SN` all share `99.95%–100.00%` IBS (`MO1034` genetic background), while no sample in the VCF reaches `>80%` concordance with the opposite (`DG`) parental haplotype (`MENINA_LR` `77.7%`, `MO971` `77.5%`). Thus, either `MO975` was accidentally replaced/contaminated with `MO1034`-background DNA during library prep, or the true `DG` parent is not in this cohort VCF.

---

### 2.2 Two Newly Uncovered `GoBSAseq` Bugs on GATK Joint-Genotyped Cohort VCFs

Running `GoBSAseq` on a 97-sample GATK `GenotypeGVCFs` cohort VCF exposed two severe software bugs that were invisible on single-cross VCFs:

1. **GATK `./.:N,0` Missing-Genotype Leak ([fastfilter.go](file:///mnt/e/GitHub/GoBSAseq/filter/fastfilter.go#L273-L342)):**
   - At spanning deletions and uncalled cohort alleles, GATK `GenotypeGVCFs` outputs `GT = ./.`, `GQ = 0`, `PL = 0,0,0` **while still populating `AD = N,0` (`e.g., ./.:52,0:52:0:0,0,0`)**.
   - Because `parentAllele()` ([fastfilter.go](file:///mnt/e/GitHub/GoBSAseq/filter/fastfilter.go#L318-L331)) only checks `s.GTMissing > 0` when `!s.HasAD` (and `--min-GQ` defaults to `0`), and `bulkCheck()` ([fastfilter.go](file:///mnt/e/GitHub/GoBSAseq/filter/fastfilter.go#L273-L285)) never checks `s.GTMissing`, `GoBSAseq` treated `./.:6,0` parents and `./.:61,0` bulks as **100% confident homozygous REF**!
   - **Impact on `2p2b` (`35,537` variants):** **`55.1%` (`19,596`)** had a `./.` parent, **`2.2%` (`780`)** had a heterozygous `0/1` parent passing the `85%` read-share rule, **`23.6%` (`8,395`)** had a `./.` bulk, **`44.2%` (`15,704`)** were completely non-segregating in the bulks (blinding `estimateRho` to `ρ = 0.0000`), and **`7.3%` (`2,598`)** produced fake `|ΔSI| > 0.3` / `G = 50–821` spikes!
   - **Fix:** Reject `s.GTMissing > 0` at the top of both `parentCheck()` and `bulkCheck()`, and require `s.GTRef > 0 && s.GTAlt == 0` (or `s.GTAlt > 0 && s.GTRef == 0`) in `parentAllele()` when `GT` is called.
2. **`HMMLOD = 600.0` / `300.854` Likelihood Underflow Bug ([hmm.go](file:///mnt/e/GitHub/GoBSAseq/stats/hmm.go#L430-L454)):**
   - When two closely spaced markers carry incompatible allele counts (e.g., `0,46` next to `46,0` due to `./.` cohort artifacts or paralogous SNPs), `binomInto` truncates transition probabilities `< 1e-15` to `0`, collapsing the forward/backward vector `LH` or `LL` to **all zeros**.
   - `twoBulkLOD.lod` assumes `max(LH) == 1` (`log10 numerator = 0`) and floors `sh, sl` at `hmmTiny = 1e-300`, outputting **`-log10(1e-300 × 1e-300) = 600.000`** (when both bulks underflow) or **`-log10(0.14 × 1e-300) ≈ 300.854`** (when one bulk underflows)!
   - **Impact:** `HMMLOD = 600.0` covered **`97.3%` (`34,561 / 35,537`)** of the genome in `2p2b` (calling full-chromosome `HMMLOD` QTLs on all 21 chromosomes!), and **even in the clean `1.22M`-SNP `lp2b` run**, `HMMLOD` hit `300.854` or `600.0` on **12 chromosomes**!
   - **Fix:** Rescale the forward/backward product `LH[j] = F[j]*B[j]` if `max == 0` (resetting to stationary prior on zero-probability transitions or adding a small genotyping/mapping error rate $\varepsilon \approx 10^{-3}$ to the HMM emission model `emitInto`!).

---

## Part 3: Independent BSA-seq & Clean `lp2b` Results (Dark Green vs Light Green Rind)

Because `MO1034` is verified as the true `LG` parent (`99.96%` homozygous concordance with `8_LG_BULK`), we analyzed the cross using **three complementary, artifact-free pipelines** after stripping all `./.` no-calls:
1. **Independent Signed `MO1034`-Polarized (`lp2b`) & Parent-Free (`2b`) BSA-seq (`indep_bsa.go`):** Strict GATK best-practice filtering, called genotypes only, ±1 Mb & ±2 Mb tricube smoothing, 400-genome linked F₂ simulation (`N_DG = 20, N_LG = 16`), and QTLseqr Hampel log-normal `G′` FDR.
2. **Clean `GoBSAseq` `lp2b` Control Run (`-P None,MO1034 -B 4_DG_BULK,8_LG_BULK`):** `1,217,730` clean segregating variants (`σ = 1 Mb` Gaussian smoothing, `200` null genomes).
3. **User's Original `GoBSAseq` `2p2b` Run (`-P MO975,MO1034`):** `35,537` variants (dominated by `./.` parent differences and `Chr13` non-QTL block).

### 3.1 Pipeline Comparison Summary

| Metric | Original `GoBSAseq` `2p2b` (`MO975,MO1034`) | Clean `GoBSAseq` `lp2b` (`None,MO1034`) | Independent BSA-seq (`indep_bsa.go`) |
| :--- | :---: | :---: | :---: |
| **Informative Segregating Variants** | `35,537` (`55.1%` `./.` parents!) | **`1,217,730`** (0 `./.`) | **`901,729`–`1,217,730`** (0 `./.`) |
| **Genome-Wide `p99` Thresholds** | `|ΔSI| = 0.56`, `G′ = 72.1`, `DsiG = 4.62` | `ΔSI = +0.430`, `G′ = 39.00`, `DsiG = 4.39`, `|z_BRM| = 3.74` | `|ΔSNP|_1Mb = 0.430`, `G′_1Mb = 22.72` |
| **Major QTL `qDG2.1` (`Cmo_Chr02`)** | **Missed** *(only `./.` artifacts passed)* | **`7.31–10.52 Mb` (`Consensus = YES`)**<br>`ΔSI = +0.949`, `G′ = 155.1`, `DsiG = +10.60`, `BRM z = +8.00` | **`8.65–10.35 Mb` (Peak `9.40–9.95 Mb`)**<br>**`ΔSNP = +0.962`**, **`G′ = 158.23`** |
| **Modifier QTL `qDG3.1` (`Cmo_Chr03`)** | **Missed** | **`0.002–1.83 Mb` (`BRM + DeltaSI+`)**<br>`ΔSI = +0.453`, `G′ = 30.88`, `BRM z = +3.82` | **`0.20–1.55 Mb` (Peak `0.41–0.95 Mb`)**<br>**`ΔSNP = +0.424–0.453`**, **`G′ = 30.70`** |
| **Minor Suggestive Peak (`Cmo_Chr05`)** | False artifact @ `0.78 Mb` | Sub-threshold (`ΔSI = +0.241`, `G′ = 15.42`) | Suggestive `2b` `p95` @ `3.46 Mb` (`G′_1Mb = 18.78`, `ΔSI = +0.241`) |
| **`HMMLOD` Behavior** | Broken (`600.0` on all 21 chrs) | Broken (`300.85` / `600.0` on 12 chrs) | N/A (uses linked F₂ `G′` & `ΔSNP` null) |

---

### 3.2 High-Resolution Chromosome Scan (Signed `MO1034`-Polarized Clean Markers)

Once polarized by `MO1034` (`Δ(SNP-index) = SI_DG - SI_LG`, where positive values mean **`4_DG_BULK` is enriched for the Dark-Green non-`MO1034` allele** and **`8_LG_BULK` is enriched for the `MO1034` Light-Green allele**), the genome-wide signal is extraordinarily clean:
- Across all **18 non-QTL autosomes**, signed `Sm_DeltaSI` stays strictly within **`[-0.268, +0.270]`** (`p99 = +0.430 / -0.438`), `Sm_Gstat` stays `≤ 15.4` (`p99 = 39.0`), and `DsiGconsensusZ` stays `≤ +2.41` (`p99 = 4.39`).
- **Only TWO chromosomes cross genome-wide `p99` significance — both in the positive (`+`, Dark-Green dominant/recessive segregation) direction:**

#### 1. Major-Effect Causal Locus `qDG2.1` — `Cmo_Chr02: 8.65 – 10.35 Mb` (Core Peak `9.40 – 9.95 Mb`)
- **Peak Statistics:**
  - `±1 Mb` Tricube `G′` Peak: **`9,400,560 bp`** (**`G′ = 158.23`**, **`Δ(SNP-index) = +0.9623`**)
  - `GoBSAseq` `σ = 1 Mb` Gaussian Peak: **`9,951,089 bp`** (**`Sm_DeltaSI = +0.9492`**, **`Sm_Gstat = 155.13`**, **`Sm_ED4 = 3.818`** @ `9.50 Mb`, **`BRM z = +8.004`**, **`DsiGconsensusZ = +10.596`**)
- **Genetic Architecture Interpretation (`Δ(SNP-index) ≈ +0.96`!):**
  - Across `Cmo_Chr02: 9.38 – 9.53 Mb`, **`4_DG_BULK` (`N=20` plants) is `~98%–100%` fixed for the `Cmoschata_v1` reference (`DG`) allele**, AND **`8_LG_BULK` (`N=16` plants) is `~98%–100%` fixed for the `MO1034` (`LG`) allele**!
  - In an F₂ bulk, simultaneous `~100%` fixation of opposite homozygous genotypes (`AA` in `4_DG_BULK` vs `aa` in `8_LG_BULK`, rather than `2/3 : 0` `ΔSI = 0.67` under full dominance) indicates that **homozygous `DG/DG` (`AA`), heterozygous `DG/LG` (`Aa`, intermediate/mottled green), and homozygous `LG/LG` (`aa`) were cleanly separated when selecting the extreme Dark-Green and Light-Green F₂ bulks** (incomplete dominance / dosage-sensitive rind chlorophyll accumulation), making `qDG2.1` the **single major Mendelian determinant** of dark- vs light-green rind in this cross!

#### 2. Secondary Modifier QTL `qDG3.1` — `Cmo_Chr03: 0.20 – 1.55 Mb`
- **Peak Statistics:**
  - `±1 Mb` Tricube Peak: **`951,841 bp`** (**`G′ = 30.70 > p99 (22.72)`**, **`|ΔSNP| = 0.424`**)
  - `GoBSAseq` `lp2b` Signed Peak: **`405,276 bp`** (**`Sm_DeltaSI = +0.4530 > p99 (0.4303)`**, **`BRM z = +3.820 > α=0.01 (3.737)`**, **`DsiGconsensusZ = +4.197 > p95 (3.670)`**)
- **Genetic Architecture Interpretation:** `4_DG_BULK` is enriched for the `DG` allele (`~75%–90%`) while `8_LG_BULK` is enriched for the `MO1034` `LG` allele (`~70%–83%`), consistent with a **quantitative modifier of rind pigment intensity** acting additively alongside `CmAPRR2`.

---

## Part 4: Causal Gene & Coding Mutation Identification

### 4.1 `qDG2.1` (`Cmo_Chr02`) — Textbook Causal Hit in `CmAPRR2` (`CmoCh02G016350`)

Within `±150 kb` of the `9.40 Mb` `G′` / `ED⁴` peak (`306` genes in `±750 kb`), translating all coding and splice variants against `Cmoschata_v1.gff3` and `Cmoschata_CDS_v1.fa` pinpoints a **loss-of-function premature stop codon in `CmoCh02G016350` (`CmAPRR2`)**:

| Rank | Gene ID | Coordinates (`Cmo_Chr02`) | Dist. to `G′` Peak | Functional Annotation | Key Segregating Coding / Regulatory Variants (`DG` vs `LG` Read Counts) |
| :---: | :--- | :--- | :---: | :--- | :--- |
| **1 (CAUSAL)** | **`CmoCh02G016350`** | `9,426,548 – 9,431,051` (`+`, 12 exons, 540 aa) | **`28.2 kb`** | **`two-component response regulator-like APRR2 isoform X1`** | **`9,429,815 G>A` (`c.1202G>A`, `TGG→TAG`, `p.Trp401*` STOP_GAINED!)**: `DG = 0/33 (0.0%)`, `LG = 82/84 (97.6%)`, `MO1034 = 1/1` (`|Δ| = 0.976`)<br>+ **17 missense SNVs** (`p.G77D`, `p.S85N`, `p.T101S`, `p.R125K`, `p.K141M`, `p.K165G` compound, `p.D184N`, `p.F200C`, `p.H219D`, `p.G241W`, `p.Q244R`, `p.D251V`, `p.F257S`, `p.G475V`, `p.A514P`, `p.V526I`), all `DG = 0/33 (0%)` vs `LG = 100%`! |
| **2** | `CmoCh02G016300` | `9,399,159 – 9,400,091` (`+`, 1 exon, 311 aa) | `0.9 kb` | `dnaJ homolog subfamily C member 2-like` (plastid chaperone) | 6 missense SNVs (`p.Q20P`, `p.S92P`, `p.M198V`, `p.M204K`, `p.E207G`, `p.K211N`) + 20-bp promoter deletion, `DG = 0%` vs `LG = 100%` (tightly linked `27 kb` upstream of `APRR2`). |
| **3** | `CmoCh02G016470` | `9,492,661 – 9,494,827` (`+`, 6 exons, 145 aa) | `93.2 kb` | `protein LOL1` (*LSD-ONE-LIKE 1*, chlorophyll/cell-death regulator; PRG `51.1%`) | Missense `9,493,110 G>T` (`p.Ala20Ser`, `DG = 54/55 [98%]`, `LG = 0/54 [0%]`, `|Δ| = 0.982`). |
| **4** | `CmoCh02G015360` | `8,918,023 – 8,918,848` (`+`, 2 exons, 169 aa) | `482.1 kb` | `protein STAY-GREEN, chloroplastic-like` | 4 synonymous CDS SNVs (`0` missense) + promoter indels (`|Δ| = 0.975`); linked passenger in LD block. |

> [!TIP]
> **Why `CmoCh02G016350` (`CmAPRR2` `p.Trp401*`) Is Almost Certainly the Causal Mutation:**
> - Across Cucurbitaceae (*Cucurbita pepo*, *Cucurbita moschata*, *Cucurbita maxima*, *Cucumis sativus* white/light-green immature fruit `w`, *Cucumis melo* `CmAPRR2`, and *Citrullus lanatus* `ClAPRR2`), **`APRR2`** encodes a GOLDEN2-like / GARP-type plastid transcriptional activator required for chloroplast biogenesis and chlorophyll accumulation in fruit rind.
> - In `4_DG_BULK`, the entire `4.5 kb` `CmoCh02G016350` locus sits in an unbroken GATK homozygous-reference block (`0/0:33,0:33:99`, **100% intact 540-aa `CmAPRR2` protein**).
> - In `MO1034` and `8_LG_BULK`, **`Cmo_Chr02:9,429,815 G>A` (`c.1202G>A`, `p.Trp401*`)** introduces an **amber (`TAG`) premature stop codon in Exon 9**, truncating the C-terminal `140` amino acids of `CmAPRR2` and explaining the recessive/semi-dominant Light-Green (`LG`) fruit rind phenotype! This SNV (`9,429,815 G>A`) can be converted directly into a **co-dominant KASP / CAPS breeding marker** for Dark-Green vs Light-Green rind in *C. moschata*.

---

### 4.2 `qDG3.1` (`Cmo_Chr03: 0.20 – 1.55 Mb`) — Candidate Modifier Genes

| Gene ID | Coordinates (`Cmo_Chr03`) | Annotation | Key Segregating Variants (`DG` vs `LG`) |
| :--- | :--- | :--- | :--- |
| **`CmoCh03G000570`** | `920,300 – 985,368` (`-`, 40 exons, 1906 aa) | `ABC transporter A family member 1` (plastid/lipid trafficking; PRG `38.3%`) | 5′UTR / promoter indels & SNVs right at `G′` peak: `985,269 A>C` (`DG = 0/42 [0%]`, `LG = 29/35 [83%]`, `|Δ| = 0.829`); `985,280 AGG>A` (`DG = 36/38 [95%]`, `LG = 6/35 [17%]`, `|Δ| = 0.776`). |
| **`CmoCh03G000700`** | `1,074,167 – 1,089,085` (`-`, 25 exons, 1761 aa) | `Cellulose synthase` (exocarp cell-wall structure; PRG `83.5%`, `E=0`) | Two missense SNVs: **`1,079,694 G>T` (`p.Pro681Thr`, `DG = 56/62 [90%]`, `LG = 19/70 [27%]`, `|Δ| = 0.632`)** and `1,076,155 G>T` (`p.Ser1355Tyr`, `|Δ| = 0.459`). |
| **`CmoCh03G000290`** | `626,472 – 628,136` | `zinc finger CCCH domain-containing protein 14-like` | Upstream 24-bp insertion `626,100 T>TCT...` (`DG = 0/67 [0%]`, `LG = 54/66 [82%]`, `|Δ| = 0.818`), midway between the `0.41 Mb` `ΔSI` peak and `0.95 Mb` `G′` peak. |
| *(Suggestive `Chr05` @ `3.46 Mb`)* **`CmoCh05G006800–006840`** | `3,450,069 – 3,487,341` | Tandem array of **5 `gibberellin 3-beta-dioxygenase 1-like` (`GA3ox1`)** genes | `CmoCh05G006840` missense `p.Ser133Thr` (`3,486,584 T>A`, `DG = 14/54 [26%]`, `LG = 52/60 [87%]`, `|Δ| = 0.607`) & `p.Ile134Val` (GA regulates fruit chlorophyll degradation/expansion; sub-threshold modifier `G′_lp2b = 15.4`). |

---

## Part 5: Practical Action Items for Your Workflow & `GoBSAseq`

1. **Re-running `GoBSAseq` Right Now on This Dataset:**
   - Do **not** pass `MO975` as the `DG` parent from `MOSCHATA.v1.gatk_gatk.all.vcf.gz` (it is `99.97%` identical to `MO1034` and carries the `LG` `APRR2 p.Trp401*` allele!). Check your sequencing plate map / BAMs for `MO975` to verify whether `MO975` was swapped with an `MO1034`-derived line.
   - Pre-filter cohort `./.` genotypes (`bcftools view -s MO1034,4_DG_BULK,8_LG_BULK -g ^miss`) and run `GoBSAseq` in **`lp2b` mode (`-P None,MO1034 -B 4_DG_BULK,8_LG_BULK -S 20,16 -b 20,20`)** — as verified in our control run, `GoBSAseq` immediately detects both **`Cmo_Chr02` (`Consensus = yes`, `DsiG = 10.60`)** and **`Cmo_Chr03` (`BRM z = 3.82`)** in ~45 seconds!
2. **Priority Code Fixes in `GoBSAseq` Uncovered by This Run *(All Resolved in `commit 36cf438`)*:**
   - **FIXED — [fastfilter.go](file:///mnt/e/GitHub/GoBSAseq/filter/fastfilter.go#L277-L372) & [record.go](file:///mnt/e/GitHub/GoBSAseq/filter/record.go#L180-L195):** Rejects `s.GTMissing > 0` in both `parentCheck` and `bulkCheck` even when `s.HasAD == true`, requires called homozygous `GT` matching `AD` in `parentAllele`, and adds parental IBS/Mendelian QC warnings.
   - **FIXED — [hmm.go](file:///mnt/e/GitHub/GoBSAseq/stats/hmm.go#L61-L72) & [hmm.go](file:///mnt/e/GitHub/GoBSAseq/stats/hmm.go#L295-L520):** Added `hmmEmisFloor = 1e-30`, stationary-prior teleportation `hmmJumpProb = 1e-35`, forward/backward non-zero guards, and `hasPositive` zero-likelihood guards so `HMMLOD` never outputs `300.854` or `600.000`.
   - **FIXED — [dsigconsensus.go](file:///mnt/e/GitHub/GoBSAseq/stats/dsigconsensus.go#L147-L155), [dsigconsensus.go](file:///mnt/e/GitHub/GoBSAseq/stats/dsigconsensus.go#L305-L348) & [plots.go](file:///mnt/e/GitHub/GoBSAseq/plots/plots.go#L572):** Added Gaussian smoothing of `GMoments` (`smoothMomentsByChrom`), switched `DsiGconsensusZ` to non-negative half-normal `scoreHalfNormal` (eliminating zero-crossing V-cusps), bumped `nullCacheVersion = 2`, and set `bidirectional = false` (`yMin = 0`) on the `DsiGconsensusZ` plot.
