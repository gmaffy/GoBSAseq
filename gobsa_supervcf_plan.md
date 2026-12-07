# Plan: super VCF input for GoBSAseq

**Date:** 2026-12-07
**Goal:** let `-V` take a genome-whisperer super VCF (`*_SUPER_VCF.tsv`, made with `--bsaseq` so it has per-sample AD), skip GoBSAseq's GATK hard filter (the super VCF is already hard-filtered), run only the BSA filter gate, and rank QTL genes straight from the super VCF instead of re-running SnpEff and rebuilding a super VCF.

**Prerequisite:** release the pending `genome-whisperer` change (`LoadReference` / `Options.Reference`, audit item P0 1a) and bump `go.mod`, so this work starts from a build that does not need `go.work`.

---

## 1. What a super VCF is

`genome-whisperer CreateSuperVcf --bsaseq` (or `VariantAnnotation --bsaseq`) runs the variant pipeline with its hard filter, then SnpEff, and writes:

* `<stem>.snpEff.vcf.gz` (+ `.tbi`): the annotated VCF.
* `<stem>.snpEff_EFF.tsv`, enriched into `<stem>.snpEff_EFF_SUPER_VCF.tsv`: **the super VCF**.

The super VCF is a TSV with one row per VCF record (`annotation.streamSnpEffOneFile` → `utils.StreamVCFToBGZFAndTable`, `annotation.annotateSuperVcfFile`):

| Columns | Content |
| :--- | :--- |
| `CHROM POS REF ALT QUAL TYPE` | `ALT` is the raw field (`C,G` for a multi-allelic record) |
| `EFF` | only when the VCF declares `INFO/EFF` (usually absent) |
| per sample: `S.GT S.AD S.DP S.GQ` | `GT` **decoded to bases** (`A/G`, `G\|G`, `./.`); `AD`/`DP`/`GQ` raw, missing written as `NA`. Without `--bsaseq` only `S.GT` |
| `SNPEFF_ALLELE SNPEFF_EFFECT SNPEff_IMPACT … SNPEFF_TRANSCRIPT_ID SNPEFF_EXON_RANK ERRORS WARNINGS` | the record's primary `ANN` entry |
| `PercIdent MATCH_LEN/QLEN Eval Description` | PRG hit and gene description joined by gene |

Only `PASS`/`.` records are written (`VariantsToTableOptions.IncludeFiltered` is false). There is no `INFO` (QD, FS, SOR, MQ, rank sums), `FILTER`, `PL` or `FORMAT`. So GoBSAseq **cannot** re-run the GATK hard filter on a super VCF; it has to trust the upstream one.

---

## 2. Design

```
-V x_SUPER_VCF.tsv[.gz]   (format detected from the first line, not the extension)
  │
  ├─ Step 0  ReadInputHeader → samples from <S>.GT columns; selected samples must have <S>.AD
  ├─ Step 1  BSA gate only: each row becomes a minimal VCF line in the filter workers
  │          (CHROM POS . REF ALT QUAL PASS . GT:AD:DP:GQ <samples>); hard filter off
  ├─ Steps 2–9 unchanged
  └─ Step 10 one pass over the super VCF (through its index when bgzipped + tabixed):
             rows in QTLs ± 2 kb that pass candidateCheck → gene_space/…qtl_candidates_SUPER_VCF.tsv
             + bulk counts → GeneSpace ranks genes from that table (no SnpEff, no new super VCF)
```

**Key decision: convert rows to VCF lines inside the filter, rather than writing a second filter for TSVs.** `Filterer.processLine` ([filter/fastfilter.go](filter/fastfilter.go#L642)) already does everything the BSA gate needs: biallelic views, multi-allelic splitting, the BSA gate, parent QC, the rejection report, BGZF + `.tbi` output. A per-line adapter called at the top of `processLine` keeps all of that, and it runs in the parallel workers, so conversion is not serialised in the reader. A separate TSV filter would duplicate about 1,000 lines that would then drift apart.

---

## 3. Changes by phase

### Phase 1: super VCF reader (`filter/supervcf.go`, new)

* `type superVCF struct` holds the column layout: `chrom, pos, ref, alt, qual` indices; per sample the `gt, ad, dp, gq` column indices (−1 if absent); sample names; total columns.
* `func sniffFormat(path) (Format, error)`: reads the first line (BOM stripped). `##fileformat` or `#CHROM` means VCF; `CHROM\tPOS\tREF\tALT` means super VCF. Handles plain, gzip and bgzip input via the existing `openVCFStream` decompression.
* `func readSuperVCFHeader(br) (*Header, *superVCF, error)`: parses the header row, then builds a synthetic `Header`:
  * `Samples` = the `<S>.GT` names, so `keepIndices` keep their meaning.
  * `Formats`: `GT` (Number=1), `AD` (Number=**R**, needed for the AD re-indexing in `appendSplitRecord`), `DP` and `GQ` (Number=1).
  * `Meta`: `##fileformat=VCFv4.2` and `##GoBSAseqInput=superVCF,file=<base name>`.
* `func (s *superVCF) appendVCFLine(dst, row []byte, keep map[int]bool) []byte`: writes `CHROM POS . REF ALT QUAL PASS . GT:AD:DP:GQ`, then one field per sample:
  * kept samples: `GT` mapped from bases back to allele indices. A token equal to `REF` is 0, equal to the i-th ALT is i, and `.` is `.`. `*` maps to its ALT index. The `/`/`|` separator and ploidy are kept.
  * `AD`/`DP`/`GQ`: `NA` becomes `.`.
  * samples that are not kept: `.`, so large cohort tables stay cheap.
  * a GT token that matches no allele is written as `.` and counted. Warn if more than 0.1% of rows have one.
* `QUAL`: `NA`/`.` is written as `.`.

### Phase 2: filter integration (`filter/fastfilter.go`, `filter/vcfheader.go`, `filter/regions.go`)

* `openInput(path) (br, closeFn, *Header, adapter, error)` replaces the `openVCFStream` + `ParseHeader` pair in `HardFilterVcf` ([L942](filter/fastfilter.go#L942)), `ExtractCandidateVCF` and `ReadVCFHeader`. `adapter` is nil for a VCF.
* `Filterer.adapt` is the per-line converter. At the top of `processLine`, a non-nil adapter converts the line into `ws.conv` (a per-worker buffer), and the rest runs unchanged.
* **Hard filter off:** add `HardFilterConfig.Skip`. `hardPass` returns true when it is set. For a super VCF, `HardFilterVcf` sets it and `reportActiveFilters` prints "Hard filtering skipped: the super VCF was hard-filtered by genome-whisperer". The rejection report then shows only BSA-gate rules.
* The output name stays `stats/GoBSAseq.<mode>.hardfiltered.vcf.gz`, which is still true because the input was hard-filtered upstream. It is a minimal VCF (`GT:AD:DP:GQ`, `INFO=.`) carrying the `##GoBSAseqInput` line. `lowqual.vcf.gz` then holds the BSA-gate rejects.
* **Tabix for TSVs** (`openTabixRegions`, [filter/regions.go](filter/regions.go#L34)): today the header is every leading `#` line. Instead take the first `idx.Skip` lines plus `MetaChar` lines, so a super VCF indexed with `tabix -s1 -b2 -e2 -S1 x.tsv.gz` is read through its index too.

### Phase 3: run and CLI (`run/run.go`, `cmd/root.go`, `utils/config.go`)

* `Run` ([run/run.go](run/run.go#L692-L697)): replace the `.vcf`/`.vcf.gz` suffix check with `filter.ReadInputHeader(cfg.VCF)`, which returns the header and format. Set `cfg.InputFormat` (new field: `"vcf"` or `"supervcf"`).
* Fail before Step 1 when:
  * a selected sample has no `<S>.AD` column ("super VCF lacks AD for HB: recreate it with `genome-whisperer CreateSuperVcf --bsaseq`");
  * BAM or reads inputs are also given (as with `-V` today).
* Gene-space prerequisites (`missingGeneSpaceParams`/`validateGeneSpaceSetup`, [run/run.go](run/run.go#L53-L83)): for a super VCF only `--gff` is required.
  * If the table has `SNPEFF_EFFECT` and `SNPEFF_IMPACT` (case-insensitive), `--snpEffDB` is not needed and is ignored with a note.
  * If it lacks them: with `--snpEffDB` set, fall back to annotating candidates (Phase 4); without it, warn at startup that gene space will be skipped.
* Log once at Step 1 which hard filter the input carries ("super VCF: hard-filtered upstream, GoBSAseq hard-filter flags ignored"). Warn if any `--max-*`/`--min-*` hard-filter flag was set explicitly.
* No new flag: `-V` takes either format, and `--config` `variant:` too.

### Phase 4: gene space from the super VCF (`filter/`, `genespace/`, `run/run.go`)

* `filter.ExtractSuperVCFCandidates(cfg, mode, idxs, regions, outTSV) (map[SiteKey]SiteCounts, error)` makes one pass over the super VCF (indexed when possible). For each row overlapping a region (QTLs ± 2 kb from `genespace.Regions`):
  1. convert it with the adapter;
  2. apply `candidateCheck` (the same relaxed check as for VCF input, which removes rows monomorphic in the BSA samples; these are common in cohort tables);
  3. write the **original row** to `gene_space/GoBSAseq.<mode>.qtl_candidates_SUPER_VCF.tsv` (header copied);
  4. record `SiteCounts` keyed by `CHROM POS REF ALT` (the whole ALT field, as the table and tester use).

  This shares the region, check and count code with `ExtractCandidateVCF`. Factor the per-record body into `candidateRecord(cols, ws) (pass bool, sc SiteCounts)` and keep two writers: VCF records for VCF input, TSV rows for super VCF input.
* `genespace.Input.Table`: a pre-annotated variant table. When it is set, `Run` ([genespace/genespace.go](genespace/genespace.go#L110-L153)) skips `annotation.CreateSuperVcf` and calls `score(in, in.Table, jobs)` directly. The subset table is small, so the per-interval scans inside `GeneSpace.readVariants` stay cheap even when the input super VCF is genome-wide.
* Step 10 ([run/run.go](run/run.go#L460-L490)) picks the path:
  * **VCF input:** `ExtractCandidateVCF` → SnpEff → rank (unchanged).
  * **Annotated super VCF:** `ExtractSuperVCFCandidates` → rank from the subset table.
  * **Super VCF without SnpEff columns and with `--snpEffDB`:** `ExtractCandidateVCF` over the adapter stream, which writes a minimal candidate VCF → SnpEff → rank.
* Descriptions and PRG: `GeneSpace` scores them from `--gene-descriptions`/`--prg`, not from table columns. The table's PRG columns lack subject coverage and alignment length, so the `--prg` file stays the source for PRG scoring. Optional upstream follow-up: let `GeneSpace` fall back to the table's `Description` column when no description file is given.

### Phase 5: docs

* README: an "Input" section on the two formats. Make the super VCF with `--bsaseq`, and preferably with `--light-filtering`, because MQRankSum/ReadPosRankSum misbehave near fixation in pooled bulks and GoBSAseq cannot undo upstream filtering. Also cover what is skipped, the outputs, and tabix-indexing a bgzipped super VCF (`tabix -s1 -b2 -e2 -S1`).
* Audit: add the input path to Stages 0, 1 and 10.

---

## 4. Behaviour compared with VCF input

| Aspect | VCF | Super VCF |
| :--- | :--- | :--- |
| Hard filter (QUAL, QD, FS, SOR, MQ, rank sums) | GoBSAseq, from flags | done upstream; flags ignored |
| FILTER ≠ PASS | rejected | not present (table holds PASS only) |
| BSA gate, splitting, parent QC | yes | identical (same code) |
| `./.` bulk rescue | informative PL or GQ > 0 | GQ > 0 only (no PL); otherwise `--allow-missing-bulk-gt` |
| `--min-GQ` (parents) | GQ | GQ column |
| Gene-space candidates | re-read input, SnpEff, new table | rows copied from the super VCF; no SnpEff |
| Annotation per record | all ANN entries (SnpEff on candidates) | primary ANN entry chosen upstream |
| Passes over the input | filter + gene space | same (gene space indexed if `.tbi`) |

---

## 5. Edge cases and risks

* **GT decoding:** alleles are matched by exact string, so a case or normalisation mismatch becomes missing and is counted (Phase 1). Haploid and phased calls keep their shape.
* **Cohort tables:** hundreds of samples make rows long. Only kept samples are parsed. Rows monomorphic in the BSA samples drop at the BSA gate and at `candidateCheck`.
* **Upstream `IncludeFiltered` tables** would contain failing records with no FILTER column to detect them. Document that the default table is required.
* **Tabix on TSV:** `-e2` sets the end to POS, so a deletion starting just before a region is missed by the index lookup. The ± 2 kb padding covers it in practice.
* **Plain gzip** `.tsv.gz` decompresses on one thread. Recommend bgzip.
* **Multi-allelic rows:** the ALT field is kept whole, and counts and table rows share the key. The tester already scores each ALT.
* **Null cache:** the key is built from markers, depths and settings, so it is unaffected. A super VCF and its source VCF give the same markers and can share a cache.

---

## 6. Tests

* `filter`:
  * `TestSuperVCFHeader`: samples, BOM, AD present or missing, `EFF` and annotation columns ignored.
  * `TestSuperVCFLine`: SNP, indel, multi-ALT, `*`, phased, haploid, `./.`, `NA` fields, non-kept placeholders, unmatched-token counter.
* `filter` equivalence, the main guarantee: build a VCF, convert it with genome-whisperer's own `utils.VariantsToTableFile(..., {BSAseq: true})`, then run `HardFilterVcf` on both (VCF with `Skip` set, no PL). The `[]Site` and rejection counts must be identical. Same for `ExtractSuperVCFCandidates` against `ExtractCandidateVCF`: identical counts, and the subset rows equal to the source rows. Run both indexed and streamed.
* `genespace`: `Run` with `Table` set ranks genes without calling SnpEff (extends `TestScore`).
* `run`:
  * `TestRunEndToEndSuperVCF`: the simulated F2 from `run/e2e_test.go`, converted to a super VCF, gives the same `final.qtl.tsv` as the VCF run.
  * A missing-AD table fails with the `--bsaseq` hint.
* `cmd`: `-V` with a `.tsv` through `--config`.

---

## 7. Decisions (recommendation first)

1. **Input selection:** auto-detect from the content of `-V`. Alternative: a separate `--super-vcf` flag.
2. **Filtered-marker output name:** keep `hardfiltered.vcf.gz` for both formats. Alternative: `bsafiltered.vcf.gz` for super VCF input.
3. **Super VCF without SnpEff columns:** annotate candidates when `--snpEffDB` is given, otherwise skip gene space with a startup warning. Alternative: always require an annotated table.
4. **Hard-filter flags with a super VCF:** ignore them with a warning. Alternative: reject them as an error.
5. **QUAL:** do not filter on it, as requested, even though the column is present. Alternative: apply `--min-QUAL-*` because QUAL is available.

---

## 8. Order and size

Phase 1 → 2 → 3 make QTL calling work on super VCFs and can ship alone. Phase 4 adds gene space, and Phase 5 the docs.

| Phase | Code | Tests |
| :--- | :--- | :--- |
| 1. Reader | ~200 lines | ~150 |
| 2. Filter integration | ~80 | ~120 (equivalence) |
| 3. Run/CLI | ~80 | ~60 |
| 4. Gene space | ~150 | ~150 |
| 5. Docs | README section | E2E ~60 |

**Out of scope:** BAM input producing a super VCF (`variants.RunPipeline` + `annotation.CreateSuperVcfWithInputs`) and then taking this path. It is a natural follow-up once Phase 4 lands.
