// Package genespace ranks the genes in GoBSAseq's QTLs as candidates with
// genome-whisperer's GeneSpace. SnpEff annotates the QTL candidate VCF
// (filter.ExtractCandidateVCF) and each variant is scored on the bulks' read
// counts against the smoothed QTL signal (bulkTester), not on genotype calls,
// which cannot describe pooled bulks.
package genespace

import (
	"fmt"
	"os"
	"path/filepath"
	"slices"

	"github.com/fatih/color"
	"github.com/gmaffy/GoBSAseq/filter"
	"github.com/gmaffy/GoBSAseq/stats"
	"github.com/gmaffy/GoBSAseq/utils"
	"github.com/gmaffy/genome-whisperer/annotation"
	gw "github.com/gmaffy/genome-whisperer/genespace"
)

// DefaultMinConcordance is the concordance a variant needs to count when
// AnalysisConfig.MinConcordance is 0; PromoterLength is the upstream window
// attributed to a gene. Both match genome-whisperer's GeneSpace defaults.
const (
	DefaultMinConcordance = 0.9
	PromoterLength        = 2000
)

// Interval is one QTL handed to gene-space analysis. Direction is
// stats.FinalQTL.Direction: "+", "−", "mixed" or "none".
type Interval struct {
	Chrom       string
	Start, Stop int
	Direction   string
}

// Input is what gene-space analysis needs from a GoBSAseq run.
type Input struct {
	Cfg  utils.AnalysisConfig
	Mode string // BSA mode: 2p2b, hplb, …
	// VCF holds the QTL candidate variants and Counts their samples' counts
	// (filter.ExtractCandidateVCF). Without counts, variants are scored on
	// genotype concordance.
	VCF        string
	Counts     map[filter.SiteKey]filter.SiteCounts
	Smoothed   []stats.SmoothedStats
	Thresholds stats.Thresholds
	// OneBulkP0 is the one-bulk null frequency of the high-parent allele
	// where it is REF and where it is ALT (stats.OneBulkP0); zero values fall
	// back to the population's expected frequency.
	OneBulkP0 [2]float64
}

// Intervals returns the consensus final QTLs: their core (all methods above
// threshold), or their span when span is set. Loci with partial support are
// left out.
func Intervals(qtls []stats.FinalQTL, span bool) []Interval {
	var ivs []Interval
	for _, q := range qtls {
		if !q.Consensus {
			continue
		}
		start, stop := q.Start, q.Stop
		if span {
			start, stop = q.SpanStart, q.SpanStop
		}
		ivs = append(ivs, Interval{Chrom: q.Chrom, Start: int(start), Stop: int(stop), Direction: q.Direction})
	}
	return ivs
}

// Regions returns the VCF regions gene-space analysis reads for the
// intervals: each widened by PromoterLength, so the promoters of genes at the
// edges are included.
func Regions(ivs []Interval) []filter.Region {
	regs := make([]filter.Region, len(ivs))
	for i, iv := range ivs {
		regs[i] = filter.Region{Chrom: iv.Chrom, Start: int64(max(1, iv.Start-PromoterLength)), Stop: int64(iv.Stop + PromoterLength)}
	}
	return regs
}

// job is an interval with the sample groups its direction gives.
type job struct {
	iv       Interval
	res, sus []string
}

// plan pairs each interval with its sample groups, skipping those the mode
// cannot contrast.
func plan(in Input, ivs []Interval) []job {
	var jobs []job
	for _, iv := range ivs {
		res, sus := gtLines(in.Cfg, in.Mode, iv.Direction)
		if len(res) == 0 || len(sus) == 0 {
			color.Yellow("  Skipping %s:%d-%d (direction %s): %s has no contrasting sample group (res=%v sus=%v)",
				iv.Chrom, iv.Start, iv.Stop, iv.Direction, in.Mode, res, sus)
			continue
		}
		jobs = append(jobs, job{iv, res, sus})
	}
	return jobs
}

// Run annotates in.VCF with SnpEff and ranks the genes of each interval,
// writing GeneSpace_<chrom>_<start>-<stop>.xlsx/.tsv under
// <OutputDir>/gene_space. SnpEffDB and the GFF are required; the gene
// descriptions and PRG table are optional.
func Run(in Input, ivs []Interval) error {
	color.Cyan("\n============================= Gene space analysis (%s) ==============================\n", in.Mode)
	if in.Cfg.SnpEffDB == "" || in.Cfg.Gff == "" {
		color.Yellow("Skipping gene space analysis: --snpEffDB and --gff are required.")
		return nil
	}
	jobs := plan(in, ivs)
	if len(jobs) == 0 {
		color.Yellow("Skipping gene space analysis: no interval has a high- and a low-phenotype sample group.")
		return nil
	}

	color.Green("Step 1: Annotating variants with SnpEff ...")
	err, tables := annotation.CreateSuperVcf([]string{in.VCF}, in.Cfg.SnpEffDB, true, in.Cfg.GeneDesc, in.Cfg.Prg)
	if err != nil {
		return fmt.Errorf("gene space: SnpEff annotation: %w", err)
	}
	if len(tables) == 0 {
		return fmt.Errorf("gene space: SnpEff produced no annotated table")
	}
	color.Green("SnpEff annotation complete: %v", tables)

	color.Cyan("Step 2: Ranking the genes of %d interval(s) ...", len(jobs))
	for _, r := range score(in, tables[0], jobs) {
		iv := r.iv
		if r.err != nil {
			// One failed interval does not stop the others.
			color.Red("  gene space analysis failed for %s:%d-%d: %v", iv.Chrom, iv.Start, iv.Stop, r.err)
			continue
		}
		color.Green("  %s:%d-%d: %d gene(s) ranked: %s", iv.Chrom, iv.Start, iv.Stop, len(r.rows), r.report)
	}
	color.Green("Gene space analysis complete.")
	return nil
}

// scored is one interval's gene ranking.
type scored struct {
	iv     Interval
	rows   []gw.GeneSpaceRow
	report string
	err    error
}

// score ranks the genes of each job's interval from the annotated variant
// table. The GFF, descriptions and PRG table are read once for all jobs.
func score(in Input, table string, jobs []job) []scored {
	outDir := filepath.Join(in.Cfg.OutputDir, "gene_space")
	out := make([]scored, len(jobs))
	for i, j := range jobs {
		out[i].iv = j.iv
	}
	if err := os.MkdirAll(outDir, 0775); err != nil {
		for i := range out {
			out[i].err = err
		}
		return out
	}
	ref, err := gw.LoadReference(in.Cfg.Gff, in.Cfg.GeneDesc, in.Cfg.Prg)
	if err != nil {
		for i := range out {
			out[i].err = err
		}
		return out
	}
	minConc := in.Cfg.MinConcordance
	if minConc == 0 {
		minConc = DefaultMinConcordance
	}
	tester := newTester(in)
	for i, j := range jobs {
		color.Blue("  Interval: %s:%d-%d (direction %s)  res=%v  sus=%v", j.iv.Chrom, j.iv.Start, j.iv.Stop, j.iv.Direction, j.res, j.sus)
		out[i].rows, out[i].report, out[i].err = gw.GeneSpace(gw.Options{
			Reference:      ref,
			VariantTable:   table,
			Chrom:          j.iv.Chrom,
			Start:          j.iv.Start,
			Stop:           j.iv.Stop,
			ResLines:       j.res,
			SusLines:       j.sus,
			OutDir:         outDir,
			Trait:          in.Cfg.Trait,
			MinConcordance: minConc,
			PromoterLength: PromoterLength,
			Tester:         tester,
		})
	}
	return out
}

// newTester returns the read-count VariantTester, or nil (genotype
// concordance) when there are no counts or tracks to score against.
func newTester(in Input) gw.VariantTester {
	if len(in.Counts) == 0 || len(in.Smoothed) == 0 {
		color.Yellow("No bulk read counts or smoothed tracks; gene space uses genotype concordance.")
		return nil
	}
	t, err := newBulkTester(in)
	if err != nil {
		color.Yellow("Bulk read-count scoring unavailable (%v); gene space uses genotype concordance.", err)
		return nil
	}
	color.Blue("  Scoring %d candidate site(s) on bulk read counts (concordance = P(variant tracks the QTL signal)).", len(in.Counts))
	return t.test
}

// gtCol returns the VariantsToTable genotype column name for a VCF sample.
func gtCol(sample string) string {
	if sample == "" || sample == "None" {
		return ""
	}
	return sample + ".GT"
}

func nonEmptyGTCols(names ...string) []string {
	var cols []string
	for _, name := range names {
		if col := gtCol(name); col != "" {
			cols = append(cols, col)
		}
	}
	return cols
}

// modeSamples returns the high/low parent and bulk sample names bsaType uses,
// "" for a role it lacks. Mode names are <parents><bulks>: parents "", "2p",
// "hp" or "lp"; bulks "2b", "hb" or "lb". ok is false for an unknown mode.
func modeSamples(cfg utils.AnalysisConfig, bsaType string) (hp, lp, hb, lb string, ok bool) {
	if len(bsaType) != 2 && len(bsaType) != 4 {
		return
	}
	parents, bulks := bsaType[:len(bsaType)-2], bsaType[len(bsaType)-2:]
	if !slices.Contains([]string{"", "2p", "hp", "lp"}, parents) || !slices.Contains([]string{"2b", "hb", "lb"}, bulks) {
		return
	}
	if parents == "2p" || parents == "hp" {
		hp = cfg.HighParentName
	}
	if parents == "2p" || parents == "lp" {
		lp = cfg.LowParentName
	}
	if bulks == "2b" || bulks == "hb" {
		hb = cfg.HighBulkName
	}
	if bulks == "2b" || bulks == "lb" {
		lb = cfg.LowBulkName
	}
	return hp, lp, hb, lb, true
}

// gtLines splits the samples into the groups whose genotypes the causal
// variant should separate: res carries the high-phenotype allele, sus the
// low-phenotype allele. The high bulk is always in res and the low bulk in
// sus. Parents follow the QTL's direction: at an ordinary locus the high
// parent joins res and the low parent sus; at a transgressive locus (the high
// bulk carries the low parent's allele, or the low bulk the high parent's)
// the parents swap. "mixed" and "none" are treated as ordinary.
//
// A mode with only one side of the contrast (hphb, lplb, and hplb/lphb at
// transgressive loci) returns an empty group.
func gtLines(cfg utils.AnalysisConfig, bsaType, direction string) (res, sus []string) {
	hp, lp, hb, lb, ok := modeSamples(cfg, bsaType)
	if !ok {
		return nil, nil
	}
	// Direction is the sign of ΔSI, or of AFDev (bulk SI − p0) in one-bulk
	// modes, so a low-bulk-only mode's ordinary QTL is "−" and its
	// transgressive one "+".
	transgressive := direction == "−"
	if hb == "" {
		transgressive = direction == "+"
	}
	if transgressive {
		hp, lp = lp, hp
	}
	return nonEmptyGTCols(hp, hb), nonEmptyGTCols(lp, lb)
}
