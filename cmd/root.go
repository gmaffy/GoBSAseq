/*
Copyright © 2026 Godwin Mafireyi <mafireyi@gmail.com>
*/
package cmd

import (
	"bufio"
	"fmt"
	"os"
	"strconv"
	"strings"

	"github.com/fatih/color"
	"github.com/gmaffy/GoBSAseq/run"
	"github.com/gmaffy/GoBSAseq/utils"
	"github.com/gmaffy/genome-whisperer/genespace"
	"github.com/spf13/cobra"
	"github.com/spf13/pflag"
)

// rootCmd represents the base command when called without any subcommands
var rootCmd = &cobra.Command{
	Use:   "GoBSAseq",
	Short: "Pipeline for BSAseq analysis implemented in Go",
	Long:  `Pipeline for BSAseq analysis implemented in Go.`,
	// Errors are reported once, by Execute, and are not usage errors.
	SilenceUsage:  true,
	SilenceErrors: true,
	RunE: func(cmd *cobra.Command, args []string) error {
		flags := cmd.Flags()
		if path, _ := flags.GetString("config"); path != "" {
			if err := applyConfigFile(flags, path); err != nil {
				return err
			}
		}
		cfg, hf, err := configFromFlags(flags)
		if err != nil {
			return err
		}
		if cfg.OutputDir, err = utils.CreateResultsDir(cfg.OutputDir); err != nil {
			return err
		}
		return run.Run(&cfg, hf)
	},
}

// Config-file keys that are not flag names. The template's sample keys fill
// one side of a pair flag; *Reads keys take "fwd rev [sample name]".
var (
	configAliases = map[string]string{
		"Reference": "reference",
		"VCF":       "variant",
		"OutputDir": "out",
		"proteins":  "protein",
	}
	configPairKeys = map[string]struct {
		flag string
		side int
	}{
		"HighParentBam": {"parents-bams", 0}, "LowParentBam": {"parents-bams", 1},
		"HighBulkBam": {"bulks-bams", 0}, "LowBulkBam": {"bulks-bams", 1},
		"HighParent": {"parents", 0}, "LowParent": {"parents", 1},
		"HighBulk": {"bulks", 0}, "LowBulk": {"bulks", 1},
	}
	configReadsKeys = map[string]struct {
		reads, names string
		side         int
	}{
		"HighParentReads": {"hp-reads", "parents", 0}, "LowParentReads": {"lp-reads", "parents", 1},
		"HighBulkReads": {"hb-reads", "bulks", 0}, "LowBulkReads": {"lb-reads", "bulks", 1},
	}
)

// applyConfigFile sets flags from a config file (CreateTemplate). Each line is
// "key: value": key is a flag's long name (bulk-sizes, population, …) or one
// of the template's sample keys (HighParentBam, LowBulkReads, …). Blank lines,
// # comments and unfilled <placeholder> values are ignored. A flag given on the
// command line overrides the file.
func applyConfigFile(flags *pflag.FlagSet, path string) error {
	f, err := os.Open(path)
	if err != nil {
		return fmt.Errorf("--config: %w", err)
	}
	defer f.Close()

	values := map[string]string{} // flag → value
	pairs := map[string]*[2]string{}
	setPair := func(flag string, side int, v string) {
		if pairs[flag] == nil {
			pairs[flag] = &[2]string{}
		}
		pairs[flag][side] = v
	}
	sc := bufio.NewScanner(f)
	for n := 1; sc.Scan(); n++ {
		line := strings.TrimSpace(sc.Text())
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		key, value, ok := strings.Cut(line, ":")
		if !ok {
			return fmt.Errorf("--config %s:%d: expected \"key: value\", got %q", path, n, line)
		}
		key, value = strings.TrimSpace(key), strings.TrimSpace(value)
		if value == "" || strings.HasPrefix(value, "<") && strings.HasSuffix(value, ">") {
			continue
		}
		if p, ok := configPairKeys[key]; ok {
			setPair(p.flag, p.side, value)
			continue
		}
		if r, ok := configReadsKeys[key]; ok {
			fs := strings.Fields(value)
			if len(fs) != 2 && len(fs) != 3 {
				return fmt.Errorf("--config %s:%d: %s wants \"fwd.fq rev.fq [sample name]\", got %q", path, n, key, value)
			}
			values[r.reads] = fs[0] + "," + fs[1]
			if len(fs) == 3 {
				setPair(r.names, r.side, fs[2])
			}
			continue
		}
		if a, ok := configAliases[key]; ok {
			key = a
		}
		if key == "config" || flags.Lookup(key) == nil {
			return fmt.Errorf("--config %s:%d: unknown key %q", path, n, key)
		}
		values[key] = value
	}
	if err := sc.Err(); err != nil {
		return fmt.Errorf("--config %s: %w", path, err)
	}
	for flag, p := range pairs {
		if _, ok := values[flag]; ok {
			return fmt.Errorf("--config %s: %s is given both directly and by its per-sample keys", path, flag)
		}
		values[flag] = p[0] + "," + p[1]
	}
	for flag, v := range values {
		if flags.Changed(flag) {
			continue // the command line wins
		}
		if err := flags.Set(flag, v); err != nil {
			return fmt.Errorf("--config %s: %s: %w", path, flag, err)
		}
	}
	return nil
}

// configFromFlags builds the run configuration from parsed flags. OutputDir is
// the --out value; the caller creates the results directory under it.
func configFromFlags(flags *pflag.FlagSet) (utils.AnalysisConfig, utils.HardFilterConfig, error) {
	str := func(name string) string { v, _ := flags.GetString(name); return v }
	num := func(name string) float64 { v, _ := flags.GetFloat64(name); return v }
	boolean := func(name string) bool { v, _ := flags.GetBool(name); return v }
	integer := func(name string) int { v, _ := flags.GetInt(name); return v }
	fail := func(format string, a ...any) (utils.AnalysisConfig, utils.HardFilterConfig, error) {
		return utils.AnalysisConfig{}, utils.HardFilterConfig{}, fmt.Errorf(format, a...)
	}

	pathPair := func(name string) (string, string) {
		a, b, _ := strings.Cut(str(name), ",")
		return strings.TrimSpace(a), strings.TrimSpace(b)
	}
	hpBam, lpBam := pathPair("parents-bams")
	hbBam, lbBam := pathPair("bulks-bams")
	hpFwd, hpRev := pathPair("hp-reads")
	lpFwd, lpRev := pathPair("lp-reads")
	hbFwd, hbRev := pathPair("hb-reads")
	lbFwd, lbRev := pathPair("lb-reads")

	highParent, lowParent, err := parseSamplePair(str("parents"))
	if err != nil {
		return fail("--parents: %v", err)
	}
	highBulk, lowBulk, err := parseSamplePair(str("bulks"))
	if err != nil {
		return fail("--bulks: %v", err)
	}

	var ints [5][2]int
	for i, f := range []struct {
		name     string
		optional bool
	}{{"bulks-depth", false}, {"parents-depth", false}, {"bulk-sizes", false}, {"bulks-max-depth", true}, {"parents-max-depth", true}} {
		if ints[i][0], ints[i][1], err = parseIntPair(str(f.name), f.optional); err != nil {
			return fail("--%s: %v", f.name, err)
		}
	}
	bulksDepth, parentsDepth, bulkSizes, bulksMax, parentsMax := ints[0], ints[1], ints[2], ints[3], ints[4]

	oneBulkP0 := strings.ToLower(strings.TrimSpace(str("one-bulk-p0")))
	if oneBulkP0 != "empirical" && oneBulkP0 != "theoretical" {
		return fail("--one-bulk-p0 must be empirical or theoretical, got %q", oneBulkP0)
	}
	cmPerMb, nullReps := num("cm-per-mb"), integer("null-reps")
	if cmPerMb < 0 || nullReps < 20 {
		return fail("--cm-per-mb must be ≥ 0 and --null-reps ≥ 20")
	}
	refParent := strings.ToLower(strings.TrimSpace(str("ref-parent")))
	if refParent != "high" && refParent != "low" && refParent != "none" {
		return fail("--ref-parent must be high, low or none, got %q", refParent)
	}
	population := str("population")
	if _, err := utils.ParsePopulation(population); err != nil {
		return fail("--population: %v", err)
	}
	if mc := num("min-concordance"); mc <= 0 || mc > 1 {
		return fail("--min-concordance must be in (0, 1], got %v", mc)
	}
	if t := str("trait"); t != "" {
		if _, err := genespace.GetProfile(t); err != nil {
			return fail("--trait: %v", err)
		}
	}
	windowSize, _ := flags.GetInt64("window-size")
	stepSize, _ := flags.GetInt64("step-size")
	mergeDistance, _ := flags.GetInt64("merge-distance")

	// --min-SOR-SNP and --min-FS-SNP were misnamed maxima; the new names win.
	maxSnp := func(name, old string) float64 {
		if flags.Changed(old) && !flags.Changed(name) {
			return num(old)
		}
		return num(name)
	}
	hf := utils.HardFilterConfig{
		LightFilter:              boolean("light-filtering"),
		SNP_QD_Min:               num("min-QD-SNP"),
		SNP_QUAL_Min:             num("min-QUAL-SNP"),
		SNP_SOR_Max:              maxSnp("max-SOR-SNP", "min-SOR-SNP"),
		SNP_FS_Max:               maxSnp("max-FS-SNP", "min-FS-SNP"),
		SNP_MQ_Min:               num("min-MQ-SNP"),
		SNP_MQRankSum_Min:        num("min-MQRankSum-SNP"),
		SNP_ReadPosRankSum_Min:   num("min-ReadPosRankSum-SNP"),
		INDEL_QD_Min:             num("min-QD-INDEL"),
		INDEL_QUAL_Min:           num("min-QUAL-INDEL"),
		INDEL_FS_Max:             num("max-FS-INDEL"),
		INDEL_ReadPosRankSum_Min: num("min-ReadPosRankSum-INDEL"),
		INDEL_SOR_Max:            num("max-SOR-INDEL"),
	}

	cfg := utils.AnalysisConfig{
		VCF: str("variant"),

		HighParFwdReads: hpFwd, HighParRevReads: hpRev,
		LowParFwdReads: lpFwd, LowParRevReads: lpRev,
		HighBulkFwdReads: hbFwd, HighBulkRevReads: hbRev,
		LowBulkFwdReads: lbFwd, LowBulkRevReads: lbRev,

		HighParBam: hpBam, LowParBam: lpBam,
		HighBulkBam: hbBam, LowBulkBam: lbBam,

		Population:             population,
		WindowSize:             int(windowSize),
		StepSize:               int(stepSize),
		BrmAlpha:               num("brm-alpha"),
		MergeDistance:          mergeDistance,
		MinQTLMarkers:          integer("min-qtl-markers"),
		GeneSpaceSpan:          boolean("gene-space-span"),
		MinGQ:                  integer("min-GQ"),
		SplitMultiallelic:      !boolean("no-split-multiallelic"),
		MinPooledMAF:           num("min-pooled-maf"),
		RequireNonParentAllele: boolean("require-nonparent-allele"),
		AllowMissingBulkGT:     boolean("allow-missing-bulk-gt"),
		RefParent:              refParent,
		OneBulkP0Mode:          oneBulkP0,
		CMPerMb:                cmPerMb,
		NullReps:               nullReps,
		NoNullCache:            boolean("no-null-cache"),
		OutputDir:              str("out"),

		HighParentName: highParent, HighParentDepth: parentsDepth[0], HighParentMaxDepth: parentsMax[0],
		LowParentName: lowParent, LowParentDepth: parentsDepth[1], LowParentMaxDepth: parentsMax[1],
		HighBulkName: highBulk, HighBulkDepth: bulksDepth[0], HighBulkMaxDepth: bulksMax[0], HighBulkSize: bulkSizes[0],
		LowBulkName: lowBulk, LowBulkDepth: bulksDepth[1], LowBulkMaxDepth: bulksMax[1], LowBulkSize: bulkSizes[1],

		SnpEffDB:       str("snpEffDB"),
		Ref:            str("reference"),
		Protein:        str("protein"),
		Gff:            str("gff"),
		Cds:            str("cds"),
		GeneDesc:       str("gene-descriptions"),
		Prg:            str("prg"),
		Trait:          str("trait"),
		MinConcordance: num("min-concordance"),

		Caller:             str("caller"),
		Merger:             str("merger"),
		DeepVariantVersion: str("deepvariant-version"),
		ModelType:          str("model-type"),
		Verbose:            boolean("verbose"),
		Threads:            integer("threads"),
	}
	return cfg, hf, nil
}

// parseIntPair parses "a,b" integers; empty is (0, 0) when optional.
func parseIntPair(raw string, optional bool) (int, int, error) {
	if strings.TrimSpace(raw) == "" && optional {
		return 0, 0, nil
	}
	a, b, ok := strings.Cut(raw, ",")
	x, errA := strconv.Atoi(strings.TrimSpace(a))
	y, errB := strconv.Atoi(strings.TrimSpace(b))
	if !ok || errA != nil || errB != nil {
		return 0, 0, fmt.Errorf("want a,b (two integers), got %q", raw)
	}
	return x, y, nil
}

func parseSamplePair(raw string) (string, string, error) {
	trimmed := strings.TrimSpace(raw)
	if trimmed == "" {
		return "", "", nil
	}
	if strings.EqualFold(trimmed, "none") {
		return "None", "None", nil
	}
	parts := strings.Split(raw, ",")
	if len(parts) != 2 {
		return "", "", fmt.Errorf("expected two comma-separated names (e.g. high,low or None,low) or None, got %q", raw)
	}
	return strings.TrimSpace(parts[0]), strings.TrimSpace(parts[1]), nil
}

func Execute() {
	if err := rootCmd.Execute(); err != nil {
		fmt.Fprintln(os.Stderr, color.RedString("Error: %v", err))
		os.Exit(1)
	}
}

func init() {
	addRootFlags(rootCmd.Flags())
}

// addRootFlags defines the root command's flags on fs.
func addRootFlags(fs *pflag.FlagSet) {
	// ---------------------------------------- Input files ----------------------------------------------------- //
	fs.StringP("config", "c", "", "Config file of \"flag-name: value\" lines (see CreateTemplate); command-line flags override it")
	fs.StringP("variant", "V", "", "Variant File")
	fs.StringP("parents", "P", ",", "parent names (hp,lp; use None to skip, e.g. None,lp or None)")
	fs.StringP("bulks", "B", ",", "bulk names (hb,lb; use None to skip, e.g. hb,None)")
	fs.String("parents-bams", ",", "parent bam files (hp,lp)")
	fs.String("bulks-bams", ",", "bulk bam files (hb,lb)")
	fs.String("hp-reads", ",", "high parent reads (fwd,rev)")
	fs.String("lp-reads", ",", "low parent reads (fwd,rev)")
	fs.String("hb-reads", ",", "high bulk reads (fwd,rev)")
	fs.String("lb-reads", ",", "low bulk reads (fwd,rev)")

	// ================================================ Parameters ================================================== //
	// -------------------------------------------------- Inputs ---------------------------------------------------- //
	fs.StringP("parents-depth", "p", "5,5", "Parents min depth (hp,lp)")
	fs.StringP("bulks-depth", "b", "40,40", "Bulks min depth (hb,lb)")
	fs.StringP("bulk-sizes", "S", "20,20", "Bulk sizes (hb,lb)")
	fs.String("bulks-max-depth", "", "Bulks max-depth cap hb,lb to drop coverage outliers (empty = disabled)")
	fs.String("parents-max-depth", "", "Parents max-depth cap hp,lp to drop coverage outliers (empty = disabled)")
	fs.Int("min-GQ", 0, "Minimum genotype quality (GQ) for PARENT samples; 0 = disabled, applied only when GQ present (not applied to bulks, to avoid AF-correlated bias)")
	fs.Bool("no-split-multiallelic", false, "Do not decompose multi-allelic records into biallelic records before filtering")
	fs.Bool("require-nonparent-allele", false, "One parent + one bulk modes: drop sites where the bulk has <2 reads of the allele the parent does not carry (removes non-segregating sites, but also QTL markers where the bulk is fixed for the parent's allele)")
	fs.Bool("allow-missing-bulk-gt", false, "Allow bulk samples with missing GT (./.) when AD is usable and PL is not all-zero (0,0,0), for VCFs without PL/GQ; bulks with informative PL or GQ>0 are rescued automatically")
	fs.Float64("cm-per-mb", 0, "Recombination rate for the HMM LOD, in cM per Mb. 0 = assume 1 Morgan (one crossover per meiosis) over each chromosome")
	fs.Int("null-reps", 200, "Number of simulated no-QTL genomes for the genome-wide thresholds (HMM LOD, BRM, DsiGconsensusZ, smoothed tracks)")
	fs.Bool("no-null-cache", false, "Recompute the genome-wide null instead of reusing the one cached by an earlier run on the same data and settings")
	fs.String("one-bulk-p0", "empirical", "One-bulk modes: null allele frequency of the high-parent allele. empirical = genome-wide median per polarity (absorbs reference mapping bias); theoretical = the population's expected value")
	fs.String("ref-parent", "none", "Bulks-only (2b) mode: which parent the reference genome is (high, low or none). high/low fixes allele polarity so ΔSI is signed; none (unknown, or the reference is not a parent) makes 2b use |ΔSI|. Use high/low only if the reference is that parent or the same inbred line. Ignored when a parent sample is given")
	fs.Float64("min-pooled-maf", -1, "Segregation floor for 2b/hp2b/lp2b: minimum pooled minor allele frequency of the two bulks (-1 = auto: 0.4 x expected minor AF, 0.2 for F2; 0 = off)")

	// ------------------------------------------------- Smoothing -------------------------------------------------- //
	fs.Int64P("window-size", "w", 2000000, "Window Size")
	fs.Int64P("step-size", "s", 100000, "Smoothing grid spacing (bp) on dense chromosomes: kernels are evaluated on this grid and interpolated to markers; capped at window/40 (σ/20)")
	fs.Int64("min-qtl-width", 0, "Ignored: width follows from smoothing; use --min-qtl-markers")
	_ = fs.MarkDeprecated("min-qtl-width", "region width follows from smoothing; use --min-qtl-markers")
	fs.Int64("merge-distance", 0, "Maximum gap in bp to merge same-direction QTL support (0 uses smoothing sigma)")
	fs.Int("min-qtl-markers", 5, "Minimum significant markers supporting a QTL")

	// ------------------------------------------------- Threshold -------------------------------------------------- //
	fs.Float64("brm-alpha", 0.01, "BRM genome-wide significance level (also its level in the final QTL overlap with the HMM LOD and DsiGconsensusZ p99)")
	fs.StringP("population", "m", "F2", "Population type (F2, F3, F4, RIL, BCnH, BCnL, BCnF2H, BCnF2L, e.g. BC1H)")
	fs.Int("rep", 1000, "Ignored: thresholds come from the genome-wide null (--null-reps)")
	_ = fs.MarkDeprecated("rep", "thresholds now come from the genome-wide null simulation; use --null-reps")

	// ----------------------------------------------- Filtering ---------------------------------------------------- //
	fs.Bool("light-filtering", false, "Enable light filtering")
	fs.Float64("min-QD-SNP", 2.0, "QualByDepth SNPs")
	fs.Float64("min-QUAL-SNP", 30.0, "Variant quality SNPs")
	fs.Float64("max-SOR-SNP", 3.0, "Maximum StrandOddsRatio SNPs")
	fs.Float64("max-FS-SNP", 60.0, "Maximum FisherStrand SNPs")
	fs.Float64("min-SOR-SNP", 3.0, "Deprecated: use --max-SOR-SNP")
	fs.Float64("min-FS-SNP", 60.0, "Deprecated: use --max-FS-SNP")
	_ = fs.MarkDeprecated("min-SOR-SNP", "it is a maximum; use --max-SOR-SNP")
	_ = fs.MarkDeprecated("min-FS-SNP", "it is a maximum; use --max-FS-SNP")
	fs.Float64("min-MQ-SNP", 40.0, "RMSMappingQuality SNPs")
	fs.Float64("min-MQRankSum-SNP", -12.5, "MappingQualityRank SNPs")
	fs.Float64("min-ReadPosRankSum-SNP", -8.0, "ReadPosRank SNPs")

	fs.Float64("min-QD-INDEL", 2.0, "QualByDepth INDELs")
	fs.Float64("min-QUAL-INDEL", 30.0, "Variant quality INDELs")
	fs.Float64("max-FS-INDEL", 200.0, "FisherStrand INDELs")
	fs.Float64("min-ReadPosRankSum-INDEL", -20.0, "ReadPosRank INDELs")
	fs.Float64("max-SOR-INDEL", 10.0, "StrandOddsRatio INDELs")

	// ------------------------------------- Gene space analysis --------------------------------------------------- //

	fs.String("snpEffDB", "", "snpEff database")
	fs.String("gff", "", "gff3 file path")
	fs.Bool("gene-space-span", false, "Gene space analysis on the final QTLs' span (union of HMM LOD, BRM and DsiGconsensusZ regions) instead of their consensus core")
	fs.String("trait", "", "Gene space: trait profile for description scoring ("+strings.Join(genespace.ProfileNames(), ", ")+"; empty = "+genespace.DefaultProfile+")")
	fs.Float64("min-concordance", 0.9, "Gene space: minimum concordance for a variant to count as tracking the QTL (posterior P(variant tracks the bulk signal))")
	fs.String("cds", "", "cds file path")
	fs.StringP("reference", "r", "", "reference file path")
	fs.String("protein", "", "protein fasta path")
	fs.String("gene-descriptions", "", "gene descriptions file path")
	fs.String("prg", "", "prg blast file path ")

	// ------------------------------------------- OutDir ----------------------------------------------------------- //
	fs.StringP("out", "o", ".", "Output directory")

	// ------------------------------------------ Variant Calling --------------------------------------------------- //
	fs.String("caller", "deepvariant", "Variant caller to use. Options: gatk or deepvariant")
	fs.String("merger", "glnexus", "GVCF merger to use. Options: gatk or glnexus")
	fs.String("deepvariant-version", "1.10.0", "DeepVariant version")
	fs.String("model-type", "WGS", "DeepVariant Model Type: WGS,WES,PACBIO,ONT_R104,HYBRID_PACBIO_ILLUMINA")
	fs.BoolP("verbose", "v", false, "Verbose")

	fs.IntP("threads", "t", 4, "Number of threads")
}
