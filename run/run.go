package run

import (
	"fmt"
	"maps"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"

	bam2 "github.com/biogo/hts/bam"
	"github.com/fatih/color"
	"github.com/gmaffy/GoBSAseq/filter"
	"github.com/gmaffy/GoBSAseq/genespace"
	"github.com/gmaffy/GoBSAseq/plots"
	"github.com/gmaffy/GoBSAseq/stats"
	"github.com/gmaffy/GoBSAseq/utils"
	utils2 "github.com/gmaffy/genome-whisperer/utils"
	"github.com/gmaffy/genome-whisperer/variants"
	"golang.org/x/term"
)

func promptForSampleChoice(sampleMap map[int]string, label string) (int, error) {
	keys := slices.Sorted(maps.Keys(sampleMap))
	for _, i := range keys {
		fmt.Printf("%v : %v\n", i, sampleMap[i])
	}

	color.Blue("\nEnter %s number:", label)
	var choice int
	if _, err := fmt.Scan(&choice); err != nil {
		return 0, fmt.Errorf("%s number should be numerical and part of the list above: %w", label, err)
	}
	if !slices.Contains(keys, choice) {
		return 0, fmt.Errorf("invalid input")
	}
	return choice, nil
}

func sampleIndexByName(sampleMap map[int]string, name string) (int, bool) {
	for k, v := range sampleMap {
		if v == name {
			return k, true
		}
	}
	return 0, false
}

// missingGeneSpaceParams lists the unset gene-space inputs that are required.
// --gene-descriptions and --prg are optional: they only add description and
// PRG-hit scoring.
func missingGeneSpaceParams(cfg *utils.AnalysisConfig) []string {
	var missing []string
	if cfg.SnpEffDB == "" {
		missing = append(missing, "SnpEffDB")
	}
	if cfg.Gff == "" {
		missing = append(missing, "Gff")
	}
	return missing
}

func isInteractiveStdin() bool {
	return term.IsTerminal(int(os.Stdin.Fd()))
}

func validateGeneSpaceSetup(cfg *utils.AnalysisConfig) error {
	if cfg.SnpEffDB == "" && cfg.Gff == "" && cfg.GeneDesc == "" && cfg.Prg == "" {
		color.Yellow("Gene space analysis not configured; continuing without gene space analysis.")
		return nil
	}
	if missing := missingGeneSpaceParams(cfg); len(missing) > 0 {
		color.Yellow("Gene space analysis parameters missing (%s); continuing without gene space analysis.", strings.Join(missing, ", "))
		return nil
	}
	for _, gsFile := range []string{cfg.Gff, cfg.GeneDesc, cfg.Prg} {
		if gsFile != "" && !filePathExists(gsFile) {
			return fmt.Errorf("gene space analysis requires %s to be present", gsFile)
		}
	}
	return nil
}

func resolveAllSamples(cfg *utils.AnalysisConfig, sampleNames []string, interactive bool) error {
	sampleMap := map[int]string{0: "None"}
	for i, name := range sampleNames {
		sampleMap[i+1] = name
	}

	roles := []struct {
		label string
		flag  string
		name  *string
		idx   *int
	}{
		{"HIGH PARENT", "-P", &cfg.HighParentName, &cfg.HighParentIdx},
		{"LOW PARENT", "-P", &cfg.LowParentName, &cfg.LowParentIdx},
		{"HIGH BULK", "-B", &cfg.HighBulkName, &cfg.HighBulkIdx},
		{"LOW BULK", "-B", &cfg.LowBulkName, &cfg.LowBulkIdx},
	}

	for _, r := range roles {
		if err := resolveSampleRole(r.name, r.idx, sampleMap, sampleNames, r.label, r.flag, interactive); err != nil {
			return err
		}
	}
	return nil
}

func resolveSampleRole(name *string, idx *int, sampleMap map[int]string, sampleNames []string, label, flag string, interactive bool) error {
	bold := color.New(color.Bold).SprintFunc()
	trimmed := strings.TrimSpace(*name)
	*name = trimmed

	if strings.EqualFold(trimmed, "none") {
		*name = "None"
		*idx = -1
		fmt.Printf("%s is: None (skipped)\n", label)
		return nil
	}

	if trimmed != "" {
		if k, ok := sampleIndexByName(sampleMap, trimmed); ok {
			*idx = k - 1
			delete(sampleMap, k)
			fmt.Printf("%s is: %s\n", label, trimmed)
			return nil
		}
		if slices.Contains(sampleNames, trimmed) {
			return fmt.Errorf("%s %q is already assigned to another role", label, trimmed)
		}
		if !interactive {
			return fmt.Errorf("%s %q is not in the VCF sample list %v", label, trimmed, sampleNames)
		}
		color.Yellow("%s %s is not part of the VCF sample list\n", label, trimmed)
		color.Cyan("Choose the number corresponding to the appropriate %s", label)
	} else if !interactive {
		return fmt.Errorf("%s not specified and stdin is not interactive (pass %s, using None to skip)", label, flag)
	} else {
		color.Cyan("Choose the number corresponding to the appropriate %s", label)
	}

	choice, err := promptForSampleChoice(sampleMap, label)
	if err != nil {
		color.Red("%v", err)
		return err
	}
	*name = sampleMap[choice]
	*idx = choice - 1
	if choice != 0 {
		delete(sampleMap, choice)
	}
	fmt.Printf("\n-----------------------------------------------------------\n%s is: %s\n-----------------------------------------------------------\n\n", label, bold(*name))
	return nil
}

func bsaseqType(cfg *utils.AnalysisConfig) (string, []int, error) {
	hp := cfg.HighParentName != "" && cfg.HighParentName != "None"
	lp := cfg.LowParentName != "" && cfg.LowParentName != "None"
	hb := cfg.HighBulkName != "" && cfg.HighBulkName != "None"
	lb := cfg.LowBulkName != "" && cfg.LowBulkName != "None"

	switch {
	case hp && lp && hb && lb:
		color.Cyan("================================ Running 2 parent 2 bulk analysis ==========================================")
		return "2p2b", []int{cfg.HighParentIdx, cfg.LowParentIdx, cfg.HighBulkIdx, cfg.LowBulkIdx}, nil

	case hp && lp && hb && !lb:
		color.Cyan("=================================== Running 2 parent High Bulk ============================================")
		return "2phb", []int{cfg.HighParentIdx, cfg.LowParentIdx, cfg.HighBulkIdx}, nil
	case hp && lp && !hb && lb:
		color.Cyan("=================================== Running 2 parent Low bulk =============================================")
		return "2plb", []int{cfg.HighParentIdx, cfg.LowParentIdx, cfg.LowBulkIdx}, nil
	case hp && !lp && hb && lb:
		color.Cyan("=================================== Running High parent 2 bulks ===========================================")
		return "hp2b", []int{cfg.HighParentIdx, cfg.HighBulkIdx, cfg.LowBulkIdx}, nil
	case hp && !lp && hb && !lb:
		color.Cyan("=================================== Running high parent high bulk ==========================================")
		return "hphb", []int{cfg.HighParentIdx, cfg.HighBulkIdx}, nil
	case hp && !lp && !hb && lb:
		color.Cyan("=================================== Running High parent low bulk ===========================================")
		return "hplb", []int{cfg.HighParentIdx, cfg.LowBulkIdx}, nil
	case !hp && lp && hb && lb:
		color.Cyan("=================================== Running Low parent 2 bulks =============================================")
		return "lp2b", []int{cfg.LowParentIdx, cfg.HighBulkIdx, cfg.LowBulkIdx}, nil
	case !hp && lp && hb && !lb:
		color.Cyan("Running Low parent high bulk")
		return "lphb", []int{cfg.LowParentIdx, cfg.HighBulkIdx}, nil
	case !hp && lp && !hb && lb:
		color.Cyan("Running Low parent low bulk")
		return "lplb", []int{cfg.LowParentIdx, cfg.LowBulkIdx}, nil
	case !hp && !lp && hb && lb:
		color.Cyan("Running bulks only")
		return "2b", []int{cfg.HighBulkIdx, cfg.LowBulkIdx}, nil
	default:
		return "bad", []int{}, fmt.Errorf("invalid combination — at least one bulk is required")
	}

}

type BamInfo struct {
	Name string // logical name from GetBamName
	Path string // absolute path to BAM file
}

func bsaSeqTypeBam(cfg *utils.AnalysisConfig) (string, map[string]BamInfo, error) {
	bamMap := make(map[string]BamInfo)

	hpBam := cfg.HighParBam
	lpBam := cfg.LowParBam
	hbBam := cfg.HighBulkBam
	lbBam := cfg.LowBulkBam

	hp := hpBam != ""
	lp := lpBam != ""
	hb := hbBam != ""
	lb := lbBam != ""

	if hp {
		hpBamName, err := GetBamName(hpBam)
		if err != nil {
			return "", nil, err
		}
		cfg.HighParentName = hpBamName
		bamMap["hp"] = BamInfo{Name: hpBamName, Path: hpBam}
	} else {
		cfg.HighParentName = "None"
	}
	if lp {
		lpBamName, err := GetBamName(lpBam)
		if err != nil {
			return "", nil, err
		}
		cfg.LowParentName = lpBamName
		bamMap["lp"] = BamInfo{Name: lpBamName, Path: lpBam}
	} else {
		cfg.LowParentName = "None"
	}
	if hb {
		hbBamName, err := GetBamName(hbBam)
		if err != nil {
			return "", nil, err
		}
		cfg.HighBulkName = hbBamName
		bamMap["hb"] = BamInfo{Name: hbBamName, Path: hbBam}
	} else {
		cfg.HighBulkName = "None"
	}
	if lb {
		lbBamName, err := GetBamName(lbBam)
		if err != nil {
			return "", nil, err
		}
		cfg.LowBulkName = lbBamName
		bamMap["lb"] = BamInfo{Name: lbBamName, Path: lbBam}
	} else {
		cfg.LowBulkName = "None"
	}

	switch {
	case hp && lp && hb && lb:
		return "2p2b", bamMap, nil
	case hp && lp && hb && !lb:
		return "2phb", bamMap, nil
	case hp && lp && !hb && lb:
		return "2plb", bamMap, nil
	case hp && !lp && hb && lb:
		return "hp2b", bamMap, nil
	case hp && !lp && hb && !lb:
		return "hphb", bamMap, nil
	case hp && !lp && !hb && lb:
		return "hplb", bamMap, nil
	case !hp && lp && hb && lb:
		return "lp2b", bamMap, nil
	case !hp && lp && hb && !lb:
		return "lphb", bamMap, nil
	case !hp && lp && !hb && lb:
		return "lplb", bamMap, nil
	case !hp && !lp && hb && lb:
		return "2b", bamMap, nil
	default:
		return "bad", nil, fmt.Errorf("invalid combination — at least one bulk is required")
	}
}

func getRunType(cfg *utils.AnalysisConfig) (string, error) {

	if cfg.VCF != "" {
		if cfg.HighParBam == "" && cfg.LowParBam == "" && cfg.HighBulkBam == "" && cfg.LowBulkBam == "" && cfg.HighParFwdReads == "" && cfg.HighParRevReads == "" && cfg.LowParFwdReads == "" && cfg.LowParRevReads == "" && cfg.HighBulkFwdReads == "" && cfg.HighBulkRevReads == "" && cfg.LowBulkFwdReads == "" && cfg.LowBulkRevReads == "" {
			return "vcf", nil
		}
		return "", fmt.Errorf("if VCF flag is passed then no other flag should be passed")
	}
	if cfg.HighBulkBam != "" || cfg.LowBulkBam != "" {
		if cfg.VCF == "" && cfg.HighParFwdReads == "" && cfg.HighParRevReads == "" && cfg.LowParFwdReads == "" && cfg.LowParRevReads == "" && cfg.HighBulkFwdReads == "" && cfg.HighBulkRevReads == "" && cfg.LowBulkFwdReads == "" && cfg.LowBulkRevReads == "" {
			return "bams", nil
		}
		return "", fmt.Errorf("if bulk bams flags are passed then neither VCFs or reads should be passed")
	}
	if cfg.HighParFwdReads != "" || cfg.HighParRevReads != "" || cfg.LowParFwdReads != "" || cfg.LowParRevReads != "" || cfg.HighBulkFwdReads != "" || cfg.HighBulkRevReads != "" || cfg.LowBulkFwdReads != "" || cfg.LowBulkRevReads != "" {
		if cfg.VCF == "" && cfg.HighParBam == "" && cfg.LowParBam == "" && cfg.HighBulkBam == "" && cfg.LowBulkBam == "" {
			return "reads", nil
		}
		return "", fmt.Errorf("if reads flags are passed then neither VCFs or bams should be passed")
	}

	return "", fmt.Errorf("invalid run type")
}

func bsaseq(cfg *utils.AnalysisConfig, hfcfg *utils.HardFilterConfig, btype string, idxs []int) error {
	//--------------------------------------- Filter -----------------------------------------------------------------//
	color.Cyan("=========================================== Options =========================================================\n")

	color.Blue("High Parent: %s (Min depth :%v)\n", cfg.HighParentName, cfg.HighParentDepth)
	color.Blue("Low Parent: %s (Min depth :%v)\n", cfg.LowParentName, cfg.LowParentDepth)
	color.Blue("High Bulk: %s (Min depth :%v, Bulk size: %v)\n", cfg.HighBulkName, cfg.HighBulkDepth, cfg.HighBulkSize)
	color.Blue("Low Bulk: %s (Min depth :%v, Bulk size: %v)\n", cfg.LowBulkName, cfg.LowBulkDepth, cfg.LowBulkSize)

	color.Blue("VCF: %s\n", cfg.VCF)
	color.Blue("Output directory: %s\n", cfg.OutputDir)
	color.Blue("Population type: %s\n", cfg.Population)
	color.Blue("Window size: %d\n\n", cfg.WindowSize)

	color.Cyan("============================================================================================================\n\n")

	color.Cyan("STEP 1/10: Filtering %s with bsaseq Type %v ...\n\n", cfg.VCF, btype)

	fmt.Println("---------------------------------- Filtering parameters -----------------------------------------")

	if hfcfg.LightFilter {
		color.Yellow("Light filtering enabled")
	} else {
		color.Yellow("Light filtering disabled. Filtering using GATK best practices ...")
		color.Blue("SNPs")
		fmt.Printf("keep QD ≥ %v, QUAL ≥ %v, SOR ≤ %v, FS ≤ %v, MQ ≥ %v, MQRankSum ≥ %v, ReadPosRankSum ≥ %v (absent annotations pass)\n", hfcfg.SNP_QD_Min, hfcfg.SNP_QUAL_Min, hfcfg.SNP_SOR_Max, hfcfg.SNP_FS_Max, hfcfg.SNP_MQ_Min, hfcfg.SNP_MQRankSum_Min, hfcfg.SNP_ReadPosRankSum_Min)
		color.Blue("Indels")
		fmt.Printf("keep QD ≥ %v, QUAL ≥ %v, FS ≤ %v, ReadPosRankSum ≥ %v, SOR ≤ %v (absent annotations pass)\n\n", hfcfg.INDEL_QD_Min, hfcfg.INDEL_QUAL_Min, hfcfg.INDEL_FS_Max, hfcfg.INDEL_ReadPosRankSum_Min, hfcfg.INDEL_SOR_Max)
	}

	fmt.Printf("--------------------------------------------------------------------------------------------\n\n")

	passedVariants, _, _, err := filter.HardFilterVcf(*cfg, *hfcfg, btype, idxs)

	if err != nil {
		fmt.Printf("Error filtering VCF: %v\n", err)
		return err
	}
	//fmt.Printf("Original variants: %v\nFiltered Variants: %v\n\n", original, passed)

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 2/10: Calculating raw BSAseq statistics ...\n")

	// ----------------------------------------- Stats ---------------------------------------------------------------//
	rawStats, err := stats.RawStats(*cfg, btype, idxs, passedVariants)
	if err != nil {
		return err
	}

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 3/10: Calculating genome-wide thresholds (null simulation) ...\n")

	// ----------------------------------------- Threshold calculation -----------------------------------------------//
	// Before smoothing: DsiGconsensusZ is standardised against this null.
	thresholds, err := stats.CalculateThresholds(*cfg, btype, rawStats)
	if err != nil {
		return err
	}

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 4/10: Smoothing and normalising raw statistics ...\n")

	// ---------------------------------------- smoothing ------------------------------------------------------------//
	smoothedStats, err := stats.SmoothAndNormalise(*cfg, btype, rawStats, thresholds)
	if err != nil {
		return err
	}

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 5/10: Calculating BRM blocks ...\n")

	// ------------------------------------------ BRM blocks ------------------------------------------------------- //
	brmBlocks, err := stats.RunBRM(*cfg, btype, smoothedStats, thresholds)
	if err != nil {
		return err
	}
	color.Green("Detected %d BRM blocks", len(brmBlocks))

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 6/10: Detecting QTLs from individual statistics ...\n")

	qtlDir := filepath.Join(cfg.OutputDir, "qtls")
	if err := os.MkdirAll(qtlDir, 0775); err != nil {
		return fmt.Errorf("failed to create qtls directory: %w", err)
	}

	mergeGap := cfg.EffectiveMergeDistance()

	individualPeaks, qtls := stats.DetectIndividualQTLs(smoothedStats, thresholds, btype, cfg.SignedDeltaSI(btype), mergeGap, cfg.EffectiveMinQTLMarkers())
	err = stats.WriteIndividualQTLs(qtls, btype, filepath.Join(cfg.OutputDir, "qtls", fmt.Sprintf("GoBSAseq.%s.individual.qtl.xlsx", btype)))
	if err != nil {
		fmt.Printf("Error writing individual QTLs to Excel: %v\n", err)
		return err
	}
	color.Green("Detected %d individual-stat QTLs", len(qtls))

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 7/10: Detecting QTLs from DsiGconsensusZ ...\n")

	consensusPeaks := stats.DetectDsiGconsensusZQTLs(smoothedStats, thresholds, mergeGap, cfg.EffectiveMinQTLMarkers())
	err = stats.WriteDsiGconsensusZQTLs(consensusPeaks, filepath.Join(cfg.OutputDir, "qtls", fmt.Sprintf("GoBSAseq.%s.dsigconsensusz.qtl.xlsx", btype)))
	if err != nil {
		fmt.Printf("Error writing DsiGconsensusZ QTLs to Excel: %v\n", err)
		return err
	}
	color.Green("Detected %d DsiGconsensusZ QTL peaks", len(consensusPeaks))

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 8/10: Final QTLs: consensus of HMM LOD, BRM and DsiGconsensusZ ...\n")
	if !stats.HMMAvailable(*cfg, btype) {
		color.Yellow("No HMM LOD in this mode (2b without --ref-parent): BRM and DsiGconsensusZ both test the ΔSI contrast, so final QTLs rest on a single line of evidence")
	}

	final := stats.ConsensusQTLs(smoothedStats, thresholds, brmBlocks, individualPeaks,
		cfg.SignedDeltaSI(btype), stats.HMMAvailable(*cfg, btype), mergeGap, cfg.EffectiveMinQTLMarkers())
	if err := stats.WriteFinalQTLs(final, filepath.Join(cfg.OutputDir, "qtls", fmt.Sprintf("GoBSAseq.%s.final.qtl.xlsx", btype))); err != nil {
		color.Red("Error writing final QTLs: %v", err)
		return err
	}
	nCons := 0
	for _, q := range final {
		if q.Consensus {
			nCons++
		}
	}
	color.Green("Final QTLs: %d consensus, %d loci with partial support", nCons, len(final)-nCons)
	if warn := invertedPolarityWarning(cfg.SignedDeltaSI(btype), btype, final); warn != "" {
		color.Yellow("%s", warn)
	}

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")

	color.Cyan("STEP 9/10: Plotting ...\n")

	// ------------------------------------------------ Plots ------------------------------------------------------- //
	if err := plots.GeneratePlots(*cfg, btype, smoothedStats, thresholds, brmBlocks); err != nil {
		color.Red("Error generating plots: %v", err)
		return err
	}
	//color.Green("MC-based QTL detection completed\n\n")

	fmt.Printf("-------------------------------------------------------------------------------------------------\n\n")
	color.Cyan("STEP 10/10: Gene space analysis ...\n")
	// --------------------------------------------------- Gene Space ---------------------------------------------- //
	if len(missingGeneSpaceParams(cfg)) > 0 {
		color.Yellow("Skipping gene space analysis: required parameters not configured.")
		return nil
	}
	ivs := genespace.Intervals(final, cfg.GeneSpaceSpan)
	if len(ivs) == 0 {
		color.Yellow("Skipping gene space analysis: no consensus QTLs.")
		return nil
	}
	candPath := filepath.Join(cfg.OutputDir, "gene_space", fmt.Sprintf("GoBSAseq.%s.qtl_candidates.vcf.gz", btype))
	counts, err := filter.ExtractCandidateVCF(*cfg, *hfcfg, btype, idxs, genespace.Regions(ivs), candPath)
	if err != nil {
		return fmt.Errorf("gene space: QTL candidate VCF: %w", err)
	}
	if len(counts) == 0 {
		color.Yellow("Skipping gene space analysis: no candidate variants in the QTLs.")
		return nil
	}
	color.Cyan("Extracted %d QTL-region candidate variants for gene-space annotation (%s).", len(counts), candPath)
	p0, _ := stats.OneBulkP0(rawStats)
	in := genespace.Input{
		Cfg: *cfg, Mode: btype, VCF: candPath, Counts: counts,
		Smoothed: smoothedStats, Thresholds: thresholds, OneBulkP0: p0,
	}
	if err := genespace.Run(in, ivs); err != nil {
		color.Red("Gene space analysis error: %v", err)
		return err
	}
	return nil
}

// invertedPolarityWarning flags a run whose consensus QTLs all point the
// unexpected way, a hint that parent or bulk labels are swapped. Direction is
// the sign of ΔSI, or of AFDev (bulk SI − p0) in one-bulk modes, so the
// expected direction is "+" except in low-bulk-only modes, where an ordinary
// QTL depletes the high-parent allele ("−").
func invertedPolarityWarning(signed bool, btype string, final []stats.FinalQTL) string {
	if !signed {
		return ""
	}
	hasHB, _, _, _ := stats.BulkFlags(btype)
	nExpected, nInverted := 0, 0
	for _, q := range final {
		if !q.Consensus {
			continue
		}
		pos, neg := q.Direction == "+", q.Direction == "−" || q.Direction == "-"
		if !hasHB {
			pos, neg = neg, pos
		}
		switch {
		case pos:
			nExpected++
		case neg:
			nInverted++
		}
	}
	if nInverted == 0 || nExpected > 0 {
		return ""
	}
	if !hasHB {
		return fmt.Sprintf(
			"Polarity note (%s): all %d consensus QTL(s) have positive direction (+): the Low bulk is enriched for the High-parent allele. "+
				"If this is unexpected for your trait, check that the High/Low parent and bulk labels are not swapped.",
			btype, nInverted)
	}
	return fmt.Sprintf(
		"Polarity note (%s): all %d consensus QTL(s) have negative direction (−): the High bulk is enriched for the Low-parent allele. "+
			"If this is unexpected for your trait, check that the High/Low parent and bulk labels are not swapped.",
		btype, nInverted)
}

func filePathExists(theFile string) bool {
	if _, err := os.Stat(theFile); os.IsNotExist(err) {
		return false
	}
	return true
}

// GetBamName returns the sample name (@RG SM) of a BAM or CRAM file. Every
// read group must name the same sample.
func GetBamName(bam string) (string, error) {
	var header string
	switch {
	case strings.HasSuffix(bam, ".bam"):
		f, err := os.Open(bam)
		if err != nil {
			return "", fmt.Errorf("open %s: %w", bam, err)
		}
		defer f.Close()
		r, err := bam2.NewReader(f, 1)
		if err != nil {
			return "", fmt.Errorf("%s is not a valid BAM file: %w", bam, err)
		}
		defer r.Close()
		text, err := r.Header().MarshalText()
		if err != nil {
			return "", fmt.Errorf("%s: header: %w", bam, err)
		}
		header = string(text)
	case strings.HasSuffix(bam, ".cram"):
		out, err := exec.Command("samtools", "view", "-H", bam).Output()
		if err != nil {
			return "", fmt.Errorf("samtools view -H %s: %w", bam, err)
		}
		header = string(out)
	default:
		return "", fmt.Errorf("%s: expected a .bam or .cram file", bam)
	}
	name, err := headerSampleName(header)
	if err != nil {
		return "", fmt.Errorf("%s: %w", bam, err)
	}
	return name, nil
}

// headerSampleName returns the one sample (SM) the @RG lines of a SAM header
// name.
func headerSampleName(header string) (string, error) {
	var name string
	nRG := 0
	for line := range strings.Lines(header) {
		if !strings.HasPrefix(line, "@RG\t") {
			continue
		}
		nRG++
		sm := ""
		for _, f := range strings.Split(strings.TrimRight(line, "\r\n"), "\t") {
			if v, ok := strings.CutPrefix(f, "SM:"); ok {
				sm = v
			}
		}
		switch {
		case sm == "":
			return "", fmt.Errorf("read group without a sample (SM) tag: %s", strings.TrimSpace(line))
		case name != "" && sm != name:
			return "", fmt.Errorf("read groups name several samples (%s, %s); BSA needs one sample per file", name, sm)
		}
		name = sm
	}
	if nRG == 0 {
		return "", fmt.Errorf("no @RG read group in the header")
	}
	return name, nil
}

// variantOptions maps the BSA config onto genome-whisperer's BAM-to-VCF
// pipeline. Species and RefVer only name the output files: the snpEff
// database when given, else the reference FASTA's base name. Merging and hard
// filtering always run, since BSA needs one joint, filtered VCF.
func variantOptions(cfg *utils.AnalysisConfig, hf utils.HardFilterConfig, bams []string, outDir string) variants.Options {
	name := cfg.SnpEffDB
	if name == "" {
		name = strings.TrimSuffix(filepath.Base(cfg.Ref), filepath.Ext(cfg.Ref))
	}
	return variants.Options{
		Bams:         bams,
		OutDir:       outDir,
		Species:      name,
		RefVer:       name,
		RefFasta:     cfg.Ref,
		Caller:       cfg.Caller,
		Merger:       cfg.Merger,
		DVVer:        cfg.DeepVariantVersion,
		ModelType:    cfg.ModelType,
		GatkLogLevel: "WARNING",
		HardFilter:   utils2.HardFilterConfig(hf),
		Threads:      cfg.Threads,
		Verbose:      cfg.Verbose,
	}
}

func Run(cfg *utils.AnalysisConfig, hf utils.HardFilterConfig) error {
	// =========================================== Gene Space Check ================================================= //
	if err := validateGeneSpaceSetup(cfg); err != nil {
		return err
	}

	// ============================================ Run Type ====================================================== //
	runType, err := getRunType(cfg)
	if err != nil {
		return err
	}
	fmt.Printf("Run type: %s\n", runType)

	if runType == "reads" {
		return fmt.Errorf("FASTQ input (--*-reads) is not supported yet: align the reads and pass --parents-bams/--bulks-bams, or call variants and pass -V")
	}

	if runType == "bams" {
		fmt.Printf("Running BSAseq with bam-based analysis\n")
		//--------------------------------------- Get valid bams and bsaseq type ----------------------------------- //

		bType, bamMap, err := bsaSeqTypeBam(cfg)
		if err != nil {
			fmt.Println(err)
			return err
		}

		bams := []string{}
		for _, bam := range bamMap {
			bams = append(bams, bam.Path)
		}

		// -------------------------------------------- VCF Output paths ------------------------------------------- //

		fmt.Printf("Running BAM BSAseq with %s analysis\n", bType)
		vcDir, _ := filepath.Abs(filepath.Join(cfg.OutputDir, "vcfs"))
		if err := os.MkdirAll(vcDir, os.ModePerm); err != nil {

			return fmt.Errorf("failed to create vcfs directory: %w", err)
		}
		// ----------------------------------------- Run variant calling ------------------------------------------- //
		vcfFile, err := variants.RunPipeline(variantOptions(cfg, hf, bams, vcDir))
		if err != nil {
			return fmt.Errorf("failed to run variant calling: %w", err)
		}
		cfg.VCF = vcfFile
		fmt.Println(cfg.VCF)

	}

	fmt.Printf("HighParent: %s\n", cfg.HighParentName)
	fmt.Printf("LowParent: %s\n", cfg.LowParentName)
	fmt.Printf("HighBulk: %s\n", cfg.HighBulkName)
	fmt.Printf("LowBulk: %s\n", cfg.LowBulkName)

	// ========================================== Open VCF ========================================================== //

	color.Cyan("=============================== Checking parameters =====================================================\n")
	if !strings.HasSuffix(cfg.VCF, ".vcf.gz") && !strings.HasSuffix(cfg.VCF, ".vcf") {
		return fmt.Errorf("VCF file must be a .vcf or .vcf.gz file")
	}

	// The filter streams the VCF itself; only the header is needed here.
	hdr, err := filter.ReadVCFHeader(cfg.VCF)
	if err != nil {
		return fmt.Errorf("failed to read VCF header %q: %w", cfg.VCF, err)
	}

	// ================================================= Sample selection =========================================== //
	sampleNames := hdr.Samples
	color.Cyan("\n========================================== SAMPLE SELECTION =================================================\n\n")
	fmt.Printf("Here are the samples found in your VCF file ...\n\n")
	fmt.Println(sampleNames)

	if err := resolveAllSamples(cfg, sampleNames, isInteractiveStdin()); err != nil {
		return err
	}

	// ================================================== Run ================================================== //

	bType, idxs, err := bsaseqType(cfg)
	if err != nil {
		fmt.Println(err)
		return err
	}

	err = bsaseq(cfg, &hf, bType, idxs)
	if err != nil {
		return err
	}

	return nil

}
