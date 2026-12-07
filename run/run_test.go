package run

import (
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/gmaffy/GoBSAseq/stats"
	"github.com/gmaffy/GoBSAseq/utils"
)

func TestInvertedPolarityWarning(t *testing.T) {
	allNeg := []stats.FinalQTL{
		{Chrom: "chr2", Consensus: true, Direction: "−"},
		{Chrom: "chr3", Consensus: true, Direction: "−"},
	}
	if w := invertedPolarityWarning(true, "hp2b", allNeg); !strings.Contains(w, "all 2 consensus QTL(s) have negative") {
		t.Fatalf("expected inverted polarity warning, got %q", w)
	}
	if w := invertedPolarityWarning(false, "2b", allNeg); w != "" {
		t.Fatalf("unsigned mode should not warn, got %q", w)
	}
	mixed := []stats.FinalQTL{
		{Chrom: "chr2", Consensus: true, Direction: "+"},
		{Chrom: "chr3", Consensus: true, Direction: "−"},
	}
	if w := invertedPolarityWarning(true, "lp2b", mixed); w != "" {
		t.Fatalf("mixed directions should not warn, got %q", w)
	}
	allPos := []stats.FinalQTL{{Chrom: "chr2", Consensus: true, Direction: "+"}}
	if w := invertedPolarityWarning(true, "lp2b", allPos); w != "" {
		t.Fatalf("all-positive should not warn, got %q", w)
	}
	// Low-bulk-only modes: an ordinary QTL is "−", so only all-"+" warns.
	if w := invertedPolarityWarning(true, "2plb", allNeg); w != "" {
		t.Fatalf("2plb with ordinary (−) QTLs should not warn, got %q", w)
	}
	if w := invertedPolarityWarning(true, "hplb", allPos); !strings.Contains(w, "Low bulk is enriched for the High-parent allele") {
		t.Fatalf("hplb all-positive should warn, got %q", w)
	}
	if w := invertedPolarityWarning(true, "2phb", allPos); w != "" {
		t.Fatalf("2phb all-positive should not warn, got %q", w)
	}
	nonCons := []stats.FinalQTL{{Chrom: "chr2", Consensus: false, Direction: "−"}}
	if w := invertedPolarityWarning(true, "hp2b", nonCons); w != "" {
		t.Fatalf("non-consensus should not warn, got %q", w)
	}
}

func TestValidateGeneSpaceSetup(t *testing.T) {
	// None configured: must succeed immediately without prompting.
	if err := validateGeneSpaceSetup(&utils.AnalysisConfig{}); err != nil {
		t.Fatalf("empty gene space config returned error: %v", err)
	}

	// Partially configured: must succeed without prompting (warns and skips).
	if err := validateGeneSpaceSetup(&utils.AnalysisConfig{SnpEffDB: "myDB"}); err != nil {
		t.Fatalf("partial gene space config returned error: %v", err)
	}

	// Fully configured with existing files: must succeed.
	tmp := t.TempDir()
	gff := filepath.Join(tmp, "genes.gff3")
	desc := filepath.Join(tmp, "desc.tsv")
	prg := filepath.Join(tmp, "prg.tsv")
	for _, p := range []string{gff, desc, prg} {
		if err := os.WriteFile(p, []byte("ok\n"), 0o644); err != nil {
			t.Fatal(err)
		}
	}
	full := &utils.AnalysisConfig{SnpEffDB: "myDB", Gff: gff, GeneDesc: desc, Prg: prg}
	if err := validateGeneSpaceSetup(full); err != nil {
		t.Fatalf("valid gene space config returned error: %v", err)
	}

	// Descriptions and PRG are optional.
	minimal := &utils.AnalysisConfig{SnpEffDB: "myDB", Gff: gff}
	if err := validateGeneSpaceSetup(minimal); err != nil {
		t.Fatalf("SnpEffDB+GFF config returned error: %v", err)
	}
	if missing := missingGeneSpaceParams(minimal); len(missing) != 0 {
		t.Fatalf("SnpEffDB+GFF reported missing %v", missing)
	}
	// An optional file that is given must exist.
	badDesc := &utils.AnalysisConfig{SnpEffDB: "myDB", Gff: gff, GeneDesc: filepath.Join(tmp, "missing.tsv")}
	if err := validateGeneSpaceSetup(badDesc); err == nil || !strings.Contains(err.Error(), "missing.tsv") {
		t.Fatalf("expected missing description file error, got %v", err)
	}

	// Fully configured with a missing file: must return error.
	bad := &utils.AnalysisConfig{SnpEffDB: "myDB", Gff: filepath.Join(tmp, "missing.gff3"), GeneDesc: desc, Prg: prg}
	if err := validateGeneSpaceSetup(bad); err == nil || !strings.Contains(err.Error(), "missing.gff3") {
		t.Fatalf("expected missing file error, got %v", err)
	}
}

func TestResolveAllSamplesHeadless(t *testing.T) {
	samples := []string{"MO1034", "HB_pool", "LB_pool", "HP_line"}

	t.Run("2p2b", func(t *testing.T) {
		cfg := &utils.AnalysisConfig{
			HighParentName: "HP_line",
			LowParentName:  "MO1034",
			HighBulkName:   "HB_pool",
			LowBulkName:    "LB_pool",
		}
		if err := resolveAllSamples(cfg, samples, false); err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		if cfg.HighParentIdx != 3 || cfg.LowParentIdx != 0 || cfg.HighBulkIdx != 1 || cfg.LowBulkIdx != 2 {
			t.Fatalf("unexpected indices: hp=%d lp=%d hb=%d lb=%d", cfg.HighParentIdx, cfg.LowParentIdx, cfg.HighBulkIdx, cfg.LowBulkIdx)
		}
		bType, idxs, err := bsaseqType(cfg)
		if err != nil || bType != "2p2b" || len(idxs) != 4 {
			t.Fatalf("bsaseqType = (%q, %v, %v), want 2p2b", bType, idxs, err)
		}
	})

	t.Run("lp2b_with_None_high_parent", func(t *testing.T) {
		cfg := &utils.AnalysisConfig{
			HighParentName: "none",
			LowParentName:  "MO1034",
			HighBulkName:   "HB_pool",
			LowBulkName:    "LB_pool",
		}
		if err := resolveAllSamples(cfg, samples, false); err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		if cfg.HighParentName != "None" || cfg.HighParentIdx != -1 {
			t.Fatalf("expected normalized None/-1, got %q/%d", cfg.HighParentName, cfg.HighParentIdx)
		}
		bType, idxs, err := bsaseqType(cfg)
		if err != nil || bType != "lp2b" || len(idxs) != 3 || idxs[0] != 0 || idxs[1] != 1 || idxs[2] != 2 {
			t.Fatalf("bsaseqType = (%q, %v, %v), want lp2b [0 1 2]", bType, idxs, err)
		}
	})

	t.Run("2b_with_None_parents", func(t *testing.T) {
		cfg := &utils.AnalysisConfig{
			HighParentName: "None",
			LowParentName:  "None",
			HighBulkName:   "HB_pool",
			LowBulkName:    "LB_pool",
		}
		if err := resolveAllSamples(cfg, samples, false); err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		bType, idxs, err := bsaseqType(cfg)
		if err != nil || bType != "2b" || len(idxs) != 2 || idxs[0] != 1 || idxs[1] != 2 {
			t.Fatalf("bsaseqType = (%q, %v, %v), want 2b [1 2]", bType, idxs, err)
		}
	})

	t.Run("hphb_with_None_low_parent_and_low_bulk", func(t *testing.T) {
		cfg := &utils.AnalysisConfig{
			HighParentName: "HP_line",
			LowParentName:  "None",
			HighBulkName:   "HB_pool",
			LowBulkName:    "None",
		}
		if err := resolveAllSamples(cfg, samples, false); err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		bType, idxs, err := bsaseqType(cfg)
		if err != nil || bType != "hphb" || len(idxs) != 2 || idxs[0] != 3 || idxs[1] != 1 {
			t.Fatalf("bsaseqType = (%q, %v, %v), want hphb [3 1]", bType, idxs, err)
		}
	})

	t.Run("unknown_sample_noninteractive", func(t *testing.T) {
		cfg := &utils.AnalysisConfig{
			HighParentName: "DOES_NOT_EXIST",
			LowParentName:  "MO1034",
			HighBulkName:   "HB_pool",
			LowBulkName:    "LB_pool",
		}
		err := resolveAllSamples(cfg, samples, false)
		if err == nil || !strings.Contains(err.Error(), "DOES_NOT_EXIST") {
			t.Fatalf("expected unknown sample error, got %v", err)
		}
	})

	t.Run("empty_sample_noninteractive", func(t *testing.T) {
		cfg := &utils.AnalysisConfig{
			HighParentName: "",
			LowParentName:  "MO1034",
			HighBulkName:   "HB_pool",
			LowBulkName:    "LB_pool",
		}
		err := resolveAllSamples(cfg, samples, false)
		if err == nil || !strings.Contains(err.Error(), "not interactive") {
			t.Fatalf("expected non-interactive error, got %v", err)
		}
	})

	t.Run("duplicate_sample_rejected", func(t *testing.T) {
		cfg := &utils.AnalysisConfig{
			HighParentName: "MO1034",
			LowParentName:  "MO1034",
			HighBulkName:   "HB_pool",
			LowBulkName:    "LB_pool",
		}
		err := resolveAllSamples(cfg, samples, false)
		if err == nil || !strings.Contains(err.Error(), "already assigned") {
			t.Fatalf("expected duplicate assignment error, got %v", err)
		}
	})
}

func TestVariantOptionsNaming(t *testing.T) {
	hf := utils.HardFilterConfig{SNP_QD_Min: 2}
	cfg := &utils.AnalysisConfig{Ref: "/ref/Cmos_v1.fa", Caller: "gatk", Merger: "gatk", Threads: 8}
	o := variantOptions(cfg, hf, []string{"a.bam"}, "/out/vcfs")
	if o.Species != "Cmos_v1" || o.RefVer != "Cmos_v1" {
		t.Fatalf("without snpEffDB want names from the FASTA, got %q/%q", o.Species, o.RefVer)
	}
	if o.RefFasta != cfg.Ref || o.OutDir != "/out/vcfs" || o.Threads != 8 || o.HardFilter.SNP_QD_Min != 2 || o.NoMerging || o.NoHardFilter {
		t.Fatalf("options not carried over: %+v", o)
	}
	cfg.SnpEffDB = "Cmoschata"
	if o := variantOptions(cfg, hf, nil, ""); o.Species != "Cmoschata" || o.RefVer != "Cmoschata" {
		t.Fatalf("want snpEffDB names, got %q/%q", o.Species, o.RefVer)
	}
}

func TestHeaderSampleName(t *testing.T) {
	hd := "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n"
	for _, c := range []struct {
		header, want string
		ok           bool
	}{
		{hd + "@RG\tID:rg1\tSM:HB\tPL:ILLUMINA\n", "HB", true},
		{hd + "@RG\tID:lane1\tSM:HB\n@RG\tID:lane2\tSM:HB\r\n", "HB", true}, // ID differs from SM
		{hd + "@RG\tID:rg1\tSM:HB\n@RG\tID:rg2\tSM:LB\n", "", false},
		{hd + "@RG\tID:rg1\tPL:ILLUMINA\n", "", false},
		{hd, "", false},
	} {
		got, err := headerSampleName(c.header)
		if (err == nil) != c.ok || got != c.want {
			t.Errorf("%q: got %q, %v; want %q (ok=%v)", c.header, got, err, c.want, c.ok)
		}
	}
	for _, bad := range []string{"x.sam", filepath.Join(t.TempDir(), "missing.bam")} {
		if name, err := GetBamName(bad); err == nil || name != "" {
			t.Errorf("%s: got %q, %v; want an error and no name", bad, name, err)
		}
	}
}
