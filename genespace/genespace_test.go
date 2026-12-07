package genespace

import (
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/gmaffy/GoBSAseq/filter"
	"github.com/gmaffy/GoBSAseq/stats"
	"github.com/gmaffy/GoBSAseq/utils"
)

func TestGTLines(t *testing.T) {
	cfg := utils.AnalysisConfig{HighParentName: "HP", LowParentName: "LP", HighBulkName: "HB", LowBulkName: "LB"}
	for _, tc := range []struct {
		mode, dir string
		res, sus  []string
	}{
		{"2p2b", "+", []string{"HP.GT", "HB.GT"}, []string{"LP.GT", "LB.GT"}},
		// At a "−" locus the high bulk carries the low parent's allele.
		{"2p2b", "−", []string{"LP.GT", "HB.GT"}, []string{"HP.GT", "LB.GT"}},
		{"2p2b", "mixed", []string{"HP.GT", "HB.GT"}, []string{"LP.GT", "LB.GT"}},
		{"2b", "none", []string{"HB.GT"}, []string{"LB.GT"}},
		{"2b", "−", []string{"HB.GT"}, []string{"LB.GT"}},
		{"2phb", "+", []string{"HP.GT", "HB.GT"}, []string{"LP.GT"}},
		// Low-bulk-only modes: Direction is the sign of AFDev in the low bulk,
		// so an ordinary QTL is "−" and a transgressive one "+".
		{"2plb", "−", []string{"HP.GT"}, []string{"LP.GT", "LB.GT"}},
		{"2plb", "+", []string{"LP.GT"}, []string{"HP.GT", "LB.GT"}},
		{"hp2b", "+", []string{"HP.GT", "HB.GT"}, []string{"LB.GT"}},
		{"hp2b", "−", []string{"HB.GT"}, []string{"HP.GT", "LB.GT"}},
		{"lp2b", "−", []string{"LP.GT", "HB.GT"}, []string{"LB.GT"}},
		{"hplb", "−", []string{"HP.GT"}, []string{"LB.GT"}},
		{"lphb", "+", []string{"HB.GT"}, []string{"LP.GT"}},
		// One side of the contrast only.
		{"hphb", "+", []string{"HP.GT", "HB.GT"}, nil},
		{"lplb", "−", nil, []string{"LP.GT", "LB.GT"}},
		{"lplb", "+", []string{"LP.GT"}, []string{"LB.GT"}},
		{"hplb", "+", nil, []string{"HP.GT", "LB.GT"}},
		{"lphb", "−", []string{"LP.GT", "HB.GT"}, nil},
		{"bad", "+", nil, nil},
	} {
		res, sus := gtLines(cfg, tc.mode, tc.dir)
		if !slices.Equal(res, tc.res) || !slices.Equal(sus, tc.sus) {
			t.Errorf("%s %s: got res=%v sus=%v, want res=%v sus=%v", tc.mode, tc.dir, res, sus, tc.res, tc.sus)
		}
	}
}

func TestIntervalsAndRegions(t *testing.T) {
	final := []stats.FinalQTL{
		{Chrom: "chr2", Start: 1000, Stop: 5000, SpanStart: 500, SpanStop: 6500, Consensus: true, Direction: "+"},
		{Chrom: "chr3", Start: 3000, Stop: 4000, SpanStart: 2800, SpanStop: 4200, Consensus: false},
	}
	core := Intervals(final, false)
	if len(core) != 1 || core[0] != (Interval{"chr2", 1000, 5000, "+"}) {
		t.Fatalf("core intervals = %+v, want [chr2:1000-5000 +]", core)
	}
	span := Intervals(final, true)
	if len(span) != 1 || span[0].Start != 500 || span[0].Stop != 6500 {
		t.Fatalf("span intervals = %+v, want [chr2:500-6500]", span)
	}
	// Regions add the promoter window, clamped at position 1.
	regs := Regions(append(core, span...))
	if regs[0] != (filter.Region{Chrom: "chr2", Start: 1, Stop: 5000 + PromoterLength}) || regs[1].Stop != 6500+PromoterLength {
		t.Errorf("regions = %+v", regs)
	}
}

// score ranks genes from an annotated table on the bulk read counts: the gene
// whose variant follows the QTL signal comes first, the one whose variant is
// unlinked has no concordant variant.
func TestScore(t *testing.T) {
	dir := t.TempDir()
	write := func(name, body string) string {
		p := filepath.Join(dir, name)
		if err := os.WriteFile(p, []byte(body), 0o644); err != nil {
			t.Fatal(err)
		}
		return p
	}
	gff := write("a.gff", strings.Join([]string{
		"1\t.\tgene\t1500\t2500\t.\t+\t.\tID=gA",
		"1\t.\tmRNA\t1500\t2500\t.\t+\t.\tID=gA.1;Parent=gA",
		"1\t.\tgene\t2600\t3500\t.\t+\t.\tID=gB",
		"1\t.\tmRNA\t2600\t3500\t.\t+\t.\tID=gB.1;Parent=gB",
	}, "\n")+"\n")
	table := write("v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tHP.GT\tLP.GT\tHB.GT\tLB.GT\tSNPEFF_EFFECT\tSNPEFF_IMPACT\tSNPEFF_GENE_NAME",
		// Genotype calls cannot tell these apart: both bulks are 0/1.
		"1\t2000\tA\tG\tG/G\tA/A\tA/G\tA/G\tmissense_variant\tMODERATE\tgA",
		"1\t3000\tA\tG\tG/G\tA/A\tA/G\tA/G\tmissense_variant\tMODERATE\tgB",
	}, "\n")+"\n")
	hom1, hom0 := []int8{1, 1}, []int8{0, 0}
	in := testInput("2p2b", "none", map[filter.SiteKey]filter.SiteCounts{
		{Chrom: "1", Pos: 2000, Ref: "A", Alt: "G"}: counts(hom1, hom0, []int32{5, 45}, []int32{40, 10}),
		{Chrom: "1", Pos: 3000, Ref: "A", Alt: "G"}: counts(hom1, hom0, []int32{25, 25}, []int32{26, 24}),
	})
	in.Cfg.HighParentName, in.Cfg.LowParentName, in.Cfg.HighBulkName, in.Cfg.LowBulkName = "HP", "LP", "HB", "LB"
	in.Cfg.Gff, in.Cfg.OutputDir = gff, dir
	jobs := plan(in, []Interval{{Chrom: "1", Start: 1000, Stop: 4000, Direction: "+"}, {Chrom: "2", Start: 1, Stop: 10, Direction: "+"}})
	res := score(in, table, jobs)
	if len(res) != 2 || res[0].err != nil || res[1].err == nil {
		t.Fatalf("want chr 1 ranked and chr 2 (no genes) failed, got %+v", res)
	}
	// gB counts gA's variant only as a promoter (upstream) variant.
	rows := res[0].rows
	if len(rows) != 2 || rows[0].Gene != "gA" || rows[0].NumConcordant != 1 || rows[0].BestMode != bulkModeAF ||
		rows[0].TopEffect != "missense_variant" || rows[1].TopPos == 3000 {
		t.Errorf("rows: %+v", rows)
	}
	for _, v := range rows[1].ConcordantVariants {
		if v.POS == 3000 {
			t.Errorf("unlinked variant counted as concordant: %+v", v)
		}
	}
	for _, ext := range []string{".xlsx", ".tsv"} {
		if _, err := os.Stat(filepath.Join(dir, "gene_space", "GeneSpace_1_1000-4000"+ext)); err != nil {
			t.Error(err)
		}
	}

	// Without counts, genotype concordance applies: no variant separates the
	// groups (both bulks 0/1), so neither gene has a concordant variant.
	in.Counts = nil
	res = score(in, table, jobs[:1])
	if res[0].err != nil || res[0].rows[0].NumConcordant != 0 || res[0].rows[1].NumConcordant != 0 {
		t.Errorf("genotype concordance: %+v", res[0])
	}

	// A missing GFF fails every interval.
	in.Cfg.Gff = filepath.Join(dir, "missing.gff")
	if res = score(in, table, jobs); res[0].err == nil || res[1].err == nil {
		t.Errorf("missing GFF: %+v", res)
	}
}

// Run returns early, without SnpEff, when gene space cannot run.
func TestRunSkips(t *testing.T) {
	in := testInput("hphb", "none", nil)
	if err := Run(in, []Interval{{Chrom: "1", Start: 1, Stop: 10, Direction: "+"}}); err != nil {
		t.Errorf("no --snpEffDB: %v", err)
	}
	in.Cfg.SnpEffDB, in.Cfg.Gff = "db", "a.gff"
	in.Cfg.HighParentName, in.Cfg.HighBulkName = "HP", "HB"
	if err := Run(in, []Interval{{Chrom: "1", Start: 1, Stop: 10, Direction: "+"}}); err != nil {
		t.Errorf("hphb has no low-phenotype group: %v", err)
	}
}
