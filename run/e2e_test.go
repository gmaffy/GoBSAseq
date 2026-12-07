package run

import (
	"bufio"
	"fmt"
	"math"
	"math/rand/v2"
	"os"
	"path/filepath"
	"sort"
	"strconv"
	"strings"
	"testing"

	"github.com/gmaffy/GoBSAseq/stats"
	"github.com/gmaffy/GoBSAseq/utils"
)

// simGamete is one recombinant chromosome: its parental origin (1 = high
// parent) is start before the first crossover and flips at each one.
type simGamete struct {
	start int
	xo    []int
}

func (g simGamete) at(pos int) int {
	if sort.SearchInts(g.xo, pos)%2 == 0 {
		return g.start
	}
	return 1 - g.start
}

// simulateF2VCF writes a 2-parent, 2-bulk F2 BSA VCF: chromosomes of chromLen
// bp and 1 Morgan each, nSNP markers per chromosome, nF2 plants of which the
// top and bottom bulk (by phenotype) are pooled and read at ~40×. An additive
// QTL sits at qtlChrom:qtlPos (chromosome index from 0; none if negative).
// The high parent carries the high-phenotype allele.
func simulateF2VCF(t *testing.T, path string, seed uint64, nChrom, chromLen, nSNP, nF2, bulk, qtlChrom, qtlPos int) {
	t.Helper()
	rng := rand.New(rand.NewPCG(seed, seed^0x9e3779b97f4a7c15))
	poisson := func(lambda float64) int {
		l, k, p := math.Exp(-lambda), 0, 1.0
		for {
			p *= rng.Float64()
			if p <= l {
				return k
			}
			k++
		}
	}
	newGamete := func() simGamete {
		g := simGamete{start: rng.IntN(2)}
		for range poisson(1) {
			g.xo = append(g.xo, rng.IntN(chromLen))
		}
		sort.Ints(g.xo)
		return g
	}

	type plant struct {
		pheno float64
		gams  [][2]simGamete
	}
	plants := make([]plant, nF2)
	for i := range plants {
		p := plant{gams: make([][2]simGamete, nChrom)}
		for c := range p.gams {
			p.gams[c] = [2]simGamete{newGamete(), newGamete()}
		}
		q := 0
		if qtlChrom >= 0 {
			q = p.gams[qtlChrom][0].at(qtlPos) + p.gams[qtlChrom][1].at(qtlPos)
		}
		p.pheno = float64(q) + 0.8*rng.NormFloat64()
		plants[i] = p
	}
	sort.Slice(plants, func(i, j int) bool { return plants[i].pheno < plants[j].pheno })
	low, high := plants[:bulk], plants[nF2-bulk:]
	freq := func(b []plant, c, pos int) float64 {
		n := 0
		for _, p := range b {
			n += p.gams[c][0].at(pos) + p.gams[c][1].at(pos)
		}
		return float64(n) / float64(2*len(b))
	}

	f, err := os.Create(path)
	if err != nil {
		t.Fatal(err)
	}
	w := bufio.NewWriter(f)
	fmt.Fprintln(w, "##fileformat=VCFv4.2")
	for c := range nChrom {
		fmt.Fprintf(w, "##contig=<ID=chr%d,length=%d>\n", c+1, chromLen)
	}
	fmt.Fprintln(w, `##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">`)
	fmt.Fprintln(w, `##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">`)
	fmt.Fprintln(w, `##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">`)
	fmt.Fprintln(w, `##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">`)
	fmt.Fprintln(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHP\tLP\tHB\tLB")
	const bases = "ACGT"
	for c := range nChrom {
		pos := rng.Perm(chromLen - 1)[:nSNP]
		sort.Ints(pos)
		for _, p := range pos {
			p++
			highIsAlt := rng.IntN(2) == 0
			cols := make([]string, 0, 4)
			for _, parentHigh := range []bool{true, false} {
				d := 15 + rng.IntN(16)
				if parentHigh == highIsAlt {
					cols = append(cols, fmt.Sprintf("1/1:0,%d:%d:60", d, d))
				} else {
					cols = append(cols, fmt.Sprintf("0/0:%d,0:%d:60", d, d))
				}
			}
			for _, b := range [][]plant{high, low} {
				fa := freq(b, c, p)
				if !highIsAlt {
					fa = 1 - fa
				}
				d := max(5, int(40+8*rng.NormFloat64()))
				a := 0
				for range d {
					if rng.Float64() < fa {
						a++
					}
				}
				r := d - a
				gt := "0/1"
				switch {
				case a == 0:
					gt = "0/0"
				case r == 0:
					gt = "1/1"
				}
				cols = append(cols, fmt.Sprintf("%s:%d,%d:%d:30", gt, r, a, d))
			}
			ref := rng.IntN(4)
			alt := (ref + 1 + rng.IntN(3)) % 4
			fmt.Fprintf(w, "chr%d\t%d\t.\t%c\t%c\t500\tPASS\t.\tGT:AD:DP:GQ\t%s\n",
				c+1, p, bases[ref], bases[alt], strings.Join(cols, "\t"))
		}
	}
	if err := w.Flush(); err != nil {
		t.Fatal(err)
	}
	if err := f.Close(); err != nil {
		t.Fatal(err)
	}
}

// readFinalQTLs returns the rows of a final QTL TSV as column → value maps.
func readFinalQTLs(t *testing.T, path string) []map[string]string {
	t.Helper()
	b, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimRight(string(b), "\n"), "\n")
	head := strings.Split(lines[0], "\t")
	var rows []map[string]string
	for _, l := range lines[1:] {
		row := map[string]string{}
		for i, v := range strings.Split(l, "\t") {
			if i < len(head) {
				row[head[i]] = v
			}
		}
		rows = append(rows, row)
	}
	return rows
}

// TestRunEndToEnd runs the whole VCF pipeline on a simulated F2 with one QTL,
// in a two-bulk and a low-bulk-only mode: the consensus QTL must cover the
// true position, point the expected way, and be the only one.
func TestRunEndToEnd(t *testing.T) {
	if testing.Short() {
		t.Skip("end-to-end run")
	}
	const qtlChrom, qtlPos = 1, 3_000_000
	vcf := filepath.Join(t.TempDir(), "sim.vcf")
	simulateF2VCF(t, vcf, 7, 2, 6_000_000, 1500, 1000, 20, qtlChrom, qtlPos)

	for _, c := range []struct {
		parents, bulks [2]string
		mode, dir      string
	}{
		{[2]string{"HP", "LP"}, [2]string{"HB", "LB"}, "2p2b", "+"},
		{[2]string{"HP", "LP"}, [2]string{"None", "LB"}, "2plb", "−"},
	} {
		t.Run(c.mode, func(t *testing.T) {
			out := t.TempDir()
			cfg := e2eConfig(vcf, out, c.parents, c.bulks)
			if err := Run(&cfg, e2eHardFilter); err != nil {
				t.Fatal(err)
			}
			rows := readFinalQTLs(t, filepath.Join(out, "qtls", "GoBSAseq."+c.mode+".final.qtl.tsv"))
			var cons []map[string]string
			for _, r := range rows {
				if r["Consensus"] == "yes" {
					cons = append(cons, r)
				}
			}
			if len(cons) != 1 {
				t.Fatalf("want one consensus QTL, got %d: %v", len(cons), rows)
			}
			q := cons[0]
			start, _ := strconv.Atoi(q["Span_Start"])
			stop, _ := strconv.Atoi(q["Span_Stop"])
			if q["Chrom"] != "chr2" || start > qtlPos || stop < qtlPos || q["Direction"] != c.dir {
				t.Errorf("QTL %s:%d-%d direction %s; want chr2 spanning %d, direction %s",
					q["Chrom"], start, stop, q["Direction"], qtlPos, c.dir)
			}
			final := []stats.FinalQTL{{Chrom: q["Chrom"], Consensus: true, Direction: q["Direction"]}}
			if w := invertedPolarityWarning(cfg.SignedDeltaSI(c.mode), c.mode, final); w != "" {
				t.Errorf("unexpected polarity warning %q", w)
			}
		})
	}
}

// TestRunEndToEndNull: no consensus QTL on a simulated F2 without one.
func TestRunEndToEndNull(t *testing.T) {
	if testing.Short() {
		t.Skip("end-to-end run")
	}
	vcf := filepath.Join(t.TempDir(), "null.vcf")
	simulateF2VCF(t, vcf, 3, 2, 6_000_000, 1500, 1000, 20, -1, 0)
	out := t.TempDir()
	cfg := e2eConfig(vcf, out, [2]string{"HP", "LP"}, [2]string{"HB", "LB"})
	if err := Run(&cfg, e2eHardFilter); err != nil {
		t.Fatal(err)
	}
	for _, r := range readFinalQTLs(t, filepath.Join(out, "qtls", "GoBSAseq.2p2b.final.qtl.tsv")) {
		if r["Consensus"] == "yes" {
			t.Errorf("consensus QTL on null data: %v", r)
		}
	}
}

func e2eConfig(vcf, out string, parents, bulks [2]string) utils.AnalysisConfig {
	return utils.AnalysisConfig{
		VCF: vcf, Population: "F2", WindowSize: 2_000_000, StepSize: 100_000,
		BrmAlpha: 0.01, MinQTLMarkers: 5, SplitMultiallelic: true, MinPooledMAF: -1,
		RefParent: "none", OneBulkP0Mode: "empirical", NullReps: 50, NoNullCache: true,
		OutputDir:      out,
		HighParentName: parents[0], LowParentName: parents[1], HighParentDepth: 5, LowParentDepth: 5,
		HighBulkName: bulks[0], LowBulkName: bulks[1], HighBulkDepth: 10, LowBulkDepth: 10,
		HighBulkSize: 20, LowBulkSize: 20, Threads: 2,
	}
}

// e2eHardFilter is the CLI's default hard filter.
var e2eHardFilter = utils.HardFilterConfig{
	SNP_QD_Min: 2, SNP_QUAL_Min: 30, SNP_SOR_Max: 3, SNP_FS_Max: 60, SNP_MQ_Min: 40,
	SNP_MQRankSum_Min: -12.5, SNP_ReadPosRankSum_Min: -8,
	INDEL_QD_Min: 2, INDEL_QUAL_Min: 30, INDEL_FS_Max: 200, INDEL_ReadPosRankSum_Min: -20, INDEL_SOR_Max: 10,
}
