package genespace

import (
	"math"
	"testing"

	"github.com/gmaffy/GoBSAseq/filter"
	"github.com/gmaffy/GoBSAseq/stats"
	"github.com/gmaffy/GoBSAseq/utils"
	gw "github.com/gmaffy/genome-whisperer/genespace"
)

// testerTracks is a QTL on chromosome 1 whose high bulk carries the
// high-parent allele at 0.8 and low bulk at 0.2 (ΔSI 0.6); 5:1 is weaker.
func testerTracks() []stats.SmoothedStats {
	row := func(pos int64, hi, lo float64) stats.SmoothedStats {
		return stats.SmoothedStats{CHROM: "1", POS: pos, SmHighSI: hi, SmLowSI: lo, SmDeltaSI: hi - lo,
			SmDeltaSI2: (hi - lo) * (hi - lo), SmAFDev: lo - 0.5, ReadVar0: 0.0005}
	}
	return []stats.SmoothedStats{row(5000, 0.52, 0.48), row(1000, 0.8, 0.2), row(2000, 0.8, 0.2), row(3000, 0.8, 0.2)} // unsorted: the tester sorts
}

// counts builds SiteCounts from parent genotypes and bulk REF/ALT reads.
func counts(hp, lp []int8, hb, lb []int32) filter.SiteCounts {
	return filter.SiteCounts{
		AD: [filter.NumSlots][]int32{nil, nil, hb, lb},
		GT: [filter.NumSlots][]int8{hp, lp, nil, nil},
	}
}

func testInput(mode, refParent string, sites map[filter.SiteKey]filter.SiteCounts) Input {
	return Input{
		Cfg:  utils.AnalysisConfig{Population: "F2", HighBulkSize: 20, LowBulkSize: 20, RefParent: refParent},
		Mode: mode, Counts: sites, Smoothed: testerTracks(),
		Thresholds: stats.Thresholds{BRMU: 3, Rho: 0.01},
	}
}

func newTestTester(t *testing.T, mode, refParent string, sites map[filter.SiteKey]filter.SiteCounts) *bulkTester {
	t.Helper()
	bt, err := newBulkTester(testInput(mode, refParent, sites))
	if err != nil {
		t.Fatal(err)
	}
	return bt
}

func TestBulkTester(t *testing.T) {
	hom1, hom0, miss := []int8{1, 1}, []int8{0, 0}, []int8{-1, -1}
	type tc struct {
		name           string
		mode, ref      string
		pos            int
		alt            string
		sc             filter.SiteCounts
		testable       bool
		minConc        float64
		maxConc        float64
		allele, susAll string
	}
	cases := []tc{
		// High parent ALT, enriched in the high bulk beyond the track: tracks the QTL.
		{"causal", "2p2b", "none", 2000, "G", counts(hom1, hom0, []int32{5, 45}, []int32{40, 10}), true, 0.99, 1, "1", "0"},
		// Polarity from the low parent alone.
		{"low parent only", "lp2b", "none", 2000, "G", counts(nil, hom0, []int32{5, 45}, []int32{40, 10}), true, 0.99, 1, "1", "0"},
		// Same reads with the high parent carrying REF: the high-parent allele
		// is depleted in the high bulk, against the + track.
		{"wrong direction", "2p2b", "none", 2000, "G", counts(hom0, hom1, []int32{5, 45}, []int32{40, 10}), true, 0, 0.01, "", ""},
		// Unlinked: equal frequencies in both bulks.
		{"unlinked", "2p2b", "none", 2000, "G", counts(hom1, hom0, []int32{25, 25}, []int32{25, 25}), true, 0, 0.05, "", ""},
		// Both parents ALT: not from the cross.
		{"parents share allele", "2p2b", "none", 2000, "G", counts(hom1, hom1, []int32{5, 45}, []int32{40, 10}), true, 0, 0, "", ""},
		// No parent call and no --ref-parent: |ΔSI| against |track|; ALT is enriched in the high bulk.
		{"unpolarized", "2b", "none", 2000, "G", counts(miss, nil, []int32{5, 45}, []int32{40, 10}), true, 0.99, 1, "1", "0"},
		{"unpolarized REF up", "2b", "none", 2000, "G", counts(nil, nil, []int32{45, 5}, []int32{10, 40}), true, 0.99, 1, "0", "1"},
		// 2b --ref-parent low: ALT is the high-parent allele.
		{"ref-parent low", "2b", "low", 2000, "G", counts(nil, nil, []int32{5, 45}, []int32{40, 10}), true, 0.99, 1, "1", "0"},
		// Multiallelic: ALT 2 segregates, ALT 1 does not.
		{"multiallelic", "2p2b", "none", 2000, "T,G", filter.SiteCounts{
			AD: [filter.NumSlots][]int32{nil, nil, {5, 1, 45}, {40, 1, 10}}, GT: [filter.NumSlots][]int8{{2, 2}, {0, 0}, nil, nil}}, true, 0.99, 1, "2", "0"},
		// Low-bulk-only: an ordinary QTL depletes the high-parent allele in the
		// low bulk (AFDev < 0), so the high-parent allele marks the high phenotype.
		{"low bulk only", "2plb", "none", 2000, "G", counts(hom1, hom0, nil, []int32{42, 8}), true, 0.99, 1, "1", "0"},
		// Where the track is not BRM-significant there is nothing to follow.
		{"no signal", "2p2b", "none", 5000, "G", counts(hom1, hom0, []int32{5, 45}, []int32{40, 10}), false, 0, 0, "", ""},
		// One bulk without polarity cannot be scored.
		{"one bulk unpolarized", "2plb", "none", 2000, "G", counts(miss, nil, nil, []int32{42, 8}), false, 0, 0, "", ""},
		// No reads in a bulk.
		{"no depth", "2p2b", "none", 2000, "G", counts(hom1, hom0, []int32{0, 0}, []int32{40, 10}), false, 0, 0, "", ""},
	}
	for _, c := range cases {
		key := filter.SiteKey{Chrom: "1", Pos: c.pos, Ref: "A", Alt: c.alt}
		bt := newTestTester(t, c.mode, c.ref, map[filter.SiteKey]filter.SiteCounts{key: c.sc})
		got := bt.test("1", gw.Variant{POS: c.pos, REF: "A", ALT: c.alt})
		if got.Testable != c.testable || got.Concordance < c.minConc || got.Concordance > c.maxConc {
			t.Errorf("%s: got testable=%v concordance=%.4f, want testable=%v in [%g, %g]",
				c.name, got.Testable, got.Concordance, c.testable, c.minConc, c.maxConc)
		}
		if c.allele != "" && (got.Allele != c.allele || got.SusAllele != c.susAll || got.Mode != bulkModeAF) {
			t.Errorf("%s: got allele %q sus %q mode %q, want %q %q %q", c.name, got.Allele, got.SusAllele, got.Mode, c.allele, c.susAll, bulkModeAF)
		}
	}

	// A variant missing from the counts is untestable.
	bt := newTestTester(t, "2p2b", "none", nil)
	if got := bt.test("1", gw.Variant{POS: 2000, REF: "A", ALT: "G"}); got.Testable {
		t.Errorf("variant without counts scored: %+v", got)
	}
}

// One-bulk scoring centres the read fraction on the p0 of the high allele's
// polarity: with REF mapping bias, a high-parent REF allele at 0.6 in an
// unlinked region is no deviation.
func TestBulkTesterOneBulkP0(t *testing.T) {
	key := filter.SiteKey{Chrom: "1", Pos: 2000, Ref: "A", Alt: "G"}
	hom1, hom0 := []int8{1, 1}, []int8{0, 0}
	// Low bulk only, high parent REF: 30 of 50 reads REF (0.6).
	sites := map[filter.SiteKey]filter.SiteCounts{key: counts(hom0, hom1, nil, []int32{30, 20})}
	in := testInput("2plb", "none", sites)
	// The track says the low bulk is depleted for the high allele, so a
	// variant at 0.6 runs against it with the theoretical p0 0.5 …
	bt, err := newBulkTester(in)
	if err != nil {
		t.Fatal(err)
	}
	theory := bt.test("1", gw.Variant{POS: 2000, REF: "A", ALT: "G"})
	// … and is null-like once p0 = 0.6 where the high allele is REF.
	in.OneBulkP0 = [2]float64{0.6, 0.4}
	if bt, err = newBulkTester(in); err != nil {
		t.Fatal(err)
	}
	biased := bt.test("1", gw.Variant{POS: 2000, REF: "A", ALT: "G"})
	if !theory.Testable || !biased.Testable || theory.Concordance > 1e-3 || biased.Concordance > 0.1 {
		t.Errorf("theoretical %+v, bias-corrected %+v: want both discordant", theory, biased)
	}
	// Fully depleted to 0.2 against p0 0.6: concordant.
	sites[key] = counts(hom0, hom1, nil, []int32{10, 40})
	if got := bt.test("1", gw.Variant{POS: 2000, REF: "A", ALT: "G"}); got.Concordance < 0.99 || got.Allele != "0" {
		t.Errorf("depleted high allele: %+v", got)
	}
	if bt.p0Pol != [2]float64{0.6, 0.4} {
		t.Errorf("p0 by polarity %v", bt.p0Pol)
	}
	in.OneBulkP0 = [2]float64{}
	if bt, _ = newBulkTester(in); bt.p0Pol != [2]float64{0.5, 0.5} {
		t.Errorf("unset p0 should fall back to the population's: %v", bt.p0Pol)
	}
}

func TestTrackPosterior(t *testing.T) {
	// Beyond the track in its direction scores as well as on it.
	on := trackPosterior(0.6, 0.6, 0.005, 0.02, false)
	beyond := trackPosterior(0.9, 0.6, 0.005, 0.02, false)
	if on < 0.99 || beyond < on {
		t.Errorf("on=%v beyond=%v, want both ≈ 1 and beyond ≥ on", on, beyond)
	}
	// Mirror image for a negative track.
	if p := trackPosterior(-0.9, -0.6, 0.005, 0.02, false); math.Abs(p-beyond) > 1e-12 {
		t.Errorf("negative track: %v, want %v", p, beyond)
	}
	// At zero the null wins; the opposite direction is decisively H0.
	if p := trackPosterior(0, 0.6, 0.005, 0.02, false); p > 1e-6 {
		t.Errorf("x=0: %v", p)
	}
	if p := trackPosterior(-0.6, 0.6, 0.005, 0.02, false); p > 1e-6 {
		t.Errorf("opposite direction: %v", p)
	}
	// Folding doubles the null likelihood.
	a, b := trackPosterior(0.3, 0.6, 0.005, 0.02, false), trackPosterior(0.3, 0.6, 0.005, 0.02, true)
	if want := a / (a + 2*(1-a)); math.Abs(b-want) > 1e-12 {
		t.Errorf("folded: %v, want %v", b, want)
	}
}
