package genespace

// Gene-space variant scoring from bulk allele counts.
//
// Genotype calls cannot score pooled bulks: a bulk holding both alleles is
// called 0/1 at any allele frequency. bulkTester instead asks whether a
// candidate variant's bulk read counts follow the QTL signal at its position,
// in the units and variance model of the smoothed tracks and BRM:
//
//	x   the variant's statistic: ΔSI = SI_high − SI_low (two bulks) or
//	    AFDev = SI − p0 (one bulk, p0 for the high-parent allele's
//	    polarity as RawStats set it), SI the high-parent allele's read
//	    fraction; |ΔSI| when polarity is unknown (two bulks only).
//	μ   the BRM signal of the nearest smoothed marker (smoothed ΔSI, AFDev,
//	    or √ΔSI²c in 2b without --ref-parent).
//	H1  the variant tracks the locus: x ~ N(μ', s1²) for some μ' at least as
//	    far from 0 as μ, in μ's direction. Smoothing dilutes the causal
//	    contrast, so a variant beyond the track is not penalised. s1² is read
//	    variance at the smoothed bulk frequencies, overdispersed by th.Rho.
//	H0  an unlinked segregating variant: x ~ N(0, s0²), read variance at p0
//	    plus pool-sampling variance p0(1−p0)/(c·n) per bulk.
//
// The concordance is P(H1 | x) with equal priors, so MinConcordance 0.9 asks
// for a 9:1 likelihood ratio. Variants are only scored where the smoothed
// marker is BRM-significant (|z| ≥ th.BRMU): elsewhere there is no locus
// signal to follow. Parents fix polarity from homozygous calls, and a variant
// both parents carry homozygously scores 0, since it cannot come from the
// cross.

import (
	"cmp"
	"math"
	"slices"
	"sort"
	"strconv"
	"strings"

	"github.com/gmaffy/GoBSAseq/filter"
	"github.com/gmaffy/GoBSAseq/stats"
	"github.com/gmaffy/GoBSAseq/utils"
	gw "github.com/gmaffy/genome-whisperer/genespace"
)

// bulkModeAF is the gene-space Mode reported for read-count concordance.
const bulkModeAF = "AF"

type bulkTester struct {
	sites        map[filter.SiteKey]filter.SiteCounts
	tracks       map[string][]stats.SmoothedStats // by chromosome, position-sorted
	brm          stats.BRMScorer
	u, rho       float64
	p0           float64    // the population's expected high-parent allele frequency
	p0Pol        [2]float64 // one bulk: p0 where the high allele is REF, ALT
	poolH, poolL float64    // pool-sampling variance of each bulk's frequency
	hasHB, hasLB bool
	refParent    string // 2b only: --ref-parent ("high", "low" or "none")
}

func newBulkTester(in Input) (*bulkTester, error) {
	brm, err := stats.NewBRMScorer(in.Cfg, in.Mode)
	if err != nil {
		return nil, err
	}
	pop, err := utils.ParsePopulation(in.Cfg.Population)
	if err != nil {
		return nil, err
	}
	high, low, _, err := in.Cfg.BulkSizes(in.Mode)
	if err != nil {
		return nil, err
	}
	hasHB, hasLB, _, _ := stats.BulkFlags(in.Mode)
	t := &bulkTester{
		sites: in.Counts, tracks: map[string][]stats.SmoothedStats{}, brm: brm,
		u: in.Thresholds.BRMU, rho: in.Thresholds.Rho, p0: pop.P0, p0Pol: in.OneBulkP0,
		hasHB: hasHB, hasLB: hasLB,
	}
	for k, p := range t.p0Pol {
		if !(p > 0 && p < 1) {
			t.p0Pol[k] = pop.P0
		}
	}
	v := pop.P0 * (1 - pop.P0)
	if hasHB {
		t.poolH = v / (pop.VarScale * float64(high))
	}
	if hasLB {
		t.poolL = v / (pop.VarScale * float64(low))
	}
	if in.Mode == "2b" {
		t.refParent = in.Cfg.RefParent
	}
	for i := range in.Smoothed {
		s := in.Smoothed[i]
		t.tracks[s.CHROM] = append(t.tracks[s.CHROM], s)
	}
	for _, sm := range t.tracks {
		slices.SortStableFunc(sm, func(a, b stats.SmoothedStats) int { return cmp.Compare(a.POS, b.POS) })
	}
	return t, nil
}

// test is the gw.VariantTester: the best-scoring ALT of the variant.
func (t *bulkTester) test(chrom string, v gw.Variant) gw.SNPTest {
	sc, ok := t.sites[filter.SiteKey{Chrom: chrom, Pos: v.POS, Ref: v.REF, Alt: v.ALT}]
	row := t.nearest(chrom, int64(v.POS))
	if !ok || row == nil {
		return gw.SNPTest{}
	}
	mu := t.brm.Signal(row)
	if math.IsNaN(mu) || mu == 0 || (t.u > 0 && t.brm.Z(row, t.rho) < t.u) {
		return gw.SNPTest{} // no significant bulk contrast here to follow
	}
	var best gw.SNPTest
	for i, alt := range strings.Split(v.ALT, ",") {
		if !realAllele(alt) {
			continue
		}
		if r := t.testAllele(sc, i+1, row, mu); r.Testable && (!best.Testable || r.Concordance > best.Concordance) {
			best = r
		}
	}
	return best
}

// testAllele scores the biallelic view REF vs ALT k.
func (t *bulkTester) testAllele(sc filter.SiteCounts, k int, row *stats.SmoothedStats, mu float64) gw.SNPTest {
	h, ok := t.highAllele(sc, k)
	if !ok {
		return gw.SNPTest{Testable: true} // the parents rule it out of the cross
	}
	if h < 0 && !(t.hasHB && t.hasLB) {
		return gw.SNPTest{} // a one-bulk deviation needs polarity
	}
	a := h // the allele whose read fraction is tracked
	if a < 0 {
		a = k
	}
	fH, dH, okH := readFraction(sc.AD[filter.SlotHB], a, k)
	fL, dL, okL := readFraction(sc.AD[filter.SlotLB], a, k)
	if (t.hasHB && !okH) || (t.hasLB && !okL) {
		return gw.SNPTest{}
	}
	p1 := t.p0Pol[0] // one bulk: the null for the high allele's polarity
	if h > 0 {
		p1 = t.p0Pol[1]
	}

	rv := func(f float64, d int) float64 {
		f = min(max(f, 0.01), 0.99)
		return f * (1 - f) * (1 + float64(d-1)*t.rho) / float64(d)
	}
	var x, var1, var0 float64
	switch {
	case t.hasHB && t.hasLB:
		x = fH - fL
		var1 = rv(row.SmHighSI, dH) + rv(row.SmLowSI, dL)
		var0 = rv(t.p0, dH) + rv(t.p0, dL) + t.poolH + t.poolL
	case t.hasHB:
		x = fH - p1
		var1 = rv(row.SmHighSI, dH)
		var0 = rv(p1, dH) + t.poolH
	default:
		x = fL - p1
		var1 = rv(row.SmLowSI, dL)
		var0 = rv(p1, dL) + t.poolL
	}

	var res int // the allele that marks the high-phenotype group
	if h >= 0 {
		// The high-parent allele marks the high phenotype at an ordinary
		// locus: enriched in the high bulk, or depleted in a lone low bulk.
		ordinary := mu > 0
		if !t.hasHB {
			ordinary = mu < 0
		}
		res = h
		if !ordinary {
			res = k - h
		}
	} else {
		if x > 0 {
			res = k // ALT enriched in the high bulk
		}
		x, mu = math.Abs(x), math.Abs(mu)
	}
	return gw.SNPTest{
		Concordance: trackPosterior(x, mu, var1, var0, h < 0),
		Mode:        bulkModeAF,
		Allele:      strconv.Itoa(res),
		SusAllele:   strconv.Itoa(k - res),
		Testable:    true,
	}
}

// trackPosterior is P(H1 | x) with equal priors, for H1: x ~ N(μ', var1) with
// μ' at least as far from 0 as mu in mu's direction, and H0: x ~ N(0, var0),
// folded at 0 when x is a magnitude.
func trackPosterior(x, mu, var1, var0 float64, folded bool) float64 {
	m := mu
	if (mu > 0 && x > mu) || (mu < 0 && x < mu) {
		m = x
	}
	l1 := -(x-m)*(x-m)/(2*var1) - 0.5*math.Log(var1)
	l0 := -x*x/(2*var0) - 0.5*math.Log(var0)
	if folded {
		l0 += math.Ln2
	}
	return 1 / (1 + math.Exp(l0-l1))
}

// highAllele returns the high-parent allele (0 or k) of the view REF vs ALT
// k: from the parents' homozygous calls, else from --ref-parent in 2b, else -1
// (unknown). ok is false when both parents are homozygous for the same
// allele, so the variant cannot come from the cross.
func (t *bulkTester) highAllele(sc filter.SiteCounts, k int) (h int, ok bool) {
	hp, lp := homAllele(sc.GT[filter.SlotHP], k), homAllele(sc.GT[filter.SlotLP], k)
	switch {
	case hp >= 0 && lp >= 0:
		return hp, hp != lp
	case hp >= 0:
		return hp, true
	case lp >= 0:
		return k - lp, true
	}
	switch t.refParent {
	case "high":
		return 0, true
	case "low":
		return k, true
	}
	return -1, true
}

// homAllele returns the allele (0 or k) a genotype call is homozygous for, or
// -1 for a missing, heterozygous or other-allele call.
func homAllele(gt []int8, k int) int {
	if len(gt) == 0 {
		return -1
	}
	a := int(gt[0])
	if a != 0 && a != k {
		return -1
	}
	for _, g := range gt[1:] {
		if int(g) != a {
			return -1
		}
	}
	return a
}

// readFraction returns allele a's share of the REF + ALT k reads in ad, and
// that depth.
func readFraction(ad []int32, a, k int) (float64, int, bool) {
	if len(ad) <= k {
		return 0, 0, false
	}
	d := int(ad[0]) + int(ad[k])
	if d <= 0 {
		return 0, 0, false
	}
	return float64(ad[a]) / float64(d), d, true
}

// nearest returns the smoothed marker closest to pos on chrom, nil if none.
func (t *bulkTester) nearest(chrom string, pos int64) *stats.SmoothedStats {
	sm := t.tracks[chrom]
	if len(sm) == 0 {
		return nil
	}
	i := sort.Search(len(sm), func(i int) bool { return sm[i].POS >= pos })
	switch {
	case i == len(sm):
		i--
	case i > 0 && pos-sm[i-1].POS < sm[i].POS-pos:
		i--
	}
	return &sm[i]
}

// realAllele excludes symbolic, spanning-deletion and missing ALT alleles.
func realAllele(a string) bool {
	return a != "" && a != "." && a != "*" && !strings.HasPrefix(a, "<")
}
