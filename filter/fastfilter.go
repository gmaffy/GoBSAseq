package filter

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"slices"
	"strconv"
	"strings"
	"sync"

	"github.com/fatih/color"
	"github.com/gmaffy/GoBSAseq/utils"
	"github.com/schollz/progressbar/v3"
)

// ── BSA-seq constants ─────────────────────────────────────────────────────────

// parentAllelePurity is the fraction of a parent's reads that must support one
// allele for the parent to count as homozygous for it.
const parentAllelePurity = 0.85

// secondAltMaxFraction caps the share of a sample's reads on ALT alleles other
// than the target. Reads on other ALTs are excluded from the SNP-index, so a
// large share would make the biallelic view unrepresentative.
const secondAltMaxFraction = 0.05

// minNonParentReads is the minimum number of reads of the allele the lone
// parent does NOT carry that a single bulk must show in one-parent one-bulk
// modes when --require-nonparent-allele is set (see bsaCheck).
const minNonParentReads = 2

// pooledMAFAutoFactor sets the automatic segregation floor: the pooled minor
// allele frequency of both bulks must be at least this fraction of the
// population's expected minor allele frequency (0.2 for F2).
const pooledMAFAutoFactor = 0.4

// Site is one biallelic site that passed filtering, in compact form. Samples
// are in keepIndices order (the order RawStats expects).
type Site struct {
	Chrom     string
	Pos       int64
	Ref, Alt  string
	HighIsAlt bool // the high-parent allele is the ALT allele (false: REF). In 2b mode it is set only by --ref-parent low
	Samples   [4]SampleAD
	NSamples  uint8
}

// roles holds each role's position within keepIndices (-1 = absent).
type roles struct{ hp, lp, hb, lb int }

func modeRoles(bsaType string) (hp, lp, hb, lb bool, err error) {
	switch bsaType {
	case "2p2b":
		return true, true, true, true, nil
	case "2phb":
		return true, true, true, false, nil
	case "2plb":
		return true, true, false, true, nil
	case "hp2b":
		return true, false, true, true, nil
	case "lp2b":
		return false, true, true, true, nil
	case "hphb":
		return true, false, true, false, nil
	case "hplb":
		return true, false, false, true, nil
	case "lphb":
		return false, true, true, false, nil
	case "lplb":
		return false, true, false, true, nil
	case "2b":
		return false, false, true, true, nil
	}
	return false, false, false, false, fmt.Errorf("unsupported bsaseq type %q", bsaType)
}

// Filterer applies GATK hard filters and the BSA-seq filters to VCF lines. It
// is immutable after construction and safe for concurrent use.
type Filterer struct {
	h            *Header
	cfg          utils.AnalysisConfig
	hf           utils.HardFilterConfig
	bsaType      string
	keep         []int
	r            roles
	colToKeep    map[int]int // VCF sample index → position in keep
	maxCol       int
	minPooledMAF float64
	split        bool
}

// NewFilterer validates the mode and sample indices against the header.
func NewFilterer(h *Header, cfg utils.AnalysisConfig, hf utils.HardFilterConfig, bsaType string, keepIndices []int) (*Filterer, error) {
	hp, lp, hb, lb, err := modeRoles(bsaType)
	if err != nil {
		return nil, err
	}
	if len(keepIndices) == 0 || len(keepIndices) > 4 {
		return nil, fmt.Errorf("need 1–4 sample indices, got %d", len(keepIndices))
	}
	f := &Filterer{h: h, cfg: cfg, hf: hf, bsaType: bsaType, keep: keepIndices,
		colToKeep: map[int]int{}, maxCol: -1, split: cfg.SplitMultiallelic}
	for p, idx := range keepIndices {
		if idx < 0 || idx >= len(h.Samples) {
			return nil, fmt.Errorf("sample index %d out of range (VCF has %d samples)", idx, len(h.Samples))
		}
		if _, dup := f.colToKeep[idx]; dup {
			return nil, fmt.Errorf("sample index %d used for two roles", idx)
		}
		f.colToKeep[idx] = p
		if idx > f.maxCol {
			f.maxCol = idx
		}
	}
	pos := func(present bool, idx int, role string) (int, error) {
		if !present {
			return -1, nil
		}
		if p, ok := f.colToKeep[idx]; ok {
			return p, nil
		}
		return -1, fmt.Errorf("%s sample index %d is not among the kept samples %v", role, idx, keepIndices)
	}
	if f.r.hp, err = pos(hp, cfg.HighParentIdx, "high parent"); err != nil {
		return nil, err
	}
	if f.r.lp, err = pos(lp, cfg.LowParentIdx, "low parent"); err != nil {
		return nil, err
	}
	if f.r.hb, err = pos(hb, cfg.HighBulkIdx, "high bulk"); err != nil {
		return nil, err
	}
	if f.r.lb, err = pos(lb, cfg.LowBulkIdx, "low bulk"); err != nil {
		return nil, err
	}

	// Segregation floor for bulk modes without two informative parents.
	switch {
	case cfg.MinPooledMAF >= 0:
		f.minPooledMAF = cfg.MinPooledMAF
	default: // < 0: automatic, from the population's expected minor allele frequency
		p0, err := utils.ExpectedAF(cfg.Population)
		if err != nil {
			p0 = 0.5
		}
		f.minPooledMAF = pooledMAFAutoFactor * min(p0, 1-p0)
	}
	return f, nil
}

// ── GATK hard filter ──────────────────────────────────────────────────────────

// siteInfo holds the site-level annotations used by the GATK hard filter.
type siteInfo struct {
	qd, fs, sor, mq, mqrs, rprs                   float64
	hasQD, hasFS, hasSOR, hasMQ, hasMQRS, hasRPRS bool
}

func parseSiteInfo(info []byte) siteInfo {
	var si siteInfo
	if len(info) == 1 && info[0] == '.' {
		return si
	}
	for len(info) > 0 {
		j := bytes.IndexByte(info, ';')
		kv := info
		if j >= 0 {
			kv, info = info[:j], info[j+1:]
		} else {
			info = nil
		}
		e := bytes.IndexByte(kv, '=')
		if e < 0 {
			continue
		}
		v := kv[e+1:]
		switch string(kv[:e]) {
		case "QD":
			si.qd, si.hasQD = parseFloatField(v)
		case "FS":
			si.fs, si.hasFS = parseFloatField(v)
		case "SOR":
			si.sor, si.hasSOR = parseFloatField(v)
		case "MQ":
			si.mq, si.hasMQ = parseFloatField(v)
		case "MQRankSum":
			si.mqrs, si.hasMQRS = parseFloatField(v)
		case "ReadPosRankSum":
			si.rprs, si.hasRPRS = parseFloatField(v)
		}
	}
	return si
}

// hardPass applies the GATK germline hard-filter recommendations, with GATK
// VariantFiltration semantics: a record fails when an annotation is present and
// beyond its threshold; absent annotations pass (e.g. rank-sums are not
// computed when no sample is heterozygous). SNPs (and same-length MNPs) use the
// SNP set; any length change uses the INDEL set. Light mode keeps FS/SOR but
// drops the rank-sum tests, which are unreliable near allele fixation in pools.
func (f *Filterer) hardPass(qual float64, hasQual bool, si *siteInfo, isSNP bool) bool {
	hf := &f.hf
	strict := !hf.LightFilter
	if isSNP {
		switch {
		case hasQual && qual < hf.SNP_QUAL_Min,
			si.hasQD && si.qd < hf.SNP_QD_Min,
			si.hasMQ && si.mq < hf.SNP_MQ_Min,
			si.hasFS && si.fs > hf.SNP_FS_Max,
			si.hasSOR && si.sor > hf.SNP_SOR_Max,
			strict && si.hasMQRS && si.mqrs < hf.SNP_MQRankSum_Min,
			strict && si.hasRPRS && si.rprs < hf.SNP_ReadPosRankSum_Min:
			return false
		}
		return true
	}
	switch {
	case hasQual && qual < hf.INDEL_QUAL_Min,
		si.hasQD && si.qd < hf.INDEL_QD_Min,
		si.hasFS && si.fs > hf.INDEL_FS_Max,
		si.hasSOR && si.sor > hf.INDEL_SOR_Max,
		strict && si.hasRPRS && si.rprs < hf.INDEL_ReadPosRankSum_Min:
		return false
	}
	return true
}

// ── BSA-seq filter ────────────────────────────────────────────────────────────

// drop is the reason a biallelic record was rejected (dropNone = kept). The
// filter counts each reason so the cost of every rule is visible.
type drop int

const (
	dropNone drop = iota
	dropMalformed
	dropFilterField
	dropGATK
	dropMissingGT
	dropNoAD
	dropMinDepth
	dropMaxDepth
	dropParentGQ
	dropOtherAlt
	dropParentNotHom
	dropParentsSame
	dropSegregation
	dropNonParent
	nDrops
)

var dropNames = [nDrops]string{
	dropMalformed:    "malformed record or missing sample column",
	dropFilterField:  "FILTER not PASS/.",
	dropGATK:         "GATK hard filter (QUAL/QD/FS/SOR/MQ/rank-sums)",
	dropMissingGT:    "missing or partial genotype (./.) in parent or bulk",
	dropNoAD:         "bulk without usable allele depths (AD or RO/AO)",
	dropMinDepth:     "below minimum depth (-p/-b)",
	dropMaxDepth:     "above maximum depth cap",
	dropParentGQ:     "parent GQ below --min-GQ",
	dropOtherAlt:     "other-ALT reads > 5% of allele depth",
	dropParentNotHom: "parent not homozygous for REF or this ALT",
	dropParentsSame:  "parents carry the same allele",
	dropSegregation:  "segregation floor (pooled bulk minor AF, --min-pooled-maf)",
	dropNonParent:    "bulk lacks the non-parent allele (--require-nonparent-allele)",
}

// bulkMissingGTAllowed reports whether a bulk sample with missing GT (./. or .)
// carries enough genotyping evidence to trust its AD rather than dropping it as
// an uncalled GATK cohort artifact:
//   - If FORMAT/PL is present: accept iff at least one PL > 0 (rejecting
//     explicit PL=0,0,0 uncalled/spanning-deletion blocks, while rescuing
//     upstream diploid-GQ-masked pooled bulks such as PL=300,0,1800 or tied
//     0/0-vs-0/1 PL=0,0,1800).
//   - If FORMAT/PL is absent/'.': accept when GQ > 0 (proving the caller
//     genotyped the site before GT masking), or when allowMissingGT is set
//     (--allow-missing-bulk-gt).
func bulkMissingGTAllowed(s *SampleAD, allowMissingGT bool) bool {
	if s.HasPL {
		return s.PLInformative
	}
	return s.GQ > 0 || allowMissingGT
}

// bulkCheck: called genotype (rejecting uninformative GATK cohort ./. no-calls
// with PL=0,0,0 or GQ<=0, while rescuing ./. bulks backed by informative PL,
// GQ > 0, or --allow-missing-bulk-gt), allele depths present, informative depth
// (REF + target ALT, the reads the SNP-index uses) within bounds, and little
// support for other ALTs. No GQ floor: in a pool, GQ tracks allele frequency
// and would bias the SNP-index.
func bulkCheck(s *SampleAD, minDepth, maxDepth int, allowMissingGT bool) (drop, bool) {
	rescued := false
	if s.GTMissing > 0 {
		if !bulkMissingGTAllowed(s, allowMissingGT) {
			return dropMissingGT, false
		}
		rescued = true
	}
	switch d := s.Ref + s.Alt; {
	case !s.HasAD:
		return dropNoAD, false
	case d == 0 || int(d) < minDepth:
		return dropMinDepth, false
	case maxDepth > 0 && int(max(s.AlleleDepth(), s.DP)) > maxDepth:
		return dropMaxDepth, false
	case float64(s.Other) > secondAltMaxFraction*float64(s.AlleleDepth()):
		return dropOtherAlt, false
	}
	return dropNone, rescued
}

// parentCheck: called genotype (rejecting ./. no-calls even when AD is
// populated), depth (allele depth, or DP when AD is absent) within bounds, GQ
// above the floor when present (a parent is a real genotype), and — for a lone
// parent, whose reads are not otherwise cross-checked — little other-ALT
// support. Returns the parent's homozygous allele (0 = REF, 1 = target ALT).
func parentCheck(s *SampleAD, minDepth, maxDepth, minGQ int, lone bool) (int, drop) {
	if s.GTMissing > 0 {
		return 0, dropMissingGT
	}
	d := s.AlleleDepth()
	if !s.HasAD {
		d = max(s.DP, 0)
	}
	switch {
	case int(d) < minDepth:
		return 0, dropMinDepth
	case maxDepth > 0 && int(max(s.AlleleDepth(), s.DP)) > maxDepth:
		return 0, dropMaxDepth
	case minGQ > 0 && s.GQ >= 0 && int(s.GQ) < minGQ:
		return 0, dropParentGQ
	case lone && s.HasAD && float64(s.Other) > secondAltMaxFraction*float64(s.AlleleDepth()):
		return 0, dropOtherAlt
	}
	if a, ok := parentAllele(s); ok {
		return a, dropNone
	}
	return 0, dropParentNotHom
}

// parentAllele returns the allele a parent is homozygous for (0 = REF,
// 1 = target ALT) and whether the call is confident. When GT is present it
// must be called and homozygous for REF or target ALT (rejecting ./. no-calls,
// other-ALT calls, and heterozygous 0/1 parents even when read counts are
// skewed). When allele depths are present, the TARGET allele's own share must
// reach parentAllelePurity (reads on other ALTs count against both), zero
// informative reads is not confident, and the read-supported allele must match
// GT when GT is present. Without AD, a homozygous REF or target-ALT genotype
// is used.
func parentAllele(s *SampleAD) (int, bool) {
	if s.GTMissing > 0 || s.GTOther > 0 {
		return 0, false
	}
	hasGT := s.GTRef > 0 || s.GTAlt > 0
	gtAllele := -1
	if hasGT {
		switch {
		case s.GTRef > 0 && s.GTAlt == 0:
			gtAllele = 0
		case s.GTAlt > 0 && s.GTRef == 0:
			gtAllele = 1
		default:
			return 0, false
		}
	}
	if s.HasAD {
		total := s.AlleleDepth()
		if total == 0 {
			return 0, false
		}
		ref, alt := float64(s.Ref)/float64(total), float64(s.Alt)/float64(total)
		adAllele := -1
		switch {
		case ref >= parentAllelePurity || (s.Alt+s.Other <= 1 && s.Ref > s.Alt+s.Other):
			adAllele = 0
		case alt >= parentAllelePurity || (s.Ref+s.Other <= 1 && s.Alt > s.Ref+s.Other):
			adAllele = 1
		default:
			return 0, false
		}
		if hasGT && gtAllele != adAllele {
			return 0, false
		}
		return adAllele, true
	}
	if hasGT {
		return gtAllele, true
	}
	return 0, false
}

// parentDiag accumulates parental sanity-check counters during filtering
// (zero extra VCF passes). Used to detect identical/swapped parents and
// parent-bulk Mendelian incompatibilities.
type parentDiag struct {
	// Two-parent IBS at sites actively segregating in both bulks (pooled MAF >= floor)
	segHomSame int
	segHomDiff int
	// Two-parent IBS at sites where at least one kept sample is non-REF (excludes cohort-only 0/0)
	polyHomSame int
	polyHomDiff int
	// Parent-bulk Mendelian check at sites where both bulks are pure homozygous for the same allele
	hpMendTested, hpMendViol int
	lpMendTested, lpMendViol int
}

func (d *parentDiag) add(o parentDiag) {
	d.segHomSame += o.segHomSame
	d.segHomDiff += o.segHomDiff
	d.polyHomSame += o.polyHomSame
	d.polyHomDiff += o.polyHomDiff
	d.hpMendTested += o.hpMendTested
	d.hpMendViol += o.hpMendViol
	d.lpMendTested += o.lpMendTested
	d.lpMendViol += o.lpMendViol
}

const (
	// bulkPureAF defines "pure homozygous" in both bulks for the Mendelian
	// incompatibility test: AF <= 0.02 (pure REF) or AF >= 0.98 (pure ALT).
	bulkPureAF = 0.02
	// segSameWarnFrac warns in two-parent two-bulk mode when both parents carry
	// the same allele at >= 50% of sites actively segregating in the bulks.
	segSameWarnFrac = 0.50
	// polySameWarnFrac warns in two-parent one-bulk modes when both parents
	// carry the same allele at >= 95% of polymorphic sites.
	polySameWarnFrac = 0.95
	// mendViolWarnFrac warns when a parent is homozygous for the opposite allele
	// at >= 2% of sites where both bulks are pure homozygous for the same allele.
	mendViolWarnFrac = 0.02
	// minDiagSites avoids spurious warnings on tiny toy/test VCFs.
	minDiagSites = 100
)

// bsaCheck applies the mode-specific BSA-seq filter to one biallelic view and
// returns the polarity (is the high-parent allele the ALT?) or a drop reason.
// It also updates diag with parental IBS and Mendelian-compatibility counters.
//
//   - Bulks: bulkCheck.
//   - Two-parent modes: both parents pass parentCheck and differ.
//   - One-parent modes: the lone parent passes parentCheck (incl. other-ALT).
//   - 2b / hp2b / lp2b: without two informative parents nothing proves the site
//     segregates in the cross, so the pooled minor allele frequency of the two
//     bulks must reach the segregation floor (removes fixed differences from the
//     reference and sites polymorphic only in other samples of the VCF).
//   - One-parent one-bulk modes, only with --require-nonparent-allele: the bulk
//     must show the allele the parent does NOT carry at least minNonParentReads
//     times. Off by default: it removes non-segregating sites but also true QTL
//     markers where the bulk is fixed for the parent's allele.
func (f *Filterer) bsaCheck(sa []SampleAD, diag *parentDiag) (highIsAlt bool, why drop, rescuedBulkGT bool) {
	c := &f.cfg
	if f.r.hb >= 0 {
		var r bool
		if why, r = bulkCheck(&sa[f.r.hb], c.HighBulkDepth, c.HighBulkMaxDepth, c.AllowMissingBulkGT); why != dropNone {
			return false, why, false
		}
		rescuedBulkGT = rescuedBulkGT || r
	}
	if f.r.lb >= 0 {
		var r bool
		if why, r = bulkCheck(&sa[f.r.lb], c.LowBulkDepth, c.LowBulkMaxDepth, c.AllowMissingBulkGT); why != dropNone {
			return false, why, false
		}
		rescuedBulkGT = rescuedBulkGT || r
	}

	twoBulks := f.r.hb >= 0 && f.r.lb >= 0
	twoParents := f.r.hp >= 0 && f.r.lp >= 0
	ha, la := -1, -1
	if f.r.hp >= 0 {
		if ha, why = parentCheck(&sa[f.r.hp], c.HighParentDepth, c.HighParentMaxDepth, c.MinGQ, !twoParents); why != dropNone {
			return false, why, false
		}
	}
	if f.r.lp >= 0 {
		if la, why = parentCheck(&sa[f.r.lp], c.LowParentDepth, c.LowParentMaxDepth, c.MinGQ, !twoParents); why != dropNone {
			return false, why, false
		}
	}

	// Compute bulk segregation / homozygosity once for both diagnostics and the
	// pooled-MAF gate below.
	var poolAF float64
	if twoBulks {
		h, l := &sa[f.r.hb], &sa[f.r.lb]
		hTot, lTot := float64(h.Ref+h.Alt), float64(l.Ref+l.Alt)
		poolAF = float64(h.Alt+l.Alt) / (hTot + lTot)
		if diag != nil && (ha >= 0 || la >= 0) {
			hAF, lAF := float64(h.Alt)/hTot, float64(l.Alt)/lTot
			bothPureRef := hAF <= bulkPureAF && lAF <= bulkPureAF
			bothPureAlt := hAF >= 1-bulkPureAF && lAF >= 1-bulkPureAF
			if bothPureRef || bothPureAlt {
				if ha >= 0 {
					diag.hpMendTested++
					if (bothPureRef && ha == 1) || (bothPureAlt && ha == 0) {
						diag.hpMendViol++
					}
				}
				if la >= 0 {
					diag.lpMendTested++
					if (bothPureRef && la == 1) || (bothPureAlt && la == 0) {
						diag.lpMendViol++
					}
				}
			}
		}
	}
	if diag != nil && twoParents {
		// Exclude cohort-only all-REF sites (0/0 in every kept sample).
		anyAlt := ha == 1 || la == 1
		if !anyAlt && f.r.hb >= 0 && sa[f.r.hb].Alt > 0 {
			anyAlt = true
		}
		if !anyAlt && f.r.lb >= 0 && sa[f.r.lb].Alt > 0 {
			anyAlt = true
		}
		if anyAlt {
			if ha == la {
				diag.polyHomSame++
			} else {
				diag.polyHomDiff++
			}
		}
		if twoBulks {
			mafFloor := f.minPooledMAF
			if mafFloor <= 0 {
				mafFloor = 0.2
			}
			if poolAF >= mafFloor && poolAF <= 1-mafFloor {
				if ha == la {
					diag.segHomSame++
				} else {
					diag.segHomDiff++
				}
			}
		}
	}

	if twoParents && ha == la {
		return false, dropParentsSame, false
	}
	// The high-parent allele: the high parent's, else the one the low parent lacks.
	highIsAlt = ha == 1 || (ha < 0 && la == 0)
	// No parent sample (2b): polarity is known only if the reference genome is a
	// parent. --ref-parent low means REF is the low parent's allele, so ALT is
	// the high one; high and none leave REF as the reference allele for SI.
	if ha < 0 && la < 0 && c.RefParent == "low" {
		highIsAlt = true
	}

	if twoBulks && !twoParents && f.minPooledMAF > 0 {
		if poolAF < f.minPooledMAF || poolAF > 1-f.minPooledMAF {
			return false, dropSegregation, false
		}
	}
	if !twoBulks && !twoParents && c.RequireNonParentAllele {
		b := max(f.r.hb, f.r.lb)
		nonParent := sa[b].Alt
		if max(ha, la) == 1 { // the lone parent carries ALT
			nonParent = sa[b].Ref
		}
		if nonParent < minNonParentReads {
			return false, dropNonParent, false
		}
	}
	return highIsAlt, dropNone, rescuedBulkGT
}

// ── per-record processing ─────────────────────────────────────────────────────

type passRec struct {
	chrom    string
	beg, end int // 0-based half-open span of REF, for tabix
	n        int // bytes of the rendered record (including '\n')
}

type batchResult struct {
	seq           int
	pass          []byte // rendered passing records
	recs          []passRec
	rej           []byte // rendered rejected records
	sites         []Site
	entering      int // biallelic records entering the filter (after splitting)
	drops         [nDrops]int
	rescuedBulkGT int
	diag          parentDiag
	nLines        int
}

// workerState holds per-goroutine scratch buffers and string interning.
type workerState struct {
	cols    [][]byte
	alts    [][]byte
	keys    [][]byte
	raw     [4]rawSample
	adBufs  [4][]int32
	gtBufs  [4][]int8
	views   [4]SampleAD
	chroms  map[string]string
	strings map[string]string
}

func newWorkerState() *workerState {
	return &workerState{cols: make([][]byte, 9), chroms: map[string]string{}, strings: map[string]string{}}
}

func (ws *workerState) intern(m map[string]string, b []byte) string {
	if s, ok := m[string(b)]; ok {
		return s
	}
	s := string(b)
	if len(m) < 1<<16 {
		m[s] = s
	}
	return s
}

// appendSubset renders the record with only the kept sample columns.
func (f *Filterer) appendSubset(dst []byte, cols [][]byte, ws *workerState) []byte {
	for i := 0; i < 9; i++ {
		if i > 0 {
			dst = append(dst, '\t')
		}
		dst = append(dst, cols[i]...)
	}
	for p := range f.keep {
		dst = append(dst, '\t')
		dst = append(dst, ws.raw[p].text...)
	}
	return append(dst, '\n')
}

// processLine filters one VCF data line and appends its outputs to res.
// Malformed lines are rejected (written to the rejected VCF unchanged).
func (f *Filterer) processLine(line []byte, ws *workerState, res *batchResult) {
	cols := ws.cols
	rest, ok := splitTabs(line, cols)
	var pos int64
	if ok {
		pos, _ = strconv.ParseInt(string(cols[1]), 10, 64)
	}
	if !ok || rest == nil || pos < 1 {
		res.rej = append(append(res.rej, line...), '\n')
		res.entering++
		res.drops[dropMalformed]++
		return
	}

	// Real ALT alleles. Records without one (".", <NON_REF>, "*") carry no
	// variant to analyse and are skipped, as before.
	ws.alts = ws.alts[:0]
	altField := cols[4]
	for {
		j := bytes.IndexByte(altField, ',')
		a := altField
		if j >= 0 {
			a = altField[:j]
		}
		ws.alts = append(ws.alts, a)
		if j < 0 {
			break
		}
		altField = altField[j+1:]
	}
	nReal := 0
	for _, a := range ws.alts {
		if isRealAlt(a) {
			nReal++
		}
	}
	if nReal == 0 {
		return
	}
	nAlleles := len(ws.alts) + 1

	// Kept sample columns only; stop after the last one needed.
	fi := parseFormat(cols[8], ws.keys)
	ws.keys = fi.keys
	found := 0
	for col := 0; col <= f.maxCol; col++ {
		j := bytes.IndexByte(rest, '\t')
		field := rest
		if j >= 0 {
			field = rest[:j]
		}
		if p, ok := f.colToKeep[col]; ok {
			ws.adBufs[p], ws.gtBufs[p] = parseSample(field, &fi, nAlleles, &ws.raw[p], ws.adBufs[p], ws.gtBufs[p])
			found++
		}
		if j < 0 {
			break
		}
		rest = rest[j+1:]
	}
	if found != len(f.keep) {
		res.rej = append(append(res.rej, line...), '\n')
		res.entering++
		res.drops[dropMalformed]++
		return
	}

	// Site-level checks shared by every ALT.
	filterOK := len(cols[6]) == 0 || bytes.Equal(cols[6], []byte("PASS")) || bytes.Equal(cols[6], []byte("."))
	qual, hasQual := parseFloatField(cols[5])
	var si siteInfo
	if filterOK {
		si = parseSiteInfo(cols[7])
	}
	refLen := len(cols[3])

	var chrom string
	anyPass := false
	views := ws.views[:len(f.keep)]
	for altPos, a := range ws.alts {
		if !isRealAlt(a) {
			continue
		}
		res.entering++
		if !filterOK {
			res.drops[dropFilterField]++
			continue
		}
		if !f.hardPass(qual, hasQual, &si, len(a) == refLen) {
			res.drops[dropGATK]++
			continue
		}
		for p := range views {
			views[p] = biallelicView(&ws.raw[p], altPos+1)
		}
		highIsAlt, why, rescued := f.bsaCheck(views, &res.diag)
		if why != dropNone {
			res.drops[why]++
			continue
		}
		if rescued {
			res.rescuedBulkGT++
		}

		if chrom == "" {
			chrom = ws.intern(ws.chroms, cols[0])
		}
		site := Site{Chrom: chrom, Pos: pos, Ref: ws.intern(ws.strings, cols[3]), Alt: ws.intern(ws.strings, a),
			HighIsAlt: highIsAlt, NSamples: uint8(len(views))}
		copy(site.Samples[:], views)
		res.sites = append(res.sites, site)

		start := len(res.pass)
		if f.split && len(ws.alts) > 1 {
			res.pass = appendSplitRecord(res.pass, cols, ws.alts, ws.raw[:len(f.keep)], &fi, f.h, altPos)
			res.pass = append(res.pass, '\n')
		} else {
			res.pass = f.appendSubset(res.pass, cols, ws)
		}
		res.recs = append(res.recs, passRec{chrom: chrom, beg: int(pos) - 1, end: int(pos) - 1 + refLen, n: len(res.pass) - start})
		anyPass = true
		if !f.split {
			break // without splitting, the first passing ALT represents the record
		}
	}
	if !anyPass {
		res.rej = f.appendSubset(res.rej, cols, ws)
	}
}

// ── filter profile reporting ──────────────────────────────────────────────────

// FilterProfile records which quality annotations the caller wrote into the VCF.
type FilterProfile struct {
	Caller            string
	HasQD             bool
	HasFS             bool
	HasSOR            bool
	HasMQ             bool
	HasMQRankSum      bool
	HasReadPosRankSum bool
	HasGQ             bool
}

// HasGATKAnnotations reports whether the core GATK hard-filter annotations exist.
func (p FilterProfile) HasGATKAnnotations() bool { return p.HasQD || p.HasFS || p.HasSOR || p.HasMQ }

// DetectFilterProfile inspects the header for available annotations and makes a
// best-effort guess at the calling tool (for reporting).
func DetectFilterProfile(h *Header) FilterProfile {
	p := FilterProfile{Caller: "unknown"}
	if h == nil {
		return p
	}
	p.HasQD, p.HasFS, p.HasSOR, p.HasMQ = h.HasInfo("QD"), h.HasInfo("FS"), h.HasInfo("SOR"), h.HasInfo("MQ")
	p.HasMQRankSum, p.HasReadPosRankSum = h.HasInfo("MQRankSum"), h.HasInfo("ReadPosRankSum")
	_, p.HasGQ = h.Formats["GQ"]

	var meta strings.Builder
	for _, l := range h.Meta {
		if strings.HasPrefix(l, "##contig") || strings.HasPrefix(l, "##INFO") || strings.HasPrefix(l, "##FORMAT") {
			continue
		}
		meta.WriteString(strings.ToLower(l))
	}
	m := meta.String()
	switch {
	case strings.Contains(m, "deepvariant"):
		p.Caller = "deepvariant"
	case strings.Contains(m, "haplotypecaller") || strings.Contains(m, "gatk"):
		p.Caller = "gatk"
	case p.HasGATKAnnotations():
		p.Caller = "gatk-like"
	case p.HasGQ:
		p.Caller = "deepvariant-like"
	}
	return p
}

func (f *Filterer) reportActiveFilters(p FilterProfile) {
	hf, cfg := f.hf, f.cfg
	mode := "GATK best-practice (strict)"
	if hf.LightFilter {
		mode = "light (BSA-tuned: strand kept, rank-sums dropped)"
	}
	color.Blue("Detected caller: %s | filter mode: %s", p.Caller, mode)

	active := []string{"FILTER=PASS", "QUAL"}
	add := func(present bool, name string) {
		if present {
			active = append(active, name)
		}
	}
	add(p.HasQD, "QD")
	add(p.HasMQ, "MQ")
	add(p.HasFS, "FS")
	add(p.HasSOR, "SOR")
	if !hf.LightFilter {
		add(p.HasMQRankSum, "MQRankSum")
		add(p.HasReadPosRankSum, "ReadPosRankSum")
	}
	color.Blue("Active annotation filters: %s", strings.Join(active, ", "))
	if !p.HasGATKAnnotations() {
		color.Yellow("No GATK annotations found (e.g. DeepVariant): relying on FILTER=PASS, QUAL and depth.")
	}
	if cfg.MinGQ > 0 {
		if p.HasGQ {
			color.Blue("BSA gate: min GQ = %d (parent samples only; bulks are depth-only to avoid AF bias)", cfg.MinGQ)
		} else {
			color.Yellow("min-GQ=%d requested but GQ is not present in this VCF; skipping GQ filter.", cfg.MinGQ)
		}
	}
	if f.split {
		color.Blue("Multi-allelic decomposition: enabled (other-ALT reads are kept for the tolerance check)")
	} else {
		color.Yellow("Multi-allelic decomposition: disabled (first passing ALT represents each record)")
	}
	color.Blue("BSA gate: bulk depth = REF+ALT allele depth; other-ALT tolerance = %.0f%% of allele depth", secondAltMaxFraction*100)
	if f.r.hb >= 0 && f.r.lb >= 0 && !(f.r.hp >= 0 && f.r.lp >= 0) {
		if f.minPooledMAF > 0 {
			color.Blue("BSA gate: segregation — pooled bulk minor allele frequency ≥ %.3f", f.minPooledMAF)
		} else {
			color.Yellow("BSA gate: segregation filter disabled (--min-pooled-maf 0)")
		}
	}
	if f.r.hp < 0 && f.r.lp < 0 {
		switch cfg.RefParent {
		case "high", "low":
			color.Blue("Polarity (2b): reference genome is the %s parent (--ref-parent), so ΔSI is signed", cfg.RefParent)
		default:
			color.Yellow("Polarity (2b): unknown (--ref-parent none). SI is the REF fraction, whose sign vs the parents " +
				"varies by SNP, so 2b uses |ΔSI|: QTLs can be found but not which bulk carries which parent's allele. " +
				"BRM uses the polarity-free ΔSI² form; no HMM LOD.")
		}
	} else if cfg.RefParent == "high" || cfg.RefParent == "low" {
		color.Yellow("--ref-parent %s ignored: polarity comes from the parent sample(s)", cfg.RefParent)
	}
	if !(f.r.hb >= 0 && f.r.lb >= 0) && !(f.r.hp >= 0 && f.r.lp >= 0) {
		if cfg.RequireNonParentAllele {
			color.Blue("BSA gate: one parent + one bulk — the bulk must carry ≥%d reads of the non-parent allele", minNonParentReads)
		} else {
			color.Yellow("BSA note: one parent + one bulk cannot tell a bulk fixed for the parent's allele from a " +
				"non-segregating site; use --require-nonparent-allele to drop such sites")
		}
	}
	if cfg.HighBulkMaxDepth > 0 || cfg.LowBulkMaxDepth > 0 || cfg.HighParentMaxDepth > 0 || cfg.LowParentMaxDepth > 0 {
		color.Blue("BSA gate: max-depth caps — HB:%d LB:%d HP:%d LP:%d (0 = off)",
			cfg.HighBulkMaxDepth, cfg.LowBulkMaxDepth, cfg.HighParentMaxDepth, cfg.LowParentMaxDepth)
	}
}

// ── pipeline ──────────────────────────────────────────────────────────────────

type lineBatch struct {
	seq    int
	arena  []byte
	starts []int // line i is arena[starts[i]:starts[i+1]]
}

const (
	batchMaxLines = 8192
	batchMaxBytes = 8 << 20
)

// writeHeader writes the original "##" lines and a #CHROM line naming only the
// kept samples.
func writeHeader(w io.Writer, h *Header, keep []int) error {
	var b bytes.Buffer
	for _, l := range h.Meta {
		b.WriteString(l)
		b.WriteByte('\n')
	}
	b.WriteString("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
	for _, idx := range keep {
		b.WriteByte('\t')
		b.WriteString(h.Samples[idx])
	}
	b.WriteByte('\n')
	_, err := w.Write(b.Bytes())
	return err
}

type indexEntry struct {
	chrom      string
	beg, end   int
	begV, endV vpos
}

// HardFilterVcf streams cfg.VCF through the GATK hard filter and the BSA-seq
// filter. It writes GoBSAseq.<mode>.hardfiltered.vcf.gz (+ .tbi) with the kept
// samples, and GoBSAseq.<mode>.lowqual.vcf.gz with records where no ALT passed.
// It returns the passing sites in input order, the number of biallelic records
// that entered the filter (after splitting), and the number that passed.
//
// Throughput comes from: multi-threaded BGZF decompression; parsing in parallel
// workers; parsing only QUAL/FILTER/the needed INFO keys and the kept sample
// columns; compact per-site output instead of parsed VCF objects; and parallel
// BGZF compression whose block offsets are known exactly, so the tabix index is
// built in the same pass.
func HardFilterVcf(cfg utils.AnalysisConfig, hfcfg utils.HardFilterConfig, bsaType string, keepIndices []int) ([]Site, int, int, error) {
	br, closeIn, err := openVCFStream(cfg.VCF)
	if err != nil {
		return nil, 0, 0, fmt.Errorf("open VCF %q: %w", cfg.VCF, err)
	}
	defer closeIn()
	h, err := ParseHeader(br)
	if err != nil {
		return nil, 0, 0, err
	}
	f, err := NewFilterer(h, cfg, hfcfg, bsaType, keepIndices)
	if err != nil {
		return nil, 0, 0, err
	}
	f.reportActiveFilters(DetectFilterProfile(h))
	return f.run(br)
}

func (f *Filterer) run(br *bufio.Reader) ([]Site, int, int, error) {
	cfg := f.cfg
	statsDir := filepath.Join(cfg.OutputDir, "stats")
	if err := os.MkdirAll(statsDir, 0775); err != nil {
		return nil, 0, 0, err
	}
	hfPath := filepath.Join(statsDir, fmt.Sprintf("GoBSAseq.%s.hardfiltered.vcf.gz", f.bsaType))
	badPath := filepath.Join(statsDir, fmt.Sprintf("GoBSAseq.%s.lowqual.vcf.gz", f.bsaType))

	hfFile, err := os.Create(hfPath)
	if err != nil {
		return nil, 0, 0, fmt.Errorf("create hard-filtered VCF: %w", err)
	}
	defer hfFile.Close()
	badFile, err := os.Create(badPath)
	if err != nil {
		return nil, 0, 0, fmt.Errorf("create rejected VCF: %w", err)
	}
	defer badFile.Close()

	hfOut := bufio.NewWriterSize(hfFile, 1<<20)
	badOut := bufio.NewWriterSize(badFile, 1<<20)
	hfW := newBGZFWriter(hfOut, -1)
	badW := newBGZFWriter(badOut, -1)
	closeWriters := func() error {
		e1 := hfW.Close()
		e2 := badW.Close()
		e3 := hfOut.Flush()
		e4 := badOut.Flush()
		for _, e := range []error{e1, e2, e3, e4} {
			if e != nil {
				return e
			}
		}
		return nil
	}
	if err := writeHeader(hfW, f.h, f.keep); err != nil {
		closeWriters()
		return nil, 0, 0, err
	}
	if err := writeHeader(badW, f.h, f.keep); err != nil {
		closeWriters()
		return nil, 0, 0, err
	}

	workers := runtime.GOMAXPROCS(0)
	batches := make(chan *lineBatch, workers*2)
	results := make(chan *batchResult, workers*2)
	arenas := sync.Pool{New: func() any { return make([]byte, 0, batchMaxBytes+(1<<16)) }}

	// Reader: cut the stream into line batches.
	var readErr error
	go func() {
		defer close(batches)
		seq := 0
		for {
			b := &lineBatch{seq: seq, arena: arenas.Get().([]byte)[:0], starts: make([]int, 0, batchMaxLines+1)}
			var err error
			for len(b.starts) < batchMaxLines && len(b.arena) < batchMaxBytes {
				var start int
				b.arena, start, err = readLineInto(br, b.arena)
				if len(b.arena) > start && b.arena[start] != '#' {
					b.starts = append(b.starts, start)
				} else {
					b.arena = b.arena[:start]
				}
				if err != nil {
					break
				}
			}
			if len(b.starts) > 0 {
				b.starts = append(b.starts, len(b.arena))
				batches <- b
				seq++
			}
			if err != nil {
				if err != io.EOF {
					readErr = err
				}
				return
			}
		}
	}()

	// Workers.
	var wg sync.WaitGroup
	for range workers {
		wg.Add(1)
		go func() {
			defer wg.Done()
			ws := newWorkerState()
			for b := range batches {
				res := &batchResult{seq: b.seq, nLines: len(b.starts) - 1}
				for i := 0; i+1 < len(b.starts); i++ {
					f.processLine(b.arena[b.starts[i]:b.starts[i+1]], ws, res)
				}
				arenas.Put(b.arena[:0])
				results <- res
			}
		}()
	}
	go func() { wg.Wait(); close(results) }()

	// Writer: restore input order, write outputs, record exact index positions.
	bar := progressbar.Default(-1, "Filtering variants")
	var (
		sites         []Site
		entries       []indexEntry
		needCSI       bool
		entering      int
		drops         [nDrops]int
		rescuedBulkGT int
		diag          parentDiag
		pending       = map[int]*batchResult{}
		next          = 0
		writeErr      error
	)
	emit := func(res *batchResult) {
		sites = append(sites, res.sites...)
		entering += res.entering
		for i, n := range res.drops {
			drops[i] += n
		}
		rescuedBulkGT += res.rescuedBulkGT
		diag.add(res.diag)
		off := 0
		for _, r := range res.recs {
			rec := res.pass[off : off+r.n]
			off += r.n
			if !needCSI && r.end > tbiMaxPos {
				// Coordinates past 2^29 bp (~536.8 Mb, e.g. onion) cannot be
				// addressed by .tbi. Release buffered index entries immediately
				// so memory stays O(1) on giant genomes, and fall back to .csi.
				needCSI = true
				entries = nil
			}
			if needCSI {
				hfW.Write(rec)
			} else {
				hfW.Reserve(len(rec))
				beg := hfW.Pos()
				hfW.Write(rec)
				entries = append(entries, indexEntry{chrom: r.chrom, beg: r.beg, end: r.end, begV: beg, endV: hfW.Pos()})
			}
		}
		if len(res.rej) > 0 {
			badW.Write(res.rej)
		}
		_ = bar.Add(res.nLines)
	}
	for res := range results {
		pending[res.seq] = res
		for {
			r, ok := pending[next]
			if !ok {
				break
			}
			delete(pending, next)
			emit(r)
			next++
		}
	}
	_ = bar.Finish()
	fmt.Println()

	if err := closeWriters(); err != nil {
		writeErr = err
	}
	if readErr != nil {
		return nil, 0, 0, fmt.Errorf("VCF read error: %w", readErr)
	}
	if writeErr != nil {
		return nil, 0, 0, fmt.Errorf("write filtered VCF: %w", writeErr)
	}

	writeVCFIndex(hfPath, hfW, entries, needCSI)

	color.Blue("Hard filtering complete:\n%d variant records entered the filter (after multi-allelic splitting).\n%d passed.\n%d rejected:",
		entering, len(sites), entering-len(sites))
	for i, n := range drops {
		if n > 0 {
			color.Blue("  %10d  %s", n, dropNames[i])
		}
	}
	if rescuedBulkGT > 0 {
		color.Cyan("Rescued %d passing sites with missing bulk GT (./.) backed by informative PL/GQ (or --allow-missing-bulk-gt).", rescuedBulkGT)
	}
	f.reportParentDiagnostics(diag)
	return sites, entering, len(sites), nil
}

// Region is a 1-based inclusive genomic interval (chrom:Start-Stop).
type Region struct {
	Chrom string
	Start int64
	Stop  int64
}

// candidateCheck applies a relaxed sample-level check for QTL-region candidate
// variant extraction (Stage 10 gene-space annotation). Unlike strict BSA-marker
// filtering (bsaCheck), it does not discard potential causal variants due to
// missing bulk GT (e.g. pooled indels or GQ-masked calls), low parent depth,
// or pooled-MAF / non-parent-allele floors. It still excludes cohort-only 0/0
// sites (no kept sample carries the ALT) and uninformative PL=0,0,0 no-calls.
func (f *Filterer) candidateCheck(views []SampleAD) bool {
	hasRealAlt := false
	for i := range views {
		s := &views[i]
		if s.GTMissing > 0 && s.HasPL && !s.PLInformative {
			continue
		}
		if s.Alt > 0 || s.GTAlt > 0 {
			hasRealAlt = true
			break
		}
	}
	if !hasRealAlt {
		return false
	}
	bulkOK := func(idx int) bool {
		if idx < 0 {
			return false
		}
		b := &views[idx]
		if b.GTMissing > 0 && b.HasPL && !b.PLInformative {
			return false
		}
		return b.Ref+b.Alt > 0 || b.DP > 0
	}
	return bulkOK(f.r.hb) || bulkOK(f.r.lb)
}

// annotationInfoKeys are INFO fields of earlier variant-effect annotation.
// ExtractCandidateVCF drops them so SnpEff annotates the candidates afresh.
var annotationInfoKeys = []string{"ANN", "EFF", "LOF", "NMD"}

// ExtractCandidateVCF extracts all site-quality-passing, kept-sample
// polymorphic variants overlapping regions from cfg.VCF into a BGZF-compressed
// VCF (+ .tbi) at outPath for downstream gene-space / causal-variant
// annotation. Relaxing BSA-marker-only filters (missing bulk GT, parent depth/
// homozygosity, pooled MAF) prevents genuine causal mutations inside QTL
// intervals from being hidden from annotation while avoiding whole-genome
// annotation overhead.
//
// A record is written whole (multi-allelic records unsplit, genotypes
// unchanged) when any of its ALTs passes, with earlier effect annotations
// (annotationInfoKeys) removed. A bgzipped cfg.VCF with a .tbi index is read
// through it, so only the regions are decompressed. It returns the records'
// allele depths and genotypes for the mode's samples, by SiteKey, in slots
// SlotHP…SlotLB (nil for a role the mode lacks). When no record qualifies,
// no file is left at outPath.
func ExtractCandidateVCF(cfg utils.AnalysisConfig, hfcfg utils.HardFilterConfig, bsaType string, keepIndices []int, regions []Region, outPath string) (map[SiteKey]SiteCounts, error) {
	counts := map[SiteKey]SiteCounts{}
	byChrom := make(map[string][]Region, len(regions))
	for _, r := range regions {
		if r.Chrom == "" || r.Stop < r.Start {
			continue
		}
		byChrom[r.Chrom] = append(byChrom[r.Chrom], r)
	}
	if len(byChrom) == 0 {
		return counts, nil
	}

	br, closeIn, indexed, err := openVCFRegions(cfg.VCF, byChrom)
	if err != nil {
		return nil, fmt.Errorf("open VCF %q: %w", cfg.VCF, err)
	}
	defer closeIn()
	if indexed {
		color.Blue("Reading the QTL regions of %s through its tabix index.", cfg.VCF)
	}
	h, err := ParseHeader(br)
	if err != nil {
		return nil, err
	}
	f, err := NewFilterer(h, cfg, hfcfg, bsaType, keepIndices)
	if err != nil {
		return nil, err
	}
	slots := [NumSlots]int{f.r.hp, f.r.lp, f.r.hb, f.r.lb}

	if err := os.MkdirAll(filepath.Dir(outPath), 0775); err != nil {
		return nil, fmt.Errorf("create candidate VCF dir: %w", err)
	}
	outFile, err := os.Create(outPath)
	if err != nil {
		return nil, fmt.Errorf("create candidate VCF: %w", err)
	}
	defer outFile.Close()
	bufOut := bufio.NewWriterSize(outFile, 1<<20)
	bgW := newBGZFWriter(bufOut, -1)
	outHdr := *f.h
	outHdr.Meta = slices.DeleteFunc(slices.Clone(f.h.Meta), func(l string) bool {
		return slices.ContainsFunc(annotationInfoKeys, func(k string) bool { return strings.HasPrefix(l, "##INFO=<ID="+k+",") })
	})
	if err := writeHeader(bgW, &outHdr, f.keep); err != nil {
		_ = bgW.Close()
		_ = bufOut.Flush()
		return nil, err
	}

	ws := newWorkerState()
	var (
		lineBuf []byte
		recBuf  []byte
		infoBuf []byte
		entries []indexEntry
		needCSI bool
	)
	for {
		var start int
		lineBuf, start, err = readLineInto(br, lineBuf[:0])
		if len(lineBuf) > start && lineBuf[start] != '#' {
			line := lineBuf[start:]
			rest, ok := splitTabs(line, ws.cols)
			if ok && rest != nil {
				if regs := byChrom[string(ws.cols[0])]; len(regs) > 0 {
					pos, _ := strconv.ParseInt(string(ws.cols[1]), 10, 64)
					refLen := len(ws.cols[3])
					if pos >= 1 && refLen > 0 {
						endPos := pos + int64(refLen) - 1
						overlaps := false
						for _, r := range regs {
							if pos <= r.Stop && endPos >= r.Start {
								overlaps = true
								break
							}
						}
						if overlaps {
							filterOK := len(ws.cols[6]) == 0 || bytes.Equal(ws.cols[6], []byte("PASS")) || bytes.Equal(ws.cols[6], []byte("."))
							if filterOK {
								ws.alts = ws.alts[:0]
								altField := ws.cols[4]
								for {
									j := bytes.IndexByte(altField, ',')
									a := altField
									if j >= 0 {
										a = altField[:j]
									}
									ws.alts = append(ws.alts, a)
									if j < 0 {
										break
									}
									altField = altField[j+1:]
								}
								nReal := 0
								for _, a := range ws.alts {
									if isRealAlt(a) {
										nReal++
									}
								}
								if nReal > 0 {
									fi := parseFormat(ws.cols[8], ws.keys)
									ws.keys = fi.keys
									nAlleles := len(ws.alts) + 1
									found := 0
									for col := 0; col <= f.maxCol; col++ {
										j := bytes.IndexByte(rest, '\t')
										field := rest
										if j >= 0 {
											field = rest[:j]
										}
										if p, ok := f.colToKeep[col]; ok {
											ws.adBufs[p], ws.gtBufs[p] = parseSample(field, &fi, nAlleles, &ws.raw[p], ws.adBufs[p], ws.gtBufs[p])
											found++
										}
										if j < 0 {
											break
										}
										rest = rest[j+1:]
									}
									if found == len(f.keep) {
										qual, hasQual := parseFloatField(ws.cols[5])
										si := parseSiteInfo(ws.cols[7])
										views := ws.views[:len(f.keep)]
										chrom := ws.intern(ws.chroms, ws.cols[0])
										pass := false
										for altPos, a := range ws.alts {
											if !isRealAlt(a) || !f.hardPass(qual, hasQual, &si, len(a) == refLen) {
												continue
											}
											for p := range views {
												views[p] = biallelicView(&ws.raw[p], altPos+1)
											}
											if f.candidateCheck(views) {
												pass = true
												break
											}
										}
										if pass {
											infoBuf = stripInfoKeys(infoBuf[:0], ws.cols[7], annotationInfoKeys)
											ws.cols[7] = infoBuf
											recBuf = f.appendSubset(recBuf[:0], ws.cols, ws)
											end := int(pos) - 1 + refLen
											if !needCSI && end > tbiMaxPos {
												needCSI = true
												entries = nil
											}
											if needCSI {
												bgW.Write(recBuf)
											} else {
												bgW.Reserve(len(recBuf))
												beg := bgW.Pos()
												bgW.Write(recBuf)
												entries = append(entries, indexEntry{chrom: chrom, beg: int(pos) - 1, end: end, begV: beg, endV: bgW.Pos()})
											}
											var sc SiteCounts
											for i, k := range slots {
												if k >= 0 {
													sc.AD[i] = slices.Clone(ws.raw[k].ad)
													sc.GT[i] = slices.Clone(ws.raw[k].gt)
												}
											}
											counts[SiteKey{Chrom: chrom, Pos: int(pos), Ref: string(ws.cols[3]), Alt: string(ws.cols[4])}] = sc
										}
									}
								}
							}
						}
					}
				}
			}
		}
		if err != nil {
			if err == io.EOF {
				break
			}
			_ = bgW.Close()
			_ = bufOut.Flush()
			return nil, fmt.Errorf("read VCF for QTL candidates: %w", err)
		}
	}

	e1 := bgW.Close()
	e2 := bufOut.Flush()
	e3 := outFile.Close()
	if err := errors.Join(e1, e2, e3); err != nil {
		return nil, fmt.Errorf("write candidate VCF: %w", err)
	}
	if len(counts) == 0 {
		os.Remove(outPath)
		return counts, nil
	}
	writeVCFIndex(outPath, bgW, entries, needCSI)
	return counts, nil
}

// stripInfoKeys appends info without the entries whose key is in keys ("."
// if none remain).
func stripInfoKeys(dst, info []byte, keys []string) []byte {
	start := len(dst)
	for e := range bytes.SplitSeq(info, []byte{';'}) {
		k, _, _ := bytes.Cut(e, []byte{'='})
		if len(e) == 0 || bytes.Equal(e, []byte{'.'}) || slices.Contains(keys, string(k)) {
			continue
		}
		if len(dst) > start {
			dst = append(dst, ';')
		}
		dst = append(dst, e...)
	}
	if len(dst) == start {
		dst = append(dst, '.')
	}
	return dst
}

// writeVCFIndex writes a pure-Go .tbi index for standard chromosomes, or falls
// back to a .csi index via `tabix -f -C -p vcf` when any record exceeded the
// 2^29 bp (.tbi) coordinate limit (e.g. giant chromosomes such as onion).
func writeVCFIndex(vcfPath string, bw *bgzfWriter, entries []indexEntry, needCSI bool) {
	if needCSI {
		os.Remove(vcfPath + ".tbi")
		color.Yellow("Positions exceed 2^29 bp TBI limit; writing .csi index via tabix -C ...")
		if out, err := exec.Command("tabix", "-f", "-C", "-p", "vcf", vcfPath).CombinedOutput(); err != nil {
			os.Remove(vcfPath + ".csi")
			color.Yellow("CSI index not written: %v (%s)", err, strings.TrimSpace(string(out)))
		}
		return
	}
	if err := writeTabix(vcfPath+".tbi", bw, entries); err != nil {
		os.Remove(vcfPath + ".tbi")
		color.Yellow("Tabix index not written: %v", err)
	}
}

// parentWarnings inspects diag and returns human-readable diagnostic notes
// (info lines) and warning messages for swapped, near-identical, or
// Mendelian-incompatible parent samples.
func (f *Filterer) parentWarnings(d parentDiag) (notes []string, warns []string) {
	hpName := f.cfg.HighParentName
	if hpName == "" && f.r.hp >= 0 && f.cfg.HighParentIdx < len(f.h.Samples) {
		hpName = f.h.Samples[f.cfg.HighParentIdx]
	}
	lpName := f.cfg.LowParentName
	if lpName == "" && f.r.lp >= 0 && f.cfg.LowParentIdx < len(f.h.Samples) {
		lpName = f.h.Samples[f.cfg.LowParentIdx]
	}

	twoParents := f.r.hp >= 0 && f.r.lp >= 0
	if twoParents {
		segTot := d.segHomSame + d.segHomDiff
		polyTot := d.polyHomSame + d.polyHomDiff
		if segTot > 0 {
			pct := 100 * float64(d.segHomSame) / float64(segTot)
			notes = append(notes, fmt.Sprintf("Parent QC (%s vs %s): IBS at segregating bulk sites = %.2f%% (%d same, %d opposite)",
				hpName, lpName, pct, d.segHomSame, d.segHomDiff))
			if segTot >= minDiagSites && float64(d.segHomSame)/float64(segTot) >= segSameWarnFrac {
				warns = append(warns, fmt.Sprintf(
					"WARNING: Parents %s and %s carry the SAME homozygous allele at %.1f%% (%d/%d) of sites segregating in the bulks! "+
						"One parent may be mislabeled, duplicated, or from the same genetic background as the other parent. "+
						"Two-parent filtering is discarding real segregating markers — verify parent sample identity, "+
						"or re-run with one verified parent (hp2b/lp2b) or bulks only (2b).",
					hpName, lpName, pct, d.segHomSame, segTot))
			}
		} else if polyTot > 0 {
			pct := 100 * float64(d.polyHomSame) / float64(polyTot)
			notes = append(notes, fmt.Sprintf("Parent QC (%s vs %s): IBS at polymorphic sites = %.2f%% (%d same, %d opposite)",
				hpName, lpName, pct, d.polyHomSame, d.polyHomDiff))
			if polyTot >= minDiagSites && float64(d.polyHomSame)/float64(polyTot) >= polySameWarnFrac {
				warns = append(warns, fmt.Sprintf(
					"WARNING: Parents %s and %s carry the SAME homozygous allele at %.1f%% (%d/%d) of polymorphic sites! "+
						"They appear genetically near-identical or duplicated — verify parent sample identity, "+
						"or re-run with one parent or bulks only (2b).",
					hpName, lpName, pct, d.polyHomSame, polyTot))
			}
		}
	}

	checkMend := func(role, name string, viol, tested int) {
		if tested == 0 {
			return
		}
		rate := float64(viol) / float64(tested)
		notes = append(notes, fmt.Sprintf("Parent QC (%s %s vs bulks): Mendelian incompatibility = %.2f%% (%d/%d pure-bulk sites)",
			role, name, 100*rate, viol, tested))
		if tested >= minDiagSites && rate >= mendViolWarnFrac {
			warns = append(warns, fmt.Sprintf(
				"WARNING: %s parent %s is homozygous for the OPPOSITE allele at %.2f%% (%d/%d) of sites where both bulks are pure homozygous for the same allele. "+
					"A true parent of this cross should not show widespread Mendelian incompatibilities — verify that %s is a parent of these bulks.",
				role, name, 100*rate, viol, tested, name))
		}
	}
	checkMend("High", hpName, d.hpMendViol, d.hpMendTested)
	checkMend("Low", lpName, d.lpMendViol, d.lpMendTested)
	return notes, warns
}

func (f *Filterer) reportParentDiagnostics(d parentDiag) {
	notes, warns := f.parentWarnings(d)
	for _, n := range notes {
		color.Cyan("%s", n)
	}
	for _, w := range warns {
		color.Red("%s", w)
	}
}
