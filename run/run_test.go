package run

import (
	"strings"
	"testing"

	"github.com/gmaffy/GoBSAseq/stats"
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
	nonCons := []stats.FinalQTL{{Chrom: "chr2", Consensus: false, Direction: "−"}}
	if w := invertedPolarityWarning(true, "hp2b", nonCons); w != "" {
		t.Fatalf("non-consensus should not warn, got %q", w)
	}
}
