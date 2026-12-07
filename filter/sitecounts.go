package filter

// SiteKey identifies a VCF record the way the annotated variant table does:
// Alt is the record's whole ALT field.
type SiteKey struct {
	Chrom    string
	Pos      int
	Ref, Alt string
}

// Sample slots of SiteCounts: the mode's high and low parent and bulk.
const (
	SlotHP = iota
	SlotLP
	SlotHB
	SlotLB
	NumSlots
)

// SiteCounts is one record's allele depths and genotypes for the mode's
// samples, by slot (SlotHP…SlotLB). AD[i] is REF then every ALT, nil when the
// sample has no usable AD or the mode lacks the role; GT[i] holds allele
// indices, -1 for a missing allele.
type SiteCounts struct {
	AD [NumSlots][]int32
	GT [NumSlots][]int8
}
