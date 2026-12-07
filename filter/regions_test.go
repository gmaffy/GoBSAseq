package filter

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

// writeIndexedVCF writes a bgzipped VCF with a .tbi, as the filter does.
func writeIndexedVCF(t *testing.T, path, header string, records [][3]string) {
	t.Helper()
	f, err := os.Create(path)
	if err != nil {
		t.Fatal(err)
	}
	bw := bufio.NewWriter(f)
	bg := newBGZFWriter(bw, -1)
	bg.Write([]byte(header))
	var entries []indexEntry
	for _, r := range records {
		line := []byte(strings.Join(r[:], "\t") + "\tA\tG\t50\tPASS\t.\n")
		var pos int
		fmt.Sscan(r[1], &pos)
		bg.Reserve(len(line))
		beg := bg.Pos()
		bg.Write(line)
		entries = append(entries, indexEntry{chrom: r[0], beg: pos - 1, end: pos, begV: beg, endV: bg.Pos()})
	}
	if err := bg.Close(); err != nil {
		t.Fatal(err)
	}
	if err := bw.Flush(); err != nil {
		t.Fatal(err)
	}
	if err := f.Close(); err != nil {
		t.Fatal(err)
	}
	writeVCFIndex(path, bg, entries, false)
}

// The regions of an indexed VCF are read through the index: the header and
// every record in the regions, but not the whole file. Without the index the
// whole file streams.
func TestOpenVCFRegions(t *testing.T) {
	header := "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
	var recs [][3]string
	for _, c := range []string{"chr1", "chr2"} {
		for pos := 1; pos <= 200000; pos += 10 {
			recs = append(recs, [3]string{c, fmt.Sprint(pos), "."})
		}
	}
	path := filepath.Join(t.TempDir(), "x.vcf.gz")
	writeIndexedVCF(t, path, header, recs)

	regions := map[string][]Region{
		"chr1": {{Chrom: "chr1", Start: 50000, Stop: 50100}, {Chrom: "chr1", Start: 50050, Stop: 50200}},
		"chr2": {{Chrom: "chr2", Start: 150001, Stop: 150001}},
		"chr9": {{Chrom: "chr9", Start: 1, Stop: 10}},
	}
	read := func() (string, []string, bool) {
		br, closeFn, indexed, err := openVCFRegions(path, regions)
		if err != nil {
			t.Fatal(err)
		}
		defer closeFn()
		b, err := io.ReadAll(br)
		if err != nil {
			t.Fatal(err)
		}
		var hdr strings.Builder
		var inRegion []string
		lines := strings.Split(strings.TrimSuffix(string(b), "\n"), "\n")
		seen := map[string]bool{}
		for _, l := range lines {
			if strings.HasPrefix(l, "#") {
				hdr.WriteString(l + "\n")
				continue
			}
			if seen[l] {
				t.Errorf("record read twice: %s", l)
			}
			seen[l] = true
			var c string
			var pos int64
			fmt.Sscan(strings.Replace(l, "\t", " ", 2), &c, &pos)
			for _, r := range regions[c] {
				if pos >= r.Start && pos <= r.Stop {
					inRegion = append(inRegion, fmt.Sprintf("%s:%d", c, pos))
					break
				}
			}
		}
		if indexed && len(lines) > len(recs)/4 {
			t.Errorf("indexed read returned %d of %d records", len(lines), len(recs))
		}
		return hdr.String(), inRegion, indexed
	}

	hdr, got, indexed := read()
	if !indexed {
		t.Fatal("the .tbi was not used")
	}
	want := "chr1:50001 chr1:50011 chr1:50021 chr1:50031 chr1:50041 chr1:50051 chr1:50061 chr1:50071 chr1:50081 chr1:50091 " +
		"chr1:50101 chr1:50111 chr1:50121 chr1:50131 chr1:50141 chr1:50151 chr1:50161 chr1:50171 chr1:50181 chr1:50191 chr2:150001"
	if hdr != header || strings.Join(got, " ") != want {
		t.Errorf("indexed read:\nheader %q\nrecords %v", hdr, got)
	}

	if err := os.Remove(path + ".tbi"); err != nil {
		t.Fatal(err)
	}
	hdr2, got2, indexed := read()
	if indexed || hdr2 != header || strings.Join(got2, " ") != want {
		t.Errorf("streamed read: indexed=%v records %v", indexed, got2)
	}
}
