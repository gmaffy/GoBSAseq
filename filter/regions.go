package filter

import (
	"bufio"
	"bytes"
	"cmp"
	"compress/gzip"
	"errors"
	"io"
	"os"
	"slices"

	"github.com/biogo/hts/bgzf"
	"github.com/biogo/hts/bgzf/index"
	"github.com/biogo/hts/tabix"
)

// openVCFRegions opens a VCF to read the records overlapping regions (by
// chromosome). A bgzipped VCF with a tabix (.tbi) index is read through it:
// the header, then only the BGZF chunks the index lists for the regions, in
// file order. Records near a region may come too, so callers still test each
// record's position. Without a usable index the whole file is streamed.
// indexed reports which.
func openVCFRegions(path string, regions map[string][]Region) (br *bufio.Reader, closeFn func(), indexed bool, err error) {
	if br, closeFn, err := openTabixRegions(path, regions); err == nil {
		return br, closeFn, true, nil
	}
	br, closeFn, err = openVCFStream(path)
	return br, closeFn, false, err
}

var errNoTabix = errors.New("no tabix index")

func openTabixRegions(path string, regions map[string][]Region) (*bufio.Reader, func(), error) {
	idx, err := readTabixIndex(path + ".tbi")
	if err != nil {
		return nil, nil, err
	}
	f, err := os.Open(path)
	if err != nil {
		return nil, nil, err
	}
	bg, err := bgzf.NewReader(f, 1)
	if err != nil {
		f.Close()
		return nil, nil, err
	}
	closeFn := func() { bg.Close(); f.Close() }

	// The header: every leading '#' line.
	var header bytes.Buffer
	hr := bufio.NewReader(bg)
	for {
		line, err := hr.ReadBytes('\n')
		if len(line) == 0 || line[0] != '#' {
			break
		}
		header.Write(line)
		if err != nil {
			break
		}
	}

	var chunks []bgzf.Chunk
	for chrom, regs := range regions {
		for _, r := range regs {
			cs, err := idx.Chunks(chrom, int(max(r.Start-1, 0)), int(r.Stop))
			if errors.Is(err, index.ErrNoReference) {
				break // no records on chrom
			}
			if err != nil {
				closeFn()
				return nil, nil, err
			}
			chunks = append(chunks, cs...)
		}
	}
	chunks = mergeChunks(chunks)
	cr, err := index.NewChunkReader(bg, chunks)
	if err != nil {
		closeFn()
		return nil, nil, err
	}
	return bufio.NewReaderSize(io.MultiReader(&header, cr), 1<<20), closeFn, nil
}

// readTabixIndex reads a .tbi file (BGZF-compressed, which gzip reads).
func readTabixIndex(path string) (*tabix.Index, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, errNoTabix
	}
	defer f.Close()
	gz, err := gzip.NewReader(f)
	if err != nil {
		return nil, err
	}
	defer gz.Close()
	idx, err := tabix.ReadFrom(gz)
	if err == nil && idx == nil {
		err = errNoTabix // an index of no references
	}
	return idx, err
}

// mergeChunks sorts chunks by start and merges overlapping or touching ones,
// so each record is read once.
func mergeChunks(chunks []bgzf.Chunk) []bgzf.Chunk {
	v := func(o bgzf.Offset) int64 { return o.File<<16 | int64(o.Block) }
	slices.SortFunc(chunks, func(a, b bgzf.Chunk) int { return cmp.Compare(v(a.Begin), v(b.Begin)) })
	out := chunks[:0]
	for _, c := range chunks {
		if n := len(out); n > 0 && v(c.Begin) <= v(out[n-1].End) {
			if v(c.End) > v(out[n-1].End) {
				out[n-1].End = c.End
			}
			continue
		}
		out = append(out, c)
	}
	return out
}
