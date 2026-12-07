package cmd

import (
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"github.com/spf13/pflag"
)

func TestParseSamplePair(t *testing.T) {
	tests := []struct {
		raw      string
		wantHigh string
		wantLow  string
		wantErr  bool
	}{
		{raw: ",", wantHigh: "", wantLow: ""},
		{raw: "", wantHigh: "", wantLow: ""},
		{raw: "None", wantHigh: "None", wantLow: "None"},
		{raw: "none", wantHigh: "None", wantLow: "None"},
		{raw: " NONE ", wantHigh: "None", wantLow: "None"},
		{raw: "None,None", wantHigh: "None", wantLow: "None"},
		{raw: "None,MO1034", wantHigh: "None", wantLow: "MO1034"},
		{raw: "None, MO1034", wantHigh: "None", wantLow: "MO1034"},
		{raw: "MO1034,None", wantHigh: "MO1034", wantLow: "None"},
		{raw: "HP,LP", wantHigh: "HP", wantLow: "LP"},
		{raw: " HP , LP ", wantHigh: "HP", wantLow: "LP"},
		{raw: "SingleName", wantErr: true},
		{raw: "A,B,C", wantErr: true},
	}

	for _, tc := range tests {
		gotHigh, gotLow, err := parseSamplePair(tc.raw)
		if tc.wantErr {
			if err == nil {
				t.Errorf("parseSamplePair(%q): expected error, got (%q, %q)", tc.raw, gotHigh, gotLow)
			}
			continue
		}
		if err != nil {
			t.Errorf("parseSamplePair(%q): unexpected error: %v", tc.raw, err)
			continue
		}
		if gotHigh != tc.wantHigh || gotLow != tc.wantLow {
			t.Errorf("parseSamplePair(%q) = (%q, %q), want (%q, %q)", tc.raw, gotHigh, gotLow, tc.wantHigh, tc.wantLow)
		}
	}
}

func newTestFlags(t *testing.T, args ...string) *pflag.FlagSet {
	t.Helper()
	fs := pflag.NewFlagSet("test", pflag.ContinueOnError)
	addRootFlags(fs)
	if err := fs.Parse(args); err != nil {
		t.Fatal(err)
	}
	return fs
}

func writeConfig(t *testing.T, body string) string {
	t.Helper()
	p := filepath.Join(t.TempDir(), "config.txt")
	if err := os.WriteFile(p, []byte(body), 0o644); err != nil {
		t.Fatal(err)
	}
	return p
}

// A config file sets flags by name or template key; the command line wins.
func TestApplyConfigFile(t *testing.T) {
	fs := newTestFlags(t, "-S", "30,30")
	p := writeConfig(t, strings.Join([]string{
		"# comment",
		"VCF: in.vcf.gz",
		"parents: HP,LP",
		"bulks: <high bulk,low bulk>", // unfilled placeholder
		"bulk-sizes: 50,50",           // overridden by -S
		"population: BC1H",
		"OutputDir: C:\\results", // Windows path: only the first colon splits
		"snpEffDB: db1",
		"min-concordance: 0.8",
		"",
	}, "\r\n"))
	if err := applyConfigFile(fs, p); err != nil {
		t.Fatal(err)
	}
	cfg, _, err := configFromFlags(fs)
	if err != nil {
		t.Fatal(err)
	}
	if cfg.VCF != "in.vcf.gz" || cfg.HighParentName != "HP" || cfg.LowParentName != "LP" ||
		cfg.HighBulkName != "" || cfg.HighBulkSize != 30 || cfg.Population != "BC1H" ||
		cfg.OutputDir != `C:\results` || cfg.SnpEffDB != "db1" || cfg.MinConcordance != 0.8 {
		t.Errorf("config not applied: %+v", cfg)
	}

	// Per-sample keys fill pair flags.
	fs = newTestFlags(t)
	p = writeConfig(t, "HighParentBam: hp.bam\nLowBulkBam: lb.bam\nHighBulkReads: f.fq r.fq HB\n")
	if err := applyConfigFile(fs, p); err != nil {
		t.Fatal(err)
	}
	if cfg, _, err = configFromFlags(fs); err != nil {
		t.Fatal(err)
	}
	if cfg.HighParBam != "hp.bam" || cfg.LowParBam != "" || cfg.LowBulkBam != "lb.bam" || cfg.HighBulkBam != "" ||
		cfg.HighBulkFwdReads != "f.fq" || cfg.HighBulkRevReads != "r.fq" || cfg.HighBulkName != "HB" {
		t.Errorf("per-sample keys not applied: %+v", cfg)
	}

	for _, bad := range []string{
		"no-colon-here\n",
		"bogus-key: 1\n",
		"config: other.txt\n",
		"HighBulkReads: only-one.fq\n",
		"parents-bams: a.bam,b.bam\nHighParentBam: c.bam\n",
		"null-reps: many\n", // not an int
	} {
		if err := applyConfigFile(newTestFlags(t), writeConfig(t, bad)); err == nil {
			t.Errorf("%q: expected an error", bad)
		}
	}
	if err := applyConfigFile(newTestFlags(t), filepath.Join(t.TempDir(), "missing.txt")); err == nil {
		t.Error("missing config file: expected an error")
	}
}

// The CreateTemplate output applies cleanly and, unfilled, leaves the defaults.
func TestConfigTemplate(t *testing.T) {
	fs := newTestFlags(t)
	if err := applyConfigFile(fs, writeConfig(t, configTemplate)); err != nil {
		t.Fatal(err)
	}
	got, _, err := configFromFlags(fs)
	if err != nil {
		t.Fatal(err)
	}
	want, _, _ := configFromFlags(newTestFlags(t))
	if !reflect.DeepEqual(got, want) {
		t.Errorf("unfilled template changed the config:\n got %+v\nwant %+v", got, want)
	}
}

func TestConfigFromFlags(t *testing.T) {
	cfg, hf, err := configFromFlags(newTestFlags(t, "-P", "None,LP", "-B", "HB,LB", "--bulks-max-depth", "200,300",
		"--max-SOR-SNP", "4", "--min-FS-SNP", "50", "--trait", "disease-resistance"))
	if err != nil {
		t.Fatal(err)
	}
	if cfg.HighParentName != "None" || cfg.LowParentName != "LP" || cfg.HighBulkMaxDepth != 200 || cfg.LowBulkMaxDepth != 300 ||
		cfg.HighBulkDepth != 40 || cfg.LowBulkSize != 20 || cfg.Trait != "disease-resistance" || cfg.MinConcordance != 0.9 {
		t.Errorf("unexpected config %+v", cfg)
	}
	if hf.SNP_SOR_Max != 4 || hf.SNP_FS_Max != 50 {
		t.Errorf("SOR/FS maxima: got %v, %v; want 4, 50 (deprecated --min-FS-SNP honoured)", hf.SNP_SOR_Max, hf.SNP_FS_Max)
	}
	for _, args := range [][]string{
		{"-P", "A,B,C"}, {"-B", "X"}, {"-b", "40"}, {"-p", "a,b"}, {"-S", ""}, {"--bulks-max-depth", "1"},
		{"--one-bulk-p0", "median"}, {"--cm-per-mb", "-1"}, {"--null-reps", "10"}, {"--ref-parent", "mid"},
		{"--population", "F9"}, {"--min-concordance", "0"}, {"--min-concordance", "1.5"}, {"--trait", "nope"},
	} {
		if _, _, err := configFromFlags(newTestFlags(t, args...)); err == nil {
			t.Errorf("%v: expected an error", args)
		}
	}
}

func TestParseIntPair(t *testing.T) {
	if a, b, err := parseIntPair(" 3 , 4 ", false); err != nil || a != 3 || b != 4 {
		t.Errorf("got %d %d %v", a, b, err)
	}
	if a, b, err := parseIntPair("", true); err != nil || a != 0 || b != 0 {
		t.Errorf("optional empty: got %d %d %v", a, b, err)
	}
	for _, bad := range []string{"", "3", "3,", "a,4", "1,2,3"} {
		if _, _, err := parseIntPair(bad, false); err == nil {
			t.Errorf("%q: expected an error", bad)
		}
	}
}

// CreateTemplate does not overwrite an existing file.
func TestCreateTemplate(t *testing.T) {
	p := filepath.Join(t.TempDir(), "c.txt")
	CreateTemplateCmd.SetArgs(nil)
	if err := CreateTemplateCmd.Flags().Set("file", p); err != nil {
		t.Fatal(err)
	}
	if err := CreateTemplateCmd.RunE(CreateTemplateCmd, nil); err != nil {
		t.Fatal(err)
	}
	if b, err := os.ReadFile(p); err != nil || string(b) != configTemplate {
		t.Fatalf("template not written: %v", err)
	}
	if err := CreateTemplateCmd.RunE(CreateTemplateCmd, nil); err == nil {
		t.Error("second CreateTemplate overwrote the file")
	}
}
