/*
Copyright © 2026 Godwin Mafireyi <mafireyi@gmail.com>
*/
package cmd

import (
	"fmt"
	"os"

	"github.com/spf13/cobra"
)

// configTemplate is the CreateTemplate output. Keys are the root command's
// long flag names, plus the per-sample keys applyConfigFile accepts; values
// left as <placeholders> are ignored.
const configTemplate = `# GoBSAseq config: "key: value" per line; run with  GoBSAseq --config config.txt
# Keys are the command's long flag names (GoBSAseq --help). Flags given on the
# command line override this file. Lines starting with # and values left as
# <placeholders> are ignored.

# ================================ Output ===================================
out: <output directory>

# ============================ Input (pick one) ==============================
# A VCF ...
variant: <path to vcf or vcf.gz>
parents: <high parent sample,low parent sample (None to skip one)>
bulks: <high bulk sample,low bulk sample (None to skip one)>
# ... or BAM/CRAM files (sample names come from their @RG SM tags)
HighParentBam: <path to bam/cram file>
LowParentBam: <path to bam/cram file>
HighBulkBam: <path to bam/cram file>
LowBulkBam: <path to bam/cram file>
reference: <path to reference fasta (BAM input)>

# ============================== Population =================================
population: F2
bulk-sizes: 20,20
bulks-depth: 40,40
parents-depth: 5,5

# ====================== Gene space analysis (optional) =====================
snpEffDB: <snpEff database>
gff: <path to gff3 file>
gene-descriptions: <path to gene descriptions tsv>
prg: <path to prg blast top-hits file>
`

// CreateTemplateCmd writes a config file template for --config.
var CreateTemplateCmd = &cobra.Command{
	Use:   "CreateTemplate",
	Short: "Write a config file template for --config",
	Long: `Write a config file template for GoBSAseq --config (default config.txt).
Fill in the values, delete or leave as <placeholders> the ones you do not use,
then run: GoBSAseq --config config.txt`,
	SilenceUsage: true,
	RunE: func(cmd *cobra.Command, args []string) error {
		path, _ := cmd.Flags().GetString("file")
		f, err := os.OpenFile(path, os.O_WRONLY|os.O_CREATE|os.O_EXCL, 0644)
		if err != nil {
			return fmt.Errorf("create template: %w", err)
		}
		if _, err := f.WriteString(configTemplate); err != nil {
			f.Close()
			return fmt.Errorf("write template: %w", err)
		}
		if err := f.Close(); err != nil {
			return fmt.Errorf("write template: %w", err)
		}
		fmt.Printf("Template written to %s\n", path)
		return nil
	},
}

func init() {
	rootCmd.AddCommand(CreateTemplateCmd)
	CreateTemplateCmd.Flags().StringP("file", "f", "config.txt", "Template file to create (an existing file is not overwritten)")
}
