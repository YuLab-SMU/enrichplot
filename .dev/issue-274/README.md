# Issue 274 reproduction and verification

The 12-column regression fixture and the public GSE8057 enrichment results
show that the updated heatmap lays out the column names without the
overlap reproduced on the original development revision. Single-tip
groups keep the label beside the colored clade marker. The updated
figures use Times New Roman for text, configured in the export scripts.

- [12-column fixture before and after](fixture-before-after.png)
- [GSE8057 before and after](gse8057-before-after.png)

The GSE8057 analysis uses the human differential gene lists distributed as
`clusterProfiler::DE_GSE8057`, grouped by treatment and time. It runs a
GO biological process over-representation analysis using
`org.Hs.eg.db` 3.22.0, BH adjustment, a p-value cutoff of 0.05, a
q-value cutoff of 0.2, and the default annotated gene background. Seven
of eight input groups returned hits. The comparison uses the same
selected terms and canvas size in both panels. We verified that both
panels use the same seven column labels in the same order and the same
adjusted p-values for all 31 colored cells. The 53 missing combinations
appear in the same positions. The new panel uses a lighter grey for them.

[Verified term-by-column values](gse8057-heatmap-cells.csv)

Run from the repository with the development package and analysis
dependencies installed and Times New Roman available to Cairo.

```sh
Rscript .dev/issue-274/render-fixture.R . /path/to/output "Times New Roman"
Rscript .dev/issue-274/analyze-go.R /path/to/output
```

The analysis script accepts `--reuse` to redraw from its output CSV. Use
`--reuse --baseline` with the baseline package installed to export
the baseline view of the same results.

[GSE8057 study record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8057)
