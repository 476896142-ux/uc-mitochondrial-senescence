# Functional-analysis completion (2026-12-01)

The ten fixed MSR-DEGs were CAT, ME2, SLC25A5, NBR1, PINK1, COX5B, MTHFD2, GPX4, UCP2, and MAVS. No genes were added to this analysis.

## Executed methods and annotation sources

`11b_complete_functional.R` ran successfully with R 4.6.1, clusterProfiler 4.20.0, DOSE 4.6.0, and org.Hs.eg.db 3.23.1. GO BP used enrichGO with SYMBOL keys. Reactome and KEGG used enricher with Entrez identifiers and official pathway mappings. Each over-representation analysis used a right-tailed hypergeometric test, BH correction across the overlapping eligible terms within that database, minGSSize 10, maxGSSize 500, pvalueCutoff 1, and qvalueCutoff 1. The unfiltered @result slot was exported, so an empty or nonsignificant result would be retained explicitly. Backgrounds were the complete database-annotated human-gene universes; no measured-gene universe was supplied.

Reactome v98 was released on 2026-10-27. The official GMT downloaded on 2026-12-01 contained 2,874 pathways and 12,021 unique symbols. Of these, 11,589 matched human official SYMBOL entries in org.Hs.eg.db; mapping yielded 11,591 unique Entrez genes across 2,842 pathways. The 432 symbols without an official-symbol match are listed separately. All ten input genes mapped. The human mapping was generated from GMT, not from ReactomePA or the NCBI2Reactome file. A download of the larger NCBI mapping was attempted but not used. The GMT archive and extracted source are preserved in reference_cache; source hashes are in annotation_provenance.csv.

KEGG human pathway links and names were retrieved through the official REST service on 2026-12-01. The service reported a pathway date of 2026/12/01. The complete annotation includes 9,473 background genes and nine of the ten input genes; UCP2 is the sole input gene absent from this pathway mapping. The complete mappings are preserved. Initial service timeouts were resolved by retrieving the complete reverse-direction link endpoint, then running enricher with the same hypergeometric algorithm and parameters. These successful full results reproduce the existing KEGG statistics.

Source links:
- Reactome v98 announcement: https://reactome.org/11
- Reactome GMT: https://reactome.org/download/current/ReactomePathways.gmt.zip
- Reactome download documentation: https://reactome.org/download-data
- KEGG links: https://rest.kegg.jp/link/pathway/hsa
- KEGG pathway names: https://rest.kegg.jp/list/pathway/hsa
- KEGG database metadata: https://rest.kegg.jp/info/kegg

## Results and completeness audit

| Database | Annotated input | Background genes | Tested overlapping terms | BH FDR < 0.05 |
|---|---:|---:|---:|---:|
| GO BP | 10 | 18,842 | 558 | 114 |
| KEGG | 9 | 9,473 | 44 | 6 |
| Reactome | 10 | 11,591 | 60 | 4 |

GO BP and KEGG statistics reproduced the original exports to floating-point precision (maximum absolute P-value/FDR difference below 5.0e-16). Although the original KEGG script used the default qvalueCutoff of 0.2, the new unfiltered calculation confirms that the original file already contained all 44 tested terms. No original KEGG term was missing. The new exports explicitly retain all terms.

The four significant Reactome pathways were:

| Reactome pathway | Gene members | BH FDR |
|---|---|---:|
| Mitochondrial protein degradation | SLC25A5, ME2, COX5B | 0.00404222845392029 |
| Aerobic respiration and respiratory electron transport | UCP2, ME2, COX5B | 0.0279060508357037 |
| FOXO-mediated transcription | CAT, PINK1 | 0.0279060508357037 |
| Selective autophagy | NBR1, PINK1 | 0.038648674505051 |

The pathway-member assignments above were checked against the saved full_symbols table and the SYMBOL–Entrez input mapping. Entrez 4200 is ME2; MTHFD2 is 10797. These four enriched Reactome terms do not contain MTHFD2 among the input hits.

The six significant KEGG terms were pathways of neurodegeneration (FDR 0.0225519686584691), chemical carcinogenesis–reactive oxygen species (0.0225519686584691), Parkinson disease (0.0245693568640196), amyotrophic lateral sclerosis (0.0366448515180603), mitophagy–animal (0.0366448515180603), and carbon metabolism (0.0371027576762675). Carbon metabolism hits were CAT and ME2. The mitophagy hits were NBR1 and PINK1.

## STRING and gene-set boundaries

The existing STRING response was audited rather than silently replaced with a new network version. It contains seven edges among eight connected input genes at combined score >= 0.4: CAT–GPX4, COX5B–GPX4, COX5B–SLC25A5, NBR1–PINK1, NBR1–MAVS, GPX4–PINK1, and PINK1–UCP2. ME2 and MTHFD2 have degree zero; the revised degree table includes all ten genes. GPX4 and PINK1 have degree three, COX5B and NBR1 degree two, and the other four connected genes degree one. No hub was designated. STRING's combined association score is not a measurement of a physical binding interaction. Only two edges reach 0.7.

PYCR1 and SOD2 belong to the 69-gene candidate resource intersection, but neither is one of the ten selected differential genes. PYCR1 is in the filtered meta-analysis (log2FC 0.422798752220313, FDR 5.23146208772842e-06) and falls below the absolute-effect threshold of 0.5. SOD2 is absent from the common filtered meta-analysis table. A MTHFD2–PYCR1 discovery edge, or a SOD2 discovery role, is therefore not an output of this ten-gene analysis. Literature discussion of one-carbon/proline metabolism and redox processes should identify its source separately.

## Reproduction and execution boundary

From the public repository root, run the portable script with an output directory, the bundled annotation directory, and the preserved original aggregate directory:

```powershell
Rscript scripts/11b_complete_functional.R D:/analysis/functional_completion gene_sets/functional_annotations aggregate_results
```

The bundled annotation CSVs fix the Reactome and KEGG backgrounds used here. GO depends on the recorded local Bioconductor annotation version. All enrichment calculations and the STRING aggregate audit were executed on the real fixed gene set. This step does not rerun sample preprocessing, gene selection, model validation, single-cell analysis, or spatial analysis.

Reactome citation: Ragueneau E, Gong C, Sinquin P, Sevilla C, Beavers D, Grentner A, et al. The Reactome Knowledgebase 2026. Nucleic Acids Res. 2026;54(D1):D673–D681. DOI: 10.1093/nar/gkaf1223. https://academic.oup.com/nar/article/54/D1/D673/8326464

The optional `scripts/11b_prepare_reactome_mapping.R GMT_FILE OUTPUT_DIR` reconstructs the published human Reactome mapping from the official GMT using the recorded annotation package. This reconstruction was executed and its term/gene pairs matched the released snapshot exactly.
