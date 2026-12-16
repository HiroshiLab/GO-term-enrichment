# GO-term-enrichment

## Objective
Scripts for two related analyses of gene co-expression clusters/modules:

1. **Enrichment**: which GO terms, pathways or other gene annotations are enriched in each cluster (Fisher's exact test with p- and q-values).
2. **Cluster/module overlap**: how much clusters/modules share genes, either
   - between clusters in one clustering, tested against the overlap of all cluster pairs (`calc_percent_cluster_overlap.py`), or
   - across ClusterONE runs with different decay factors, focusing on the modules that contain genes of interest (`module_overlap.py`).

## Repository layout
- `src/`: all scripts. Run them from your data folder as `python <path to repo>/src/<script>.py`; the commands below assume you are in the repo folder.
  - `src/Conversion-parsing_scripts/`: extra conversion and parsing scripts
  - `src/archive/`: old versions, kept for reference
- `data/`: `go.obo.v1.2.txt` (GO ontology) and `go.obo.v1.2_parsed.txt` (its parsed GOID: function table)

## Requirements
- **Python 3.6 or newer**, with these packages:

  | Package | Used by |
  |---|---|
  | numpy, pandas | `calc_percent_cluster_overlap.py`, `merge_description.py`, `parse_phytozome_ann.py`, `get_maxmedMAD_from_exprs.py` |
  | scipy | `module_overlap.py` |
  | statsmodels | `get_maxmedMAD_from_exprs.py` |
  | matplotlib (optional) | `module_overlap.py`, only with `--plot-engine python` or when R/ggplot2 is not available |

  The other scripts need only the Python standard library (`Test_Fisher.py` uses the included `fisher.py`).
- **R**, for q-values in `Test_Fisher.py` (it runs `R CMD BATCH` with the included `qvalue.R`; base R is enough) and, optionally, the ggplot2 package for `module_overlap.py` heatmaps (`plot_tier_heatmap.R`).

Install everything with conda:

        conda create -n go-enrich -c conda-forge python numpy pandas scipy statsmodels matplotlib r-base r-ggplot2
        conda activate go-enrich

## Pathway or GO term formatting
Files downloaded from PMN (Plant Metabolic Network) or GO (gene ontology) need to be formatted correctly for the next steps.

### Pathway files
1. Obtain pathway file downloaded from PMN for your species: https://pmn.plantcyc.org/ containing the pathway and genes annotated to that pathway
2. Get the file into pathway:gene format:

        python src/parse_plantcyc_file_getpath-gene.py <pathway file from PMN> <index where genes are> <index where pathway name is> <index where path ID is>
        
        example:
        
        python src/parse_plantcyc_file_getpath-gene.py All_instances_of_Pathways_in_Zea_mays_mays.txt 3 0 5

OPTIONAL: If needed, convert gene IDs from pathway file to IDs from your expression data
NEEDED: a BLAST reciprocal best match file

        python src/Conversion-parsing_scripts/covert_geneIDs_pathfile.py <BLAST reciprocal best match> <pathway file>

### GO term files
1. obtain go.obo file from http://geneontology.org/docs/download-ontology/ (a copy, v1.2, and its parsed version are in `data/`)
2. parse to get GOID: function

        python src/parse_GO_obo-ID-func.py <go.obo file>

3. for GO term: gene file, need gene associations

### Pfam annotation
1. obtain pfamA.tsv file from http://ftp.ebi.ac.uk/pub/databases/Pfam/Pfam-N/

### gene association
To associate genes, get gene association file from phytozome- this has gene and their pfam IDs and GO IDs
1. https://phytozome-next.jgi.doe.gov/ 
2. sign in and click on species of interest.
3. go to standard data files, select .annotation_info.txt file and download
4. use annotation file, pfamA.tsv file, and data/go.obo.v1.2_parsed.txt to make table with descriptions:

        python src/parse_phytozome_ann.py -ann_file <.annotation_info.txt> -pfam_file pfamA.tsv -go_file data/go.obo.v1.2_parsed.txt -pfam_ind <index with pfam IDs> -go_ind <index with goIDs> -split_by <how pfamIDs and goIDs are delimited- usually a ,>
        
        result: .annotation_info.txt.parsed.txt file with pfam and Go descriptions

## Cluster enrichment
NOTE: With pathway, GO, or cluster file, need to get rid of certain characters “, ‘, / for enrichment, specificially Test_Fisher.py to work
1. get enrichment table with a cluster file

   Need: a cluster tab-delimited file which lists gene:cluster
    
   Need: a GO term or pathway file which contains GO term: gene or pathway: gene
   
        options:
        -cl <cluster file>
        -go <pathway or GO term file>
        -genenum <integer 1 or 2>*
           * Enrichment needs a negative set to compare against. 
             -genenum 1 compares against the total number of genes in the cluster file. 
             -genenum 2 compares against the total number of genes in the pathway/GO term file.
             if there is a limited number of clusters in the cluster file (not all genes from data set) use -genenum 2
        
        example:
        python src/cluster_enrichment_final.py -genenum 1 -cl Maize_RPKM_nogenelen.txt_PCC.txt_clusters_0.718.txt -go All_instances_of_Pathways_in_Zea_mays_mays.txt.parsed.txt_newID.txt
        
    Output: table for enrichment file: tableforEnrichment_clusterfilename
    
2. do fisher's exact test to get p-value and/or q-value
  
  Use enrichment table to find significant clusters:
        options:
        0 = p-value only
        1 = q-value (multiple testing corrected) and p-value
        
        Notes:
        qvalue.R script must be in same folder as the Test_Fisher.py script
        NO "" in your tableforEnrichment file
  
       python src/Test_Fisher.py tableforEnrichment_clusterfilename.txt 1
       
  Output: tableforEnrichment_clusterfilename.txt.pqvalue
       
 OPTIONAL:
 
 3. Get only the significant under (-) or over (+) represented clusters
 
        python src/parse_enrichment_get_sig.py <.pqvalue file>
        

 4. Merge GO term description into results file 
 
        python src/merge_description.py -key [GO term key] -table [output from step 3] 
 
 5. Get only significant over (+) represented clusters for specific pathway(s)
        options:
        -dir <directory with .pqvalue files>
        -split <delimiter between cluster and pathway, usually "|">
        -path <list of pathways>
        
        python src/parse_enrich_get_sig_clust_for_path.py -dir ./ -split "|" -path pathA,pathB,pathC

## Cluster overlap

### Binary matrix of genes in significant clusters
 6. Obtain a binary matrix of significant clusters where genes are the row names and columns are the cluster. 1 represents the gene is present in the cluster, 0 represents the gene is absent in the cluster.
    
     options:
       
      REQUIRED:
        
      -cl = file with enrichment for significant clusters (format is .fisher.pqvalue)... if you want all clusters use -cl ALL
        
      -dir = directory with cluster files where file contains: gene \t cluster
        
      -path = tab-delimited file with a header line: gene \t pathway (or other annotation) \t any other columns. The pathway and other columns are added to the matrix next to each gene.
      
      OPTIONAL:
        
      -genes = comma-separated list of genes you want to extract. This option only gets a matrix that contains clusters with this list of genes
        
      -pval = p-value cutoff for cluster significance
        
      -qval = q-value cutoff for cluster significance
      
      OUTPUT:
        
      binary matrix: filename_binmatrix.txt
        
      example:
        
        python src/get_binmatrix_for_genes_in_sigclust.py -cl ALL -dir cluster_dir/ -path All_instances_of_Pathways_in_Zea_mays_mays.txt.parsed.txt_newID.txt 

### Percent overlap of clusters
 7. Calculate the percent overlap between the clusters/modules in your binary matrix from step 6, and compare it with the overlap between all clusters in the data set to judge whether it is higher than expected.

        INPUT:
        
        -bin binary matrix with clusters you are interested in (from get_binmatrix_for_genes_in_sigclust.py, step 6)
        
        -mr file with all clusters, e.g. the .modules.txt output of the MR / ClusterONE scripts: tab-delimited, no header, column 1 = cluster name, column 4 = space-separated genes in the cluster
        
        OUTPUT:
        
        <bin file>_clusteroverlap.txt: one row per pair of clusters in the binary matrix, with three columns:
            0 = % of the first cluster's genes that are in the second
            1 = % of the second cluster's genes that are in the first
            2 = % of all genes in either cluster that are in both (Jaccard x 100)
        
        <bin file>_allcluster_percentiles.txt: the 95th, 99th and 99.5th percentiles of those same three values over every pair of clusters in the -mr file. An overlap above a percentile is in the top 5%, 1% or 0.5% of all cluster pairs, so you can use these as significance cutoffs.
        
        Example:
        
          python src/calc_percent_cluster_overlap.py -bin ALL_binmatrix.txt -mr Brachy_expressionmat-norm_2017nph_mod.txt_nodup_avg_MR-SP_025.modules.txt 

### Module overlap across ClusterONE decay factors
 8. Compare ClusterONE co-expression modules across runs with different decay factors for one species, focusing on the modules that contain a list of **query genes** (`module_overlap.py`). It can also count a second list of **target genes** (e.g. phenylpropanoid genes) inside those modules. Needs python 3 with scipy; heatmaps are drawn by `plot_tier_heatmap.R` (R with ggplot2, keep it in the same folder as the script), or with matplotlib if R is not available.

        python src/module_overlap.py --dir <folder with module files> --species brachy --genes brachy_gene_list.txt \
            --targets brachy_phenylprop_genes.txt --reference orig --outdir brachy_module_overlap_out

#### Inputs and options

| Option | Meaning |
|---|---|
| `--dir` | folder with the ClusterONE module files (and any Cytoscape node files) |
| `--species` | text in the file names that identifies the species (e.g. brachy, maize, Ja); every matching file is one run |
| `--pattern` | glob for module files (default `*.modules.csv`). ClusterONE CSV output with columns Cluster, Size, Density, Internal weight, External weight, Quality, P-value, Members (space-separated genes) |
| `--genes` / `--gene` | query genes: a file with one gene ID per line and an optional name in a second column (tab- or space-separated) (`#` comments allowed), and/or a comma-separated list |
| `--targets` / `--target` | target genes: a tab-separated file with gene IDs in column 1 and a name (e.g. the enzyme) in column 2, with a header line (use `--targets-no-header` if it has none), and/or a comma-separated list |
| `--reference` | text in the label of the reference run (e.g. `orig`); summaries then compare only the reference with each other run |
| `--node-pattern` | glob for Cytoscape neighbourhood clusters (default `*node*.csv`, `''` to turn off); see section 6 below |
| `--quantiles` | background quantiles of overlap between all module pairs (default `0.95,0.99,0.995`) |
| `--sort-columns` | order heatmap/tier-matrix columns by their codes instead of the `--targets` order |
| `--plot-engine`, `--rscript` | `r` (default, ggplot2, editable PDF text) or `python` (matplotlib); path to Rscript |
| `--case-sensitive` | match gene IDs case-sensitively (default: ignore case) |
| `--outdir` | output folder (default `module_overlap_out`) |

Every table is tab-separated and named `<species>_<name>.tsv`; heatmaps are `.pdf` with a `.png` copy. Files marked **(targets)** are written only when `--targets`/`--target` is given.

#### Terms used below

- **Run**: one ClusterONE result file. Its label comes from the filename, e.g.
  `cluster_one_brachy_decay25_025.modules.csv` becomes `brachy_decay25_025`.
- **Run A / run B**: the two runs in a comparison. With `--reference orig`, run A is
  always the reference run and the **summary** files contain only reference vs. each
  other run. The per-pair files always contain every pair of runs in both directions.
- **Module A**: a module in run A that contains a query gene.
- **Best match (module B)**: of the modules in run B that contain the same query gene,
  the one with the highest Jaccard to module A. ClusterONE modules overlap, so one gene
  can be in many modules in a run, and "the module containing gene X" is usually several
  modules.
- **Pair**: one module A plus its best match. Summary means count each distinct
  A → B pair once, even when several query genes lead to it.
- **Gene universe**: all genes assigned to any module in run A or run B.
- **Query-gene exclusion**: a query gene is in both A and B by construction, so it is
  removed before calculating p-values and target-set statistics.

#### Similarity metrics

| Metric | Formula | Notes |
|---|---|---|
| Jaccard | shared / union | 1 = identical. Strict when module sizes differ. |
| Overlap coefficient | shared / smaller module | 1 = the smaller module is entirely inside the larger one. A low Jaccard with a high overlap coefficient means the module grew or shrank but kept its core. |
| Rand index | fraction of gene pairs on which A and B agree (both in, both out, or split the same way) | Always about 0.99 here because most gene pairs are outside both modules. Not very informative. |
| Adjusted Rand index | Rand index corrected for chance | 1 = identical, about 0 = random, below 0 = less overlap than random. |
| Hypergeometric p-value | one-sided Fisher's exact test, P(overlap ≥ observed) for random modules of the same sizes | Query genes excluded. Nearly every real match is highly significant, so it acts only as a floor. |
| BH-adjusted p | Benjamini–Hochberg | Calculated separately within each run comparison. |

Rough conventions for interpreting values: Jaccard ≥ 0.75 is a stable module, 0.5–0.75
is a partial match, ≤ 0.5 means the module has dissolved (Hennig). Adjusted Rand
> 0.9 is excellent, > 0.8 good, > 0.65 moderate (Steinley).

#### 1. Query-gene membership

**`_membership.tsv`**: one row for each run × query gene × module containing that gene.

| Column | Meaning |
|---|---|
| run, query_gene, cluster | the run, the query gene, and the ClusterONE module ID |
| size, density, quality, pvalue | ClusterONE statistics for that module |
| n_other_query_genes_in_module, other_query_genes_in_module | other query genes in the same module |

**`_gene_module_counts.tsv`**: a table of query genes × runs giving how many modules contain each gene in each run.
0 in every run means the gene was not clustered, or the ID doesn't match.

**`_query_comodule.tsv`**: one row for each pair of query genes, with one column per run giving how many modules
contain both genes. Shows whether your query genes stay together across decay factors.

#### 2. Overlap within each run, against background

The same idea as `calc_percent_cluster_overlap.py` (step 7), applied to each ClusterONE run.

**`_allmodule_percentiles.tsv`**: the background. For each run, the overlap between every pair of modules in that run:
one row per run × metric (jaccard, frac_of_module = shared / one module's size, both orders, and overlap_coef),
with the number of modules and of pairs, the mean, and the `--quantiles`.

**`_interest_module_overlap.tsv`**: for each run, every pair of modules that contain a query gene (plus any Cytoscape
neighbourhood clusters of that run, `source_A`/`source_B` = cytoscape): sizes, query genes and their names in each module,
the intersection, jaccard, frac_of_A, frac_of_B, overlap_coef, and in the `exceeds_*` columns the highest background quantile
each metric is above (blank if none). The run's background quantiles are repeated in the `bg_*` columns, and named
genes (from the second column of `--genes`/`--targets`) in the intersection are listed.

#### 3. Module-level comparison across runs (best matches)

**`_module_pairwise.tsv`**: one row for each query gene × module A × run B, showing module A's best match in run B.

| Column | Meaning |
|---|---|
| query_gene, run_A, cluster_A, size_A | the module of interest |
| run_B, best_cluster_B, size_B | its best match (`NA` if the query gene is in no module in run B) |
| intersection | genes in both modules |
| jaccard, overlap_coef, rand_index, adj_rand_index | similarity metrics (see above) |
| hypergeom_pval, hypergeom_padj_BH | significance of the overlap |
| n_query_genes_shared, query_genes_shared | query genes in both modules (including the one that produced the match) |

**`_comparison_summary.tsv`**: one row for each run comparison (A → B), averaged over distinct best-match pairs.

| Column | Meaning |
|---|---|
| n_modules_A | distinct run-A modules that contain query genes |
| n_modules_B | distinct run-B modules that are best matches. Fewer than n_modules_A means several A modules map to the same B module. |
| total_pairs | distinct A → B pairs. Can exceed n_modules_A when an A module containing two query genes gets a different best match for each. |
| n_unmatched | A modules whose query gene is in no module in run B (left out of the means) |
| gene_universe | genes used for the Rand indices and p-values |
| mean_jaccard, mean_overlap_coef, mean_rand_index, mean_adj_rand_index | means over the pairs |
| n_sig_padj05, frac_sig_padj05 | pairs with BH-adjusted p < 0.05 |

**`_neighborhood_pairwise.tsv`**: an alternative to best-matching. For each query gene, all modules containing it in a
run are merged into one gene set, its "neighbourhood", and neighbourhoods are compared
between runs (every pair of runs, one direction).

| Column | Meaning |
|---|---|
| query_gene, run_A, run_B | |
| neighborhood_size_A, neighborhood_size_B | genes in the merged neighbourhood |
| intersection, jaccard, overlap_coef | overlap of the two neighbourhoods |

#### 4. Target genes in the modules (targets)

**`_target_overlap.tsv`**: one row per row of `_module_pairwise.tsv`, counting target genes in module A and its
best match B.

For each side (`_A` and `_B`):

| Column | Meaning |
|---|---|
| n_targets | target genes in the module (query gene included) |
| frac_of_target_list | n_targets / size of the whole target list |
| frac_of_targets_in_run | n_targets / target genes clustered anywhere in that run |
| frac_of_module | n_targets / module size |
| target_enrich_pval | one-sided hypergeometric test that the module holds more targets than expected (query gene excluded) |
| targets | the target gene IDs |

Then:

| Column | Meaning |
|---|---|
| n_targets_in_both, targets_in_both | targets in both A and B (query gene included) |
| n_targets_A_excl_query, n_targets_B_excl_query, n_targets_shared_excl_query | the same counts with the query gene removed |
| target_jaccard | shared targets / targets in A or B (`NA` if neither has any) |
| target_overlap_coef | shared targets / the smaller of the two target sets (`NA` if either has none) |
| target_retention_A | shared targets / targets in A: what fraction of A's targets are also in B (`NA` if A has none) |

The last three use only the targets present in the two modules, not the whole target
list, so targets absent from both modules don't affect them.

**`_target_comparison_summary.tsv`**: one row for each run comparison, averaged over the same distinct pairs as
`_comparison_summary.tsv`.

| Column | Meaning |
|---|---|
| total_pairs | distinct A → B pairs |
| n_pairs_any_targets, mean_target_jaccard | pairs where A or B has targets, and their mean target Jaccard |
| n_pairs_both_have_targets, mean_target_overlap_coef | pairs where both have targets, and their mean overlap coefficient |
| n_pairs_A_has_targets, mean_target_retention_A | pairs where A has targets, and their mean retention |
| mean_targets_A, mean_targets_B, mean_shared_targets | average number of targets in A, in B and in both, per pair (query gene excluded; pairs without targets count as 0) |

#### 5. Collapsed analysis

Several A modules can share a best match, and one A module can match several B modules.
The collapsed files merge these. Within each comparison, A and B modules linked through
best matches, directly or via a chain, form one **group**. For example, orig 55 → decay15
87, orig 2869 → decay15 87 and orig 55 → decay15 27 form the group {55, 2869} ↔ {27, 87}.
Each side of a group becomes the union of its modules' genes, and all statistics are
recalculated on these merged modules. All query genes that produced a group's links are
excluded from its p-values and target statistics.

Groups are formed separately for each comparison, so group IDs (G1, G2, …) don't
correspond between comparisons. Use `modules_A` and `modules_B` to see what is in each.

**`_collapsed_module_pairwise.tsv`**: one row per group: run_A, run_B, group, modules_A, modules_B (`;`-separated IDs),
n_modules_A, n_modules_B, size_A and size_B (genes in the merged modules), intersection,
jaccard, overlap_coef, rand_index, adj_rand_index, hypergeom_pval, hypergeom_padj_BH
(BH within the comparison), query_genes.

**`_collapsed_comparison_summary.tsv`**: like `_comparison_summary.tsv`, averaged over groups: total_groups, n_modules_A and
n_modules_B (modules merged into groups), n_unmatched_A, gene_universe, mean_jaccard,
mean_overlap_coef, mean_rand_index, mean_adj_rand_index, n_sig_padj05, frac_sig_padj05.

**`_collapsed_target_overlap.tsv`** (targets): one row per group: run_A, run_B, group, modules_A, modules_B, size_A, size_B,
query_genes, n_targets_A, n_targets_B, n_shared_targets, target_jaccard,
target_overlap_coef, target_retention_A, target_enrich_pval_A, target_enrich_pval_B,
targets_A, targets_B, shared_targets. All counts and lists exclude the group's query genes.

**`_collapsed_target_comparison_summary.tsv`** (targets): like `_target_comparison_summary.tsv`, averaged over groups: total_groups,
n_groups_any_targets, mean_target_jaccard, n_groups_both_have_targets,
mean_target_overlap_coef, n_groups_A_has_targets, mean_target_retention_A,
mean_targets_A, mean_targets_B, mean_shared_targets.

#### 6. Decay-tier matrices and heatmaps (targets)

These show, for each module containing a query gene in the **original run**, which
target genes are kept in its best matches at each decay factor.

- **Original run**: the run whose label contains `orig`, or the one named with
  `--reference`.
- **Decay runs**: all other runs, ranked by decay value (the last number in the label),
  lowest first. For brachy: 1 = decay 15, 2 = decay 25, 3 = decay 35. A lower decay
  gives smaller modules, so a target kept at decay 1 is the hardest to keep.

**Cell codes**

| Code | The target is in the original module and in the matched module(s) of |
|---|---|
| 6 | decays 1, 2 and 3 |
| 5 | decays 2 and 3 |
| 4 | decays 1 and 2 |
| 3 | decay 3 only |
| 2 | decay 2 only |
| 1 | decay 1 only |
| 7 | decays 1 and 3 but not 2 (rare) |
| 0 | none of them |
| NA | the target is not in the original module |
| self | the target is the row's own query gene (white cell with a diagonal line) |

Heatmap colours: 6 dark red, 5 dark orange, 4 light red, 3 yellow-green, 2 yellow,
1 blue, 7 purple, 0 grey, NA white. The legend always lists 6–0 and NA (7 only when it
occurs). The codes and colours are set in `TIER_CODES` and `TIER_COLORS` at the top of
the script. With more than 3 decay runs, other combinations are written as e.g. `1+4`.

**Layout (both versions)**

- Target columns that are NA in every row are dropped. Columns are named by the second
  column of the `--targets` file (e.g. the enzyme); when two targets share a name the
  gene ID is added, e.g. `MYB1/SWAM (bradi2g47590)`.
- Rows follow the `--genes` order and columns the `--targets` order. With
  `--sort-columns`, columns are instead sorted by row 1, highest code on the left and NA
  last; columns that tie in row 1 are sorted by row 2, then row 3, and so on.
- The `.tsv` keeps every row. The heatmap leaves out rows that are NA for every target
  (original modules containing no targets).
- Each heatmap's input is also written as `_heatmap_data.tsv` (long format) and
  `_heatmap_legend.tsv`, so it can be redrawn with `plot_tier_heatmap.R`.

**`_target_decay_tier_matrix.tsv` and `_target_decay_tier_heatmap.pdf`**: one row for each query gene × original-run module containing it, so a gene in three
original modules has three rows.

| Column | Meaning |
|---|---|
| query_gene, query_name | the query gene and its name from the second column of `--genes` (blank if none) |
| orig_cluster, orig_size | the original-run module |
| best_match_decay\<d\> | its best match in each decay run (`NA` if the query gene is in no module of that run) |
| one column per target | the cell code |

**`_collapsed_target_decay_tier_matrix.tsv` and `_collapsed_target_decay_tier_heatmap.pdf`**: the same table after merging original modules that share best matches, so that a module
split into pieces at one decay factor is counted as one.

*How the groups are made.* This differs from section 5, where groups are formed
separately for each pair of runs. Here a single table needs one fixed set of rows, so the
links from all decay runs are combined:

1. Take every best-match link from the original run to each decay run, as in
   `_module_pairwise.tsv` (original module → its best match in decay 1, in decay 2 and in
   decay 3, for each query gene in it).
2. Treat each link as a connection between the two modules. Original modules connected
   directly or through a chain of shared best matches, **in any of the decay runs**, form
   one group (one row). Example from brachy: original modules 152, 185 and 1311 all
   best-match decay-15 module 1605, so they form one group, even though at decay 25 they
   match three different modules (151, 188, 1313). In section 5 they would be one group
   in the orig → decay15 comparison but three groups in orig → decay25.
3. Original modules whose query genes have no match in any decay run stay as one-module
   groups.

*How each row is scored.*

- The row's **original set** is the union of the genes in its original modules.
- Its **decay-k set** is the union of the genes in all decay-k modules that those
  original modules were best-matched to.
- Each target gets a code from the table above, using these merged sets in place of
  single modules.
- NA marks targets not in the original set.
- A target that is **one of the row's query genes** needs special handling: each query
  gene is in its own best matches by construction, so counting those would always give
  a 6. Such a target is therefore scored only against the modules reached through the
  row's **other** query genes: their original modules and their best matches. The cell
  is written `self:<code>` (diagonal line over that colour); `self:NA` if it is the
  group's only query gene or is not in the other query genes' modules.

| Column | Meaning |
|---|---|
| group | G1, G2, … (numbered by smallest original module ID; not related to the group IDs of section 5) |
| query_genes, query_names | query genes whose modules make up the group |
| orig_clusters, orig_size | the original modules merged (`;`-separated) and the number of genes in their union |
| matched_clusters_decay\<d\> | the decay modules merged for each decay run (`NA` if none) |
| one column per target | the cell code |

#### 7. Cytoscape hub clusters across decay factors

Optional. A hub cluster is one gene and all its direct network neighbours, exported from
Cytoscape as a CSV with the genes in a column called `name` (an `enzyme` column, if
present, gives gene names). Each file is matched to the decay run of the same species and
decay number, e.g. `cluster_one_brachy_decay25_C5H_defaultnode.csv` → run
`brachy_decay25_025`, hub `C5H_defaultnode` (files for `orig` runs are skipped). The same
hub is followed across decay runs by its name only, with no best-match search. The
**hub gene** is the gene whose name (from `--genes`, `--targets` or the `enzyme` column)
matches the hub name; it is in every hub cluster by construction, so it is left out of
the p-values.

**`_hub_pairwise.tsv`**: each hub compared between every pair of decay runs (A = lower decay): sizes, intersection,
jaccard, overlap_coef, frac_A_kept_in_B, frac_B_in_A, rand_index, adj_rand_index,
hypergeom_pval and BH-adjusted p, and the genes kept (in both), lost (A only) and gained
(B only), as counts, named genes and IDs.

**`_hub_gene_tiers.tsv`**: every gene in any decay run's cluster for a hub: name, whether it is a query, target or the hub gene,
its tier code (as in section 6) and 1/0 for each decay run (NA = no hub cluster in that run).

**`_hub_decay_tier_matrix.tsv` and `_hub_decay_tier_heatmap.pdf`**: rows = hubs, with the hub gene and the
cluster size in each decay run; columns = target genes (query genes if there are no targets); cell =
tier code of the decay runs whose hub cluster contains the gene, NA = in none, self = the hub gene.

#### Which file to look at

| Question | File |
|---|---|
| Which modules contain my genes? | `_membership.tsv`, `_gene_module_counts.tsv` |
| Do my genes' modules overlap more than modules usually do within a run? | `_interest_module_overlap.tsv` (background: `_allmodule_percentiles.tsv`) |
| Overall, how stable are my genes' modules across decay factors? | `_comparison_summary.tsv`, or `_collapsed_comparison_summary.tsv` to treat split or merged modules as one |
| Which specific module matches which, and how well? | `_module_pairwise.tsv`, `_collapsed_module_pairwise.tsv` |
| Do the target genes stay with my modules? | `_target_comparison_summary.tsv`, `_collapsed_target_comparison_summary.tsv` |
| Which targets are gained or lost for a given module? | `_target_overlap.tsv`, `_collapsed_target_overlap.tsv` |
| Do my query genes stay together? | `_query_comodule.tsv` |
| At which decay factors does each target stay with my genes' modules? | `_target_decay_tier_heatmap.pdf`, or `_collapsed_target_decay_tier_heatmap.pdf` with split modules merged (tables: `_matrix.tsv`) |
| How does a Cytoscape hub's neighbourhood change across decay factors? | `_hub_pairwise.tsv`, `_hub_gene_tiers.tsv`, `_hub_decay_tier_heatmap.pdf` |

## Other functions

### Get feature log-ratio

1. Given an enrichment file, get percentage of GO/pathway/etc. for a given class (like Sm genes or PM genes) and the log ratio

        INPUT:
        
        enrichment table (tableforEnrichment.pqvalue) with class in second column
        
        OUTPUT:
        
        "_percent_logratio.txt" file
        
        python src/parse_enrichment_get_feature_logratio.py <tableforEnrichment.pqvalue>
