# UCSC 469 versus 482: output equivalence

**Equivalent: true for these fixtures.** All eight data-output MD5 comparisons
matched byte for byte. This is a fixture-based result, not proof for every GTF
or an end-to-end RNA-seq validation.

Both tool versions were installed through Conda. Version 469 ran in Linux/amd64
with networking disabled; 482 ran natively on macOS/arm64. Commands matched the
workflow: `gtfToGenePred -geneNameAsName2 -ignoreGroupsWithoutExons`, followed by
`genePredToBed`. No timestamps, fields, or ordering were normalized before hashing.

| Input | genePred MD5 (both versions) | BED MD5 (both versions) | Equal |
| --- | --- | --- | --- |
| mixed.gtf | 27abab5d5afcdc34e418ecb053f4dd70 | 721a8daca9d017a4dcc8c910fdd4d231 | true |
| reordered.gtf | 4266be6ef8f393bdcdadb1043c890ace | f6fffbc4aa71706864cc637e15e81b81 | true |
| single_base.gtf | 05d201e7446274c4f45b7aa713a35ca1 | 39608accb2ef58b8d61b9afb86fb5f92 | true |
| without_exons.gtf | d41d8cd98f00b204e9800998ecf8427e | d41d8cd98f00b204e9800998ecf8427e | true |

Mixed and reordered fixtures cover coding/noncoding transcripts, alternative
splicing, both strands and multiple chromosomes. Separate fixtures test a
single-base exon and a transcript without exons (both tools emit empty outputs
for the latter with the workflow flag).

The real GTF_TO_PRED and PRED_TO_BED Nextflow modules also passed with the mixed
fixture and the installed macOS Conda environment. Their metadata records 482.
Version metadata intentionally differs from Linux 469; it is provenance, not
converted annotation data. Runtime paths and execution reports also need not match.

Repeat the module activation/conversion test from the repository root:

```sh
nextflow -c workflow_code/nextflow.config run tests/ucsc_smoke.nf \
  -profile local,conda --conda_env_root "$HOME/conda-envs/rnaseq-v2.1.2" \
  --ucsc_test_outdir /tmp/ucsc-fresh-results -work-dir /tmp/ucsc-fresh-work \
  --outdir /tmp/ucsc-fresh-reports
```

Use fresh test directories to prevent reuse through `storeDir`.
