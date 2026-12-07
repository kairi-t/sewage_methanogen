<h1>Manhole methanogens</h1>
Cultivation-dependent and -independent characterization of manhole methanogens

<h2>Content</h2>

- scripts
  - analyze_cbah_phylo.R: R script used to analyze the phylogeny of conjugated bile acid hydrolases (CBAHs) found in select bacteria and <i>Methanobrevibacter smithii</i> and <i>M. intestini</i>
  - manhole_mbb_analysis.R: R script used to analyze the phylogeny of <i>Methanobrevibacter</i> spp. including those found in this study
  - test_bile_tolerance.R: R script used to analyze the bile acid tolerance phenotype of host-associated and free-living methanogens
  - wgs_metaphlan_analysis_v2.R: R script used to analyze the MetaPhlAn results
- raw_data/metadata
  - mbb_meta3.csv: list of <i>Methanobrevibacter</i> genome accession IDs
- intermediate_data/
  - manhole_min_ezaai_out/
    - aai.tsv: EzAAI output comparing <i>Methanobrevibacter</i> genomes
  - manhole_min_fastani_out/
    - fastani_out.txt: FastANI output comparing <i>Methanobrevibacter</i> genomes
  - mbb_cbah_analysis/
    - cbah_aminos_v4.fa: List of amino acid (AA) sequences of CBAHs of interest
    - pva_cbah_aminos_aligned.fa: Multiple sequence alignment of CBAH AAs of via MUSCLE (i.e., `muscle -align cbah_aminos_v4.fa -output pva_cbah_aminos_aligned.fa`)
    - pva_cbah_muscle_align.nwk: Maximum likelihood phylogeny of the CBAHs from the alignment using FastTree 2 (i.e., `fasttree -wag -gamma pva_cbah_aminos_aligned.fa > pva_cbah_muscle_align.nwk`)
  - min_gtdbtk_out/align:
    - gtdbtk.ar53.user_msa.fasta: Multiple sequence alignment of GTDB-Tk marker genes
    - manhole_mbb_fasttree_subtree.nwka: Maximum likelihood phylogeny of <i>Methanobrevibacter</i> spp. the GTDB-Tk marker alignment using FastTree 2
