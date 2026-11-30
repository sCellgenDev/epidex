*[MAbID]: Multiplexing Antibodies by barcode IDentification — antibody-DNA conjugates deposit a barcode at the genomic location of their epitope
*[ChromaPlex]: The single-cell kit: the MAbID chemistry with three rounds of combinatorial cell barcoding. Bulk workbooks share the name, with the bulkMAbID kits
*[ChromaFlex]: The bulk workbook layout for secondary antibodies: one column per sample, in which a DPM may report a different target
*[ChromaPlex-Tx]: ChromaPlex with the transcriptome (cDNA) library added
*[DPM]: DNA Phosphate Modified adapter — the antibody-specific barcode ligated to blunt-end genomic fragments
*[RPM]: RNA Phosphate Modified adapter — the DPM's transcriptome counterpart
*[DPMs]: DNA Phosphate Modified adapters — the antibody-specific barcodes ligated to blunt-end genomic fragments
*[gDNA]: Genomic DNA — the chromatin modality of a MAbID library
*[cDNA]: Complementary DNA — the transcriptome modality of a MAbID library
*[TSO]: Template Switch Oligo — primes the template switch that starts cDNA second-strand synthesis
*[UMI]: Unique Molecular Identifier — a random sequence that distinguishes two copies of the same molecule from two molecules
*[UMIs]: Unique Molecular Identifiers — random sequences that distinguish two copies of the same molecule from two molecules
*[LIGTAG]: Ligation tag — a constant sequence marking a completed barcode ligation round
*[TAG1]: The Round 1 cell-barcode tags (lab name: Odd), numbered 101-196
*[TAG2]: The Round 2 cell-barcode tags (lab name: Even), numbered 201-296
*[TAG3]: The Round 3 tags (lab name: Terminal), numbered 301-396; in bulk, a mix of 16 of them (6 in bulkMAbID_6TAG3) supplies library complexity instead of cell identity
*[Odd]: Lab name of the Round 1 cell-barcode tags (TAG1)
*[Even]: Lab name of the Round 2 cell-barcode tags (TAG2)
*[Terminal]: Lab name of the Round 3 tags (TAG3)
*[triplet]: The Round 1 + Round 2 + Round 3 barcode combination that identifies one cell
*[kit record]: The kit, kit version, tag library and pipeline version a run used, written to pipeline_info/kit.yml and the tagged BAM header
*[well]: A position in a 96-well plate, e.g. A5
*[AluI]: Restriction enzyme cutting AG^CT
*[HpyCH4V]: Restriction enzyme cutting TG^CA
*[oD]: Offset Distance — signed distance in bp from a read's inferred 5' end to the restriction cut site it was assigned
*[MAPQ]: Mapping quality — the aligner's phred-scaled confidence that a read is placed correctly
*[CIGAR]: Compact Idiosyncratic Gapped Alignment Report — the per-read string describing matches, insertions, deletions and clips
*[SAM]: Sequence Alignment/Map — the text alignment format
*[BAM]: Binary Alignment/Map — the compressed binary form of SAM
*[BAI]: The classic BAM index; cannot address contigs longer than 512 Mbp
*[CSI]: Coordinate-Sorted Index — the BAM index that handles contigs over 512 Mbp
*[TBI]: Tabix index, for bgzipped position-sorted text files such as fragment files
*[BED]: Browser Extensible Data — a tab-separated interval format
*[GTF]: Gene Transfer Format — the gene annotation file
*[GFF]: General Feature Format — GTF's more permissive relative
*[FASTA]: The plain-text sequence format holding the reference genome
*[FASTQ]: The sequencing read format: sequence plus per-base quality
*[bgzip]: Blocked GZIP — gzip-compatible compression in indexable blocks, which plain gzip is not
*[faidx]: The samtools FASTA index, allowing random access into a (bgzipped) reference
*[mmi]: The minimap2 binary genome index
*[RPGC]: Reads Per Genomic Content — coverage scaled so that mean genome-wide depth is 1x
*[CPM]: Counts Per Million mapped reads
*[BPM]: Bins Per Million — the TPM-like coverage normalisation
*[RPKM]: Reads Per Kilobase per Million mapped reads
*[bigWig]: An indexed binary coverage track format, readable by IGV and UCSC
*[bigwig]: An indexed binary coverage track format, readable by IGV and UCSC
*[loom]: An HDF5 layout for a single annotated count matrix with named layers
*[h5ad]: The AnnData on-disk format: one cells x features matrix with annotation
*[h5mu]: The MuData on-disk format: several h5ad modalities that share a cell axis
*[MuData]: Multimodal AnnData — several matrices with different features over one cell axis
*[AnnData]: Annotated Data — the Python single-cell matrix container
*[MatrixMarket]: The sparse triplet text format CellRanger writes as matrix.mtx
*[mtx]: MatrixMarket sparse triplet format, as written by CellRanger
*[GMM]: Gaussian Mixture Model — one of the QC report's ways to separate real cells from background
*[homotone]: A fragment whose two DPM ligations report the same epitope
*[heterotone]: A fragment whose two DPM ligations report different epitopes — a co-occurrence event
*[cis]: A read pair whose two mates are placed on the same contig
*[trans]: A read pair whose two mates are placed on different contigs
*[SPRITE]: Split-Pool Recognition of Interactions by Tag Extension — the method whose barcode configuration format epidex-demux reads
*[HPC]: High-Performance Computing cluster
*[SLURM]: Simple Linux Utility for Resource Management — the cluster job scheduler
*[NFS]: Network File System — shared storage, typically slower than node-local disk
*[RSS]: Resident Set Size — a process's physical memory footprint
*[LPT]: Longest Processing Time first — a scheduling heuristic
*[OOM]: Out Of Memory — the kernel killing a process that exceeded its allocation
*[SQ]: The SAM header line declaring a reference sequence
*[QNAME]: The read name field of a SAM record
*[nf-core]: The community Nextflow pipeline framework this pipeline deliberately does not depend on
*[ENCODE]: Encyclopedia of DNA Elements — source of the standard blacklist region files
*[IGV]: Integrative Genomics Viewer
*[QC]: Quality control
*[PCR]: Polymerase Chain Reaction
*[Ensembl]: Reference provider that names chromosomes without a prefix (1, 2, X, MT)
*[UCSC]: Reference provider that names chromosomes with a chr prefix (chr1, chr2, chrX, chrM)
*[AmexG]: Ambystoma mexicanum genome — the axolotl assembly, 28 Gbp over ~27,000 contigs
*[GRCh38]: The human reference assembly
*[GRCm39]: The mouse reference assembly
*[hg38]: The human reference assembly, UCSC naming
*[mm10]: Shorthand used here for the mouse reference directory
*[epitope]: The antibody target a DPM reports, e.g. H3K27me3
*[religation]: Two non-adjacent genomic fragments joined during DPM or adapter ligation, giving a Hi-C-like pair
