# PRJEB7772

338 runs in ENA.

| strategy | selection | source | instrument | layout | organism | runs |
|---|---|---|---|---|---|---|
| WGS | MDA | METAGENOMIC | Illumina MiSeq | PAIRED | Homo sapiens | 171 |
| AMPLICON | unspecified | OTHER | Illumina MiSeq | SINGLE | Homo sapiens | 167 |

Sample aliases (338), first 15: `1`, `10`, `100`, `101`, `102`, `103`, `104`, `105`, `10568.UC.Imp.F.4`, `10569.UC.lr.B`, `10571.CD.lr.J`, `10577.UC.F.M.2`, `10578.UC.er.D`, `10579.HHC.Con.M.1`, `10586.UC.lr.A`

## PMC OA (cdsci-lake export)

### PMC5796561 doi:10.1186/s40168-018-0410-y (deposit sentence)
A human gut phage catalog correlates the gut phageome with type 2 diabetes

- mention [METHODS]: The VLP-based metagenomic sequencing datasets generated in three previous studies were downloaded from the EMBL-EBI (PRJEB7772) and NCBI SRA (SRP021107, SRX020505, and SRX020504).
- *METHODS*: Metagenomic datasets used in this study
- *METHODS*: All WCMS reads used in this study were obtained from the NCBI short read archive (SRA) database (SRA045646) generated from a previously published Chinese T2D microbiome study.
- *METHODS*: The VLP-based metagenomic sequencing datasets generated in three previous studies were downloaded from the EMBL-EBI (PRJEB7772) and NCBI SRA (SRP021107, SRX020505, and SRX020504).
- *METHODS*: Detection of known phage genomes in the metagenome
- *METHODS*: Known bacterial phage genomes were downloaded from the European Nucleotide Archive database (ENA, http://www.ebi.ac.uk/genomes/phage.html) and formatted as the ENA phage database (ENADB), and the corresponding protein sequences were formatted as the European Nucleotide Archive Protein Database (ENAPDB).
- *METHODS*: The WCMS reads (145 samples in stage I of the T2D study) and VLP reads (including all three VLP metagenomic datasets (Additional file 1: Table S1)) were mapped to the genomes in the ENADB by the software Soap2.
- *METHODS*: Only the ENA genomes with > 30% breadth of coverage were selected for display.
- *METHODS*: Briefly, we identified a large scaffold (≥ 10 kb) as a candidate sequence of phage origin if (1) the scaffold was probed by spacer(s) of CRISPRs, (2) the scaffold was mapped by VLP metagenomic reads with a high breadth of coverage (≥ 40%), and (3) the scaffold encoded gene(s) homologous to the gene(s) from ENA phages.
- *METHODS*: Definition of phage operational taxonomic units and profile of bacterial genera
- *METHODS*: The relative abundance of a pOTU in a sample was calculated by summing the numbers of all phage genomes belonging to the pOTU and dividing by the number of 16S rRNA gene reads in the sample.
- *METHODS*: The MetaPhlAn software was used to profile the bacterial genera for each sample based on metagenomic reads with default flags.
- *METHODS*: Only the genes encoded by phage scaffolds with hits in the EPSPDB and only the top two hits were taken into consideration for the taxonomic assignment.
- *METHODS*: Each gene encoded by the phage scaffolds contributed to the scaffold taxonomic assignment based on its hits, with the top hit weighted as 1 and the second as 0.5.
- *METHODS*: The protein sequences annotated as LST were extracted from all ENA phage sequences.

### PMC11986028 doi:10.1038/s41467-025-58856-6 (deposit sentence)
Characterization of the phyllosphere virome of fresh vegetables and potential transfer to the human gut

- mention [SUPPL]: The sequencing data for the human gut VLP metagenomes used in this study are available in the EMBL-EBI database under accession codes PRJEB7772, PRJEB42612, PRJEB29491, and PRJEB9524, and in the NCBI database under accession codes PRJNA545408, PRJNA504921, PRJNA648797, PRJNA723467, PRJNA722819, PRJNA389927, PRJNA662107, PRJNA891875, and PRJNA622386.
- *METHODS*: VLP enrichment, DNA extraction, and shotgun metagenome sequencing
- *METHODS*: The pellet was stored at −70 °C for bacterial metagenome DNA extraction.
- *METHODS*: The concentrate was treated with three units of DNase I (Sigma-Aldrich, USA) and RNase A (Bioneer, South Korea) and incubated at 37 °C for up to 3 h to remove free nucleic acids.
- *METHODS*: Negative controls were prepared to detect possible contamination from the reagents in the commercial kits, but no DNA was detected.
- *METHODS*: Sequencing libraries were constructed using the Accel-NGS 1S Plus DNA Library kit (Swift Biosciences, USA), according to the manufacturer’s instructions.
- *METHODS*: Shotgun metagenome sequencing was performed on an Illumina NovaSeq 6000 sequencer (2 × 150 bp) (Illumina, USA).
- *METHODS*: Bacterial DNA extraction and amplicon sequencing
- *METHODS*: Negative controls were also included to detect possible contamination from the reagents in commercial kits.
- *METHODS*: The V5-V6 regions of bacterial 16S rRNA gene were amplified with chloroplast-excluding primers, combined with Illumina sequencing overhang adapters using AccuPower PCR Premix (Bioneer, South Korea), as described previously.
- *METHODS*: Amplicons were prepared in triplicates and purified using the QIAquick PCR purification kit (Qiagen, USA).
- *METHODS*: The 16S amplicons were sequenced on an Illumina MiSeq sequencer (2 × 300 bp) (Illumina, USA).
- *METHODS*: Preprocessing of VLP metagenome data
- *METHODS*: Bacterial 16S rRNA gene analysis
- *METHODS*: 16S rRNA gene amplicon sequences were analyzed using QIIME2 v2021.08.
- *METHODS*: The total number of bacterial genomes was estimated by quantifying 16S rRNA gene copies using quantitative PCR with chloroplast-excluding primers.
- *METHODS*: The 16S rRNA gene sequences of E. coli K12 were used as a standard.
- *METHODS*: The number of 16S rRNA gene copies was then normalized based on the average number of 16S rRNA gene copies per genome in Gammaproteobacteria whose ASVs were the most abundant (51.6 ± 28.2% on average) in the bacterial microbiome of fresh vegetables.
- *METHODS*: Hosts were assigned to vOTUs only if the taxonomy of all hits was consistent.
- *METHODS*: Hosts were not assigned if they were not observed in the 16S rRNA gene data.
- *METHODS*: Comparison with public gut virome databases and human gut VLP metagenome datasets
- *METHODS*: Raw reads of human gut VLP metagenome datasets (13 studies, n = 1306 subjects) were collected from NCBI Sequence Read Archive (Supplementary Data 5).
- *METHODS*: Illumina adapter sequences and low-quality reads were trimmed using Trimmomatic v0.39 (ILLUMINACLIP:TruSeq3-PE-2.fa:2:30:10, LEADING:20, TRAILING:20, SLIDINGWINDOW:4:20, MINLEN:100-240).
- *METHODS*: Viral genomes from the Gut Phage Database, human Gut Virome Database, and Metagenomic Gut Virus and IMG/VR databases were compared at the genus-level with those of vOTUs using vConTACT2.
- *METHODS*: The intake values of four short-term food groups (vegetables, fruits, potatoes, and legumes) were further categorized into three groups (high, medium, and low), whose sample number was evenly distributed across the groups.

### PMC9927247 doi:10.1128/spectrum.02159-21
A Matching Strategy To Guide Donor Selection for Ulcerative Colitis in Fecal Microbiota Transplantation: Meta-Analysis and Analytic Hierarchy Process

- mention [TABLE]: of samples from: DNA extraction method or kit Region(s) Sequencing platform HCs UC patients PRJEB7772 Norman et al.

### PMC10919464 doi:10.1097/MD.0000000000037091
Gut microbiota-based discriminative model for patients with ulcerative colitis: A meta-analysis and real-world study

- mention [RESULTS]: Moreover, within the cohort of 4 studies (PRJEB7772, PRJNA313074, PRJEB18471, and PRJEB33851), our analysis revealed noteworthy variations in the Shannon diversity index, microbial evenness, and Bray–Curtis distances between the healthy control group and patients diagnosed with UC, with the exception of PRJEB18471 and PRJNA313074 (Fig.

### PMC10563150 doi:10.1093/bioinformatics/btad586
Phables: from fragmented assemblies to high-quality bacteriophage genomes

- mention [SUPPL]: The Lake Water dataset was downloaded from NCBI with BioProject number PRJNA756429, the Paddy Soil dataset from BioProject number PRJNA756429, the Wastewater dataset from BioProject number PRJNA434744, and the whole genome sequencing runs of the IBD data from BioProject number PRJEB7772.
- mention [METHODS]: Stool samples from patients with IBD and their healthy household controls (NCBI BioProject number PRJEB7772), referred to as ‘IBD’

### PMC10104058 doi:10.1101/2023.04.04.535632
Phables: from fragmented assemblies to high-quality bacteriophage genomes

- mention [METHODS]: Stool samples from patients with IBD and their healthy household controls (NCBI BioProject number PRJEB7772), referred to as IBD
- mention [SUPPL]: The Lake Water dataset was downloaded from NCBI with BioProject number PRJNA756429, the Paddy Soil dataset from BioProject number PRJNA756429, the Wastewater dataset from BioProject number PRJNA434744, and the whole genome sequencing runs of the IBD data from BioProject number PRJEB7772.

### PMC10072058 doi:10.1080/19490976.2023.2194794
Temperate bacteriophages infecting the mucin-degrading bacterium Ruminococcus gnavus from the human gut

- mention [METHODS]: were accessed through BioProject PRJEB7772.


## Papers mentioning the accession (oldest first)

- 2018 A human gut phage catalog correlates the gut phageome with type 2 diabetes. (Microbiome) doi:10.1186/s40168-018-0410-y PMC5796561
- 2018 EBI Metagenomics in 2017: enriching the analysis of microbial communities, from sequence reads to assemblies. (Nucleic Acids Res) doi:10.1093/nar/gkx967 PMC5753268
- 2023 Phables: from fragmented assemblies to high-quality bacteriophage genomes. (Bioinformatics) doi:10.1093/bioinformatics/btad586 PMC10563150
- 2023 A Matching Strategy To Guide Donor Selection for Ulcerative Colitis in Fecal Microbiota Transplantation: Meta-Analysis and Analytic Hierarchy Process. (Microbiol Spectr) doi:10.1128/spectrum.02159-21 PMC9927247
- 2023 Temperate bacteriophages infecting the mucin-degrading bacterium <i>Ruminococcus gnavus</i> from the human gut. (Gut Microbes) doi:10.1080/19490976.2023.2194794 PMC10072058
- 2024 Gut microbiota-based discriminative model for patients with ulcerative colitis: A meta-analysis and real-world study. (Medicine (Baltimore)) doi:10.1097/md.0000000000037091 PMC10919464
- 2025 Characterization of the phyllosphere virome of fresh vegetables and potential transfer to the human gut. (Nat Commun) doi:10.1038/s41467-025-58856-6 PMC11986028

## PMC10563150 (primary): Phables: from fragmented assemblies to high-quality bacteriophage genomes.
doi:10.1093/bioinformatics/btad586

- *2 Materials and methods*: Reads from single or multiple viral metagenomic samples are assembled, and the assembly graph and read mapping information are obtained.
- *4.4 Phage components from other assembly methods*: We extended our testing of Phables with co-assemblies obtained from other metagenome assemblers including metaSPAdes (Nurk et al. 2017) and MEGAHIT (Li et al. 2015) to show that the components with bubbles observed in the assembly graph are not an artefact of the assembly approach used in Hecatomb.
- *4.4 Phage components from other assembly methods*: Co-assembly is conducted by combining reads from multiple metagenomes and assembling them together, which increases the sequencing depth and provides sufficient coverage for low-abundance genomes to be recovered (Delgado and Andersson 2022).
- *Data and code availability*: The Lake Water dataset was downloaded from NCBI with BioProject number PRJNA756429, the Paddy Soil dataset from BioProject number PRJNA756429, the Wastewater dataset from BioProject number PRJNA434744, and the whole genome sequencing runs of the IBD data from BioProject number PRJEB7772.
- *1 Introduction*: With the advent of second-generation sequencing technologies, the first metagenomic samples to be sequenced were phages (Breitbart et al. 2002).
- *1 Introduction*: Metagenomics has enabled the application of modern sequencing techniques for the culture-independent study of microbial communities (Hugenholtz et al. 1998).
- *1 Introduction*: Metagenomic sequencing provides a multitude of sequencing reads from the genetic material in environmental samples that are composed of a mixture of prokaryotic, eukaryotic, and viral species.
- *1 Introduction*: Metagenomic analysis pipelines start by assembling sequencing reads from metagenomic samples into longer contiguous sequences that are used in downstream analyses.
- *1 Introduction*: Most metagenome assemblers (Peng et al. 2011, Namiki et al. 2012, Li et al. 2015, Nurk et al. 2017) use ‘de Bruijn graphs’ (Pevzner et al. 2001) as the primary data structure where they break sequencing reads into smaller pieces of length k, known as k-mers, and represent (k−1)-mers as vertices and k-mers as edges.
- *1 Introduction*: As the contextual and contiguity information of reads is lost in de Bruijn graphs, mutations in metagenomes with high strain diversity appear as ‘bubbles’ in the assembly graph where a vertex has multiple outgoing edges (branches) which eventually converge as incoming edges into another vertex (Pevzner et al. 2001, 2004).
- *1 Introduction*: Moreover, most metagenome assemblers are designed and optimized for bacterial genomes and fail to recover viral populations with low coverage and genomic repeats (Roux et al. 2017, Sutton et al. 2019).
- *1 Introduction*: This concept has been successfully applied to develop tools such as GraphMB (Lamurias et al. 2022), MetaCoAG (Mallawaarachchi and Lin 2022a,b), and RepBin (Xue et al. 2022), where the assembly graphs are utilized in conjunction with taxonomy-independent metagenomic binning methods to recover high-quality metagenome-assembled genomes (hereafter MAGs) of bacterial genomes.
- *1 Introduction*: Moreover, assembly graphs have been used for bacterial strain resolution in metagenomic data (Quince et al. 2021).
- *1 Introduction*: However, limited studies have been conducted to resolve phage genomes in metagenomic data, particularly in viral-enriched metagenomes.
- *1 Introduction*: Computational tools have enabled large-scale studies to recover novel phages entirely from metagenomic sequencing data (Simmonds et al. 2017) and gain insights into interactions with their hosts (Nayfach et al. 2021b, Roach et al. 2022b, Hesse et al. 2022).
- *1 Introduction*: Generating high-quality phage genomes via de novo metagenome assembly is challenging due to the modular and mosaic nature of phage genomes (Hatfull 2008, Belcaid et al. 2010, Lima-Mendez et al. 2011).
- *1 Introduction*: In an attempt to address this limitation, tools such as MARVEL (Amgarten et al. 2018) and PHAMB (Johansen et al. 2022) were developed to identify viral metagenome-assembled genomes (vMAGs) of phages from metagenomic data.
- *1 Introduction*: These programs rely on existing taxonomy-independent metagenomic binning tools such as MetaBAT2 (Kang et al. 2019) or VAMB (Nissen et al. 2021) and attempt to predict viral genome bins from this output using machine learning techniques.
- *1 Introduction*: Metagenomic binning tools are designed to capture nucleotide and sequence coverage-specific patterns of different taxonomic groups; therefore, sequences from viruses with low and uneven sequence coverage are often inaccurately binned.
- *1 Introduction*: Many metagenomic binning tools filter out short sequences [e.g. shorter than 1500 bp (Kang et al. 2019)], which further result in the loss of essential regions in phage genomes that are often present as short fragments in the assembly (Casjens and Gilcrease 2009).
- *1 Introduction*: Moreover, most metagenomic binning tools struggle to distinguish viruses from genetically diverse populations with high strain diversity and quasispecies dynamics.
- *1 Introduction*: Existing solutions developed for viral quasispecies assembly only consider one species at a time (Baaijens et al. 2020, Freire et al. 2021, 2023) and cannot be applied to complex metagenomes.
- *1 Introduction*: Despite the recent progress, it is challenging for currently available tools to recover complete high-quality phage genomes from metagenomic data, and a novel approach is required to address this issue.
- *1 Introduction*: The use of connectivity information from assembly graphs could overcome these challenges [as shown in previous studies on bacterial metagenomes (Lamurias et al. 2022, Mallawaarachchi and Lin 2022a, 2022b)] to enable the recovery of high-quality phage genomes.
- *1 Introduction*: In this article, we introduce Phables, a software tool that can resolve phage genomes from viral metagenome assemblies.
- *2.2 Step 1: Identify phage components*: Phables identifies components from the final assembly graph where all of its unitigs do not have any bacterial SMGs (identified from the preprocessing step) and at least one unitig contains one or more genes belonging to a PHROG for at least one of the PHROG categories: ‘head and packaging’, ‘connector’, ‘tail’ and ‘lysis’, which contain known phage structural proteins and are highly conserved in tailed phages (Auslander et al. 2020) (refer to Supplementary Fig.
- *2.2 Step 1: Identify phage components*: S1 in Section S3 for an analysis of the PHROG hits to all known phage genomes).
- *2.3.1 Step 2a: Represent the assembly graph*: Each directed edge (ud1→vd2) is defined by a starting vertex ‘minlength’ and an ending vertex v (the arrow denotes the direction of the overlap), where d1,d2∈{+,−} indicates whether the overlap occurs between the original sequence, indicated by a + sign or its reverse complement, indicated by a − sign.
- *2.3.1 Step 2a: Represent the assembly graph*: We also define the confidence of each edge (ud1→vd2) irrespective of whether the overlap occurs between the original sequence or its reverse complement, termed ce(u→v) as the number of paired-end reads spanning across (u→v).
- *2.3.1 Step 2a: Represent the assembly graph*: Moreover, paired-end reads are widely used in manual curation steps to join contigs from metagenome assemblies and extend them to longer sequences (Chen et al. 2020).
- *2.3.2 Step 2b: Determine flow paths*: S3 in Section S5).
- *2.3.2 Step 2b: Determine flow paths*: This type of end structure could be overlooked when a phage genome sequence is determined by shotgun methods because sequence assembly can merge the two ends to give a circular sequence.
- *2.3.2 Step 2b: Determine flow paths*: S3 in Section S5).
- *2.3.2 Step 2b: Determine flow paths*: In the viral metagenomes, we have identified structures containing several phage variant genomes, that are similar to viral quasispecies often seen in RNA viruses (Domingo and Perales 2019).
- *3.1 Simulated phage dataset*: Paired-end reads were simulated using InSilicoSeq (Gourlé et al. 2019) with the predefined MiSeq error model.
- *3.1 Simulated phage dataset*: Supplementary Tables S3 and S5 in Section S7 summarize the details of the simulations and assemblies.
- *3.2 Real datasets*: We tested Phables on the following real viral metagenomic datasets available from the National Center for Biotechnology Information (NCBI).
- *3.2 Real datasets*: Water samples from Nansi Lake and Dongping Lake in Shandong Province, China (NCBI BioProject number PRJNA756429), referred to as ‘Lake Water’
- *3.2 Real datasets*: Soil samples from flooded paddy fields from Hunan Province, China (NCBI BioProject number PRJNA866269), referred to as ‘Paddy Soil’
- *3.2 Real datasets*: Wastewater virome (NCBI BioProject number PRJNA434744), referred to as ‘Wastewater’
- *3.2 Real datasets*: Stool samples from patients with IBD and their healthy household controls (NCBI BioProject number PRJEB7772) (Norman et al. 2015), referred to as ‘IBD’
- *3.2 Real datasets*: Supplementary Tables S3–S5 in Section S7 summarize the information about the datasets and their assemblies.
- *3.3 Tools benchmarked*: PHAMB takes binning results from a metagenomic binning tool and predicts bins that contain bacteriophage sequences.
- *4.2 Benchmarking results on the real datasets*: Phables resolves unitigs within phage components to produce multiple complete and high-quality genomes from the viral metagenomes (Fig. 5).
- *4.2 Benchmarking results on the real datasets*: Phables accurately recovers short sequences such as terminal repeats that are challenging for metagenomic binning tools to recover using the assembly graph and produces high-quality genomes.
- *4.2 Benchmarking results on the real datasets*: These results show that Phables accurately recovers variant genomes including regions like terminal repeats from viral metagenomic samples and produces more high-quality/complete genomes compared to existing state-of-the-art tools.
- *5 Discussion*: Here, we introduce Phables, a new tool to resolve complete and high-quality phage genomes from viral metagenome assemblies using assembly graphs and flow decomposition techniques.
- *5 Discussion*: Decomposing assembly graphs has become a popular method to untangle genomes and recover variant genomes from assemblies and while we have successfully used it to obtain mostly circular phage genomes, further work needs to be conducted to handle metagenomes of mixed-microbial communities and recover the range of phage genomes.
- *5 Discussion*: In the future, we intend to add support for long-read assemblies from dedicated metagenome assemblers that will enable Phables to enforce longer subpaths that will span across more sequences during the flow decomposition modelling.
- *5 Discussion*: We also intend to extend the capabilities of Phables to recover linear phage genomes from complex components and explore the avenues for recovering high-quality eukaryotic viral genomes from metagenomes.
