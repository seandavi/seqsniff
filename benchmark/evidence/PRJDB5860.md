# PRJDB5860

663 runs in ENA.

| strategy | selection | source | instrument | layout | organism | runs |
|---|---|---|---|---|---|---|
| AMPLICON | PCR | GENOMIC | Illumina MiSeq | PAIRED |  | 287 |
| AMPLICON | PCR | GENOMIC | Illumina MiSeq | PAIRED | human gut metagenome | 158 |
| AMPLICON | PCR | METAGENOMIC | 454 GS FLX Titanium | SINGLE | human gut metagenome | 120 |
| AMPLICON | PCR | METAGENOMIC | Illumina MiSeq | PAIRED | human gut metagenome | 80 |
| WGS | PCR | GENOMIC | DNBSEQ-T7 | SINGLE | human gut metagenome | 18 |

Sample aliases (377), first 15: ``, `SAMD00083044`, `SAMD00083045`, `SAMD00083046`, `SAMD00083047`, `SAMD00083048`, `SAMD00083049`, `SAMD00083050`, `SAMD00083051`, `SAMD00083052`, `SAMD00083053`, `SAMD00083054`, `SAMD00083055`, `SAMD00083056`, `SAMD00083057`

## PMC OA (cdsci-lake export)

### PMC9366992 doi:10.1093/gigascience/giac077
A machine learning framework for discovery and enrichment of metagenomics metadata from open access publications

- mention [ABBR]: JDB5495, PRJDB5860, PRJDB6715, PRJEB11804, PRJDB1602), missing ENA metadata (PRJDA73021, PRJDB8477, PRJDB9293, PRJDB5614, PRJDB7448, PRJDB8518, PRJEB11766, PRJEB11827), missing metagenomics annotations (PRJEB11799, PRJDB10112) and incorrect/inaccurate ENA metadata (PRJDB6461, PRJDB10611, PRJDB5850, PRJDB5860, PRJDB5936).
- mention [ABBR]: Cases for exact matches highlighted in bold (PRJDB3293, PRJDB8953, PRJEB11763, PRJDB10210), mismatches due inconsistent data synonyms or formats (PRJDB9252, PRJDB9200, PRJDB5495, PRJDB5860, PRJDB6715, PRJEB11804, PRJDB1602), missing ENA metadata (PRJDA73021, PRJDB8477, PRJDB9293, PRJDB5614, PRJDB7448, PRJDB8518, PRJEB11766, PRJEB11827), missing metagenomics annotations (PRJEB11799, PRJDB10112) and incorrect/inaccurate ENA metadata (PRJDB6461, PRJDB10611, PRJDB5850, PRJDB5860, PRJDB59

### PMC6024022 doi:10.3389/fmicb.2018.01345
Urban Diets Linked to Gut Microbiome and Metabolome Alterations in Children: A Comparative Cross-Sectional Study in Thailand

- mention [METHODS]: PRJDB5860, which contains links and access to the stool sampling data (BioSample SAMD00097316 to SAMD00097371).

### PMC11231203 doi:10.3389/fmicb.2024.1355396
Gut microbiome signatures associated with type 2 diabetes in obesity in Mongolia

- mention [METHODS]: PRJDB5860.


## Papers mentioning the accession (oldest first)

- 2018 Urban Diets Linked to Gut Microbiome and Metabolome Alterations in Children: A Comparative Cross-Sectional Study in Thailand. (Front Microbiol) doi:10.3389/fmicb.2018.01345 PMC6024022
- 2020 Age-related changes in the gut microbiota and the core gut microbiome of healthy Thai humans. (3 Biotech) doi:10.1007/s13205-020-02265-7 PMC7261292
- 2022 A machine learning framework for discovery and enrichment of metagenomics metadata from open access publications. (Gigascience) doi:10.1093/gigascience/giac077 PMC9366992
- 2024 Gut microbiome signatures associated with type 2 diabetes in obesity in Mongolia. (Front Microbiol) doi:10.3389/fmicb.2024.1355396 PMC11231203

## PMC6024022 (primary): Urban Diets Linked to Gut Microbiome and Metabolome Alterations in Children: A Comparative Cross-Sectional Study in Thailand.
doi:10.3389/fmicb.2018.01345

- *16S rRNA Gene Sequencing*: The variable region, V1–V2, of the 16S rRNA gene was amplified from the fecal genomic DNA (1 ng) using TaKaRa Ex Taq HS (Takara Bio, Shiga, Japan) and universal primers, Tru 27F (5′-CGC TCT TCC GAT CTC TGA GRG TTT GAT YMT GGC TCA G-3′) and Tru 354R (5′-TGC TCT TCC GAT CTG ACC TGC CTC CCG TAG GAG T-3′).
- *16S rRNA Gene Sequencing*: The amplified products were then used as templates for a second PCR for further amplification with barcode-tag primers.
- *16S rRNA Gene Sequencing*: The purified DNA was applied to paired-end sequencing using a Illumina MiSeq v3 chemistry (Illumina Inc., San Diego, CA, United States).
- *Processing of 16S rRNA Gene Sequences*: The high-quality sequences obtained were clustered using the cluster_otus script, resulting in 663 non-singleton operational taxonomic units (OTUs).
- *Processing of 16S rRNA Gene Sequences*: The OTU table was subsampled for a sequence depth equal to 5,000 for all samples for the following analysis (The OTU table is deposited in Supplementary Table S3-1).
- *Processing of 16S rRNA Gene Sequences*: The taxonomic composition of each sample was determined, using the summarize_taxa_througy_plots.py command in QIIME version 1.9.12 (Kuczynski et al., 2012) (The data is deposited in Supplementary Tables S3-2–4).
- *Accession Number of the 16S rRNA Gene Sequences*: The raw sequence data were deposited in the DNA Data Bank of Japan (DDBJ) sequence read archive (DRA006238) under BioProject no.
- *Introduction*: An abnormal imbalance in the gut microbiota, called “dysbiosis,” is associated with deprivation of SCFAs in the intestine, resulting in the loss of the above benefits notably leading to a leaky gut and subsequent metabolic endotoxemia (Shen et al., 2013;
- *Study Design*: Fresh stool samples were collected from these 45 children and were subjected to the 16S rRNA gene sequencing and metabolome analysis as described below.
- *Dietary Information*: The energy from each food group and its fat portion were calculated per day per person and subjected to Wilcoxon rank-sum test in R ver. 3.3.2 to determine the statistical significance of differences between children in Bangkok and Buriram (Supplementary Tables S2-1, S2-2, respectively).
- *Phylogenetic Investigation of Communities by Reconstruction of Unobserved States (PICRUSt)*: The OTU table was normalized by the 16S rRNA copy number per chromosome, and the number of KEGG genes in each sample was counted using a KEGG gene content table [ko_13_5].
- *Capillary Electrophoresis Time of Flight Mass Spectrometry (CE-TOF MS) Measurement*: The data of CE-TOF MS is deposited in Supplementary Table S4.
- *Differences in Dietary Habits Between Children in Bangkok and Buriram*: However, its frequency and amount consumed were much greater in Buriram children (10.2 times per week, 207.1 kcal/day) than in Bangkok children (6.3 times per week, 140.8 kcal/day).
- *Differences in Dietary Habits Between Children in Bangkok and Buriram*: A PCA using the log-ratio transformed nutrient matrix data showed a significant differences of dietary habits between children in Bangkok and Buriram (p < 0.001 in PERMANOVA analysis, Supplementary Figure S2).
- *Differences in Dietary Habits Between Children in Bangkok and Buriram*: In summary, dietary habits of participating children in Bangkok were significantly modernized and westernized, whereas Buriram children had more traditional Thai dietary habits.
- *Difference in Fecal Bacterial Communities Between Children in Bangkok and Buriram*: We analyzed the bacterial composition of stool samples by amplicon sequencing of the 16S rRNA V1–V2 region.
- *Predicted Metagenomics Showing Differences in the Metabolism Between MT1 and MT2*: Genes and their functions encoded by the fecal bacterial community were quantitatively predicted by PICRUSt based on 16S rRNA gene profiles.
- *Predicted Metagenomics Showing Differences in the Metabolism Between MT1 and MT2*: As a result, KEGG pathways involved in “metabolism” and some other subcategories were shown to be overrepresented in MT2 group compared with other groups, particularly MT1 (Supplementary Figure S5).
- *Link of Dietary Nutrients to Gut Microbiome and Metabolome*: Altogether, the differences in dietary habits and gut environment between two cities were reflected to the two metabolotypes, MT1 and MT2.
- *Discussion*: In fact, participants from these two cities showed distinct dietary habits: Buriram children more or less retained Isan traditional dietary habits, which include foods low in fat and high in vegetables, whereas Bangkok children consumed more sugar and fat, perhaps reflecting the urbanization of their dietary culture.
- *Discussion*: The dietary habits of MT2 children were characterized by high-fat and remarkably low-vegetable consumption.
- *Discussion*: Interestingly, the predicted metagenomics showed that Peptostreptococcaceae, which was overrepresented in Buriram children, was involved in the biosynthesis pathway from glutamate to butyrate.

## PMC7261292 (primary): Age-related changes in the gut microbiota and the core gut microbiome of healthy Thai humans.
doi:10.1007/s13205-020-02265-7

- *Pyrotag sequencing*: The V6-V8 region of the bacterial 16S rRNA gene was amplified using PCR with a eubacterial universal primer set, Q-968F-# (5′-CWSWSWWSHT WACGCGARGAACCTTACC -3′) and Q-1390R-# (5′-CWSWSWWSHT TGACGGGCGGTGWGTAC-3′), where # indicates a series of barcode sequence tags underlined in the sequence (Nakayama 2010).
- *Pyrotag sequencing*: For each sample, the PCR mixture contained 5 µl of 10 × Ex Taq buffer, 4 µl of 2.5 mM each dNTP, 1 µl of 10 pmol of each primer, 0.25 µl of 5 U/µl TaKaRa Ex Taq HS (Takara Bio, Japan) and dH2O added to obtain a final volume of 50 µl.
- *Pyrotag sequencing*: The PCR amplicons were purified using a QIAquick 96 PCR Purification Kit (Qiagen, Valencia, CA, USA) according to the manufacturer’s protocol.
- *Pyrotag sequencing*: Approximately 100 ng of each purified amplicon from each sample was pooled and purified using ethanol precipitation prior to pyrosequencing (Nakayama et al. 2013).
- *Pyrotag sequencing*: Serial dilution of each amplicon fragment obtained was performed and amplified on a special bead (one fragment per bead), loaded and fixed onto a GS FLX Titanium Pico Titer Plate with dividers separating the reaction chambers according to the pyrosequencing process of the manufacturer’s protocol (454 Life Sciences, Roche, the Netherlands).
- *Pyrotag sequencing*: Then, each amplicon mixture was applied using emulsion PCR (emPCR) with a GS FLX Titanium LV emPCR kit (Lib-L) v2 for nucleotide sequencing.
- *Processing of 454 pyrosequencing data*: The obtained 454 batch data were sorted using the QIIME 1.7.0 software package to acquire each sample batch.
- *Processing of 454 pyrosequencing data*: (2013) as follows: 1 (minimum sequence length) = 408, e (maximum number of errors in barcode) = 0, reverse primer mismatches = 3, a (maximum number of doubtful bases) = 3 and L (maximum sequence length) = 500.
- *Sequencing coverage and estimation of bacterial diversity*: The V6-V8 region of the 16S rRNA gene was amplified from the stool samples of the 120 Thai subjects and subjected to pyrotag sequencing.
- *Sequencing coverage and estimation of bacterial diversity*: The obtained 454-sequence data were composed of 473,255 high-quality, filtered reads, corresponding to 3944 ± 948 reads per subject.
- *Abstract*: The diversities of the groups were characterized using a pyrosequencing technique with primers targeting the V6–V8 region of the 16S rRNA gene, and a significant decrease in the Firmicutes and Bacteroidetes ratio from 7.3 to 4.5 was observed with increased age.
- *Introduction*: Although this ecosystem displays high stability in healthy humans, its composition undergoes individual variations (Tiihonen et al. 2010;
- *Introduction*: However, the differences in lifestyle and dietary habits of individuals from different areas can also affect the gut microbiota, particularly the dominant gut microbiota belonging to the Firmicutes and Bacteroidetes phyla (Mueller et al. 2006;
- *Introduction*: The species Faecalibacterium prausnitzii (Costridium cluster IV), known for its anti-inflammatory properties and ability to produce short-chain fatty acids (SCFAs), was markedly decreased in Italian elderly and centenarian subjects (Mueller et al. 2006;
- *Introduction*: Each region has its own lifestyle and eating habits, which are quite different from those of other countries.
- *Introduction*: It seemed that the high frequency consumption of varieties of carbohydrates, protein sources, fruits and vegetables by northeastern children promoted a high abundance of bacterial species in the phyla Firmicutes and Bacteroidetes.
- *Introduction*: Therefore, it was interesting to gain more information on the microbial community of two more generations, adult and elderly subjects, in Thailand who have their own lifestyle and dietary habits.
- *Introduction*: Characterization of the gut microbiota composition of healthy elderly subjects was compared with younger adults from the middle part of Thailand using a high-throughput pyrosequencing technique.
- *Introduction*: The core gut microbiome of healthy Thai subjects and the correlations among gut microbiota, age and dietary habits were also considered.
- *Fecal samples*: They had not taken antibiotics for 1 month prior to sampling, they had regular excrement habits, no history of gastrointestinal disease such as gastritis, peptic ulcer, gastric cancer, colorectal cancer and inflammatory bowel disease and had not exhibited diarrhea for the previous month.
- *Taxonomic analysis*: Species-level identification was performed on RDP Seqmatch (https://rdp.cme.msu.edu/seqmatch/seqmatch.jsp), which displayed the 20 closest 16S rDNA sequences of cultured strains.
- *Discussion*: Age-related physiological changes in the gastrointestinal tract accompanied by nutritional behavior, lifestyle, frailty condition, antibiotic treatment and country-specific dietary habits have been investigated (Hayashi et al. 2003;
- *Discussion*: These results implied that the ratio of Firmicutes and Bacteroidetes, which were the most dominant phyla in the gut in each region, had its own signature (Biagi et al. 2010;
- *Discussion*: Many Bacteroides species, such as B. distasonis, B. fragilis, B. ovatus B. caccae, B. uniformis and B. vulgatus, were present in healthy elderly subjects (Hopkins and Macfarlane 2002) as well as, healthy Japanese elderly subjects as determined by 16S rDNA libraries and T-RFLP (Hayashi et al. 2003).
- *Discussion*: The author found that an age effect was only observed in the German and Italian groups, and this effect could be explained by country-specific dietary habits.
- *Footnotes*: Accession numbers Sequences obtained in this present study have been deposited in the DDBJ Sequence Read Archive (DRA) (BioProject accession number PRJDB5860, PSUB007333 and DRA accession number DRA005889).
- *Add to Collections*: National Library of Medicine 8600 Rockville Pike Bethesda, MD 20894

## PMC11231203 (primary): Gut microbiome signatures associated with type 2 diabetes in obesity in Mongolia.
doi:10.3389/fmicb.2024.1355396

- *DNA extraction, 16S rRNA gene amplicon sequencing, and data processing*: High-throughput 16S rRNA gene sequencing was performed as previously described (Kisuse et al., 2018).
- *DNA extraction, 16S rRNA gene amplicon sequencing, and data processing*: Briefly, the V3 to V4 region of the bacterial 16S rRNA gene was amplified via two-step PCR, in which the bacterial universal primer set, Bakt_341F (5′-CGCTCTTCCGATCTCTGCCTACGGGNGGCWGC AG-3′) and Bakt_805R (5′-TGCTCTTCCGATCTGACGACTA CHVGGGTATCTAATCC-3′), was used in the first step; in step two, the same primers plus index-sequences were used.
- *DNA extraction, 16S rRNA gene amplicon sequencing, and data processing*: Amplicons with index sequences were subjected to sequencing using the MiSeq Reagent Kit v3 (MS-102-3003;
- *DNA extraction, 16S rRNA gene amplicon sequencing, and data processing*: Briefly, after the total reads were demultiplexed using the index sequences, paired-end sequences were merged and denoised, and primer sequences were removed using DADA2 (Callahan et al., 2016).
- *DNA extraction, 16S rRNA gene amplicon sequencing, and data processing*: The forward and reverse primers were eliminated using the 3′ and 5′ end trim parameters “--p-trim-left-f 17” and “--p-trim-left-r 21,” respectively.
- *DNA extraction, 16S rRNA gene amplicon sequencing, and data processing*: The sequence of each amplicon sequence variant (ASV) with 97% sequence identity was taxonomically classified via the QIIME “classify-sklearn” feature using the SILVA 138 database.
- *Accessions of sequence data*: The raw sequence data obtained was deposited in the DNA Data Bank of Japan (DDBJ) (Fukuda et al., 2021) under BioProject no.
- *Accessions of sequence data*: The Sequence read archives of 16S rRNA gene amplicon sequences (DRA017379) and whole shotgun metagenomic sequence data (DRA017451) were deposited with fecal sampling data in the BioSample database (BioSample, 2023) (accessions SAMD00656652-717 and SAMD00657900-17, respectively).
- *Data availability statement*: The names of the repository/repositories and accession number(s) can be found in the article/Supplementary material.
- *Data Availability Statement*: The names of the repository/repositories and accession number(s) can be found in the article/Supplementary material.
- *Introduction*: It is reported that the gut microbiome exhibits lower alpha-diversity and a different community structure in obesity than non-obesity people (Therdtatha et al., 2021;
- *Introduction*: Mongolia, a landlocked East Asian country, exhibits a unique dietary habit characterized by high consumption of animal products and low consumption of plant matter, established traditionally under a nomadic lifestyle adapted to the dry climate (Bromage et al., 2020;
- *Introduction*: Therefore, we herein investigated gut microbial factors involved in the prevention of the co-occurrence of T2D with obesity in Mongolians, by comparing the gut microbiome of Mongolian individuals with obesity with and without T2D; first, the difference in the bacterial composition was investigated by the 16S rRNA amplicon sequencing, second, the difference in the metabolites was investigated by targeting short-chain fatty acids (SCFAs) and bile acids (BAs), third, the difference of their community functional potential was assessed by the shotgun metagenomics, and finally we address the alteration in the community function correlated with the development of T2D in Mongolian with obesity.
- *Sample collection*: All subjects provided two fresh stool samples for metagenome and metabolome analyses, in separate tubes (76 × 20 mm, Sarstedt, Munich, Germany), each containing 2 mL RNAlater (Invitrogen, Thermo Fisher Scientific, Waltham, MA) or MeOH, and five YTZ 2.5 mm zirconia balls (Nikkato, Sakai, Japan).
- *Whole shotgun metagenomics*: For whole shotgun metagenomic analysis, nine samples were selected from both the DO and NDO groups to be evenly distributed in the weighted and unweighted UniFrac-PCoA ordinations of both groups (Supplementary Figure S1).
- *Whole shotgun metagenomics*: The DNA extract prepared for the 16S rRNA amplicon sequencing was treated using RNase (NIPPON GENE Co., Ltd., Tokyo, Japan) and was purified using a Gel/PCR extraction kit (NIPPON GENE Co., Ltd., Tokyo, Japan) to remove RNA.
- *Whole shotgun metagenomics*: DNA concentration was quantified using the Quant-iT PicoGreen dsDNA Assay Kits with a dsDNA standard (Invitrogen, Thermo Fisher Scientific, Waltham, MA).
- *Whole shotgun metagenomics*: More than 1 μg of DNA in TE buffer (>12.5 ng/μL) was subjected to 150 bp paired-end sequencing on a DNBSEQ system (BGI, Shenzhen, China).
- *Quantification of SCFAs and bile acids*: The SCFA data of each sample was deposited in Supplementary Table S3.
- *Quantification of SCFAs and bile acids*: The BA data of each sample was deposited in Supplementary Table S4.
- *Differences in the microbial community composition between the DO and NDO groups*: The gut microbial community composition was profiled by barcode sequencing of 16S rRNA V3-V4 region.
- *Differences in the microbial community composition between the DO and NDO groups*: Further, correlation analysis (Supplementary Table S5) indicated that Methanobrevibacter and Solobacterium positively correlated with HbA1c.
- *Comparison of fecal BA levels between the DO and NDO groups*: Ursodeoxycholic acid and its taurine conjugated forms, tauroursodeoxycholic acid (TUDCA), tended to be more abundant in the NDO group.
- *Comparison of metagenomic profile between the DO and NDO groups*: To address differences in the functional potential of the microbial communities in the DO and NDO groups, we performed a whole shotgun metagenomic analysis by using 9 DO and 9 NDO samples.
- *Discussion*: This is consistent with prior findings showing a link between obesity and the abundance of Prevotella, which exhibits substantial potential to produce energy via high levels of sugar fermentation activity (Precup and Vodnar, 2019).
- *Discussion*: Since Faecalibacterium prausnitzii is recognized as beneficial, notably as a butyrate producer, its reduction represents dysbiosis and this might be the case in the DO group.
- *Discussion*: Methanobrevibacter is known to induce inflammation by activating dendritic cells to produce inflammatory cytokines (Bang et al., 2014) and its increase has been observed in patients with inflammatory bowel disease (Ghoshal et al., 2016;
- *Discussion*: The elevated production of SCFA in the DO group was further demonstrated using whole shotgun metagenomic analysis.
- *Discussion*: The metagenomic results identified A. hadrus as the primary source of these SCFA-synthesizing enzymes (Figure 5).
- *Acknowledgments*: We would like to express our gratitude for the technical support provided by the Center for Advanced Instrumental and Educational Supports, Faculty of Agriculture, Kyushu University, in operating the MiSeq and LCMS-8050 instruments.
- *Publisher’s note*: Any product that may be evaluated in this article, or claim that may be made by its manufacturer, is not guaranteed or endorsed by the publisher.
