# Genomic databases and sequence catalogues for conservation/specificity assessment of a *Clostridioides difficile* molecular diagnostic (2020–2026)

> Scope note: all NCBI counts below were retrieved **live on 2026-12-23** from the NCBI Datasets v2alpha REST API and the NCBI BLAST FTP metadata endpoints during this research session; the exact queries are given so they are reproducible. Several hosts (`gtdb.ecogenomic.org`, `data.gtdb.ecogenomic.org`, `ftp.ebi.ac.uk`, `www.arb-silva.de`, `www.accessdata.fda.gov`, `diffbase.uwaterloo.ca`) were **not reachable from this session's network sandbox** (HTTP 403 from the agent proxy / DNS not resolved), so figures for those resources are cited from literature and search results rather than verified first-hand. Those are flagged explicitly in the Gaps subsections.

---

## Q1. How many *C. difficile* assemblies exist in NCBI, what filters to use, and are there curated collections / pan-genome / typing databases?

### Takeaway
The pipeline's 329-genome RefSeq complete/chromosome set is now a ~1% sample: NCBI holds **38,624 *C. difficile* assemblies (taxid 1496)** — 33,944 in GenBank and 3,547 in RefSeq — and the complete/chromosome-level subset alone has grown to **376 (GenBank) / 306 (RefSeq)**. The high-value move is not more complete genomes but using the full draft GenBank set with CheckM/ANI quality filters (all exposed as API fields), plus EnteroBase as the curated, clade-and-HierCC-annotated resource.

### Cited Findings

**Live NCBI assembly counts (taxid 1496, retrieved 2026-12-23)**

| Query (`.../genome/taxon/1496/dataset_report?...`) | `total_count` |
|---|---|
| `filters.assembly_source=all` | **38,624** |
| `filters.assembly_source=genbank` | **33,944** |
| `filters.assembly_source=refseq` | **3,547** |
| `genbank` + `assembly_level=complete_genome` | **326** |
| `genbank` + `complete_genome,chromosome` | **376** |
| `refseq` + `assembly_level=complete_genome` | **272** |
| `refseq` + `complete_genome,chromosome` | **306** |
| `genbank` + `filters.exclude_atypical=true` | **33,324** (i.e. ~620 flagged atypical) |
| `refseq` + `filters.exclude_atypical=true` | 3,547 (none flagged) |

— Live query against the [NCBI Datasets v2alpha API](https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/1496/dataset_report), documented at [NCBI Datasets docs](https://www.ncbi.nlm.nih.gov/datasets/docs/)

- Genus-level and neighbour counts (RefSeq only, same API, 2026-12-23): `Clostridioides` **3,595**; `Clostridioides mangenotii` **8**; `Peptostreptococcaceae` **4,278**; `Clostridium` (sensu stricto, taxon name query) **4,523**; `Paraclostridium` **174**; `Romboutsia` **138**; `Intestinibacter` **116**; `Terrisporobacter` **64**; `Peptacetobacter` **38**; `Paeniclostridium` **3**; `Asaccharospora` **2** — Live query, [NCBI Datasets v2alpha](https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/Peptostreptococcaceae/dataset_report?filters.assembly_source=refseq)
- **Quality metrics are returned inline per assembly** by the Datasets API and can be used as hard filters. A live record (GCF_018885085.1) returns:
  ```json
  "checkm_info": {"checkm_marker_set": "Clostridium difficile",
                  "checkm_species_tax_id": 1496,
                  "checkm_marker_set_rank": "species",
                  "checkm_version": "v1.2.4",
                  "completeness": 98.91, "contamination": 0.5,
                  "completeness_percentile": 65.9578},
  "average_nucleotide_identity": {"taxonomy_check_status": "OK", ...}
  ```
  — Live query, [NCBI Datasets v2alpha dataset_report](https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/1496/dataset_report?filters.assembly_source=refseq&page_size=1)
- The species-level CheckM marker set used by NCBI for this taxon is literally `"Clostridium difficile"` at `checkm_marker_set_rank: species`, i.e. the completeness/contamination numbers are species-calibrated, not generic domain-level — Live query, same endpoint as above.
- `average_nucleotide_identity.taxonomy_check_status` is an independent, ANI-based verification that the assembly really is the labelled species; this is the field that catches mislabelled submissions — Live query, same endpoint; documented behaviour of the NCBI ANI-based taxonomy check at [NCBI Datasets docs](https://www.ncbi.nlm.nih.gov/datasets/docs/).

**Programmatic download on Linux**

- CLI route: `datasets download genome taxon 1496 --assembly-source GenBank --assembly-level complete,chromosome --exclude-atypical --dehydrated --filename cdiff.zip`, then `datasets rehydrate --directory cdiff/`. Dehydrated + rehydrate is the documented method for large downloads — [NCBI Datasets docs](https://www.ncbi.nlm.nih.gov/datasets/docs/)
- Pure-REST route (no CLI, good for pipelines): `GET https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/1496/dataset_report?filters.assembly_source=genbank&filters.assembly_level=complete_genome&page_size=1000&page_token=...`, then fetch FASTA per accession. The `total_count` field in the JSON body gives the result size (this is how all counts in the table above were obtained) — verified live this session.
- A paginated report of all 33,944 GenBank records is a few tens of MB of JSON; the FASTA for the full 33,944-assembly set is on the order of **~130 GB uncompressed / ~35–40 GB gzipped** at ~4.2 Mb/genome (arithmetic from the 4,190,038 bp UHGG representative genome length, see Q2) — *inference, not a published figure*.

**Curated collections / typing databases**

- **EnteroBase** is the principal curated, publicly accessible *C. difficile* genome + cgMLST resource, with hierarchical clustering (HierCC) used to name populations: "This hierarchical clustering is used to identify and name populations of *C. difficile*, and the database is publicly accessible at http://enterobase.warwick.ac.uk" — [Frentrup et al., *Microbial Genomics* 2020, PMC7641423](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7641423/)
- EnteroBase's *C. difficile* cgMLST scheme drew its exemplar alleles from PubMLST, so the two resources are linked — [Frentrup et al. 2020, PMC7641423](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7641423/)
- **PubMLST** hosts the original 7-locus MLST resource for the species at `https://pubmlst.org/cdifficile/` (BIGSdb platform): "A web-accessible database was set up (http://pubmlst.org/cdifficile/) to facilitate the dissemination and comparison of *C. difficile* MLST genotyping data among laboratories" — [PubMLST C. difficile, via Oxford/PubMLST literature](https://pubmlst.org/organisms/clostridioides-difficile)
- **ST↔ribotype mapping is incomplete**: 32/40 STs corresponded to a single PCR ribotype but 8/40 corresponded to multiple ribotypes, and conversely ribotype was not always predictive of ST — [PubMed 32726198](https://pubmed.ncbi.nlm.nih.gov/32726198/)
- **Ribotype cannot be read directly off short-read assemblies**; MLST often correlates with ribotype but agreement is incomplete and resolution is insufficient for some ribotypes — [Frentrup et al. 2020, PMC7641423](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7641423/)
- A large reference phylogenomic dataset exists for toxin-centred work: **8,839 *C. difficile* strains**, of which 6,492 genomes were assembled by the authors from the NCBI SRA — [Mansfield et al., *PLoS Pathogens* 2020, PMID 33370413](https://pubmed.ncbi.nlm.nih.gov/33370413/)

### Inferences
- The practical filter stack for assay design is: `assembly_source=GenBank` (not RefSeq — RefSeq discards ~90% of the available diversity for this species), `exclude_atypical=true`, `checkm_info.completeness ≥ 95`, `checkm_info.contamination ≤ 5`, `average_nucleotide_identity.taxonomy_check_status == "OK"`. All five are machine-readable from one API response, so this is a drop-in replacement for the current 329-genome selection with no new dependency.
- Restricting to complete/chromosome level buys only 376 genomes and systematically biases toward over-sequenced epidemic lineages (RT027/RT078); for a *conservation* calculation on a ~1–2 kb target, draft assemblies are adequate provided the target gene is not split across contigs — which must be checked per genome, not assumed.
- Clade/ribotype annotation is not obtainable from NCBI metadata; it has to come from EnteroBase HierCC, from MLST (via PubMLST schemes run locally with `mlst`/BIGSdb), or from in-silico typing. The pipeline's existing tcdB-based clade typing (module 02) is consistent with the literature position that toxin subtype ≠ phylogeny (see Q4).

### Gaps
- I could not verify whether PubMLST currently hosts a *cgMLST* scheme (as opposed to the 7-locus MLST scheme) for *C. difficile*, nor whether it carries ribotype annotation fields. The PubMLST BIGSdb REST API (`https://rest.pubmlst.org/db/pubmlst_cdifficile_seqdef/schemes`) would answer this in one call but was not queried within the tool budget.
- EnteroBase genome and HierCC counts as of 2026 were not verified; the 2020 publication is the only source consulted.
- No dedicated *C. difficile* **pan-genome** resource (precomputed core/accessory gene matrix) was identified. The UHGG pan-genome for MGYG000002369 (built with Panaroo, see Q2) is the closest thing found, and it is gut-metagenome-derived rather than clinical-isolate-derived.

---

## Q2. Human gut microbiome genome catalogues for use as an exclusion/background set

### Takeaway
UHGG v2.0.2 (**4,744 species representatives**, live-verified) is the right exclusion backbone because the species-representative subset is small enough to BLAST against on a laptop, but it **contains two *C. difficile* species clusters that must be removed first or every probe will appear non-specific**. HumGut (5,170 genomes at 95% identity) is a practical second tier; HRGM2 (2026) is the newest and largest but its primary download location was not verified.

### Cited Findings

**UHGG / MGnify (EMBL-EBI)**
- Live query of the MGnify API lists the catalogue as **"Unified Human Gastrointestinal Genome (UHGG) v2.0.2", id `human-gut-v2-0-2`, genome-count 4,744** (= species representatives), last updated 2024-01-23 — [MGnify API genome-catalogues](https://www.ebi.ac.uk/metagenomics/api/v1/genome-catalogues?page_size=50) (retrieved 2026-12-23)
- The v2.0 release announcement states the catalogue totals **289,232 prokaryotic genomes clustered into 4,744 species representatives**, after adding 5,878 new genomes (129 new species) over v1; 132 representatives were replaced with higher-quality genomes; **GUNC** was added for chimerism filtering (singleton species <90% completeness flagged as chimeric were excluded); pan-genomes moved from Roary to **Panaroo** for greater stringency on MAGs — [MGnify blog, Human gut v2.0](https://ebi-metagenomics.github.io/blog/2021/12/08/Human-Gut-v2-0)
- UHGG v1 (published 2020) comprised **204,938 genomes and 170,602,708 genes** — [Almeida et al., *Nature Biotechnology* 2021, PMC7801254](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7801254/)
- **Critical for exclusion use — UHGG contains *C. difficile*.** Live query returns exactly two matching species representatives in `human-gut-v2-0-2`:
  - `MGYG000002369` — `d__Bacteria;p__Firmicutes_A;c__Clostridia;o__Peptostreptococcales;f__Peptostreptococcaceae;g__Clostridioides;s__Clostridioides difficile`, genome length **4,190,038 bp**, **377 genomes in the species cluster**, completeness 99.51, contamination 0.37
  - `MGYG000002370` — `s__Clostridioides difficile_A`, 4,277,571 bp, 4 genomes in cluster, completeness 99.3, contamination 0.0
  — [MGnify API](https://www.ebi.ac.uk/metagenomics/api/v1/genome-catalogues/human-gut-v2-0-2/genomes?search=difficile) (retrieved 2026-12-23)
- Note the `_A` suffix: GTDB splits the species into `Clostridioides difficile` and `Clostridioides difficile_A`, so a GTDB-based exclusion set has **two** clusters to handle, not one — same live query as above.
- Per-genome records expose `completeness` and `contamination` directly, so the exclusion set can be quality-filtered via the API before download — same live query.
- Access routes: REST API at `https://www.ebi.ac.uk/metagenomics/api/v1/genome-catalogues/human-gut-v2-0-2/genomes` (paginated JSON, no authentication); bulk FTP at `https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/` — the API route was verified live this session; the FTP host was **blocked by this session's proxy** and its directory listing/sizes could not be confirmed.

**HumGut**
- The 97.5%-identity collection retains **30,691 genomes**; the download archive of compressed FASTA for all 30,691 is **approximately 18 GB** — [HumGut site, NMBU](https://arken.nmbu.no/~larssn/humgut/index.htm); [Hiseni et al., *Microbiome* 2021, PMC8325300](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8325300/)
- A reduced set clustered at **95% identity contains 5,170 genomes** — [HumGut site](https://arken.nmbu.no/~larssn/humgut/index.htm)
- HumGut does not rehost every FASTA; the metadata table carries an `ftp_download` column pointing at the public source for each genome — [HumGut site](https://arken.nmbu.no/~larssn/humgut/index.htm)
- Kraken2 k-mer database sizes reported in the preprint: Standard = 39 GB, HumGut_05 = 19 GB (preprint figures; final published numbers may differ) — [HumGut bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2020.03.25.007666.full.pdf)
- Code/tooling: [github.com/larssnip/HumGut](https://github.com/larssnip/HumGut)

**HRGM2 (newest catalogue, 2026)**
- Published in *Nature Microbiology* (online Dec 2025, issue Jan 2026): **155,211 non-redundant near-complete genomes from 4,824 prokaryotic species across 41 countries**, a reported ~66% increase in genome count and ~50% increase in species diversity relative to UHGG. Inclusion thresholds were ≥90% completeness, ≤5% contamination — [PubMed 41345261](https://pubmed.ncbi.nlm.nih.gov/41345261/); [bioRxiv preprint 2024.12.11.627901](https://www.biorxiv.org/content/10.1101/2024.12.11.627901.full.pdf)
- Source genomes were drawn from HRGM1, Broad Institute–OpenBiome isolates, the human Gut Microbial Biobank, and newly assembled MAGs, then deduplicated — [PubMed 41345261](https://pubmed.ncbi.nlm.nih.gov/41345261/)
- A redistributed, taxonomy-indexed build exists: the Metabuli project lists an **HRGM2 database on GTDB taxonomy at ~85 GB** with Bracken support — [Metabuli database docs](https://jaebeom-kim.github.io/metabuli-doc/databases/new-database/) (secondary source)

**NCBI BLAST prebuilt databases (verified live, 2026-12-15/17 timestamps)**
- `nt_prok` ("Prokaryota (bacteria and archaea) nt"): **8,990,813 sequences, 507,603,177,722 letters, 43 volumes, 128.9 GB uncompressed / 122.1 GB compressed**, last updated 2026-12-07 — [NCBI BLAST FTP metadata](https://ftp.ncbi.nlm.nih.gov/blast/db/nt_prok-nucl-metadata.json)
- Download with `update_blastdb.pl --decompress nt_prok` (BLAST+ ships this script); the volumes are also directly at `https://ftp.ncbi.nlm.nih.gov/blast/db/nt_prok.NN.tar.gz` (2.7 GB each × 43) — verified by listing [ftp.ncbi.nlm.nih.gov/blast/db/](https://ftp.ncbi.nlm.nih.gov/blast/db/) live.

### Inferences
- A defensible, laptop-feasible exclusion database is: **UHGG v2.0.2 species representatives (4,744 genomes ≈ 10–12 GB of FASTA at ~2.4 Mb mean) minus MGYG000002369 and MGYG000002370**, optionally plus all RefSeq *Peptostreptococcaceae* genomes (4,278) for near-neighbour depth. That is ~150× the taxonomic breadth of the current 29-species BLAST exclusion set at a size a `makeblastdb` run handles in minutes.
- The present 29-species exclusion database is almost certainly too narrow to support a specificity claim: the human gut alone has 4,744 described species-level clusters in UHGG, and the assay will be run on stool.
- Tiering is the pragmatic design: (tier 1) UHGG representatives + Peptostreptococcaceae, run locally on every candidate; (tier 2) `nt_prok` (129 GB, needs a server with ~250 GB free for download + decompress) as a one-off confirmatory screen on the final shortlist only; (tier 3) remote `blastn -remote -db nt` for final sanity-checking individual oligos.
- HRGM2 is not yet a practical primary exclusion set for this pipeline: 155,211 genomes is server-scale, and no species-representative reduced set was documented in what I could verify.

### Gaps
- **UHGG FTP download sizes could not be verified** — `ftp.ebi.ac.uk` returned HTTP 403 from this session's proxy on every attempt. The per-file sizes for the species-representative FASTA bundle and the all-genomes bundle at `https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/` remain unconfirmed; the MGnify API `downloads` endpoint for this catalogue returned only `phylo_tree.json`, so bulk FASTA is FTP-only.
- **GMGC (Global Microbial Gene Catalog)** was not researched within the tool budget — no figures, URL or size verified. Note it is a *gene* catalogue (unigenes), not a genome catalogue, so its applicability to whole-genome BLAST exclusion differs in kind from UHGG/HumGut.
- **HMP reference genomes** (the original NIH Human Microbiome Project reference strain set) were not verified for current counts or download location; the HMP DACC portal's current status in 2026 is unknown to me.
- HRGM2's primary data-availability URL was not obtained (the paper's Data Availability section at doi `10.1038/s41564-025-02206-1` was not fetched).
- Licence/terms were not verified for any of these catalogues. UHGG/MGnify data at EMBL-EBI is generally open (typically CC0/EBI terms of use) but I did not confirm this from the source.

---

## Q3. Curated 16S rRNA reference databases: SILVA, Greengenes2, RDP, NCBI 16S BLAST, GTDB

### Takeaway
For the narrow question "is this 16S-targeted probe species-specific?", the **NCBI `16S_ribosomal_RNA` BLAST database is the correct first instrument** — it is 70 MB, type-strain-curated, rebuilt weekly (verified 2026-12-15), and gives per-hit species names directly. GTDB (R10-RS226) has the most defensible *taxonomy*, and Greengenes2 is built on GTDB, but neither is a drop-in BLAST specificity screen; none of these can substitute for genome-level screening because 16S is far too conserved to establish species specificity on its own.

### Cited Findings

- **NCBI `16S_ribosomal_RNA` (verified live):** `description: "16S ribosomal RNA (Bacteria and Archaea type strains)"`, **27,657 sequences, 40,064,577 letters, 1 volume, 18.4 MB uncompressed / 73.0 MB compressed**, `last-updated 2026-12-15` — [NCBI BLAST FTP metadata](https://ftp.ncbi.nlm.nih.gov/blast/db/16S_ribosomal_RNA-nucl-metadata.json); archive at [16S_ribosomal_RNA.tar.gz](https://ftp.ncbi.nlm.nih.gov/blast/db/16S_ribosomal_RNA.tar.gz) (listed as 70 M, 2026-12-15)
  - Install: `update_blastdb.pl --decompress 16S_ribosomal_RNA` or `curl -O .../16S_ribosomal_RNA.tar.gz && tar xzf`. This is the single most laptop-friendly resource in this entire inventory.
- **GTDB:** latest release is **R10-RS226, released 16 April 2025**, comprising **732,475 genomes in 143,614 species clusters** — [GTDB release 226 statistics](https://gtdb.ecogenomic.org/stats/r226); [GTDB release notes](https://data.gtdb.aau.ecogenomic.org/releases/latest/RELEASE_NOTES.txt)
- The GTDB R10 paper is titled "GTDB release 10: a complete and systematic taxonomy for 715,230 bacterial and 17,245 archaeal genomes" (715,230 + 17,245 = 732,475) — [PMC12807784](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12807784/)
- **No GTDB R227 or any 2026 release was found.** A February 2026 site notice mentions maintenance but announces no new release; the R226 notes say some name corrections will appear "in the next release" without number or date — [GTDB release notes](https://data.gtdb.aau.ecogenomic.org/releases/latest/RELEASE_NOTES.txt)
- **Greengenes2** (McDonald et al.): its taxonomy was decorated from **GTDB r207 plus the LTP (Living Tree Project) January 2022 release**, not from a current GTDB; the authors state the taxonomy "will be updated every 6 months using the latest versions of GTDB and LTP" — [McDonald et al., *Nature Biotechnology* 2024, s41587-023-01845-1](https://www.nature.com/articles/s41587-023-01845-1)
- Greengenes2's own benchmarking: a Naive Bayes classifier (q2-feature-classifier v2022.2) comparing GTDB r207 taxonomy against **SILVA v138 or Greengenes v13_8** found **no species-level reconciliation was possible**, whereas Greengenes2 gave "excellent concordance at the genus level" — [McDonald et al. 2024](https://www.nature.com/articles/s41587-023-01845-1)
- **SILVA does not annotate at species level** (stated in the Greengenes2 concordance analysis) — [McDonald et al. 2024](https://www.nature.com/articles/s41587-023-01845-1)
- **SILVA 138.2** is the release documented on the SILVA site, dated **11.07.2024**, covering SSU (16S/18S) and LSU (23S/28S) for ARB — [SILVA release 138.2 information](https://www.arb-silva.de/documentation/release-1382); [SILVA ARB downloads](https://www.arb-silva.de/download/arb-files/)
- A phyloFlash-formatted SILVA 138.2 SSU reference (main ranks only) is mirrored on Zenodo, latest version published 2026-01-09 — [Zenodo record 10047346](https://zenodo.org/records/10047346/latest)
- Original **Greengenes v13_8** is the version used as a legacy comparator in the 2024 Greengenes2 paper, consistent with it being superseded — [McDonald et al. 2024](https://www.nature.com/articles/s41587-023-01845-1)
- A longstanding independent comparison of SILVA/RDP/Greengenes/NCBI/OTT taxonomies exists but predates all current releases — [Balvočiūtė & Huson, PMC5374703](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5374703/)

### Inferences
- Ranking for *taxonomy reliability* as of 2026: **GTDB R10-RS226 > Greengenes2 > SILVA 138.2 > original Greengenes 13_8 / RDP**. GTDB is genome-based, ANI-delimited and systematically species-resolved; Greengenes2 inherits that but from the older r207 snapshot; SILVA explicitly lacks species-level annotation, which disqualifies it for a *species-specificity* question.
- Ranking for *the actual task* (checking whether a 16S probe is species-specific): **NCBI `16S_ribosomal_RNA` BLAST database first** (type-strain-anchored, species-named, directly BLASTable, 70 MB, weekly refresh), **GTDB SSU reps second** (for GTDB-consistent naming and to catch the `C. difficile` / `C. difficile_A` split), and SILVA/Greengenes2 only as cross-checks on alignment context.
- GTDB appears to have had no release for ~20 months (Apr 2025 → Dec 2026), which is longer than its historical cadence. Any pipeline should pin the release number explicitly rather than tracking "latest".
- Strategic implication for the pipeline: the project's stated intent to use 16S as an internal control is sound, but 16S is **not** a viable *C. difficile*-specific target. The 16S gene is too conserved for species discrimination by a short probe within the Peptostreptococcaceae, and the pipeline's existing choice of `rpoB` for the internal control (task #10) is the better-supported design. The 16S databases above are therefore most valuable for *excluding* 16S-based designs and for confirming that a universal-bacteria control primer really is universal — *this is an inference from the species-annotation limitations cited above, not a direct finding.*

### Gaps
- **RDP's current status could not be verified.** I found no 2020–2026 source stating whether the Ribosomal Database Project is still being updated, frozen, or retired. This is a real gap: RDP was widely reported to have stopped updating around 2020 but I have no citable source from this research, so the report should either omit RDP or state its status as unverified.
- The **current SILVA release number** is ambiguous. The SILVA homepage was reported in search results to show release dates "14.08.26" and "11.07.24" in a table; I could not determine whether 14.08.2026 denotes a release newer than 138.2, because `www.arb-silva.de` did not resolve from this session. **Do not state a SILVA version beyond 138.2 without re-checking** `https://www.arb-silva.de/`.
- The **current Greengenes2 release identifier** (e.g. `2024.09`) was not confirmed; no search result named any Greengenes2 version. The Greengenes2 data portal (`ftp.microbio.me/greengenes_release/`) was not queried.
- GTDB SSU/16S file names and download sizes for R226 (e.g. `ssu_reps_r226.tar.gz`, `bac120_ssu_reps`) were not verified because `data.gtdb.ecogenomic.org` returned HTTP 403 from this session's proxy.
- Licence terms for SILVA (which historically restricts commercial redistribution under a CC-BY-NC-style academic licence) were **not verified** and matter if this pipeline is to be published or commercialised.

---

## Q4. Databases of *C. difficile* toxin gene variants (tcdA, tcdB, tcdC, cdtA, cdtB), toxinotypes, and tcdB subtyping

### Takeaway
There is one purpose-built resource — **DiffBase**, established by Mansfield et al. (2020) as "a central hub for collection and classification of *C. difficile* toxins" — and one canonical subtype nomenclature: **TcdA A1–A7 and TcdB B1–B12**, derived from 5,175 tcdA and 8,022 tcdB genes across 8,839 genomes. The literature is unambiguous that tcdB diversity is driven by homologous recombination and is a stated problem for diagnostic assay design, which directly justifies a pan-detection probe strategy over a single-site design.

### Cited Findings

- **The B1–B12 / A1–A7 nomenclature:** "A total of 5,175 *tcdA* and 8,022 *tcdB* genes clustered into 7 (A1-A7) and 12 (B1-B12) distinct subtypes, which form the basis of a new method for toxin-based subtyping of *C. difficile*" — [Mansfield et al., *PLoS Pathogens* 2020;16(12):e1009181, PMID 33370413](https://pubmed.ncbi.nlm.nih.gov/33370413/)
- **DiffBase:** "we established an open online database (DiffBase) as a central hub for collection and classification of *C. difficile* toxins, which will help clinicians decide on therapeutic strategies targeting specific toxin variants, and allow researchers to monitor the ongoing evolution and diversification of *C. difficile*" — [Mansfield et al. 2020, PMID 33370413](https://pubmed.ncbi.nlm.nih.gov/33370413/) / [PMC7853461](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7853461/). Maintained by the Doxey lab, University of Waterloo (author affiliation: Department of Biology, David R. Cheriton School of Computer Science, and Waterloo Centre for Microbial Research).
- **Toxin variation is explicitly framed as a diagnostics problem:** "toxin sequence variation poses major challenges for the development of diagnostic assays, therapeutics, and vaccines" — [Mansfield et al. 2020, PMID 33370413](https://pubmed.ncbi.nlm.nih.gov/33370413/)
- **Mechanism of variation:** TcdB "has diversified through extensive homologous recombination throughout its entire sequence, and formed new subtypes through distinct recombination events", whereas "TcdA varies mainly in the number of repeats in its C-terminal repetitive region" — [Mansfield et al. 2020, PMID 33370413](https://pubmed.ncbi.nlm.nih.gov/33370413/)
- **Conserved regions are identified and usable:** the same analysis "identifies eight universally conserved surface patches across the TcdB structure" — [Mansfield et al. 2020, PMID 33370413](https://pubmed.ncbi.nlm.nih.gov/33370413/). (These are protein-surface patches, not nucleotide windows, so they are not directly transferable to probe placement without back-mapping.)
- **An independent, earlier subtyping scheme exists (8 subtypes, not 12):** global comparison of TcdA/TcdB amino-acid sequences from **3,269 *C. difficile* genomes** found TcdB "could be divided into eight subtypes, of which four were first described", and that "the *tcdB* gene undergoes accelerated evolution to maximize diversity" — [Shen et al., *Communications Biology* 2020;3:347, PMID 32620855](https://pubmed.ncbi.nlm.nih.gov/32620855/)
- **Subtype distribution is decoupled from strain phylogeny:** "the distribution of TcdB subtypes was not completely aligned with the phylogeny of *C. difficile*... the *tcdB* genes not only frequently mutate, but also continuously transfer and exchange among *C. difficile* strains" — [Shen et al. 2020, PMID 32620855](https://pubmed.ncbi.nlm.nih.gov/32620855/)
- **Ribotype is not a proxy for toxin sequence:** "Ribotype Classification of *Clostridioides difficile* Isolates Is Not Predictive of the Amino Acid Sequence Diversity of the Toxin Virulence Factors TcdA and TcdB" — [Front Microbiol 2020, PMID 32636819](https://pubmed.ncbi.nlm.nih.gov/32636819/)
- **Toxinotypes have a genomic basis:** "Comparative genomics of *Clostridioides difficile* toxinotypes identifies module-based toxin gene evolution" — [Knight et al., *Microbial Genomics* 2020;6(10):mgen000449, PMID 33030421](https://pubmed.ncbi.nlm.nih.gov/33030421/)
- **Functional consequences of subtype** (relevant if the assay is to be marketed alongside therapy decisions): subtyping "partitions TcdB into binary functional and antigenic groups generated by intragenic recombinations, including two distinct cell-rounding phenotypes, whether recognizing frizzled proteins as receptors, and whether it can be efficiently neutralized by... bezlotoxumab" — [Mansfield et al. 2020, PMID 33370413](https://pubmed.ncbi.nlm.nih.gov/33370413/)
- Supporting receptor-switching literature confirming the recombination narrative: [Nat Commun 2022, PMID 36351897](https://pubmed.ncbi.nlm.nih.gov/36351897/) (TFPI as receptor, recombination-driven receptor switching in TcdB variants); [PLoS Pathog 2021, PMID 33507919](https://pubmed.ncbi.nlm.nih.gov/33507919/) (epidemic TcdB variants diverge in receptor use)
- A 2024 engineering paper takes pan-variant coverage as its explicit design goal — "De novo design of mini-protein binders broadly neutralizing *Clostridioides difficile* toxin B variants" — confirming pan-variant breadth is the accepted standard of the field — [Nat Commun 2024, PMID 39358329](https://pubmed.ncbi.nlm.nih.gov/39358329/)

### Inferences
- Two competing tcdB subtype nomenclatures are in circulation (Shen et al.'s **B1–B8**, 3,269 genomes, and Mansfield et al.'s **B1–B12**, 8,839 genomes, both 2020). They are **not interchangeable** — a "B5" in one scheme is not necessarily a "B5" in the other. Any pipeline reporting tcdB subtype must cite which scheme it uses. The B1–B12 scheme has the larger evidence base and an associated database, so it is the better default.
- The practical consequence for probe design is concrete: because tcdB diversity arises from *recombination across the whole gene* rather than point mutation at a few sites, conservation must be computed on a per-nucleotide basis over the full gene against a subtype-balanced genome set — not against whatever sample NCBI happens to contain, which is dominated by RT027/RT078. Weighting or stratifying the conservation calculation by tcdB subtype is a defensible pipeline improvement.
- Because subtype distribution is decoupled from strain phylogeny, selecting genomes by clade (as module 02 does) does **not** guarantee tcdB subtype coverage. Subtype coverage should be verified independently.

### Gaps
- **DiffBase could not be reached.** `diffbase.uwaterloo.ca` returned HTTP 403 from this session's proxy, so I could not verify that the site is still live in 2026, what its current record counts are, whether it offers a REST API or bulk FASTA download, or what its licence is. **The report must not assert DiffBase is currently operational.** The URL to verify is `https://diffbase.uwaterloo.ca/`; a mirror/repository may also exist via the Doxey lab GitHub.
- I found **no dedicated variant catalogue for tcdC, cdtA or cdtB** specifically. tcdC (the putative negative regulator, whose Δ117 frameshift and 18-bp deletion define RT027 typing) and the binary toxin genes cdtA/cdtB appear to be covered only incidentally within toxinotyping schemes (Knight et al. 2020) rather than by a standalone subtype nomenclature. This is relevant because the pipeline already has a tcdC/RT027 discriminating crRNA (task #9) — no reference variant catalogue was found to validate it against beyond the primary literature.
- The **toxinotype** scheme itself (Rupnik's classical toxinotypes 0, I–XXXIV by RFLP) has no public sequence-variant database that I could identify; its canonical reference is the Rupnik lab's web resource, which I did not locate or verify.
- No source was found quantifying how often tcdB variation causes **actual NAAT false negatives** in deployed assays. A targeted PubMed search on this was blocked by a tool-side content filter in this session. This is the single most decision-relevant missing number and should be chased (suggested queries: "tcdB variant PCR failure", "Cepheid Xpert C. difficile false negative variant", "tcdB primer mismatch missed detection").

---

## Q5. Taxonomic neighbours that matter for specificity, and whether a minimal exclusion panel is recommended in the literature

### Takeaway
The nearest neighbours are well defined by taxonomy and have substantial genome representation in RefSeq (4,278 *Peptostreptococcaceae* assemblies, live-verified), so the exclusion set can be built exhaustively rather than by picking a panel. **I found no published "recommended minimal exclusion panel" for *C. difficile* molecular assays**; what exists instead is the regulatory expectation that an analytical-specificity panel be tested, with panel composition left to the sponsor.

### Cited Findings

**Genome availability for the near-neighbour clade (RefSeq, live-verified 2026-12-23)**

| Taxon | RefSeq assemblies |
|---|---|
| Family *Peptostreptococcaceae* | **4,278** |
| Genus *Clostridioides* (incl. *C. difficile*) | **3,595** |
| *Clostridioides mangenotii* (the only other named *Clostridioides*) | **8** |
| *Paraclostridium* | **174** |
| *Romboutsia* | **138** |
| *Intestinibacter* | **116** |
| *Terrisporobacter* | **64** |
| *Peptacetobacter* | **38** |
| *Paeniclostridium* | **3** |
| *Asaccharospora* | **2** |
| Genus *Clostridium* (name query) | **4,523** |

— Live queries against [NCBI Datasets v2alpha, `/genome/taxon/{name}/dataset_report?filters.assembly_source=refseq`](https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/Romboutsia/dataset_report?filters.assembly_source=refseq)

- NCBI places taxid 1496 in a lineage that resolves to *Peptostreptococcaceae* (lineage taxids `1, 131567, 2, 1783272, 1239, 186801, 3082720, 186804, 1870884`), confirming the family-level neighbour set — [NCBI Datasets taxonomy endpoint](https://api.ncbi.nlm.nih.gov/datasets/v2alpha/taxonomy/taxon/1496) (live)
- *Clostridioides* minus *C. difficile* = **3,595 − 3,547 = 48** RefSeq assemblies, of which 8 are *C. mangenotii* — arithmetic on the live counts above. The genus is therefore almost entirely *C. difficile*; the meaningful near-neighbour mass is at family level.
- **FDA analytical-specificity expectation:** the device type falls under 21 CFR 866.3130, and FDA guidance for these assays identifies analytical specificity (cross-reactivity) as a required study section — [FDA 510(k) review documents](https://www.accessdata.fda.gov/cdrh_docs/pdf17/K171770.pdf)
- **Real-world panel sizes from cleared devices:**
  - cobas Cdiff (K171770): tested against **149 non-toxigenic *C. difficile* strains**, human epithelial cells, and other microorganisms, with no cross-reactivity and no interference at 3× LOD — [K171770](https://www.accessdata.fda.gov/cdrh_docs/pdf17/K171770.pdf)
  - Quidel Molecular Direct *C. difficile* Assay (K123998): analytical specificity panel of bacterial, viral and yeast microorganisms plus human DNA; no cross-reactivity reported — [K123998](https://510k.innolitics.com/device/K123998)
  - SensiTox *C. difficile* Toxin Test (K193490): **31 organisms** tested, none cross-reactive — note this is an immunofluorescence toxin assay, **not** a molecular test, so its panel size is not a precedent for a NAAT — [K193490](https://510k.innolitics.com/search/K193490)
- Recent *C. difficile* 510(k)s worth reading for panel composition: [K243730](https://www.accessdata.fda.gov/cdrh_docs/pdf24/K243730.pdf) (2024) and [K232092](https://www.accessdata.fda.gov/cdrh_docs/reviews/K232092.pdf) (2023)
- GTDB/UHGG place *C. difficile* in `o__Peptostreptococcales; f__Peptostreptococcaceae; g__Clostridioides` and split the species into `s__Clostridioides difficile` and `s__Clostridioides difficile_A` — [MGnify API, live](https://www.ebi.ac.uk/metagenomics/api/v1/genome-catalogues/human-gut-v2-0-2/genomes?search=difficile)

### Inferences
- The right construction is not a panel but a **rule**: include *all* RefSeq *Peptostreptococcaceae* (4,278 assemblies, ~17 GB uncompressed at 4 Mb mean) minus taxid 1496, and add the UHGG species representatives for gut background. This is one API call per tier and is fully reproducible — whereas a hand-picked 29-species panel is an arbitrary choice that a reviewer can challenge.
- An essential subtlety the current pipeline's 29-species design may miss: for a *toxin-gene* target the relevant exclusion organisms are not only taxonomic neighbours but **any organism carrying a homologous large clostridial toxin gene** — notably *Paeniclostridium sordellii* (TcsL/TcsH), *Clostridium perfringens* (TpeL) and *Clostridium novyi* (TcnA). These are distant taxonomically but carry the closest nucleotide homologues of tcdA/tcdB that exist, so they are the organisms most likely to produce a false-positive hit. Conversely, for a *16S* or *rpoB* target the taxonomic neighbours dominate. **The exclusion set should therefore differ by target gene** — *this is an inference from the toxin-family homology implied in the toxinotype/recombination literature (Knight et al. 2020; Mansfield et al. 2020), not a directly cited recommendation.*
- Note that *Paeniclostridium* has only 3 RefSeq assemblies, so homologue coverage for TcsL/TcsH must come from GenBank and/or from protein/nucleotide sequence records directly rather than from assembled genomes.

### Gaps
- **No publication was found that proposes a recommended minimal exclusion panel for *C. difficile* molecular assays.** Searches returned only FDA 510(k) summaries, which report that panels were tested but (in the snippets accessible to me) do not enumerate them. If the report needs a concrete organism list, the full-text PDFs of K171770, K243730 and K232092 must be read — and `www.accessdata.fda.gov` **did not resolve from this session**, so this could not be done here. The 510(k) numbers above are the actionable follow-up.
- CLSI guidance (e.g. MM03, MM17, or EP-series documents) on inclusivity/exclusivity panel design was not consulted — these are paywalled standards and were outside what this session could reach.
- I did **not** verify by sequence analysis that *P. sordellii* TcsL, *C. perfringens* TpeL or *C. novyi* TcnA are in fact the closest nucleotide homologues of tcdA/tcdB; this is drawn from the large-clostridial-toxin family framing in the cited toxinotype literature and should be confirmed with a direct BLAST of the candidate targets before it is stated as fact in the report.
- Whether the original 29-species exclusion set already contains these toxin-homologue organisms was not checked against the pipeline's own configuration files.

---

## Cross-cutting: what is laptop-scale vs server-scale

### Takeaway
Everything needed for a first-pass, defensible specificity screen fits in well under 30 GB; only `nt_prok` and HRGM2 require a real server.

### Cited Findings
- Laptop-scale (verified sizes): NCBI `16S_ribosomal_RNA` **73 MB compressed / 18.4 MB as a BLAST DB** ([metadata](https://ftp.ncbi.nlm.nih.gov/blast/db/16S_ribosomal_RNA-nucl-metadata.json)); UHGG v2.0.2 species representatives **4,744 genomes** ([MGnify API](https://www.ebi.ac.uk/metagenomics/api/v1/genome-catalogues?page_size=50)); HumGut 95% set **5,170 genomes** ([HumGut](https://arken.nmbu.no/~larssn/humgut/index.htm)); RefSeq *Peptostreptococcaceae* **4,278 assemblies** (live NCBI Datasets query); *C. difficile* complete/chromosome GenBank **376 assemblies** (live NCBI Datasets query).
- Mid-scale: HumGut 97.5% full archive **~18 GB** ([HumGut](https://arken.nmbu.no/~larssn/humgut/index.htm)); all 33,944 GenBank *C. difficile* assemblies (live count; size not published, estimated ~35–40 GB gzipped).
- Server-scale (verified): `nt_prok` **122 GB compressed / 128.9 GB as a BLAST DB, 43 volumes, 8,990,813 sequences** ([metadata](https://ftp.ncbi.nlm.nih.gov/blast/db/nt_prok-nucl-metadata.json)); HRGM2 Metabuli build **~85 GB** ([Metabuli docs](https://jaebeom-kim.github.io/metabuli-doc/databases/new-database/), secondary source); UHGG all-genomes (289,232 genomes — [MGnify blog](https://ebi-metagenomics.github.io/blog/2021/12/08/Human-Gut-v2-0)), size unverified.

### Inferences
- A complete upgrade of this pipeline's databases — from 329 genomes + 29 exclusion species to ~33,000 inclusion genomes (quality-filtered) + ~9,000 exclusion genomes + the NCBI 16S set — is achievable in roughly 50–60 GB of disk and no paid infrastructure.

### Gaps
- Download *times* and bandwidth requirements were not measured; the proxy-blocked hosts prevented any real transfer test.

---

## Hosts that must be allowed in the session's network settings to complete this research

These returned HTTP 403 from the agent proxy or failed DNS resolution during this session, and their figures above are therefore literature-sourced rather than verified:

- `gtdb.ecogenomic.org` and `data.gtdb.ecogenomic.org` (GTDB release stats, SSU reference files)
- `ftp.ebi.ac.uk` (UHGG bulk FASTA and file sizes)
- `www.arb-silva.de` (current SILVA release number — genuinely ambiguous, see Q3)
- `www.accessdata.fda.gov` (510(k) exclusivity panel organism lists — the main Q5 gap)
- `diffbase.uwaterloo.ca` (DiffBase liveness, record counts, API)

Hosts that **did** work and supplied the live figures: `api.ncbi.nlm.nih.gov`, `eutils.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`, `www.ebi.ac.uk`.
