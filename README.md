# SHERLOCK crRNA Design Pipeline

> ## ⚠️ This repository has moved
>
> Active development and the final version of this pipeline now live in
> **[omicsoldier/sherlock_v2](https://github.com/omicsoldier/sherlock_v2)**.
>
> Please use that repository. The code here is kept as a historical record of
> the first design round and is no longer maintained; several of its design
> decisions were superseded after review, and reproducing its results is not
> recommended.
>
> *Este repositorio se ha trasladado. El desarrollo activo y la versión final
> están en [omicsoldier/sherlock_v2](https://github.com/omicsoldier/sherlock_v2).*

<img width="1024" height="559" alt="imagen" src="https://github.com/user-attachments/assets/8a0efa24-a0c7-4174-8614-287f77d2f08a" />

**Computational pipeline for the design and in silico validation of a multiplexed
CRISPR-Cas13a (SHERLOCK) diagnostic assay targeting toxigenic *Clostridioides
difficile* from Chilean clinical fecal samples.**

---

## Why the work moved

The redesign in `sherlock_v2` was not a refactor. A review of this first round
found errors that invalidated part of the design, and the second round was built
so that each decision carries its evidence and each module validates its own
output. The main differences:

| | This repository | `sherlock_v2` |
|---|---|---|
| Design decisions | implicit | 33 documented, each with its citation |
| Target panel | 4 crRNAs | 6, including *tpiA* as a species marker |
| Validation | on the design set | plus 150 held-out assemblies |
| Specificity of the 16S control | 29 species | 27,657 NCBI type strains |
| Sequence-group coverage | not measured | every gene covers all its groups |
| Assembly quality | not assessed | CheckM and ANI audited and declared |
| Tests | — | 31, including negative controls |

Two corrections are worth naming, because anyone reading this code should know
about them. The specificity rule applied here came from work on **Cas13d**, a
different orthologue than the Cas13a this assay uses. And the direct repeat
carried one guanine that appears in none of the ten variants found in the
*Leptotrichia wadei* CRISPR array.

---

## What remains here

`entrega_mapa_genes/` holds the gene map and reference sequences prepared for
the collaborating laboratory: coordinates, GenBank records and FASTA files for
the target genes, all derived from public NCBI assemblies.

---

## Authors

**Fausto Sebastián Cabezas-Mera**  
Doctoral Candidate — Doctorado en Informática Aplicada a Salud y Medio Ambiente  
Departamento de Informática y Computación, Facultad de Ingeniería  
Universidad Tecnológica Metropolitana (UTEM), Santiago, Chile  
[fcabezasme@utem.cl](mailto:fcabezasme@utem.cl) · ORCID: [0000-0002-3064-7089](https://orcid.org/0000-0002-3064-7089) · [github.com/fcabezasmera](https://github.com/fcabezasmera)

**Ana Rosa Moya-Beltrán, Ph.D.** *(Thesis supervisor · Co-investigator)*  
Research Assistant Professor — Bioinformática y Microbiología Computacional  
Departamento de Informática y Computación, Facultad de Ingeniería  
Universidad Tecnológica Metropolitana (UTEM), Santiago, Chile  
[amoya@utem.cl](mailto:amoya@utem.cl) · [Google Scholar](https://scholar.google.com/citations?user=vYrLnT4AAAAJ)  
Premio Mejor Tesis Doctoral en Microbiología, SOMICH 2022 · Secretaria SCB 2024–2025
