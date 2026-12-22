#!/usr/bin/env python3
"""
M13_gene_map.py
SHERLOCK crRNA Design Pipeline
Module : M13 · Gene map + reference sequences for design validation

PURPOSE
    Build the map of the target genes and export their sequences, taken from
    the two annotated reference genomes declared as anchors in config.yaml:
      R20291    (RT027, clade 2)  GCF_015732555.1
      CD630Derm (RT012, clade 1)  GCF_000953275.1

    If M09 final_ranking.tsv is given (--ranking), every crRNA and RPA primer
    is located by sequence on its gene, drawn on the map, and the orientation
    of the spacer relative to the mRNA is checked. A functional Cas13a spacer
    must be ANTISENSE (reverse complement of the mRNA).

USAGE
    python scripts/M13_gene_map.py --out entrega_mapa_genes
    python scripts/M13_gene_map.py --out entrega_mapa_genes \
        --ranking main/data/09_report/final_ranking.tsv

    Genomes are downloaded from NCBI into --cache unless already there.
    That each spacer lies between its own RPA primers, and allele
    discrimination (tcdB clades, tcdC WT/RT027) are checked too.
    Requires: biopython, matplotlib

OUTPUT (in --out)
    mapa_genes.pdf               map (loci, targets, tcdC deletions)
    secuencias_genes.fasta       CDS, 5'->3' in mRNA sense
    secuencias_con_flancos.fasta CDS + flanks, as used by the design (M03)
    genbank/*.gb                 annotated records (SnapGene / Benchling)
    coordenadas_genes.tsv        coordinates, lengths, accessions
    validacion_crRNA.tsv         only with --ranking
"""

import argparse
import csv
import io
import sys
import urllib.request
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

REFS = {
    "R20291": {"acc": "GCF_015732555.1", "type": "RT027, clado 2"},
    "CD630Derm": {"acc": "GCF_000953275.1", "type": "RT012, clado 1"},
}
GENES = ["tcdR", "tcdB", "tcdE", "tcdA", "tcdC",
         "cdtR", "cdtA", "cdtB", "tpiA", "rpoB"]
# pipeline target -> (gene, references to export, flank nt used by M03, reaction)
TARGETS = {
    "tcdA_all":      ("tcdA", ["R20291", "CD630Derm"], 50, "A"),
    "tcdB_clade2":   ("tcdB", ["R20291"], 50, "A"),
    "tcdB_clade1":   ("tcdB", ["CD630Derm"], 50, "A"),
    "rpoB_all":      ("rpoB", ["R20291", "CD630Derm"], 50, "A"),
    "tcdC_wt":       ("tcdC", ["CD630Derm"], 50, "B"),
    "tcdC_junction": ("tcdC", ["R20291"], 200, "B"),
    "cdtA_groupA":   ("cdtA", ["R20291"], 50, "B"),
    "cdtB_groupA":   ("cdtB", ["R20291"], 50, "B"),
    "tpiA_all":      ("tpiA", ["R20291", "CD630Derm"], 50, "B"),
}
COLOR = {"A": "#2a78d6", "B": "#1baf7a", None: "#b9b8b2"}
INK, MUTED = "#0b0b0b", "#52514e"
C_CRNA, C_PRIMER, C_DEL = "#d03b3b", "#4a3aa7", "#d03b3b"
# targets meant to tell alleles apart -> reference that must NOT be detected
ALTERNATE = {"tcdB_clade2": "CD630Derm", "tcdB_clade1": "R20291",
             "tcdC_wt": "R20291", "tcdC_junction": "CD630Derm"}
MAX_MM = 3   # mismatches tolerated when locating an oligo on the reference

URL = ("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/download"
       "?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF")


# --------------------------------------------------------------------- data
def load_genome(acc, cache):
    base = cache / acc / "ncbi_dataset" / "data" / acc
    if not (base / "genomic.gff").exists():
        print(f"Descargando {acc} de NCBI...")
        with urllib.request.urlopen(URL.format(acc), timeout=300) as r:
            zipfile.ZipFile(io.BytesIO(r.read())).extractall(cache / acc)
    fna = next(base.glob("*_genomic.fna"))
    return (SeqIO.to_dict(SeqIO.parse(fna, "fasta")),
            (base / "genomic.gff").read_text())


def parse_genes(gff):
    out = {}
    for line in gff.splitlines():
        p = line.split("\t")
        if len(p) < 9 or p[2] not in ("gene", "pseudogene", "CDS"):
            continue
        a = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
        g = a.get("gene")
        if g not in GENES:
            continue
        if p[2] == "CDS":
            if g in out:
                out[g]["protein_id"] = a.get("protein_id", "")
                out[g]["product"] = a.get("product", "")
        elif g in out:
            sys.exit(f"ERROR: {g} duplicado en {p[0]}")
        else:
            out[g] = {"contig": p[0], "start": int(p[3]), "end": int(p[4]),
                      "strand": p[6], "pseudo": p[2] == "pseudogene",
                      "locus_tag": a.get("locus_tag", ""),
                      "protein_id": "", "product": ""}
    return out


def fetch(genome, g, flank=0):
    s = genome[g["contig"]].seq
    if g["start"] - 1 - flank < 0 or g["end"] + flank > len(s):
        sys.exit("ERROR: el flanco sale del contig")
    sub = s[g["start"] - 1 - flank: g["end"] + flank]
    return sub.reverse_complement() if g["strand"] == "-" else sub


def check_orf(seq):
    """True if seq is one intact ORF (table 11)."""
    if len(seq) % 3:
        return False
    aa = str(seq.translate(table=11))
    return (aa.endswith("*") and "*" not in aa[:-1]
            and str(seq[:3]) in ("ATG", "GTG", "TTG"))


def align(a, b):
    al = PairwiseAligner(mode="global", match_score=2, mismatch_score=-3,
                         open_gap_score=-7, extend_gap_score=-1)
    return al.align(str(a), str(b))[0]


# -------------------------------------------------------------------- oligos
def locate(oligo, seq):
    """Best ungapped hit: (mismatches, 0-based start, 'sense'|'antisense').
    'sense' = oligo reads like the mRNA; 'antisense' = it pairs with it."""
    o = oligo.upper().replace("U", "T")
    best = None
    for name, q in (("sense", o), ("antisense", str(Seq(o).reverse_complement()))):
        i = seq.find(q)
        if i >= 0:
            return 0, i, name
        for i in range(len(seq) - len(q) + 1):
            mm = 0
            for x, y in zip(q, seq[i:i + len(q)]):
                mm += x != y
                if mm > MAX_MM:
                    break
            else:
                if best is None or mm < best[0]:
                    best = (mm, i, name)
    return best


def in_amplicon(d):
    """Does the spacer site lie between the two RPA primers of its own set?"""
    c, f, r = (d[f"{k}_inicio_CDS"] for k in ("crRNA", "FP", "RP"))
    if "" in (c, f, r):
        return "REVISAR: falta ubicar crRNA o primers"
    c_end, f_end, r_end = c + d["crRNA_largo"], f + d["FP_largo"], r + d["RP_largo"]
    if c >= f_end and c_end <= r:
        return "OK"
    if c >= f and c_end <= r_end:
        return "SOLAPA PRIMER"
    return "FUERA DEL AMPLICON"


def place_designs(path, data):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t = r["target"]
            if t not in TARGETS:
                sys.exit(f"ERROR: target desconocido en ranking: {t}")
            gene, refs, flank, _ = TARGETS[t]
            for ref in refs:
                g = data[ref]["genes"][gene]
                seq = str(fetch(data[ref]["genome"], g, flank)).upper()
                row = {"target": t, "rank": r["rank"], "referencia": ref,
                       "spacer_en_archivo": r["guide_seq_rna"]}
                for key, col in (("crRNA", "guide_seq_rna"),
                                 ("FP", "fp_seq"), ("RP", "rp_seq")):
                    # RP is searched downstream of FP (tcdA has repeats)
                    off = 0
                    if key == "RP" and row["FP_inicio_CDS"] != "":
                        off = row["FP_inicio_CDS"] - 1 + flank
                    h = locate(r[col], seq[off:]) if r.get(col) else None
                    if h:
                        h = (h[0], h[1] + off, h[2])
                    # position 1 = first base of the CDS
                    row[f"{key}_inicio_CDS"] = h[1] - flank + 1 if h else ""
                    row[f"{key}_largo"] = len(r.get(col) or "")
                    row[f"{key}_mismatches"] = h[0] if h else ""
                    row[f"{key}_orientacion"] = h[2] if h else "no encontrado"
                o = row["crRNA_orientacion"]
                row["veredicto_spacer"] = {
                    "antisense": "OK",
                    "sense": "INVERTIDO: no hibrida con el mRNA",
                }.get(o, "REVISAR: no localizado en esta referencia")
                row["spacer_antisentido_RNA"] = (
                    str(Seq(r["guide_seq_rna"].upper().replace("U", "T"))
                        .reverse_complement()).replace("T", "U")
                    if o == "sense" else r["guide_seq_rna"] if o == "antisense"
                    else "")
                row["en_amplicon"] = in_amplicon(row)
                row["mismatches_alelo_alterno"] = ""
                row["discriminacion"] = "no aplica"
                if t in ALTERNATE:
                    alt = data[ALTERNATE[t]]
                    aseq = str(fetch(alt["genome"], alt["genes"][gene], flank)).upper()
                    h = locate(r["guide_seq_rna"], aseq)
                    row["mismatches_alelo_alterno"] = h[0] if h else f">{MAX_MM}"
                    row["discriminacion"] = (
                        "OK" if not h else
                        f"NO DISCRIMINA: identico en {ALTERNATE[t]}" if h[0] == 0 else
                        f"REVISAR: solo {h[0]} mm con {ALTERNATE[t]}")
                rows.append(row)
    return rows


# -------------------------------------------------------------------- export
def write_outputs(data, designs, out):
    (out / "genbank").mkdir(parents=True, exist_ok=True)
    cds, flanked, table = [], [], []
    for target, (gene, refs, flank, rxn) in TARGETS.items():
        for ref in refs:
            g = data[ref]["genes"][gene]
            genome = data[ref]["genome"]
            seq, fl = fetch(genome, g), fetch(genome, g, flank)
            ok = check_orf(seq)
            if ok == g["pseudo"]:
                sys.exit(f"ERROR: ORF de {gene}/{ref} no coincide con la anotación")
            loc = f"{g['contig']}:{g['start']}-{g['end']}({g['strand']})"
            name = f"{target}|{ref}"
            cds.append(SeqRecord(seq, id=name, description=f"{gene} {loc} {len(seq)} nt"))
            flanked.append(SeqRecord(fl, id=name, description=(
                f"{gene} {loc} +/-{flank} nt; CDS = {flank + 1}..{flank + len(seq)}")))
            table.append({
                "target_pipeline": target, "reaccion": rxn, "gen": gene,
                "referencia": ref, "tipo": REFS[ref]["type"],
                "ensamblado": REFS[ref]["acc"], "contig": g["contig"],
                "inicio": g["start"], "fin": g["end"], "hebra": g["strand"],
                "largo_nt": len(seq), "GC_pct": round(100 * sum(
                    c in "GC" for c in str(seq).upper()) / len(seq), 1),
                "estado": "pseudogen (frameshift)" if g["pseudo"] else "ORF completo",
                "locus_tag": g["locus_tag"], "proteina": g["protein_id"],
                "producto": g["product"]})
            rec = SeqRecord(fl, id=f"{gene}_{ref}"[:16], name=f"{gene}_{ref}"[:16],
                            description=f"C. difficile {ref} {gene}, {loc}, +/-{flank} nt",
                            annotations={"molecule_type": "DNA", "topology": "linear"})
            q = {"gene": [gene], "locus_tag": [g["locus_tag"]],
                 "product": [g["product"]]}
            where = FeatureLocation(flank, flank + len(seq), 1)
            if g["pseudo"]:
                rec.features.append(SeqFeature(where, type="gene",
                                               qualifiers={**q, "pseudo": [""]}))
            else:
                rec.features.append(SeqFeature(where, type="CDS", qualifiers={
                    **q, "transl_table": ["11"],
                    "translation": [str(seq.translate(table=11))[:-1]]}))
            for d in designs:
                if (d["target"], d["referencia"]) != (target, ref):
                    continue
                for key in ("crRNA", "FP", "RP"):
                    if d[f"{key}_inicio_CDS"] == "":
                        continue
                    s = d[f"{key}_inicio_CDS"] - 1 + flank
                    rec.features.append(SeqFeature(
                        FeatureLocation(s, s + d[f"{key}_largo"],
                                        1 if d[f"{key}_orientacion"] == "sense" else -1),
                        type="misc_feature" if key == "crRNA" else "primer_bind",
                        qualifiers={"label": [f"{key} rank{d['rank']}"]}))
            SeqIO.write(rec, out / "genbank" / f"{target}_{ref}.gb", "genbank")
    SeqIO.write(cds, out / "secuencias_genes.fasta", "fasta")
    SeqIO.write(flanked, out / "secuencias_con_flancos.fasta", "fasta")
    write_tsv(out / "coordenadas_genes.tsv", table)
    if designs:
        write_tsv(out / "validacion_crRNA.tsv", designs)
    return table


def write_tsv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------------- map
def arrow(ax, x0, x1, y, color, h=0.34, head=250, hatch=None):
    """Gene arrow from x0 (5') to x1 (3')."""
    d = 1 if x1 > x0 else -1
    neck = x1 - d * min(head, abs(x1 - x0) * 0.4)
    ax.fill([x0, neck, x1, neck, x0], [y - h / 2, y - h / 2, y, y + h / 2, y + h / 2],
            facecolor=color, edgecolor="white" if hatch else color, hatch=hatch, lw=0.8)


def clean(ax):
    ax.set_yticks([])
    for s in ("top", "left", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#c3c2b7")
    ax.tick_params(colors=MUTED, labelsize=8)


def page_loci(pdf, data):
    loci = [("PaLoc (locus de patogenicidad)", ["tcdR", "tcdB", "tcdE", "tcdA", "tcdC"]),
            ("CdtLoc (toxina binaria)", ["cdtR", "cdtA", "cdtB"]),
            ("Control de especie", ["rpoB"]), ("Housekeeping", ["tpiA"])]
    rxn = {g: r for g, _, _, r in TARGETS.values()}
    fig, axes = plt.subplots(4, 1, figsize=(11.7, 8.3))
    fig.subplots_adjust(left=0.17, right=0.95, top=0.86, bottom=0.10, hspace=0.75)
    fig.text(0.03, 0.955, "Mapa de los genes blanco, C. difficile",
             fontsize=15, weight="bold", color=INK)
    fig.text(0.03, 0.918, "Azul: reacción A.  Verde: reacción B.  Gris: gen vecino, no es blanco.  "
             "Achurado: pseudogén.  La flecha indica el sentido de transcripción.",
             fontsize=9, color=MUTED)
    for ax, (title, genes) in zip(axes, loci):
        xmax = 0
        for row, ref in enumerate(REFS):
            y = 1 - row
            gs = {k: v for k, v in data[ref]["genes"].items() if k in genes}
            x0 = min(v["start"] for v in gs.values())
            x1 = max(v["end"] for v in gs.values())
            xmax = max(xmax, x1 - x0)
            ax.plot([0, x1 - x0], [y, y], color="#c3c2b7", lw=1, zorder=0)
            for k, v in gs.items():
                a, b = v["start"] - x0, v["end"] - x0
                if v["strand"] == "-":
                    a, b = b, a
                arrow(ax, a, b, y, COLOR[rxn.get(k)], head=(18500 if "tcdB" in genes else
                      5300 if "cdtB" in genes else abs(b - a)) * 0.014,
                      hatch="////" if v["pseudo"] else None)
                ax.text((a + b) / 2, y + 0.24, f"{k} ({abs(b - a) + 1} nt)",
                        ha="center", va="bottom", fontsize=8, color=INK)
            missing = [k for k in genes if k not in gs]
            if missing:
                ax.text(x1 - x0 + 60, y, f"  {' y '.join(missing)}: sin gen completo anotado",
                        va="center", fontsize=8, color=MUTED)
            c = next(iter(gs.values()))["contig"]
            ax.text(-0.045, y, f"{ref}\n{c}\n{x0:,}-{x1:,}", ha="right", va="center",
                    transform=ax.get_yaxis_transform(), fontsize=7, color=MUTED)
        ax.set_xlim(0, xmax * 1.01)
        ax.set_ylim(-0.45, 1.6)
        ax.set_title(title, loc="left", fontsize=10, weight="bold", color=INK)
        clean(ax)
    axes[-1].set_xlabel("Posición relativa al inicio del locus (nt). Cada panel tiene su propia escala.",
                        fontsize=8, color=MUTED)
    pdf.savefig(fig)
    plt.close(fig)


def page_targets(pdf, data, designs):
    items = [(t, ref) for t, v in TARGETS.items() for ref in v[1]]
    fig, axes = plt.subplots(len(items), 1, figsize=(11.7, 1.05 * len(items) + 1.6))
    fig.subplots_adjust(left=0.20, right=0.97, top=0.90, bottom=0.05, hspace=0.55)
    fig.text(0.03, 0.965, "Secuencias blanco en sentido del mRNA (5'→3')",
             fontsize=15, weight="bold", color=INK)
    fig.text(0.03, 0.938, "Posición 1 = primera base del CDS.  Rojo: crRNA (número = rank).  "
             "Violeta: amplicón RPA del mismo rank.", fontsize=9, color=MUTED)
    for ax, (t, ref) in zip(axes, items):
        gene, _, _, rxn = TARGETS[t]
        g = data[ref]["genes"][gene]
        n = g["end"] - g["start"] + 1
        arrow(ax, 1, n, 0, COLOR[rxn], head=n * 0.025, h=0.5,
              hatch="////" if g["pseudo"] else None)
        mine = [d for d in designs if (d["target"], d["referencia"]) == (t, ref)]
        for d in mine:
            lane = 0.12 * (int(d["rank"]) - 1)
            if "" not in (d["FP_inicio_CDS"], d["RP_inicio_CDS"]):
                ax.plot([d["FP_inicio_CDS"], d["RP_inicio_CDS"] + d["RP_largo"]],
                        [0.4 + lane] * 2, color=C_PRIMER, lw=2.2, solid_capstyle="butt")
                ax.text(d["RP_inicio_CDS"] + d["RP_largo"] + n * 0.003, 0.4 + lane,
                        d["rank"], va="center", fontsize=6, color=C_PRIMER)
            if d["crRNA_inicio_CDS"] != "":
                x = d["crRNA_inicio_CDS"] + d["crRNA_largo"] / 2
                ax.plot([x, x], [-0.25, 0.4 + lane], color=C_CRNA, lw=1.2)
                ax.text(x + n * 0.003, 0.4 + lane, d["rank"], va="center",
                        fontsize=6, color=C_CRNA)
        ax.text(-0.012, 0.5, f"{t} (rxn {rxn})\n{ref}, {n:,} nt", ha="right", va="center",
                transform=ax.transAxes, fontsize=8, color=INK)
        ax.set_xlim(1, n)
        ax.set_ylim(-0.35, 1.0)
        clean(ax)
    pdf.savefig(fig)
    plt.close(fig)


def page_tcdc(pdf, data):
    """Alignment of tcdC: 1-based positions refer to the CD630Derm CDS."""
    wt = fetch(data["CD630Derm"]["genome"], data["CD630Derm"]["genes"]["tcdC"])
    mut = fetch(data["R20291"]["genome"], data["R20291"]["genes"]["tcdC"])
    al = align(wt, mut)
    a, b = al[0], al[1]
    pos, dels, cur, cols = 0, [], None, []
    for i, (x, y) in enumerate(zip(a, b)):
        pos += x != "-"
        cols.append(pos)
        if y == "-":
            cur = cur or [pos, pos, i]
            cur[1] = pos
        elif cur:
            dels.append(cur)
            cur = None
    if cur:
        dels.append(cur)
    fig = plt.figure(figsize=(11.7, 8.3))
    fig.text(0.03, 0.955, "tcdC: silvestre (CD630Derm) frente a RT027 (R20291)",
             fontsize=15, weight="bold", color=INK)
    txt = ";  ".join(f"{e - s + 1} nt en {s}" + (f"-{e}" if e > s else "") for s, e, _ in dels)
    fig.text(0.03, 0.918, f"Deleciones en R20291 respecto al CDS silvestre:  {txt}.  "
             "\nLa de 18 nt cae en una repetición: ubicarla en 310-327 o en 330-347 (numeración "
             "habitual) da la misma secuencia.",
             fontsize=9, color=MUTED)
    W, y = 100, 0.86
    for i in range(0, len(a), W):
        sa, sb = a[i:i + W], b[i:i + W]
        mid = "".join("|" if p == q else " " for p, q in zip(sa, sb))
        for lab, s in (("WT   ", sa), ("     ", mid), ("RT027", sb)):
            fig.text(0.03, y, f"{lab} {cols[i] if lab == 'WT   ' else '':>4} {s}",
                     family="monospace", fontsize=8, color=INK)
            if lab == "RT027":
                gaps = "".join("-" if c == "-" else " " for c in s)
                if gaps.strip():
                    fig.text(0.03, y, " " * 11 + gaps, family="monospace",
                             fontsize=8, color=C_DEL, weight="bold")
            y -= 0.021
        y -= 0.02
    pdf.savefig(fig)
    plt.close(fig)
    return dels


# --------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default="entrega_mapa_genes", type=Path)
    p.add_argument("--cache", default=Path("main/data/13_gene_map/genomes"), type=Path)
    p.add_argument("--ranking", type=Path, help="final_ranking.tsv de M09")
    args = p.parse_args()

    data = {}
    for ref, r in REFS.items():
        genome, gff = load_genome(r["acc"], args.cache)
        data[ref] = {"genome": genome, "genes": parse_genes(gff)}
    designs = place_designs(args.ranking, data) if args.ranking else []

    args.out.mkdir(parents=True, exist_ok=True)
    for row in write_outputs(data, designs, args.out):
        print(f"{row['target_pipeline']:<14}{row['referencia']:<10}"
              f"{row['largo_nt']:>6} nt  {row['estado']}")
    with PdfPages(args.out / "mapa_genes.pdf") as pdf:
        page_loci(pdf, data)
        if designs:
            page_targets(pdf, data, designs)
        for s, e, _ in page_tcdc(pdf, data):
            print(f"tcdC RT027: delecion de {e - s + 1} nt en {s}-{e}")
    bad = [d for d in designs if d["veredicto_spacer"] != "OK"
           or d["en_amplicon"] != "OK"
           or d["discriminacion"] not in ("OK", "no aplica")]
    if designs:
        for d in bad:
            print(f"  {d['target']} rank{d['rank']} ({d['referencia']}): "
                  f"{d['veredicto_spacer']} | {d['en_amplicon']} | "
                  f"{d['discriminacion']}")
        print(f"crRNA revisados: {len(designs)}  con observaciones: {len(bad)}")
    print(f"Salida: {args.out}")


if __name__ == "__main__":
    main()
