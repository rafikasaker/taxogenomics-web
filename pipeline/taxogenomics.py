#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
TAXOGENOMICS — pipeline de réévaluation taxogénomique d'un rang LPSN
=====================================================================

Reproduit la méthodologie de :
  * Bouznada et al. 2026, IJSEM 76:007329 (Arthrobacter parietis / A. vasquezii)
  * Bouznada et al. 2026, Biologia 81:137 (Deinococcus)

Usage :
    python taxogenomics.py https://lpsn.dsmz.de/genus/deinococcus
    python taxogenomics.py --config config.yaml
    python taxogenomics.py <url> --steps ani,trees16s      (relancer certaines étapes)
    python taxogenomics.py <url> --force ani                (refaire une étape)

Étapes (dans l'ordre) :
    lpsn       -> liste des espèces, souches types, 16S, publications (LPSN)
    genomes    -> génomes des souches types (NCBI Datasets, type material uniquement)
    rrna16s    -> séquences 16S déposées (NCBI) + extraites des génomes (barrnap)
    articles   -> bibliographie (Europe PMC) + PDF en accès libre (Europe PMC / Unpaywall)
    ani        -> ANI (FastANI v1.34) + AAI (FastAAI) + heatmap scindée + paires candidates
    trees16s   -> arbres 16S : ML (IQ-TREE), NJ (RapidNJ, K2P), MP (MPBoot), 1000 bootstraps
    coretree   -> arbre core génome bac120 (EasyCGTree v4.2 : Prodigal, HMMER, MUSCLE5,
                  trimAl, FastTree JTT+CAT)
    tygs       -> préparation de la soumission TYGS + lecture des résultats (dDDH d4, arbre GBDP)
    tables     -> tableaux OGRI (ANI/AAI/dDDH) + caractéristiques génomiques et 16S
    article    -> brouillon de manuscrit au format IJSEM (.docx)

Le script est reprenable : chaque étape terminée est sautée au lancement suivant.
"""

import argparse
import csv
import datetime as dt
import gzip
import html as htmlmod
import io
import json
import logging
import math
import os
import re
import shutil
import subprocess
import sys
import time
import zipfile
import warnings
warnings.filterwarnings("ignore")
from collections import defaultdict
from pathlib import Path

try:
    import requests
    import yaml
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # SVG : texte conservé comme du vrai texte (éditable dans Inkscape), polices courantes
    matplotlib.rcParams["svg.fonttype"] = "none"
    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["font.family"] = "sans-serif"
    matplotlib.rcParams["font.sans-serif"] = ["Arial", "Liberation Sans", "DejaVu Sans"]
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    from matplotlib.colors import LinearSegmentedColormap
    from Bio import SeqIO, Phylo
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.Align import PairwiseAligner
except ImportError as e:  # pragma: no cover
    sys.exit(f"Module Python manquant ({e}). Activez l'environnement : conda activate taxogenomics")

VERSION = "1.0"
UA = {"User-Agent": f"taxogenomics/{VERSION} (academic research pipeline)"}
LPSN = "https://lpsn.dsmz.de"
NCBI_DS = "https://api.ncbi.nlm.nih.gov/datasets/v2"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EASYCGTREE_GIT = "https://github.com/zdf1987/EasyCGTree4"

STEPS = ["lpsn", "genomes", "rrna16s", "articles", "ani", "trees16s",
         "coretree", "chemotax", "tygs", "figures", "tables", "article"]

DIRS = {
    "infos": "00_Infos",
    "genomes": "01_Genomes",
    "rrna": "02_Sequences_16S_rRNA",
    "articles": "03_Articles",
    "tygs": "04_TYGS",
    "ogri": "05_ANI_AAI",
    "fig": "06_Figures",
    "tab": "07_Tableaux",
    "article": "08_Article_IJSEM",
    "chemo": "09_Chemotaxonomy",
}

log = logging.getLogger("taxo")


# =====================================================================
#  Utilitaires
# =====================================================================

class Ctx:
    """Contexte d'exécution partagé par toutes les étapes."""

    def __init__(self, cfg):
        self.cfg = cfg
        self.url = cfg["lpsn_url"].strip().rstrip("/")
        m = re.search(r"lpsn\.dsmz\.de/(genus|family|species|order|class)/([^/?#]+)", self.url)
        if not m:
            sys.exit(f"Lien LPSN non reconnu : {self.url}")
        self.rank, self.slug = m.group(1), m.group(2)
        self.name = self.slug.replace("-", " ").capitalize()
        root = Path(cfg.get("output_root", ".")).expanduser().resolve()
        self.base = root / self.name.replace(" ", "_")
        self.d = {k: self.base / v for k, v in DIRS.items()}
        for p in self.d.values():
            p.mkdir(parents=True, exist_ok=True)
        self.threads = int(cfg.get("threads", 4))
        self.email = cfg.get("email", "")
        self.api_key = cfg.get("ncbi_api_key", "") or ""
        self.th = cfg.get("thresholds", {})
        self.sess = requests.Session()
        self.sess.headers.update(UA)

    def p(self, key, *parts):
        return self.d[key].joinpath(*parts)

    # --- état / reprise --------------------------------------------------
    def done_flag(self, step):
        return self.d["infos"] / f".done_{step}"

    def is_done(self, step):
        return self.done_flag(step).exists()

    def mark_done(self, step):
        self.done_flag(step).write_text(dt.datetime.now().isoformat())

    # --- tables partagées ------------------------------------------------
    def species_table(self):
        f = self.p("infos", "especes_LPSN.tsv")
        return pd.read_csv(f, sep="\t", dtype=str).fillna("") if f.exists() else pd.DataFrame()

    def genome_table(self):
        f = self.p("infos", "genomes_selectionnes.tsv")
        return pd.read_csv(f, sep="\t", dtype=str).fillna("") if f.exists() else pd.DataFrame()

    def analysis_set(self):
        """Génomes retenus pour les analyses (après sélection focale éventuelle)."""
        f = self.p("infos", "jeu_analyse.tsv")
        if f.exists():
            return pd.read_csv(f, sep="\t", dtype=str).fillna("")
        return self.genome_table()


def http_get(ctx, url, params=None, tries=4, stream=False, timeout=120, **kw):
    for i in range(tries):
        try:
            r = ctx.sess.get(url, params=params, timeout=timeout, stream=stream, **kw)
            if r.status_code == 429 or r.status_code >= 500:
                raise requests.HTTPError(f"HTTP {r.status_code}")
            return r
        except Exception as e:  # noqa
            wait = 2 ** i * 2
            log.debug(f"  échec {url} ({e}), nouvel essai dans {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"Impossible de joindre {url}")


def which(*names):
    for n in names:
        p = shutil.which(n)
        if p:
            return p
    return None


def run(cmd, cwd=None, log_file=None, check=True, shell=False):
    txt = cmd if isinstance(cmd, str) else " ".join(str(c) for c in cmd)
    log.debug(f"  $ {txt}")
    out = open(log_file, "a") if log_file else subprocess.DEVNULL
    try:
        r = subprocess.run(cmd, cwd=cwd, stdout=out, stderr=subprocess.STDOUT if log_file else subprocess.DEVNULL,
                           shell=shell)
    finally:
        if log_file:
            out.close()
    if check and r.returncode != 0:
        raise RuntimeError(f"Commande échouée ({r.returncode}) : {txt}" + (f"\n  voir {log_file}" if log_file else ""))
    return r.returncode


def tool_version(cmd):
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        txt = (out.stdout + "\n" + out.stderr).strip()
        m = re.search(r"(?:v(?:ersion)?\s*)?(\d+\.\d+(?:\.\d+)?(?:[.\-]\w+)?)", txt)
        return m.group(1) if m else txt.splitlines()[0][:40]
    except Exception:
        return "?"


def short_name(binomial):
    g, *rest = binomial.split()
    return f"{g[0]}. {' '.join(rest)}" if rest else binomial


def safe_id(binomial):
    return re.sub(r"[^A-Za-z0-9]+", "_", binomial).strip("_")


def year_of(authority):
    """Date de priorité de l'épithète : basionyme entre parenthèses s'il existe,
    1980 pour les Approved Lists ; les auteurs « ex » (non valides) sont ignorés."""
    a = authority or ""
    if "Approved Lists" in a:
        return 1980
    a = re.sub(r"\(ex [^)]*\)|\bex\b[^)]*?(?=\s[A-Z])", " ", a)
    ys = re.findall(r"(1[89]\d\d|20\d\d)", a)
    return int(ys[0]) if ys else 9999


def strain_T(strain):
    s = (strain or "").strip()
    if not s:
        return ""
    return s if s.endswith("T") or s.endswith("ᵀ") else s + "T"


def fnum(x, nd=1):
    try:
        if x is None or (isinstance(x, float) and math.isnan(x)) or x == "":
            return "–"
        return f"{float(x):.{nd}f}"
    except Exception:
        return str(x)


def clean_html(t):
    t = re.sub(r"<script.*?</script>", " ", t, flags=re.S)
    t = re.sub(r"<[^>]+>", " ", t)
    return re.sub(r"\s+", " ", htmlmod.unescape(t)).strip()


# =====================================================================
#  ÉTAPE 1 : LPSN
# =====================================================================

def lpsn_child_links(page, kind):
    return sorted(set(re.findall(rf'href="/{kind}/([a-z0-9\-]+)"', page)))


def lpsn_child_table(page):
    """Lit le tableau « Child taxa » : nom, statut nomenclatural, statut taxonomique."""
    rows = []
    i = page.find("Child taxa")
    if i < 0:
        return rows
    seg = page[i:page.find("</table>", i)]
    for tr in re.findall(r"<tr>(.*?)</tr>", seg, flags=re.S):
        tds = re.findall(r"<td>(.*?)</td>", tr, flags=re.S)
        if len(tds) < 3:
            continue
        m = re.search(r'href="/(\w+)/([a-z0-9\-]+)"', tds[0])
        if not m:
            continue
        rows.append({"kind": m.group(1), "slug": m.group(2), "label": clean_html(tds[0]),
                     "nomenclatural_status": clean_html(tds[1]), "taxonomic_status": clean_html(tds[2])})
    return rows


def lpsn_species_record(ctx, slug):
    page = http_get(ctx, f"{LPSN}/species/{slug}").text
    js = re.findall(r'href="(/json/\d+-(\d+)\.json)"', page)
    rec = {}
    if js:
        path = sorted(js, key=lambda x: int(x[1]))[-1][0]
        try:
            rec = http_get(ctx, LPSN + path).json()
        except Exception:
            rec = {}
    text = clean_html(page)
    # synonymes et notes (pour détecter une reclassification déjà proposée)
    syn = ""
    m = re.search(r"Synonyms:\s*Name Kind (.*?)(?:Emendations:|Notes:|Parent taxon:)", text)
    if m:
        syn = m.group(1)[:500]
    notes = ""
    m = re.search(r"Notes:(.*?)(?:Parent taxon:|Citation:)", text)
    if m:
        notes = m.group(1)[:800]
    tygs = re.search(r'tygs\.dsmz\.de/user_requests/new\?homotypic_id=([\d,]+)', page)
    if not rec:  # repli : analyse HTML
        m = re.search(r"Name:\s*(.*?)\s*Category:", text)
        rec["full_name"] = " ".join(m.group(1).split()[:2]) if m else slug.replace("-", " ").capitalize()
        rec["authority"] = " ".join(m.group(1).split()[2:]) if m else ""
        m = re.search(r"Type strain:\s*(.*?)\s*(?:See detailed|Conduct genome|16S rRNA gene:)", text)
        rec["type_strain_names"] = [s.strip() for s in m.group(1).split(";")] if m else []
        m = re.search(r"16S rRNA gene:\s*([A-Z]{1,2}_?\d{5,8}(?:\.\d)?)", text)
        rec["molecules"] = [{"kind": "16S rRNA gene", "identifier": m.group(1)}] if m else []
    vp = re.search(r"Valid publication:</b>(.*?)</p>", page, re.S)
    if vp and not rec.get("publication_doi"):
        d_ = re.search(r'doi\.org/([^"]+)"', vp.group(1))
        rec["publication_doi"] = d_.group(1) if d_ else ""
    if vp and not rec.get("publication_text"):
        rec["publication_text"] = clean_html(vp.group(1).split("<a ")[0])
    acc16 = ""
    for mol in rec.get("molecules", []) or []:
        if "16S" in mol.get("kind", ""):
            acc16 = mol.get("identifier", "")
            break
    return {
        "species": rec.get("full_name", ""),
        "authority": rec.get("authority", ""),
        "year": str(year_of(rec.get("authority", ""))),
        "type_strains": "; ".join(rec.get("type_strain_names", []) or []),
        "acc_16S": acc16,
        "publication": rec.get("publication_text", "") or "",
        "publication_doi": rec.get("publication_doi", "") or "",
        "publication_pmid": str(rec.get("publication_pmid", "") or ""),
        "lpsn_status": rec.get("lpsn_taxonomic_status", "") or "",
        "nomenclatural_status": rec.get("nomenclatural_status", "") or "",
        "lpsn_synonyms": syn,
        "lpsn_notes": notes,
        "tygs_homotypic_id": tygs.group(1) if tygs else "",
        "lpsn_url": f"{LPSN}/species/{slug}",
    }


def step_lpsn(ctx):
    log.info(f"[LPSN] Lecture de {ctx.url}")
    page = http_get(ctx, ctx.url).text
    focal = list(ctx.cfg.get("focal_species") or [])
    genus_pages = {}
    if ctx.rank == "genus":
        genus_pages[ctx.slug] = page
    elif ctx.rank == "species":
        g = ctx.slug.split("-")[0]
        genus_pages[g] = http_get(ctx, f"{LPSN}/genus/{g}").text
        rec = lpsn_species_record(ctx, ctx.slug)
        if rec["species"] and rec["species"] not in focal:
            focal.insert(0, rec["species"])
    else:  # famille / ordre / classe : descendre jusqu'aux genres
        todo = [(ctx.rank, ctx.slug, page)]
        while todo:
            k, s, pg = todo.pop()
            for row in lpsn_child_table(pg):
                if "correct name" not in row["taxonomic_status"]:
                    continue
                if row["kind"] == "genus":
                    genus_pages[row["slug"]] = http_get(ctx, f"{LPSN}/genus/{row['slug']}").text
                elif row["kind"] in ("family", "order"):
                    todo.append((row["kind"], row["slug"], http_get(ctx, f"{LPSN}/{row['kind']}/{row['slug']}").text))
    # infos du (des) genre(s)
    ginfo = []
    for g, pg in genus_pages.items():
        txt = clean_html(pg)
        ts = re.search(r'Type species:</b>\s*<a href="/species/([a-z0-9\-]+)"', pg)
        par = re.search(r'Parent taxon:</b>\s*<a href="/(family|order)/([a-z0-9\-]+)"', pg)
        tygs = re.search(r'tygs\.dsmz\.de/user_requests/new\?homotypic_id=([\d,]+)', pg)
        nm = re.search(r"Name:\s*(.*?)\s*Category:", txt)
        vp = re.search(r"Valid publication:</b>(.*?)</p>", pg, re.S)
        vp_doi = re.search(r'doi\.org/([^"]+)"', vp.group(1)) if vp else None
        emend = []
        k0 = pg.find("Emendations:")
        if k0 > 0:
            seg = pg[k0:]
            ends = [k for k in (seg.find('<span class="open"><b>', 20), seg.find("Notes:"), seg.find("<h")) if k > 0]
            seg = seg[:min(ends)] if ends else seg[:20000]
            for m in re.finditer(r"<span><b>([^<]*?\d{4}[a-z]?)</b></span>\s*<span>(.*?)</span>", seg, re.S):
                d_ = re.search(r'doi\.org/([^"]+)"', m.group(2))
                emend.append({"who": clean_html(m.group(1)), "citation": clean_html(m.group(2).split("<a ")[0]),
                              "doi": d_.group(1) if d_ else ""})
        ginfo.append({"genus": g.capitalize(), "genus_full": nm.group(1) if nm else g.capitalize(),
                      "type_species_slug": ts.group(1) if ts else "",
                      "parent_kind": par.group(1) if par else "", "parent_slug": par.group(2) if par else "",
                      "tygs_link": f"https://tygs.dsmz.de/user_requests/new?homotypic_id={tygs.group(1)}" if tygs else "",
                      "valid_publication": clean_html(vp.group(1).split("<a ")[0]) if vp else "",
                      "valid_publication_doi": vp_doi.group(1) if vp_doi else "",
                      "emendations": json.dumps(emend, ensure_ascii=False)})
    pd.DataFrame(ginfo).to_csv(ctx.p("infos", "genres_LPSN.tsv"), sep="\t", index=False)

    rows = []
    for g, pg in genus_pages.items():
        children = [r for r in lpsn_child_table(pg) if r["kind"] == "species"]
        if not children:
            children = [{"slug": s, "taxonomic_status": "", "nomenclatural_status": ""} for s in lpsn_child_links(pg, "species")]
        log.info(f"[LPSN] {g.capitalize()} : {len(children)} espèces listées")
        for i, ch in enumerate(children, 1):
            st = ch.get("taxonomic_status", "")
            if not ctx.cfg.get("include_lpsn_synonyms") and st and "correct name" not in st:
                continue
            if "not validly" in ch.get("nomenclatural_status", "") and not ctx.cfg.get("include_not_valid", False):
                continue
            try:
                rec = lpsn_species_record(ctx, ch["slug"])
            except Exception as e:
                log.warning(f"  {ch['slug']} : {e}")
                continue
            rec["genus"] = g.capitalize()
            rows.append(rec)
            if i % 20 == 0:
                log.info(f"    {i}/{len(children)}")
            time.sleep(0.2)
    df = pd.DataFrame(rows).drop_duplicates("species")
    df.to_csv(ctx.p("infos", "especes_LPSN.tsv"), sep="\t", index=False)
    (ctx.p("infos", "especes_focales.txt")).write_text("\n".join(focal))
    log.info(f"[LPSN] {len(df)} espèces retenues (noms corrects) -> 00_Infos/especes_LPSN.tsv")


# =====================================================================
#  ÉTAPE 2 : génomes des souches types (NCBI Datasets)
# =====================================================================

LEVEL_RANK = {"Complete Genome": 4, "Chromosome": 3, "Scaffold": 2, "Contig": 1}


def ncbi_type_reports(ctx, taxon):
    reps, token = [], None
    while True:
        params = {"filters.type_material_only": "true", "page_size": 1000,
                  "filters.assembly_version": "current"}
        if token:
            params["page_token"] = token
        hdr = {"api-key": ctx.api_key} if ctx.api_key else {}
        r = http_get(ctx, f"{NCBI_DS}/genome/taxon/{requests.utils.quote(taxon)}/dataset_report",
                     params=params, headers=hdr)
        if r.status_code != 200:
            log.warning(f"  NCBI Datasets : HTTP {r.status_code} pour {taxon}")
            break
        js = r.json()
        reps += js.get("reports", [])
        token = js.get("next_page_token")
        if not token:
            break
    return reps


def summarise_report(rep):
    ai, st = rep.get("assembly_info", {}), rep.get("assembly_stats", {})
    ann = rep.get("annotation_info", {}).get("stats", {}).get("gene_counts", {})
    ck = rep.get("checkm_info", {}) or {}
    org = rep.get("organism", {})
    strain = (org.get("infraspecific_names", {}) or {}).get("strain", "") or ai.get("biosample", {}).get("strain", "")
    name = org.get("organism_name", "")
    binom = " ".join(name.replace("[", "").replace("]", "").split()[:2])
    return {
        "assembly": rep.get("accession", ""),
        "paired": rep.get("paired_accession", ""),
        "organism_ncbi": name,
        "species_ncbi": binom,
        "strain": strain,
        "type_label": rep.get("type_material", {}).get("type_label", ""),
        "level": ai.get("assembly_level", ""),
        "atypical": "yes" if (ai.get("atypical", {}) or {}).get("is_atypical") else "",
        "size_bp": st.get("total_sequence_length", ""),
        "gc": st.get("gc_percent", ""),
        "contigs": st.get("number_of_contigs", ""),
        "n50": st.get("contig_n50", 0),
        "genes": ann.get("total", ""),
        "cds": ann.get("protein_coding", ""),
        "checkm_completeness": ck.get("completeness", ""),
        "checkm_contamination": ck.get("contamination", ""),
        "release": ai.get("release_date", ""),
        "biosample": ai.get("biosample", {}).get("accession", ""),
        "isolation_source": ai.get("biosample", {}).get("isolation_source", ""),
    }


def pick_best(cands):
    def key(c):
        try:
            cm = float(c["checkm_completeness"] or 0)
        except Exception:
            cm = 0
        return (c["atypical"] != "yes", c["type_label"] == "TYPE_MATERIAL", LEVEL_RANK.get(c["level"], 0),
                cm >= 95, int(c["n50"] or 0), c["assembly"].startswith("GCA"))
    return sorted(cands, key=key, reverse=True)[0]


def download_assembly(ctx, acc, out_fasta):
    if out_fasta.exists() and out_fasta.stat().st_size > 1000:
        return True
    url = f"{NCBI_DS}/genome/accession/{acc}/download"
    hdr = {"api-key": ctx.api_key} if ctx.api_key else {}
    r = http_get(ctx, url, params={"include_annotation_type": "GENOME_FASTA"}, headers=hdr, timeout=600)
    if r.status_code != 200:
        log.warning(f"  téléchargement {acc} : HTTP {r.status_code}")
        return False
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        fna = [n for n in z.namelist() if n.endswith((".fna", ".fasta", ".fa"))]
        if not fna:
            return False
        with open(out_fasta, "wb") as fo:
            for n in fna:
                fo.write(z.read(n))
    return True


def choose_outgroup(ctx, sp):
    og = ctx.cfg.get("outgroup", "auto")
    if isinstance(og, dict) and og.get("assembly"):
        return og
    gi = pd.read_csv(ctx.p("infos", "genres_LPSN.tsv"), sep="\t", dtype=str).fillna("")
    genera = set(gi["genus"])
    for _, g in gi.iterrows():
        if not g["parent_slug"]:
            continue
        log.info(f"[Outgroup] recherche dans {g['parent_kind']} {g['parent_slug']}")
        page = http_get(ctx, f"{LPSN}/{g['parent_kind']}/{g['parent_slug']}").text
        cands = [r for r in lpsn_child_table(page) if r["kind"] == "genus"
                 and "correct name" in r["taxonomic_status"] and r["slug"].capitalize() not in genera]
        if not cands and g["parent_kind"] == "family":  # remonter à l'ordre
            m = re.search(r'Parent taxon:</b>\s*<a href="/order/([a-z0-9\-]+)"', page)
            if m:
                op = http_get(ctx, f"{LPSN}/order/{m.group(1)}").text
                fams = [r for r in lpsn_child_table(op) if r["kind"] == "family" and r["slug"] != g["parent_slug"]
                        and "correct name" in r["taxonomic_status"]]
                for f in fams[:3]:
                    fp = http_get(ctx, f"{LPSN}/family/{f['slug']}").text
                    cands += [r for r in lpsn_child_table(fp) if r["kind"] == "genus" and "correct name" in r["taxonomic_status"]]
        for c in cands[:8]:
            gp = http_get(ctx, f"{LPSN}/genus/{c['slug']}").text
            ts = re.search(r'Type species:</b>\s*<a href="/species/([a-z0-9\-]+)"', gp)
            if not ts:
                continue
            rec = lpsn_species_record(ctx, ts.group(1))
            reps = [summarise_report(r) for r in ncbi_type_reports(ctx, rec["species"])]
            reps = [r for r in reps if r["species_ncbi"] == rec["species"]]
            if reps:
                b = pick_best(reps)
                log.info(f"[Outgroup] {rec['species']} {b['strain']} ({b['assembly']})")
                return {"name": rec["species"], "strain": b["strain"], "assembly": b["assembly"],
                        "accession_16S": rec["acc_16S"], "authority": rec["authority"]}
        break
    log.warning("[Outgroup] aucun groupe externe trouvé automatiquement : indiquez-le dans config.yaml")
    return None


def genome_id_from_path(p):
    """« Genre_espece_GCA_000123456.1.fasta » -> « Genre_espece »."""
    return re.sub(r"_GC[AF]_\d+(?:\.\d+)?$", "", Path(p).stem)


def genome_file(ctx, gid):
    """Fichier FASTA d'un génome : 01_Genomes/<id>_<GCA…>.fasta (ou <id>.fasta pour vos génomes)."""
    d = ctx.d["genomes"]
    hits = sorted(d.glob(f"{gid}_GC[AF]_*.fasta"))
    hits = [h for h in hits if genome_id_from_path(h) == gid]
    return hits[0] if hits else d / f"{gid}.fasta"


def genome_target(ctx, gid, acc):
    acc = str(acc or "")
    return ctx.d["genomes"] / (f"{gid}_{acc}.fasta" if re.match(r"^GC[AF]_\d+", acc) else f"{gid}.fasta")


def migrate_genome_names(ctx):
    """Renomme les anciens 01_Genomes/<id>.fasta en <id>_<numéro d'accession>.fasta."""
    f = ctx.p("infos", "genomes_selectionnes.tsv")
    if not f.exists():
        return
    for _, r in pd.read_csv(f, sep="\t", dtype=str).fillna("").iterrows():
        old, new = ctx.d["genomes"] / f"{r['id']}.fasta", genome_target(ctx, r["id"], r["assembly"])
        if old.exists() and old != new and not new.exists():
            old.rename(new)


def user_genome_dir(ctx):
    d = Path(ctx.cfg.get("user_genomes_dir", "mes_genomes")).expanduser()
    if not d.is_absolute():
        d = Path(__file__).resolve().parent / d
    d.mkdir(parents=True, exist_ok=True)
    return d


def user_genome_files(ctx):
    d = user_genome_dir(ctx)
    return sorted(f for f in d.iterdir() if f.is_file() and
                  re.search(r"\.(fasta|fa|fna|fas)(\.gz)?$", f.name, flags=re.I) and not is_sanger_file(f))


def is_sanger_file(f):
    """« …_16S.fasta » déposé dans mes_genomes = séquence 16S Sanger (pas un génome)."""
    return bool(re.search(r"[_\-\s]16S(?:[_\-\s]?rRNA)?(?:[_\-\s]?Sanger)?\.(fasta|fa|fna|fas|seq|txt)$", Path(f).name, re.I))


OUTGROUP_PREFIX = re.compile(r"^(outgroup|og)[_\-\s]+", re.I)


def is_user_outgroup(f):
    """Fichier de mes_genomes commençant par OUTGROUP_ (ou OG_) = groupe externe fourni par l'utilisateur."""
    return bool(OUTGROUP_PREFIX.match(Path(f).name))


def user_outgroup_files(ctx):
    return [f for f in user_genome_files(ctx) if is_user_outgroup(f)]


def user_name_from_file(f):
    """« Deinococcus_sp_RS12.fasta » -> « Deinococcus sp. RS12 »."""
    stem = re.sub(r"\.(fasta|fa|fna|fas)(\.gz)?$", "", f.name, flags=re.I)
    words = [w for w in re.split(r"[_\s]+", stem) if w]
    words = ["sp." if w.lower() in ("sp", "sp.") else w for w in words]
    return " ".join(words)


def fasta_stats(f):
    lens, gc, at = [], 0, 0
    opener = gzip.open if str(f).endswith(".gz") else open
    with opener(f, "rt") as fh:
        for rec in SeqIO.parse(fh, "fasta"):
            sq = str(rec.seq).upper()
            lens.append(len(sq))
            gc += sq.count("G") + sq.count("C")
            at += sq.count("A") + sq.count("T")
    lens.sort(reverse=True)
    tot, acc, n50 = sum(lens), 0, 0
    for L in lens:
        acc += L
        if acc >= tot / 2:
            n50 = L
            break
    return {"size_bp": tot, "gc": round(100 * gc / max(gc + at, 1), 2), "contigs": len(lens), "n50": n50}


def add_user_genomes(ctx):
    """Ajoute au jeu de données les génomes déposés par l'utilisateur dans mes_genomes/."""
    files = user_genome_files(ctx)
    f_tab = ctx.p("infos", "genomes_selectionnes.tsv")
    if not f_tab.exists():
        return
    df = pd.read_csv(f_tab, sep="\t", dtype=str).fillna("")
    if "local" not in df.columns:
        df["local"] = ""
    df = df[(df["role"] != "user") & (df["local"] != "oui")]
    rows = []
    og_files = [f for f in files if is_user_outgroup(f)]
    if og_files:  # le groupe externe déposé remplace celui choisi automatiquement
        df = df[df["role"] != "outgroup"]
    for f in og_files:
        rest = OUTGROUP_PREFIX.sub("", f.name)
        m = re.search(r"(GC[AF])_(\d+(?:\.\d+)?)", rest)
        acc = f"{m.group(1)}_{m.group(2)}" if m else ""
        if m:
            rest = rest.replace(m.group(0), "")
        words = user_name_from_file(Path(re.sub(r"[_\-\s]+(\.(fasta|fa|fna|fas))", r"\1", rest, flags=re.I))).split()
        species = " ".join(words[:2]) if len(words) >= 2 else " ".join(words)
        strain = " ".join(words[2:])
        gid = safe_id(species)
        out = genome_target(ctx, gid, acc)
        if f.name.lower().endswith(".gz"):
            out.write_bytes(gzip.open(f).read())
        else:
            shutil.copy(f, out)
        st = fasta_stats(out)
        rows.append({"assembly": acc or f"(local genome: {f.name})", "species": species, "strain": strain,
                     "role": "outgroup", "local": "oui", "year": "9999", "authority": "", "acc_16S": "", "id": gid,
                     "label": f"{species} {strain_T(strain)}".strip(), "level": "",
                     **{k: str(v) for k, v in st.items()}})
        log.info(f"[Mes génomes] Groupe externe fourni : {species} {strain} ({st['size_bp'] / 1e6:.2f} Mb)")
    for f in files:
        if is_user_outgroup(f):
            continue
        name = user_name_from_file(f)
        gid = "USER_" + safe_id(name)
        out = genome_file(ctx, gid)
        if f.name.lower().endswith(".gz"):
            out.write_bytes(gzip.open(f).read())
        else:
            shutil.copy(f, out)
        st = fasta_stats(out)
        rows.append({"assembly": f"(local genome: {f.name})", "species": name, "strain": "", "role": "user", "local": "oui",
                     "year": "9999", "authority": "", "acc_16S": "", "id": gid, "label": name,
                     "level": "", **{k: str(v) for k, v in st.items()}})
        log.info(f"[Mes génomes] {name} ({st['contigs']} contigs, {st['size_bp'] / 1e6:.2f} Mb, G+C {st['gc']} %)")
    if rows:
        df = pd.concat([df, pd.DataFrame(rows)], ignore_index=True).fillna("")
    df.to_csv(f_tab, sep="\t", index=False)


def sanger_dir(ctx):
    d = user_genome_dir(ctx) / "16S_Sanger"
    d.mkdir(exist_ok=True)
    note = d / "A_LIRE.txt"
    if not note.exists():
        note.write_text("Déposez ici les séquences 16S obtenues par Sanger pour vos souches (une par fichier FASTA).\n"
                        "Donnez au fichier le même nom que le génome : Genre_sp_SOUCHE.fasta (ex. Deinococcus_sp_RS12.fasta).\n"
                        "Elles sont utilisées en priorité pour les arbres 16S ; sinon le 16S est extrait du génome\n"
                        "et le rapport 02_Sequences_16S_rRNA/16S_sequence_sources.tsv le précise.\n")
    return d


def sanger_sequences(ctx):
    """{id du génome : séquence Sanger} à partir de mes_genomes/16S_Sanger/."""
    out = {}
    extra = [f for f in user_genome_dir(ctx).iterdir() if f.is_file() and is_sanger_file(f)]
    for f in sorted(sanger_dir(ctx).iterdir()) + sorted(extra):
        if not re.search(r"\.(fasta|fa|fna|fas|seq|txt)$", f.name, re.I):
            continue
        try:
            recs = list(SeqIO.parse(f, "fasta"))
        except Exception:
            recs = []
        if not recs:
            continue
        name = user_name_from_file(Path(re.sub(r"\.(seq|txt)$", ".fasta", f.name, flags=re.I)))
        name = re.sub(r"\s+16S(\s?rRNA)?(\s?Sanger)?$", "", name, flags=re.I)
        out["USER_" + safe_id(name)] = max(recs, key=lambda x: len(x.seq))
    return out


def sanger_signature(ctx):
    fs = [f for f in sorted(sanger_dir(ctx).iterdir()) if f.name != "A_LIRE.txt"]
    fs += [f for f in sorted(user_genome_dir(ctx).iterdir()) if f.is_file() and is_sanger_file(f)]
    return ";".join(f"{f.name}:{f.stat().st_size}" for f in fs)


def user_signature(ctx):
    # « v2 » + rôle de chaque fichier : un groupe externe déposé avant cette version (alors lu comme
    # une souche ordinaire) déclenche bien la reprise des analyses avec le bon rôle
    fs = user_genome_files(ctx)
    return ("v2|" + ";".join(f"{'OG:' if is_user_outgroup(f) else ''}{f.name}:{f.stat().st_size}" for f in fs)) if fs else ""


def step_genomes(ctx):
    sp = ctx.species_table()
    if sp.empty:
        sys.exit("Lancez d'abord l'étape lpsn")
    reports = []
    for g in sorted(set(sp["genus"])):
        log.info(f"[NCBI] Assemblages « type material » de {g}")
        reports += [summarise_report(r) for r in ncbi_type_reports(ctx, g)]
    allrep = pd.DataFrame(reports)
    allrep.to_csv(ctx.p("infos", "NCBI_tous_assemblages_type.tsv"), sep="\t", index=False)
    rows, missing = [], []
    for _, s in sp.iterrows():
        cands = [r for r in reports if r["species_ncbi"] == s["species"]]
        if not cands:
            missing.append(s["species"])
            continue
        b = pick_best(cands)
        b = dict(b)
        b.update({"species": s["species"], "authority": s["authority"], "year": s["year"],
                  "acc_16S": s["acc_16S"], "lpsn_type_strains": s["type_strains"], "role": "ingroup"})
        rows.append(b)
    og = None
    if user_outgroup_files(ctx):
        log.info("[Outgroup] Groupe externe fourni dans mes_genomes : pas de recherche automatique")
    else:
        og = choose_outgroup(ctx, sp)
    if og:
        rows.append({"assembly": og["assembly"], "species": og["name"], "strain": og.get("strain", ""),
                     "authority": og.get("authority", ""), "acc_16S": og.get("accession_16S", ""),
                     "role": "outgroup", "year": "9999"})
    df = pd.DataFrame(rows)
    df["id"] = df["species"].map(safe_id)
    df["label"] = df.apply(lambda r: f"{r['species']} {strain_T(r['strain'])}".strip(), axis=1)
    # compléter les statistiques de l'outgroup si nécessaire
    for i, r in df.iterrows():
        if r["role"] == "outgroup" and not str(r.get("size_bp", "")):
            hdr = {"api-key": ctx.api_key} if ctx.api_key else {}
            js = http_get(ctx, f"{NCBI_DS}/genome/accession/{r['assembly']}/dataset_report", headers=hdr).json()
            if js.get("reports"):
                for k, v in summarise_report(js["reports"][0]).items():
                    if k not in ("species",) and (k not in df.columns or not str(df.at[i, k])):
                        df.at[i, k] = v
    log.info(f"[NCBI] {len(df[df.role == 'ingroup'])} espèces avec génome de souche type ; "
             f"{len(missing)} sans génome")
    pd.Series(missing, name="espece_sans_genome_type").to_csv(ctx.p("infos", "especes_sans_genome.tsv"),
                                                              sep="\t", index=False)
    ok = []
    for i, r in df.iterrows():
        f = genome_target(ctx, r["id"], r["assembly"])
        log.info(f"  [{i + 1}/{len(df)}] {r['label']} ({r['assembly']})")
        if download_assembly(ctx, r["assembly"], f):
            ok.append(i)
        time.sleep(0.35 if not ctx.api_key else 0.1)
    df = df.loc[ok]
    df.to_csv(ctx.p("infos", "genomes_selectionnes.tsv"), sep="\t", index=False)
    log.info(f"[NCBI] {len(df)} génomes dans 01_Genomes/")
    add_user_genomes(ctx)


# =====================================================================
#  ÉTAPE 3 : 16S rRNA
# =====================================================================

def efetch_fasta(ctx, accs):
    out = {}
    accs = [a for a in accs if a]
    for i in range(0, len(accs), 100):
        chunk = accs[i:i + 100]
        params = {"db": "nuccore", "id": ",".join(chunk), "rettype": "fasta", "retmode": "text",
                  "email": ctx.email, "tool": "taxogenomics"}
        if ctx.api_key:
            params["api_key"] = ctx.api_key
        r = http_get(ctx, f"{EUTILS}/efetch.fcgi", params=params)
        for rec in SeqIO.parse(io.StringIO(r.text), "fasta"):
            base = rec.id.split(".")[0]
            for a in chunk:
                if a.split(".")[0] == base:
                    out[a] = rec
        time.sleep(0.4)
    return out


def pair_identity(a, b):
    """Identité (%) sur les positions où les deux séquences sont présentes (alignement global)."""
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -5, -2
    al.target_end_gap_score = al.query_end_gap_score = 0
    aln = al.align(str(a).upper(), str(b).upper())[0]
    s1, s2 = aln[0], aln[1]
    pos = [(x, y) for x, y in zip(s1, s2) if x != "-" and y != "-"]
    if not pos:
        return float("nan"), 0, 0
    # retirer les gaps internes de longueur : compter comme différences
    first = next(i for i, (x, y) in enumerate(zip(s1, s2)) if x != "-" and y != "-")
    last = max(i for i, (x, y) in enumerate(zip(s1, s2)) if x != "-" and y != "-")
    cols = list(zip(s1[first:last + 1], s2[first:last + 1]))
    diff = sum(1 for x, y in cols if x != y and "N" not in (x, y))
    return 100.0 * (len(cols) - diff) / len(cols), len(cols), diff


def step_rrna16s(ctx):
    add_user_genomes(ctx)
    gt = ctx.genome_table()
    sp = ctx.species_table()
    dep_dir, ext_dir = ctx.p("rrna", "deposees_NCBI"), ctx.p("rrna", "extraites_des_genomes")
    dep_dir.mkdir(exist_ok=True)
    ext_dir.mkdir(exist_ok=True)
    # 1) séquences déposées (toutes les espèces LPSN + outgroup)
    accs = list(sp["acc_16S"]) + list(gt.loc[gt.role == "outgroup", "acc_16S"])
    log.info(f"[16S] Téléchargement de {len([a for a in accs if a])} séquences 16S déposées (NCBI)")
    seqs = efetch_fasta(ctx, accs)
    allsp = pd.concat([sp[["species", "acc_16S", "type_strains"]],
                       gt.loc[gt.role == "outgroup", ["species", "acc_16S"]]], ignore_index=True)
    with open(ctx.p("rrna", "16S_deposees_toutes_especes.fasta"), "w") as fo:
        for _, r in allsp.iterrows():
            rec = seqs.get(r["acc_16S"])
            if rec is None:
                continue
            rec2 = SeqRecord(rec.seq, id=safe_id(r["species"]), description=f"{r['species']} [{r['acc_16S']}]")
            SeqIO.write(rec2, dep_dir / f"{safe_id(r['species'])}.fasta", "fasta")
            SeqIO.write(rec2, fo, "fasta")
    # 1b) séquences Sanger de vos souches (mes_genomes/16S_Sanger)
    sanger = sanger_sequences(ctx)
    sdir = ctx.p("rrna", "Sanger_mes_souches")
    if sdir.exists():
        shutil.rmtree(sdir)
    sdir.mkdir()
    for gid, rec in sanger.items():
        if gid in set(gt["id"]):
            SeqIO.write(SeqRecord(rec.seq, id=gid, description="Sanger (user)"), sdir / f"{gid}.fasta", "fasta")
            log.info(f"[16S] Séquence Sanger utilisée pour {gid.replace('USER_', '')} ({len(rec.seq)} pb)")
        else:
            log.warning(f"[16S] Séquence Sanger {gid} sans génome correspondant dans mes_genomes (nom à vérifier)")
    # 2) extraction depuis les génomes (barrnap)
    barrnap = which("barrnap")
    rows = []
    for _, g in gt.iterrows():
        gf = genome_file(ctx, g['id'])
        outf = ext_dir / f"{g['id']}_16S.fasta"
        copies = []
        if barrnap and not outf.exists():
            gff = ext_dir / f"{g['id']}.gff"
            run(f"barrnap --kingdom bac --threads {ctx.threads} --quiet '{gf}' > '{gff}'",
                shell=True, check=False)
            # extraction à partir du GFF (indépendant de la version de barrnap)
            contigs = SeqIO.to_dict(SeqIO.parse(gf, "fasta"))
            for line in open(gff):
                f_ = line.rstrip("\n").split("\t")
                if len(f_) < 9 or "16S" not in f_[8]:
                    continue
                s = contigs[f_[0]].seq[int(f_[3]) - 1:int(f_[4])]
                if f_[6] == "-":
                    s = s.reverse_complement()
                copies.append(SeqRecord(s, id=f"{g['id']}_copie{len(copies) + 1}",
                                        description=f"{g['species']} {f_[0]}:{f_[3]}-{f_[4]}({f_[6]})"))
            SeqIO.write(copies, outf, "fasta")
        elif outf.exists():
            copies = list(SeqIO.parse(outf, "fasta"))
        dep = sanger.get(g["id"]) if g["id"] in sanger else seqs.get(g["acc_16S"])
        full = [c for c in copies if len(c.seq) >= 1300]
        ids = [pair_identity(c.seq, dep.seq) for c in (full or copies)] if dep is not None else []
        rows.append({
            "id": g["id"], "species": g["species"], "strain": g.get("strain", ""), "acc_16S": g["acc_16S"],
            "len_deposit": len(dep.seq) if dep is not None else "",
            "copies_in_genome": len(copies), "full_length_copies": len(full),
            "len_genome_copy_max": max((len(c.seq) for c in copies), default=""),
            "identity_min": f"{min(i[0] for i in ids):.2f}" if ids else "",
            "identity_max": f"{max(i[0] for i in ids):.2f}" if ids else "",
            "nt_diff_min": min(i[2] for i in ids) if ids else "",
            "nt_diff_max": max(i[2] for i in ids) if ids else "",
        })
    t = pd.DataFrame(rows)
    t.to_csv(ctx.p("rrna", "comparaison_16S_depot_vs_genome.tsv"), sep="\t", index=False)
    # 3) fichier pour les arbres : dépôt NCBI de préférence, sinon copie génomique la plus longue
    # priorité : Sanger (vos souches) > séquence déposée NCBI (souches types) > copie extraite du génome
    aset = ctx.genome_table()
    report = []
    with open(ctx.p("rrna", "16S_jeu_arbres.fasta"), "w") as fo:
        for _, g in aset.iterrows():
            dep = seqs.get(g["acc_16S"])
            if g["id"] in sanger:
                s, src, kind = sanger[g["id"]].seq, "Sanger sequence (this study)", "Sanger"
            elif dep is not None and len(dep.seq) >= 1200:
                s, src, kind = dep.seq, g["acc_16S"], "GenBank deposited sequence"
            else:
                cps = list(SeqIO.parse(ext_dir / f"{g['id']}_16S.fasta", "fasta")) if (ext_dir / f"{g['id']}_16S.fasta").exists() else []
                if not cps:
                    log.warning(f"  pas de 16S pour {g['species']}")
                    report.append({"Strain": g["label"], "Role": g["role"], "16S source used for trees": "none (excluded from 16S trees)",
                                   "Accession / origin": "", "Length (bp)": "", "Note": "no 16S rRNA gene sequence available"})
                    continue
                c = max(cps, key=lambda x: len(x.seq))
                s, src, kind = c.seq, f"{g['assembly']} (genome)", "Extracted from the genome assembly (barrnap)"
            note = ""
            if kind.startswith("Extracted"):
                note = ("no Sanger sequence supplied: 16S extracted from the genome" if g["role"] == "user" else
                        (f"deposited sequence {g['acc_16S']} too short or unavailable" if g["acc_16S"] else "no deposited 16S sequence"))
                log.warning(f"[16S] {g['label']} : 16S extrait du génome ({note})")
            report.append({"Strain": g["label"], "Role": g["role"], "16S source used for trees": kind,
                           "Accession / origin": src, "Length (bp)": len(s), "Note": note})
            SeqIO.write(SeqRecord(s, id=g["id"], description=src), fo, "fasta")
    pd.DataFrame(report).to_csv(ctx.p("rrna", "16S_sequence_sources.tsv"), sep="\t", index=False)
    n_ext = sum(1 for r in report if str(r["16S source used for trees"]).startswith("Extracted"))
    if n_ext:
        log.warning(f"[16S] {n_ext} séquence(s) 16S extraite(s) des génomes : voir 02_Sequences_16S_rRNA/16S_sequence_sources.tsv")
    log.info("[16S] -> 02_Sequences_16S_rRNA/")


# =====================================================================
#  ÉTAPE 4 : articles
# =====================================================================

def epmc_search(ctx, query, maxn=200):
    out, cursor = [], "*"
    while len(out) < maxn:
        r = http_get(ctx, EPMC, params={"query": query, "format": "json", "pageSize": 100,
                                        "resultType": "core", "cursorMark": cursor})
        js = r.json()
        res = js.get("resultList", {}).get("result", [])
        out += res
        nxt = js.get("nextCursorMark")
        if not res or not nxt or nxt == cursor:
            break
        cursor = nxt
    return out[:maxn]


def pdf_urls(ctx, rec):
    urls = []
    for u in (rec.get("fullTextUrlList", {}) or {}).get("fullTextUrl", []):
        if u.get("documentStyle") == "pdf" and u.get("availabilityCode") in ("OA", "F", "S"):
            urls.append(u.get("url"))
    if rec.get("pmcid"):
        urls.append(f"https://europepmc.org/articles/{rec['pmcid']}?pdf=render")
    doi = rec.get("doi")
    if doi and ctx.email:
        try:
            u = http_get(ctx, f"https://api.unpaywall.org/v2/{doi}", params={"email": ctx.email}, tries=2).json()
            for loc in [u.get("best_oa_location")] + (u.get("oa_locations") or []):
                if loc and loc.get("url_for_pdf"):
                    urls.append(loc["url_for_pdf"])
        except Exception:
            pass
    return [u for u in dict.fromkeys(urls) if u]


def epmc_meta(r):
    """Métadonnées bibliographiques normalisées (anglais) d'un enregistrement Europe PMC."""
    ji = r.get("journalInfo") or {}
    j = ji.get("journal") or {}
    names = []
    for a in ((r.get("authorList") or {}).get("author") or []):
        if a.get("lastName"):
            names.append(f"{a['lastName']} {a.get('initials', '')}".strip())
        elif a.get("collectiveName"):
            names.append(a["collectiveName"])
    if not names and r.get("authorString"):
        names = [x.strip().rstrip(".") for x in r["authorString"].split(",") if x.strip()]
    abbr = j.get("medlineAbbreviation") or (j.get("isoabbreviation") or "").replace(".", "") or j.get("title", "")
    return {"title": clean_html(r.get("title", "")).rstrip("."), "authors": "; ".join(names),
            "journal": j.get("title", "") or (r.get("bookOrReportDetails") or {}).get("publisher", ""),
            "journal_abbrev": abbr, "year": str(r.get("pubYear") or ji.get("yearOfPublication") or ""),
            "volume": str(ji.get("volume") or ""), "issue": str(ji.get("issue") or ""),
            "pages": str(r.get("pageInfo") or ""), "doi": r.get("doi", "") or "", "pmid": r.get("pmid", "") or "",
            "pmcid": r.get("pmcid", "") or "", "open_access": r.get("isOpenAccess", "") or "",
            "abstract": clean_html(r.get("abstractText", "") or "")}


def format_reference(m):
    """Référence au format du modèle IJSEM : 5 auteurs puis et al. Titre. Revue Année;Vol:pages."""
    au = [a for a in str(m.get("authors", "")).split("; ") if a]
    a_txt = ", ".join(au[:5]) + (", et al" if len(au) > 5 else "")
    a_txt = (a_txt.rstrip(".") + ".") if a_txt else "Anonymous."
    pages = str(m.get("pages", "") or "").replace("-", "–")
    vol = str(m.get("volume", "") or "")
    vol = "" if vol in ("nan", "None") else re.sub(r"\s*(Pt|Part|Suppl)\b.*$", "", vol)
    pages = "" if pages in ("nan", "None") else pages
    tail = f"{m.get('journal_abbrev') or m.get('journal', '')} {m.get('year', '')}".strip()
    tail += (f";{vol}" if vol else "") + (f":{pages}" if pages else "")
    return f"{a_txt} {str(m.get('title', '')).rstrip('.')}. {tail}."


def lpsn_citation_fix(c):
    """Citation LPSN brute -> format du modèle (revue sans points, Vol:pages)."""
    c = re.sub(r"\s+", " ", c).strip()
    c = re.sub(r"(\d{4});\s*(\w+)\s*:\s*([\w\-–]+)", lambda m: f"{m.group(1)};{m.group(2)}:{m.group(3).replace('-', '–')}", c)
    return re.sub(r"\b([A-Z][a-z]{0,10})\.(?=\s)", r"\1", c)


PDF_TEXT_MAX_PAGES = 12


def pdf_text(pdf, cache):
    if cache.exists():
        return cache.read_text(errors="ignore")
    try:
        from pypdf import PdfReader
        rd = PdfReader(str(pdf))
        txt = "\n".join((pg.extract_text() or "") for pg in rd.pages[:PDF_TEXT_MAX_PAGES])
    except Exception:
        txt = ""
    cache.write_text(txt)
    return txt


_NUM = r"(\d{1,3}(?:[.,]\d+)?)"
_DASH = r"\s*(?:–|-|—|−|to|and)\s*"
POLAR_LIPIDS = ["diphosphatidylglycerol", "phosphatidylglycerol", "phosphatidylethanolamine", "phosphatidylinositol mannosides",
                "phosphatidylinositol", "phosphatidylcholine", "phosphatidylserine", "phosphatidylmethylethanolamine",
                "glycolipid", "phospholipid", "aminolipid", "aminophospholipid", "phosphoglycolipid", "lipid"]


def _rng(t, pat, unit_pat, opt_pat):
    m = re.search(pat, t, re.I | re.S)
    if not m:
        return ""
    out = f"{m.group(1).replace(',', '.')}–{m.group(2).replace(',', '.')}"
    w = t[m.end(): m.end() + 70]
    o = re.search(opt_pat, w, re.I)
    if o:
        out += f" (optimum {o.group(1).replace(',', '.')}" + (f"–{o.group(2)}" if o.lastindex and o.lastindex > 1 and o.group(2) else "") + ")"
    return out


def extract_traits(text, title=""):
    """Extraction automatique (à vérifier) des caractères décrits dans un article de description d'espèce."""
    t = re.sub(r"\s+", " ", text.replace("\u00b0 C", "°C").replace("º", "°"))
    t = re.sub(r"(\d)\s*(?:°|o)\s*C\b", r"\1 °C", t)
    tr = {}
    m = re.search(r"isolated from (.+)$", title, re.I) or re.search(r"isolated from ([^.;]{3,90})", t, re.I)
    tr["Isolation source"] = m.group(1).strip(" .") if m else ""
    m = re.search(r"Gram[-\s]?(?:stain[-\s]?)?(?:reaction[-\s]?)?(positive|negative|variable)", t, re.I)
    tr["Gram stain"] = m.group(1).lower() if m else ""
    shapes = [(r"\brod[-\s]shaped|\brods\b", "rods"), (r"\bcocci\b|\bcoccoid|\bcoccus\b", "cocci"),
              (r"\bcoryneform", "coryneform"), (r"mycel", "mycelium"), (r"\bspiral", "spiral")]
    tr["Cell morphology"] = ", ".join(dict.fromkeys(v for p, v in shapes if re.search(p, t, re.I)))
    tr["Motility"] = "non-motile" if re.search(r"\bnon-?\s?motile\b|\bimmotile\b", t, re.I) else ("motile" if re.search(r"\bmotile\b", t, re.I) else "")
    m = re.search(r"\b(strictly aerobic|obligately aerobic|facultatively anaerobic|strictly anaerobic|microaerophilic|aerobic|anaerobic)\b", t, re.I)
    tr["Oxygen requirement"] = m.group(1).lower() if m else ""
    m = re.search(r"colon(?:y|ies)[^.]{0,60}?\b(yellow(?:ish)?|white|whitish|cream|creamy|orange|pink|red|beige|grey|gray|brown|translucent|ivory)\b", t, re.I)
    tr["Colony colour"] = m.group(1).lower() if m else ""
    for enz in ("catalase", "oxidase"):
        m = re.search(rf"\b{enz}[-\s](positive|negative)", t, re.I) or re.search(rf"\b(positive|negative) for {enz}", t, re.I)
        tr[enz.capitalize()] = ("+" if m.group(1).lower() == "positive" else "−") if m else ""
    tr["Temperature range (°C)"] = _rng(t, r"(?:grow\w*|growth)[^.]{0,90}?" + _NUM + _DASH + _NUM + r"\s*°C",
                                      "°C", r"optim\w*[^.;)]{0,25}?" + _NUM + r"(?:" + _DASH + _NUM + r")?\s*°C")
    tr["pH range"] = _rng(t, r"pH(?:\s*values?\s*(?:of|between))?\s*" + _NUM + _DASH + r"(?:pH\s*)?" + _NUM,
                          "", r"optim\w*[^.;)]{0,20}?pH\s*" + _NUM + r"(?:" + _DASH + _NUM + r")?")
    tr["NaCl range (%, w/v)"] = (_rng(t, _NUM + _DASH + _NUM + r"\s*%\s*(?:\(w/v\)\s*)?NaCl", "", r"optim\w*[^.;)]{0,20}?" + _NUM + r"(?:" + _DASH + _NUM + r")?\s*%")
                                 or _rng(t, r"NaCl[^.]{0,50}?" + _NUM + _DASH + _NUM + r"\s*%", "", r"optim\w*[^.;)]{0,20}?" + _NUM + r"(?:" + _DASH + _NUM + r")?\s*%"))
    mk = re.findall(r"MK-\s?\d{1,2}(?:\s?\(H\s?\d{1,2}\))?", t)
    tr["Menaquinones"] = ", ".join(dict.fromkeys(re.sub(r"\s", "", x).replace("(H", "(H") for x in mk))[:80]
    fa_sent = [x for x in re.split(r"(?<=[.;])\s", t) if re.search(r"fatty acid", x, re.I)]
    fa_sent = [x for x in fa_sent if re.search(r"major|predominant|principal|main", x, re.I)] or fa_sent
    fas = []
    for x in fa_sent[:2]:
        for f in re.findall(r"(?:(?:iso|anteiso)[-\s]?)?C\s?\d{1,2}\s?:\s?\d(?:\s?ω\s?\d+\s?[ct])?(?:\s?(?:2-OH|3-OH|10-methyl|cyclo|DMA|alcohol|aldehyde))?|summed feature \d+(?:\s?\([^)]{0,40}\))?", x, re.I):
            f = re.sub(r"\s*:\s*", ":", f)
            f = re.sub(r"^(iso|anteiso)\s+", r"\1-", f, flags=re.I)
            f = re.sub(r"C\s+(\d)", r"C\1", f)
            fas.append(f)
    tr["Major fatty acids"] = ", ".join(list(dict.fromkeys(fas))[:6])
    pl_sent = " ".join(x for x in re.split(r"(?<=[.;])\s", t) if re.search(r"polar lipid", x, re.I))[:600]
    found = []
    for pl in POLAR_LIPIDS:
        if pl == "lipid" and found:
            continue
        if re.search(rf"(?<![a-z]){pl}s?\b", pl_sent, re.I):
            found.append(pl)
    tr["Polar lipids"] = ", ".join(x for x in found if x != "lipid")
    m = re.search(r"\b(meso|LL|L,L|ll)[-\s]?(?:2,\s?6-)?diaminopimelic", t)
    dap = (("meso-" if m.group(1).lower() == "meso" else "LL-") + "diaminopimelic acid") if m else ""
    if not dap:
        m = re.search(r"(?:peptidoglycan|cell[-\s]wall)[^.]{0,80}?\b(lysine|ornithine|L-lysine|L-ornithine|2,4-diaminobutyric acid)", t, re.I)
        dap = m.group(1) if m else ""
    pg = re.search(r"\b(?:peptidoglycan type|type)\s+(A[1-4]\s?[αβγδ]|B[12]\s?[αβγδ])", t)
    tr["Cell-wall diamino acid"] = dap + (f" (peptidoglycan type {pg.group(1).replace(' ', '')})" if pg else "")
    m = re.search(r"G\s?\+\s?C content[^.]{0,90}?" + _NUM + r"\s*(?:±\s*[\d.]+\s*)?(?:mol\s?%|%)", t, re.I)
    try:
        gc = float(m.group(1).replace(",", ".")) if m else None
        tr["G+C content (mol%)"] = f"{gc:.1f}" if gc and 20 <= gc <= 80 else ""
    except ValueError:
        tr["G+C content (mol%)"] = ""
    return tr


def description_section(text, epithet):
    m = re.search(r"Description of\s+(?:[A-Z][a-z]+\s+)?" + re.escape(epithet), text)
    return text[m.start(): m.start() + 4000] if m else ""


def step_articles(ctx):
    sp = ctx.species_table()
    maxn = int(ctx.cfg.get("max_articles", 400))
    recs, keyof = {}, {}

    def key_of(r):
        return (r.get("doi") or r.get("pmid") or r.get("id") or "").lower()

    def add(lst, why):
        ks = []
        for r in lst:
            k = key_of(r)
            if not k:
                continue
            if k not in recs:
                r["_raison"] = why
                recs[k] = r
            ks.append(k)
        return ks

    log.info("[Articles] Descriptions originales (DOI LPSN) et publications du genre")
    desc = {}
    for _, s in sp.iterrows():
        if s["publication_doi"]:
            ks = add(epmc_search(ctx, f'DOI:"{s["publication_doi"]}"', 1), f"LPSN publication of {s['species']}")
            if ks:
                desc.setdefault(s["species"], ks[0])
    gfile = ctx.p("infos", "genres_LPSN.tsv")
    genus_refs = []
    if gfile.exists():
        for _, gi in pd.read_csv(gfile, sep="\t", dtype=str).fillna("").iterrows():
            if gi.get("valid_publication_doi"):
                ks = add(epmc_search(ctx, f'DOI:"{gi["valid_publication_doi"]}"', 1), f"proposal of the genus {gi['genus']}")
                genus_refs.append({"genus": gi["genus"], "kind": "proposal", "key": ks[0] if ks else "",
                                   "citation": gi.get("valid_publication", ""), "who": gi.get("genus_full", "")})
            for e in json.loads(gi.get("emendations") or "[]"):
                ks = add(epmc_search(ctx, f'DOI:"{e["doi"]}"', 1), f"emendation of the genus {gi['genus']}") if e.get("doi") else []
                genus_refs.append({"genus": gi["genus"], "kind": "emendation", "key": ks[0] if ks else "",
                                   "citation": e.get("citation", ""), "who": e.get("who", "")})
    log.info("[Articles] Recherche des descriptions originales (sp. nov.) par épithète")
    for _, s in sp.iterrows():
        ep = s["species"].split()[1] if len(s["species"].split()) > 1 else ""
        if not ep:
            continue
        genera = {s["species"].split()[0]} | set(re.findall(rf"\b([A-Z][a-z]+) {re.escape(ep)}\b[^;]*?homotypic synonym",
                                                            str(s.get("lpsn_synonyms", ""))))
        auth = str(s.get("authority", ""))
        yr = re.search(r"\((?:ex )?[^)]*?(\d{4})\)", auth) or re.search(r"(\d{4})", auth)
        yr = int(yr.group(1)) if yr else None
        first = re.match(r"\(?(?:ex\s+)?([A-Z][\w'\-]+)", auth.replace("(ex ", "("))
        gq = " OR ".join(f'TITLE:"{x}"' for x in sorted(genera))
        res = epmc_search(ctx, f'TITLE:"{ep}" AND TITLE:"sp. nov." AND ({gq})', 25)
        res = [r for r in res
               if re.search(rf"\b({'|'.join(map(re.escape, genera))}) {re.escape(ep)}\b[^.]{{0,40}}sp\. nov", r.get("title", ""), re.I)
               and (yr is None or abs(int(r.get("pubYear") or 0) - yr) <= 1)
               and (not first or first.group(1).lower() in (r.get("authorString", "") or "").lower())]
        if res:
            res.sort(key=lambda r: str(r.get("pubYear", "9999")))
            ks = add(res[:1], f"original description of {s['species']}")
            if ks and s["species"] not in desc:
                desc[s["species"]] = ks[0]
            elif ks:  # basionyme plus ancien que la publication LPSN (comb. nov.)
                desc[s["species"] + "|original"] = ks[0]
        time.sleep(0.1)
    scope = str(ctx.cfg.get("articles_scope", "descriptions")).lower()
    if scope == "all":  # ancien comportement : tous les articles citant les espèces
        log.info("[Articles] Recherche Europe PMC par nom d'espèce")
        for _, s in sp.iterrows():
            if len(recs) >= maxn:
                break
            add(epmc_search(ctx, f'"{s["species"]}"', 25), f"mentions {s['species']}")
        for g in sorted(set(sp["genus"])):
            q = (f'TITLE:"{g}" AND (TITLE:"sp. nov." OR TITLE:"reclassification" OR TITLE:"synonym" '
                 f'OR TITLE:"phylogenomic" OR TITLE:"genome" OR TITLE:"taxonomy")')
            add(epmc_search(ctx, q, max(0, maxn - len(recs))), f"taxonomy of the genus {g}")
    else:  # par défaut : seulement les articles décrivant des espèces nouvelles (sp. nov.)
        log.info("[Articles] Autres descriptions d'espèces nouvelles du genre (sp. nov.)")
        for g in sorted(set(sp["genus"])):
            res = epmc_search(ctx, f'TITLE:"{g}" AND TITLE:"sp. nov."', maxn)
            add([r for r in res if re.search(r"sp\. nov", r.get("title", ""), re.I)], f"description of novel species ({g})")
    rows = []
    for k, r in recs.items():
        m = epmc_meta(r)
        m.update({"key": k, "reason": r.get("_raison", ""), "pdf": "", "_rec": r})
        m["reference"] = format_reference(m)
        rows.append(m)
    pdfdir = ctx.p("articles", "PDF")
    pdfdir.mkdir(exist_ok=True)
    if ctx.cfg.get("download_open_access_pdf", True):
        log.info(f"[Articles] Téléchargement des PDF en accès libre ({len(rows)} références)")
        for i, row in enumerate(rows, 1):
            first = row["authors"].split("; ")[0] if row["authors"] else ""
            name = re.sub(r"[^A-Za-z0-9]+", "_", f"{row['year']}_{first[:30]}_{row['title'][:60]}").strip("_") + ".pdf"
            f = pdfdir / name
            if f.exists():
                row["pdf"] = name
                continue
            for u in pdf_urls(ctx, row["_rec"]):
                try:
                    rr = ctx.sess.get(u, timeout=60)
                    if rr.status_code == 200 and rr.content[:4] == b"%PDF":
                        f.write_bytes(rr.content)
                        row["pdf"] = name
                        break
                except Exception:
                    continue
            if i % 25 == 0:
                log.info(f"    {i}/{len(rows)}")
    df = pd.DataFrame(rows).drop(columns=["_rec"])
    df = df.sort_values("year", ascending=False)
    keep_pdf = set(df["pdf"]) - {""}
    old = [f for f in pdfdir.glob("*.pdf") if f.name not in keep_pdf]
    if old:  # PDF d'anciennes recherches (articles qui ne décrivent pas d'espèce) : mis à part
        od = ctx.p("articles", "PDF_other_articles")
        od.mkdir(exist_ok=True)
        for f in old:
            try:
                f.replace(od / f.name)
            except OSError:
                pass
        log.info(f"[Articles] {len(old)} ancien(s) PDF hors descriptions déplacé(s) dans 03_Articles/PDF_other_articles")
    cols = ["key", "reference", "title", "authors", "journal", "journal_abbrev", "year", "volume", "issue", "pages",
            "doi", "pmid", "pmcid", "open_access", "reason", "pdf", "abstract"]
    df = df[cols]
    df.to_csv(ctx.p("articles", "bibliography.tsv"), sep="\t", index=False)
    df[df["pdf"] == ""].drop(columns=["abstract"]).to_csv(ctx.p("articles", "articles_without_open_access_PDF.tsv"), sep="\t", index=False)
    with open(ctx.p("articles", "references.bib"), "w") as fo:
        for i, r in df.reset_index(drop=True).iterrows():
            first = (r["authors"].split(" ")[0] if r["authors"] else "ref")
            key = re.sub(r"\W", "", first) + str(r["year"]) + str(i)
            fo.write(f"@article{{{key},\n  title={{{r['title']}}},\n  author={{{r['authors'].replace('; ', ' and ')}}},\n"
                     f"  journal={{{r['journal']}}},\n  year={{{r['year']}}},\n  volume={{{r['volume']}}},\n"
                     f"  pages={{{r['pages']}}},\n  doi={{{r['doi']}}},\n  pmid={{{r['pmid']}}}\n}}\n\n")
    # descriptions originales -> caractères (extraction automatique, à vérifier)
    tdir = ctx.p("articles", "text")
    tdir.mkdir(exist_ok=True)
    bykey = df.set_index("key")
    trows, drows = [], []
    for _, s in sp.iterrows():
        ks = [desc.get(s["species"] + "|original"), desc.get(s["species"])]
        ks = [k for k in ks if k and k in bykey.index]
        if not ks:
            drows.append({"species": s["species"], "key": "", "reference": "", "source": ""})
            continue
        r0 = bykey.loc[ks[0]]
        ep = s["species"].split()[1]
        texts, src = [], []
        for k in ks:
            r = bykey.loc[k]
            if r["pdf"]:
                full = pdf_text(pdfdir / r["pdf"], tdir / (Path(r["pdf"]).stem + ".txt"))
                sec = description_section(full, ep)
                if sec:
                    texts.append(sec)
                    src.append("PDF (species description)")
            if r["abstract"]:
                texts.append(r["abstract"])
                src.append("abstract")
        tr = extract_traits(" ".join(texts), r0["title"])
        trows.append({"Species": s["species"], "Type strain": strain_T(str(s.get("type_strains", "")).split(";")[0].strip()) if s.get("type_strains") else "",
                      "Reference key": ks[0], "Reference": r0["reference"], "Text used": " + ".join(dict.fromkeys(src)), **tr})
        drows.append({"species": s["species"], "key": ks[0], "reference": r0["reference"], "source": " + ".join(dict.fromkeys(src))})
    pd.DataFrame(drows).to_csv(ctx.p("articles", "species_descriptions.tsv"), sep="\t", index=False)
    pd.DataFrame(genus_refs).to_csv(ctx.p("articles", "genus_publications.tsv"), sep="\t", index=False)
    lt = pd.DataFrame(trows)
    with pd.ExcelWriter(ctx.p("articles", "Literature_traits.xlsx")) as xw:
        lt.to_excel(xw, sheet_name="Traits", index=False)
        pd.DataFrame({"Note": ["Values were extracted automatically from the abstracts and open-access PDFs of the original "
                               "species descriptions (text mining). They MUST be checked against the original articles "
                               "before use in a manuscript."]}).to_excel(xw, sheet_name="README", index=False)
    log.info(f"[Articles] {len(df)} références, {int((df['pdf'] != '').sum())} PDF libres, "
             f"{len(lt)} descriptions originales analysées -> 03_Articles/")


# =====================================================================
#  ÉTAPE 5 : ANI / AAI / heatmap / paires candidates
# =====================================================================

def run_fastani(ctx, queries, refs, out):
    ql, rl = out.with_suffix(".ql"), out.with_suffix(".rl")
    ql.write_text("\n".join(str(q) for q in queries) + "\n")
    rl.write_text("\n".join(str(r) for r in refs) + "\n")
    run(["fastANI", "--ql", ql, "--rl", rl, "-o", out, "-t", str(ctx.threads)],
        log_file=ctx.p("ogri", "fastani.log"))
    res = {}
    if out.exists():
        for line in open(out):
            q, r, ani, *_ = line.split("\t")
            res[(genome_id_from_path(q), genome_id_from_path(r))] = float(ani)
    return res


def run_fastaai(ctx, ids):
    gdir = ctx.p("ogri", "fastaai_genomes")
    if gdir.exists():
        shutil.rmtree(gdir)
    gdir.mkdir()
    for i in ids:
        src = genome_file(ctx, i)
        try:
            os.symlink(src, gdir / f"{i}.fasta")
        except OSError:
            shutil.copy(src, gdir / f"{i}.fasta")
    outdir = ctx.p("ogri", "fastaai")
    if outdir.exists():
        shutil.rmtree(outdir)
    exe = which("fastaai", "FastAAI")
    if not exe:
        log.warning("  FastAAI introuvable : AAI non calculée")
        return {}
    run([exe, "aai_index", "-g", gdir, "-o", outdir, "--threads", str(ctx.threads), "--output_style", "tsv"],
        log_file=ctx.p("ogri", "fastaai.log"))
    res = {}
    for f in outdir.rglob("*"):
        if f.is_file() and f.suffix in (".txt", ".tsv") and "results" in str(f.parent).lower() or (f.is_file() and f.name.endswith("_results.txt")):
            for line in open(f):
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                q, t = Path(parts[0]).stem, Path(parts[1]).stem
                # format tsv : query target avg_jacc_sim jacc_SD num_shared_SCPs poss_shared_SCPs AAI_estimate
                try:
                    aai = float(parts[-1])
                except ValueError:
                    aai = parts[-1]
                    if isinstance(aai, str) and aai.startswith(">"):
                        aai = "HIGH"
                    elif isinstance(aai, str) and aai.startswith("<"):
                        aai = float("nan")
                    else:
                        continue
                res[(re.sub(r"\.fasta$", "", q), re.sub(r"\.fasta$", "", t))] = aai
    return res


def exact_aai(ctx, a, b):
    """AAI classique (Konstantinidis & Tiedje 2005) par meilleurs hits réciproques DIAMOND
    (identité >= 30 %, couverture >= 70 %). Utilisée quand FastAAI renvoie « >90% »."""
    pdir = ctx.p("ogri", "fastaai", "predicted_proteins")
    wd = ctx.p("ogri", "aai_exacte")
    wd.mkdir(exist_ok=True)

    def prot(i):
        for f in pdir.glob(f"{i}.fasta*"):
            if f.suffix == ".gz":
                out = wd / f"{i}.faa"
                if not out.exists():
                    out.write_bytes(gzip.open(f).read())
                return out
            return f
        out = wd / f"{i}.faa"
        if not out.exists():
            run(["prodigal", "-i", genome_file(ctx, i), "-a", out, "-q", "-o", os.devnull])
        return out

    def best(q, t):
        db = wd / (Path(t).stem + ".dmnd")
        if not db.exists():
            run(["diamond", "makedb", "--in", t, "-d", db, "--quiet"])
        out = wd / f"{Path(q).stem}__{Path(t).stem}.tsv"
        if not out.exists():
            run(["diamond", "blastp", "-q", q, "-d", db, "-o", out, "--quiet", "--max-target-seqs", "1",
                 "--threads", str(ctx.threads), "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen"])
        hits = {}
        for line in open(out):
            qi, si, pid, ln, ql, sl = line.split("\t")
            if float(pid) >= 30 and int(ln) >= 0.7 * min(int(ql), int(sl)) and qi not in hits:
                hits[qi] = (si, float(pid))
        return hits
    if not which("diamond"):
        return float("nan")
    pa, pb = prot(a), prot(b)
    h1, h2 = best(pa, pb), best(pb, pa)
    ids = [p for q, (s, p) in h1.items() if h2.get(s, (None,))[0] == q]
    return round(float(np.mean(ids)), 2) if ids else float("nan")


def sym_matrix(pairs, ids, how="mean"):
    m = pd.DataFrame(np.nan, index=ids, columns=ids)
    for a in ids:
        for b in ids:
            if a == b:
                m.loc[a, b] = 100.0
                continue
            v = [pairs.get((a, b)), pairs.get((b, a))]
            v = [x for x in v if isinstance(x, (int, float)) and not math.isnan(x)]
            if v:
                m.loc[a, b] = float(np.mean(v)) if how == "mean" else max(v)
    return m


def dir_matrix(pairs, ids):
    m = pd.DataFrame(np.nan, index=ids, columns=ids)
    for (a, b), v in pairs.items():
        if a in ids and b in ids and isinstance(v, (int, float)):
            m.loc[a, b] = v
    for a in ids:
        m.loc[a, a] = 100.0
    return m


def italic_label(species, strain="", extra="", use_math=True):
    """Étiquette en morceaux [(texte, style)] au format des figures IJSEM :
    binôme en italique, « subsp. » / « sp. nov. » en romain, « T » en exposant,
    accession entre parenthèses. Dessinée en vrai texte : modifiable dans Inkscape."""
    if not use_math:
        return f"{species} {strain} {extra}".strip()
    sp_ = species.strip()
    parts = []
    m_sub = re.match(r"^(\S+ \S+) subsp\. (\S+)\s*(.*)$", sp_)
    m_sp = re.match(r"^(\S+) sp\.( nov\.)?\s*(.*)$", sp_)
    if m_sub:
        parts = [(m_sub.group(1), "it"), (" subsp.", "n"), (" " + m_sub.group(2), "it")]
        if m_sub.group(3):
            parts.append((" " + m_sub.group(3), "n"))
    elif m_sp:  # génome de l'utilisatrice : « Genre sp. SOUCHE » ou « Genre sp. nov. SOUCHE »
        parts = [(m_sp.group(1), "it"), (" sp. nov." if m_sp.group(2) else " sp.", "n")]
        if m_sp.group(3) and not strain:
            strain = m_sp.group(3) + ("T" if m_sp.group(2) else "")
    else:
        parts = [(sp_, "it")]
    if strain:
        if strain.endswith("T"):
            parts += [(" " + strain[:-1], "n"), ("T", "sup")]
        else:
            parts.append((" " + strain, "n"))
    if extra:
        parts.append(("  " + extra, "n"))
    return parts


def accession_genome(r):
    a = str(r.get("assembly", ""))
    if re.match(r"^GC[AF]_\d+", a):
        return a
    return "local genome" if r.get("role", "") == "outgroup" else "pending"


def draw_parts(ax, x, y, parts, fontsize=7, direction="right", weight="normal", color="black"):
    """Écrit une étiquette en plusieurs morceaux collés (italique / normal / exposant).
    direction : right (commence en x,y), left (finit en x,y), down (verticale, finit en x,y)."""
    if isinstance(parts, str):
        parts = [(parts, "n")]
    rot = 90 if direction == "down" else 0

    def props(st):
        return dict(fontsize=fontsize * (0.7 if st == "sup" else 1), fontstyle="italic" if st == "it" else "normal",
                    fontweight=weight, color=color, rotation=rot, clip_on=False, annotation_clip=False)

    # les espaces en début de morceau sont remplacés par un décalage fixe (le SVG les supprime)
    items = [(t.lstrip(), st, fontsize * 0.32 * (len(t) - len(t.lstrip()))) for t, st in parts if t.strip()]
    seq = items if direction == "right" else list(reversed(items))
    base, prev, prev_gap = None, None, 0.0
    for text, st, gap in seq:
        pr = props(st)
        if prev is None and st == "sup":  # exposant en premier (écriture de droite à gauche / verticale)
            up = fontsize * 0.38
            t = ax.annotate(text, xy=(x, y), xycoords="data",
                            xytext=(0, up) if direction == "left" else (-up, 0), textcoords="offset points",
                            ha="right" if direction == "left" else "center", va="center" if direction == "left" else "top", **pr)
        elif prev is None:
            pr.pop("annotation_clip")
            if direction == "right":
                t = ax.text(x, y, text, ha="left", va="center", **pr)
            elif direction == "left":
                t = ax.text(x, y, text, ha="right", va="center", **pr)
            else:
                t = ax.text(x, y, text, ha="center", va="top", **pr)
        elif direction == "right":
            t = ax.annotate(text, xy=(1, 0.9 if st == "sup" else 0.5), xycoords=(prev, base), xytext=(gap, 0),
                            textcoords="offset points", ha="left", va="center", **pr)
        elif direction == "left":  # on écrit de droite à gauche : l'écart est celui du morceau suivant
            t = ax.annotate(text, xy=(0, (0.9 if st == "sup" else 0.5) if base is not None else y),
                            xycoords=(prev, base if base is not None else "data"), xytext=(-prev_gap, 0),
                            textcoords="offset points", ha="right", va="center", **pr)
        else:
            t = ax.annotate(text, xy=((0.1 if st == "sup" else 0.5) if base is not None else x, 0),
                            xycoords=(base if base is not None else "data", prev), xytext=(0, -prev_gap),
                            textcoords="offset points", ha="center", va="top", **pr)
        prev, prev_gap = t, gap
        if st != "sup":
            base = t  # dernier morceau « normal » : sert de ligne de base / d'axe
    return base


# Palette relevée sur la figure de référence (bleu 60 % -> blanc 80 % -> rouge 100 %)
HEAT_NODES = [(60, "#3b4cc0"), (70, "#95b0e8"), (72, "#a4bef1"), (79, "#f2f6fe"), (80, "#fffcfb"),
              (82, "#fde4da"), (86, "#f8ad8f"), (90, "#f0876d"), (94, "#e45948"), (100, "#c72321")]


def heat_cmap():
    lo, hi = HEAT_NODES[0][0], HEAT_NODES[-1][0]
    cm = LinearSegmentedColormap.from_list("ogri_ref", [((v - lo) / (hi - lo), c) for v, c in HEAT_NODES])
    cm.set_under(HEAT_NODES[0][1])
    cm.set_bad("#e6e6e6")
    return cm


def split_heatmap(ani, aai, labels, out_png, focal=None, title_note="", decimals=0):
    """Heatmap ANI (triangle supérieur) / AAI (triangle inférieur), diagonale = 100,
    ordre par classification hiérarchique (UPGMA, distance euclidienne) avec dendrogramme."""
    from scipy.cluster.hierarchy import linkage, dendrogram
    focal = set(focal or [])
    ids = list(ani.index)
    n = len(ids)
    X = ani.loc[ids, ids].copy()
    X = X.where(~X.isna(), np.nan).fillna(min(70.0, np.nanmin(X.values) if np.isfinite(np.nanmin(X.values)) else 70.0))
    for k in ids:
        X.loc[k, k] = 100.0
    if n > 2:
        Z = linkage(X.values, method="average", metric="euclidean")
    else:
        Z = None
    cell = 0.62 if n <= 16 else (0.45 if n <= 30 else 0.30)
    fs_val = (11 if n <= 16 else (8 if n <= 30 else 5.5)) * {0: 1.0, 1: 0.78, 2: 0.64}.get(int(decimals), 0.64)
    fs_lab = 11 if n <= 16 else (8.5 if n <= 30 else 6)
    w_d, w_h = 1.1, cell * n
    lab_w = 0.075 * fs_lab * max(len("".join(t for t, _ in (labels.get(i) or [(str(i), "n")]))) for i in ids) + 0.4
    fig_w, fig_h = w_d + w_h + lab_w + 0.3, w_h + 1.6
    fig = plt.figure(figsize=(fig_w, fig_h))
    left = 0.15 / fig_w
    axd = fig.add_axes([left, 1.35 / fig_h, w_d / fig_w * 0.92, w_h / fig_h])
    axh = fig.add_axes([left + w_d / fig_w, 1.35 / fig_h, w_h / fig_w, w_h / fig_h])
    if Z is not None:
        dn = dendrogram(Z, orientation="left", ax=axd, no_labels=True, color_threshold=0,
                        above_threshold_color="black", link_color_func=lambda k: "black")
        order = dn["leaves"]  # feuille k à y = 5 + 10 k ; l'axe est orienté vers le bas (comme la heatmap)
        for coll in axd.collections:
            coll.set_linewidth(1.5)
        axd.set_ylim(10 * n, 0)
    else:
        order = list(range(n))
    axd.axis("off")
    ids = [ids[k] for k in order]
    A = ani.loc[ids, ids].values
    B = aai.reindex(index=ids, columns=ids).values
    M = np.full((n, n), np.nan)
    for a in range(n):
        for b in range(n):
            M[a, b] = 100.0 if a == b else (A[a, b] if b > a else B[a, b])
    cmap = heat_cmap()
    axh.pcolormesh(np.arange(n + 1), np.arange(n + 1), np.ma.masked_invalid(M), cmap=cmap, vmin=60, vmax=100,
                   edgecolors=(0, 0, 0, 0.07), linewidth=0.5)
    axh.set_xlim(0, n)
    axh.set_ylim(n, 0)
    axh.plot([0, n], [0, n], color="#000000", alpha=0.35, lw=2, solid_capstyle="butt")
    for a in range(n):
        for b in range(n):
            v = M[a, b]
            if np.isnan(v):
                axh.text(b + .5, a + .5, "n.d.", ha="center", va="center", fontsize=fs_val * 0.75, color="#777777")
                continue
            strong = v >= 94 or v <= 65
            axh.text(b + .5, a + .5, f"{v:.{int(decimals)}f}" if a != b else "100", ha="center", va="center", fontsize=fs_val,
                     color="white" if strong else "black", fontweight="bold" if strong else "normal")
    axh.set_xticks([])
    axh.set_yticks([])
    for sp_ in axh.spines.values():
        sp_.set_linewidth(1.0)
    for k, i in enumerate(ids):  # étiquettes à droite, avec petit trait
        axh.plot([n, n + 0.06], [k + .5, k + .5], color="black", lw=0.8, clip_on=False)
        draw_parts(axh, n + 0.1, k + .5, labels.get(i, i), fontsize=fs_lab, direction="right",
                   weight="bold" if i in focal else "normal")
    # barre de couleurs horizontale en bas
    cw = min(w_h * 0.6, 6.0)
    cax = fig.add_axes([(left + w_d / fig_w) + (w_h - cw) / 2 / fig_w, 0.45 / fig_h, cw / fig_w, 0.22 / fig_h])
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=matplotlib.colors.Normalize(60, 100))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", ticks=[60, 70, 80, 90, 95, 100])
    cb.ax.axvline(95, color="black", ls="--", lw=1.2)
    cb.ax.tick_params(labelsize=9)
    cb.set_label("ANI (upper triangle) / AAI (lower triangle) (%)", fontsize=10)
    # légende des triangles au-dessus de la heatmap
    axh.text(n, -0.25, "ANI (%) — upper triangle", ha="right", va="bottom", fontsize=fs_lab, fontweight="bold")
    axh.text(0, n + 0.25, "AAI (%) — lower triangle", ha="left", va="top", fontsize=fs_lab, fontweight="bold")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_png.with_suffix(".svg"), bbox_inches="tight")  # modifiable dans Inkscape (texte éditable)
    plt.close(fig)
    return ids


def find_candidate_clusters(ctx, ani_sym, aai_sym, gt):
    th_ani = float(ctx.th.get("ani_species", 95))
    th_aai = float(ctx.th.get("aai_species", 95))
    ids = [i for i in ani_sym.index if gt.set_index("id").loc[i, "role"] in ("ingroup", "user")]
    pairs, adj = [], defaultdict(set)
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            an, aa = ani_sym.loc[a, b], aai_sym.loc[a, b] if aai_sym is not None and b in aai_sym.columns else np.nan
            if (not np.isnan(an) and an >= th_ani) or (not np.isnan(aa) and aa >= th_aai):
                pairs.append({"id_1": a, "id_2": b, "ANI": round(an, 2) if not np.isnan(an) else "",
                              "AAI": round(aa, 2) if not np.isnan(aa) else ""})
                adj[a].add(b)
                adj[b].add(a)
    clusters, seen = [], set()
    for a in adj:
        if a in seen:
            continue
        comp, stack = set(), [a]
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            stack += list(adj[x] - comp)
        seen |= comp
        clusters.append(sorted(comp, key=lambda i: int(gt.set_index("id").loc[i, "year"] or 9999)))
    return pairs, clusters


def step_ani(ctx):
    add_user_genomes(ctx)
    gt = ctx.genome_table()
    ids = list(gt["id"])
    user_ids = list(gt.loc[gt.role == "user", "id"])
    files = {i: genome_file(ctx, i) for i in ids}
    focal = [l.strip() for l in ctx.p("infos", "especes_focales.txt").read_text().splitlines() if l.strip()] \
        if ctx.p("infos", "especes_focales.txt").exists() else []
    focal_ids = [safe_id(f) for f in focal if safe_id(f) in ids]
    if focal_ids or (user_ids and ctx.cfg.get("user_genomes_closest_only", False)):
        focal_ids += [u for u in user_ids if u not in focal_ids]
    og_ids = list(gt.loc[gt.role == "outgroup", "id"])
    # --- sélection focale : focal vs tous, puis N plus proches
    if focal_ids:
        n = int(ctx.cfg.get("n_closest", 20))
        log.info(f"[ANI] Mode focal : {focal} ; recherche des {n} espèces les plus proches")
        pre = run_fastani(ctx, [files[i] for i in focal_ids], [files[i] for i in ids if i not in og_ids],
                          ctx.p("ogri", "fastani_focal_vs_tous.tsv"))
        best = defaultdict(float)
        for (q, r), v in pre.items():
            if r not in focal_ids:
                best[r] = max(best[r], v)
        closest = [k for k, _ in sorted(best.items(), key=lambda x: -x[1])][:n]
        keep = focal_ids + [c for c in closest if c not in focal_ids] + og_ids
        gt = gt[gt["id"].isin(keep)].copy()
        gt["focal"] = gt["id"].isin(focal_ids).map({True: "oui", False: ""})
        ids = list(gt["id"])
    else:
        gt["focal"] = gt["id"].isin(user_ids).map({True: "oui", False: ""})
    gt.to_csv(ctx.p("infos", "jeu_analyse.tsv"), sep="\t", index=False)
    log.info(f"[ANI] FastANI tous-contre-tous sur {len(ids)} génomes")
    ani_pairs = run_fastani(ctx, [files[i] for i in ids], [files[i] for i in ids],
                            ctx.p("ogri", "fastani_brut.tsv"))
    log.info("[AAI] FastAAI tous-contre-tous")
    aai_pairs = run_fastaai(ctx, ids)
    high = {tuple(sorted(k)) for k, v in aai_pairs.items() if v == "HIGH"}
    if high:
        log.info(f"[AAI] {len(high)} paire(s) > 90 % : calcul exact par meilleurs hits réciproques (DIAMOND)")
    for a_, b_ in high:
        v_ = exact_aai(ctx, a_, b_)
        aai_pairs[(a_, b_)] = aai_pairs[(b_, a_)] = v_
    pd.Series({f"{a_}|{b_}": aai_pairs[(a_, b_)] for a_, b_ in high}, dtype=float).to_csv(
        ctx.p("ogri", "AAI_exacte_paires_sup90.tsv"), sep="\t", header=False)
    ani_d, aai_d = dir_matrix(ani_pairs, ids), dir_matrix(aai_pairs, ids)
    ani_s, aai_s = sym_matrix(ani_pairs, ids), sym_matrix(aai_pairs, ids)
    labels = dict(zip(gt["id"], gt["label"]))
    ctx.p("ogri", "matrices_ANI_AAI.xlsx").unlink(missing_ok=True)
    with pd.ExcelWriter(ctx.p("ogri", "ANI_AAI_matrices.xlsx")) as xw:
        for nm, m in [("ANI_mean", ani_s), ("ANI_directional", ani_d), ("AAI", aai_s)]:
            m.rename(index=labels, columns=labels).round(2).to_excel(xw, sheet_name=nm)
    ani_d.round(2).to_csv(ctx.p("ogri", "ANI_matrice.tsv"), sep="\t")
    aai_s.round(2).to_csv(ctx.p("ogri", "AAI_matrice.tsv"), sep="\t")
    g_ = gt.set_index("id")
    hm_labels = {i: italic_label(g_.loc[i, "species"], strain_T(g_.loc[i, "strain"]), f"({accession_genome(g_.loc[i])})")
                 for i in ids}
    focal_hm = set(gt.loc[gt.get("focal", pd.Series([""] * len(gt), index=gt.index)) == "oui", "id"])
    split_heatmap(ani_s, aai_s, hm_labels, ctx.p("fig", "Fig2_Heatmap_ANI_AAI.png"), focal=focal_hm,
                  decimals=int(ctx.cfg.get("heatmap_decimals", 0) or 0))
    shutil.copy(ctx.p("fig", "Fig2_Heatmap_ANI_AAI.png"), ctx.p("ogri", "Heatmap_ANI_AAI.png"))
    pairs, clusters = find_candidate_clusters(ctx, ani_s, aai_s, gt)
    pp = pd.DataFrame(pairs)
    if not pp.empty:
        pp["species_1"] = pp["id_1"].map(labels)
        pp["species_2"] = pp["id_2"].map(labels)
    pp.to_csv(ctx.p("ogri", "paires_candidates_ANI_AAI.tsv"), sep="\t", index=False)
    json.dump(clusters, open(ctx.p("ogri", "clusters_candidats.json"), "w"), indent=1)
    if clusters:
        log.info(f"[ANI] {len(clusters)} groupe(s) d'espèces au-dessus des seuils :")
        for c in clusters:
            log.info("   • " + "  +  ".join(labels[i] for i in c))
    else:
        log.info("[ANI] Aucune paire d'espèces au-dessus des seuils ANI/AAI")


# =====================================================================
#  Dessin d'arbres (style figure de publication)
# =====================================================================

def support_value(clade):
    """Renvoie (texte affiché, valeur numérique de comparaison)."""
    raw = None
    if clade.confidence is not None:
        raw = str(clade.confidence)
    elif clade.name and re.match(r"^[\d.]+(/[\d.]+)*$", str(clade.name)):
        raw = str(clade.name)
    if raw is None:
        return None, None
    nums = [float(x) for x in raw.split("/") if x]
    return raw, nums


def draw_tree(tree, labels, out_png, outgroup=None, support_kind="bootstrap", min_support=70,
              scale_label="substitutions per site", title=None, highlight=None):
    tree = Phylo.read(tree, "newick") if isinstance(tree, (str, Path)) else tree
    if outgroup:
        try:
            tree.root_with_outgroup(outgroup)
        except Exception:
            tree.root_at_midpoint()
    else:
        tree.root_at_midpoint()
    if len(tree.root.clades) == 2:  # répartir la branche racine entre les deux côtés
        c1, c2 = tree.root.clades
        tot = (c1.branch_length or 0) + (c2.branch_length or 0)
        c1.branch_length = c2.branch_length = tot / 2
    tree.ladderize(reverse=True)
    terms = tree.get_terminals()
    n = len(terms)
    depths = tree.depths()
    if not max(depths.values() or [0]):
        depths = tree.depths(unit_branch_lengths=True)
    ypos = {t: i for i, t in enumerate(terms)}

    def calc_y(c):
        if c.is_terminal():
            return ypos[c]
        ys = [calc_y(ch) for ch in c.clades]
        ypos[c] = (min(ys) + max(ys)) / 2
        return ypos[c]

    calc_y(tree.root)
    maxd = max(depths.values())
    fig_h = max(4, 0.42 * n + 1.0)  # espacement des feuilles comme sur les figures de référence
    fig, ax = plt.subplots(figsize=(9, fig_h))
    highlight = set(highlight or [])
    for c in tree.find_clades():
        x, y = depths[c], ypos[c]
        for ch in c.clades:
            ax.plot([x, x], [y, ypos[ch]], color="black", lw=1.1, solid_capstyle="round")
            ax.plot([x, depths[ch]], [ypos[ch], ypos[ch]], color="black", lw=1.1, solid_capstyle="round")
        if not c.is_terminal() and c is not tree.root:
            txt, nums = support_value(c)
            if nums:
                main = nums[-1] if support_kind == "iqtree" else nums[0]
                v = main * 100 if support_kind == "sh" and main <= 1.0 else main
                if v >= min_support:
                    show = txt if support_kind == "iqtree" else (f"{v:.0f}" if support_kind != "sh" else f"{main:.2f}")
                    ax.text(x - maxd * 0.005, y - 0.12, show, fontsize=6, ha="right", va="bottom", color="#333333")
    for t in terms:
        lab = labels.get(t.name, t.name)
        draw_parts(ax, depths[t] + maxd * 0.012, ypos[t], lab, fontsize=8, direction="right",
                   weight="bold" if t.name in highlight else "normal")
    # barre d'échelle
    sb = 10 ** math.floor(math.log10(maxd / 5)) if maxd > 0 else 0.01
    for mult in (5, 2, 1):
        if sb * mult <= maxd / 4:
            sb *= mult
            break
    y0 = n + 0.5
    ax.plot([0, sb], [y0, y0], color="black", lw=1)
    ax.text(sb / 2, y0 + 0.35, f"{sb:g}", ha="center", va="top", fontsize=7)
    Path(out_png).with_suffix(".scale.txt").write_text(f"{sb:g}")  # pour la légende (Bar, x substitutions…)
    ax.set_xlim(-maxd * 0.02, maxd * 1.75)
    ax.set_ylim(n + 1.5, -1)
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(Path(out_png).with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(Path(out_png).with_suffix(".svg"), bbox_inches="tight")  # modifiable dans Inkscape (texte éditable)
    plt.close(fig)


def tree_labels(gt, with_16S=False, genome_acc=False):
    labs = {}
    for _, r in gt.iterrows():
        if with_16S:
            extra = f"({r['acc_16S']})" if r.get("acc_16S") else "(pending)"
        elif genome_acc:
            extra = f"({accession_genome(r)})"
        else:
            extra = ""
        labs[r["id"]] = italic_label(r["species"], strain_T(r.get("strain", "")), extra)
    return labs


def export_itol(newick_in, gt, out_tree, with_16S=False, genome_acc=False):
    """Copie de l'arbre avec noms lisibles (à importer dans iTOL)."""
    t = Phylo.read(newick_in, "newick")
    m = {}
    for _, r in gt.iterrows():
        extra = (f" ({r['acc_16S'] or 'pending'})" if with_16S else (f" ({accession_genome(r)})" if genome_acc else ""))
        m[r["id"]] = f"{r['species']} {strain_T(r.get('strain', ''))}{extra}".replace("  ", " ").strip()
    for c in t.get_terminals():
        c.name = m.get(c.name, c.name)
    Phylo.write(t, out_tree, "newick")


# =====================================================================
#  ÉTAPE 6 : arbres 16S (ML / NJ / MP)
# =====================================================================

def step_trees16s(ctx):
    gt = ctx.analysis_set()
    ids = set(gt["id"])
    src = ctx.p("rrna", "16S_jeu_arbres.fasta")
    recs = [r for r in SeqIO.parse(src, "fasta") if r.id in ids]
    wd = ctx.p("rrna", "phylogenie_16S")
    wd.mkdir(exist_ok=True)
    fa = wd / "16S.fasta"
    SeqIO.write(recs, fa, "fasta")
    aln = wd / "16S_alignement_muscle.fasta"
    lg = wd / "logs.txt"
    log.info(f"[16S] Alignement MUSCLE v5 ({len(recs)} séquences)")
    if len(recs) > 400:
        run(["muscle", "-super5", fa, "-output", aln, "-threads", str(ctx.threads)], log_file=lg)
    else:
        run(["muscle", "-align", fa, "-output", aln, "-threads", str(ctx.threads)], log_file=lg)
    # alignement en une ligne (requis par RapidNJ)
    al = list(SeqIO.parse(aln, "fasta"))
    with open(wd / "16S_alignement_1ligne.fasta", "w") as fo:
        for r in al:
            fo.write(f">{r.id}\n{str(r.seq)}\n")
    shutil.copy(aln, ctx.p("rrna", "Dataset_S2_alignement_16S.fasta"))
    og = list(gt.loc[gt.role == "outgroup", "id"])
    og = og[0] if og and og[0] in {r.id for r in al} else None
    labels = tree_labels(gt, with_16S=True)
    bs = str(ctx.cfg.get("bootstrap", 1000))
    minsup = float(ctx.cfg.get("show_support_min", 70))
    focal = list(gt.loc[gt.get("focal", pd.Series([""] * len(gt))) == "oui", "id"]) if "focal" in gt else []
    # ---- ML : IQ-TREE
    iq = which("iqtree2", "iqtree", "iqtree3")
    log.info("[16S] Arbre ML (IQ-TREE, ModelFinder, UFBoot2 + SH-aLRT)")
    pre = wd / "ML_iqtree"
    run([iq, "-s", aln, "-m", "MFP", "-B", bs, "-alrt", bs, "-T", "AUTO", "--threads-max", str(ctx.threads),
         "-pre", pre, "-redo"] + (["-o", og] if og else []), log_file=lg)
    ml = Path(str(pre) + ".treefile")
    # ---- NJ : RapidNJ (Kimura 2-paramètres)
    log.info("[16S] Arbre NJ (RapidNJ, K2P, bootstrap)")
    nj = wd / "NJ_rapidnj.nwk"
    run(["rapidnj", wd / "16S_alignement_1ligne.fasta", "-i", "fa", "-a", "kim", "-b", bs, "-c", str(ctx.threads),
         "-x", nj], log_file=lg)
    njt = Phylo.read(nj, "newick")  # RapidNJ : supports bruts -> %
    nb = float(bs)
    for c in njt.find_clades():
        if c.confidence is not None and c.confidence > 100:
            c.confidence = round(100 * c.confidence / nb)
        for t in njt.get_terminals():
            t.name = t.name.strip("'")
    Phylo.write(njt, nj, "newick")
    # ---- MP : MPBoot
    log.info("[16S] Arbre MP (MPBoot, bootstrap)")
    mp_pre = wd / "MP_mpboot"
    mpb = which("mpboot", "mpboot-avx")
    run([mpb, "-s", aln, "-bb", bs, "-pre", mp_pre] + (["-o", og] if og else []), log_file=lg, check=False)
    mp = Path(str(mp_pre) + ".treefile")
    # ---- figures
    model = ""
    if Path(str(pre) + ".iqtree").exists():
        m = re.search(r"Best-fit model according to BIC:\s*(\S+)", Path(str(pre) + ".iqtree").read_text())
        model = m.group(1) if m else ""
    (wd / "modele_ML.txt").write_text(model)
    outs = [("Fig3_16S_ML", ml, "iqtree", f"ML (IQ-TREE, {model}) — SH-aLRT/UFBoot"),
            ("FigS1_16S_NJ", nj, "bootstrap", "NJ (RapidNJ, Kimura 2-P) — bootstrap"),
            ("FigS2_16S_MP", mp, "bootstrap", "MP (MPBoot) — bootstrap")]
    for name, tf, kind, ttl in outs:
        if not Path(tf).exists():
            log.warning(f"  arbre manquant : {tf}")
            continue
        draw_tree(tf, labels, ctx.p("fig", f"{name}.png"), outgroup=og, support_kind=kind,
                  min_support=minsup, title=None, highlight=focal)
        export_itol(tf, gt, ctx.p("fig", f"{name}_pour_iTOL.nwk"), with_16S=True)
    log.info("[16S] Figures -> 06_Figures/ (Fig3 ML, FigS1 NJ, FigS2 MP)")


# =====================================================================
#  ÉTAPE 7 : arbre core génome (EasyCGTree v4.2, bac120)
# =====================================================================

def install_easycgtree(ctx):
    d = Path(ctx.cfg.get("easycgtree_dir", "tools/EasyCGTree")).expanduser()
    if not d.is_absolute():
        d = Path(__file__).resolve().parent / d
    if (d / "EasyCGTree.pl").exists() and (d / "HMM" / "bac120.hmm").exists():
        return d
    log.info("[Core] Installation d'EasyCGTree v4.2 (GitHub)…")
    tmp = d.parent / "_easycgtree_src"
    if not tmp.exists():
        run(["git", "clone", "--depth", "1", EASYCGTREE_GIT, tmp])
    with zipfile.ZipFile(tmp / "EasyCGTree.v4.2-Linux.zip") as z:
        z.extractall(d.parent)
    src = d.parent / "EasyCGTree.v4.2-Linux"
    if d.exists():
        shutil.rmtree(d)
    src.rename(d)
    for part in ("HMM-Part1.zip", "HMM-Part2.zip"):
        with zipfile.ZipFile(tmp / part) as z:
            for n in z.namelist():
                if n.endswith(".hmm"):
                    (d / "HMM" / Path(n).name).write_bytes(z.read(n))
    for b in (d / "bin").iterdir():
        b.chmod(0o755)
    # utiliser les versions conda des outils si les binaires fournis ne tournent pas
    for tool, cands in {"prodigal": ["prodigal"], "hmmsearch": ["hmmsearch"], "muscle5": ["muscle"],
                        "trimal": ["trimal"], "FastTreeMP": ["FastTreeMP", "FastTree"]}.items():
        exe = d / "bin" / tool
        ok = subprocess.run([str(exe), "-h"], capture_output=True).returncode in (0, 1) if exe.exists() else False
        sys_exe = which(*cands)
        if not ok and sys_exe:
            exe.unlink(missing_ok=True)
            exe.symlink_to(sys_exe)
    return d


CORE_APPROACH = {"sm": "supermatrix (concatenation)", "st": "supertree (ASTRAL)", "cs": "majority-rule consensus"}
CORE_APP = {"fasttree": "FastTree2", "iqtree": "IQ-TREE 2"}
CORE_HMMS = ["bac120", "ubcg2", "ubcg1", "bac52", "rp1", "rp2", "essential", "uacg", "ar53", "ar122"]


def core_settings(ctx):
    """Choix de l'arbre du core génome (défauts EasyCGTree : bac120, supermatrice, FastTree, trimAl strict)."""
    c = ctx.cfg
    hmm = str(c.get("core_hmm", "bac120") or "bac120")
    tree = str(c.get("core_tree", "sm") or "sm").lower()
    app = str(c.get("core_tree_app", "fasttree") or "fasttree").lower()
    trim = str(c.get("core_trim", "strict") or "strict").lower()
    return {"hmm": hmm if hmm in CORE_HMMS else "bac120", "tree": tree if tree in CORE_APPROACH else "sm",
            "tree_app": app if app in CORE_APP else "fasttree",
            "trim": trim if trim in ("strict", "gappyout", "strictplus") else "strict"}


def core_support_kind(cs):
    if cs.get("tree") == "st":
        return "sh"          # probabilités locales a posteriori ASTRAL (0–1)
    if cs.get("tree") == "cs" or cs.get("tree_app") == "iqtree":
        return "bootstrap"   # UFBoot / fréquence des arbres de gènes (%)
    return "sh"              # FastTree : supports SH-like (0–1)


def core_saved(ctx):
    f = ctx.p("fig", "core_settings.json")
    nb = ctx.p("fig", "core_genome_nb_genes.txt")
    nb = nb.read_text().strip() if nb.exists() else ""
    try:
        return json.loads(f.read_text()) if f.exists() else {**core_settings(ctx), "n_genes": nb}
    except Exception:
        return {**core_settings(ctx), "n_genes": nb}


def step_coretree(ctx):
    gt = ctx.analysis_set()
    if len(gt) < 5:
        log.warning("[Core] Il faut au moins 5 génomes pour EasyCGTree")
        return
    d = install_easycgtree(ctx)
    tag = "genomes_" + safe_id(ctx.name)
    inp = d / tag
    if inp.exists():
        shutil.rmtree(inp)
    for p in d.glob(tag + "*"):
        if p.is_dir():
            shutil.rmtree(p)
        else:
            p.unlink()
    inp.mkdir()
    for _, r in gt.iterrows():
        shutil.copy(genome_file(ctx, r['id']), inp / f"{r['id']}.fasta")
    cs = core_settings(ctx)
    hmm, approach, app, trim = cs["hmm"], cs["tree"], cs["tree_app"], cs["trim"]
    log.info(f"[Core] EasyCGTree ({hmm}, {CORE_APPROACH[approach]}, {CORE_APP[app]}, trimAl {trim}) sur {len(gt)} génomes — peut être long")
    lg = ctx.p("fig", "coretree_easycgtree.log")
    if app == "iqtree":  # options IQ-TREE d'EasyCGTree (ModelFinder + UFBoot + SH-aLRT)
        bs_ = int(ctx.cfg.get("bootstrap", 1000))
        opt = d / "bin" / "tree_app-options.txt"
        if opt.exists():
            opt.write_text(re.sub(r"IQ-TREE Command-line=.*", f"IQ-TREE Command-line=iqtree2 --alrt {bs_} -B {bs_} -T {ctx.threads}", opt.read_text()))
    run(["perl", "EasyCGTree.pl", "-input", tag, "-hmm", hmm, "-tree", approach, "-tree_app", app, "-trim", trim,
         "-thread", str(ctx.threads)], cwd=d, log_file=lg)
    kind = {"sm": "supermatrix", "st": "supertree", "cs": "consensus"}[approach]
    trees = sorted(d.glob(f"{tag}.{hmm}.*{kind}.{app}.tree"))
    if not trees:
        raise RuntimeError(f"Arbre EasyCGTree introuvable (voir {lg})")
    cs["n_genes"] = (re.search(rf"\.(\d+)\.{kind}", trees[-1].name) or [None, ""])[1]
    ctx.p("fig", "core_settings.json").write_text(json.dumps(cs))
    nwk = ctx.p("fig", "Fig4_core_genome_bac120.nwk")
    t = Phylo.read(trees[-1], "newick")
    ids = set(gt["id"])
    for c in t.get_terminals():  # EasyCGTree peut ajouter des suffixes aux noms
        base = re.sub(r"\.(fasta|fa|fna|faa)$", "", c.name).replace("-", "_")
        if base not in ids:
            hit = [i for i in ids if base.startswith(i) or i.startswith(base)]
            base = hit[0] if hit else base
        c.name = base
    Phylo.write(t, nwk, "newick")
    (ctx.p("fig", "core_genome_nb_genes.txt")).write_text(cs["n_genes"] or "")
    og = list(gt.loc[gt.role == "outgroup", "id"])
    focal = list(gt.loc[gt["focal"] == "oui", "id"]) if "focal" in gt else []
    draw_tree(nwk, tree_labels(gt, genome_acc=True), ctx.p("fig", "Fig4_core_genome_bac120.png"), outgroup=og[0] if og else None,
              support_kind=core_support_kind(cs), min_support=50, highlight=focal)
    export_itol(nwk, gt, ctx.p("fig", "Fig4_core_genome_bac120_pour_iTOL.nwk"), genome_acc=True)
    # conserver la supermatrice
    for f in (d / f"{tag}_TEM").glob("*concatenation.fas"):
        shutil.copy(f, ctx.p("fig", "core_genome_supermatrice.fasta"))
    log.info("[Core] -> 06_Figures/Fig4_core_genome_bac120.png")


# =====================================================================
#  ÉTAPE 8 : TYGS (préparation + lecture des résultats)
# =====================================================================

TYGS_HELP = """\
=====================================================================
  TYGS — dDDH (GGDC 3.0, formule d4) et arbre GBDP
=====================================================================
TYGS (https://tygs.dsmz.de) n'a pas d'API publique : la soumission se fait
à la main (quelques minutes), puis le pipeline lit les résultats.

OPTION A (la plus simple, tout le genre) — lien préparé par le LPSN :
{links}
  -> ouvrir le lien, saisir votre e-mail, valider. Ce lien contient déjà
     toutes les souches types du genre connues de TYGS.

IMPORTANT : si vous avez déposé VOS PROPRES génomes dans « mes_genomes », ils ne
sont pas dans la base TYGS : utilisez obligatoirement l'option B pour eux.

OPTION B — téléverser les génomes de ce dossier :
  a_soumettre/lot_1, lot_2… (20 génomes maximum par soumission)
  -> https://tygs.dsmz.de/user_requests/new  : « Upload genome files »

QUAND LE CALCUL EST TERMINÉ (lien reçu par e-mail) :
  1. Ouvrir la page des résultats TYGS.
  2. Enregistrer la page entière (Ctrl+S, « Page web complète ») dans :
        04_TYGS/resultats/
     et/ou télécharger les tableaux (CSV/Excel) et l'arbre (Newick)
     dans ce même dossier.
  3. Relancer :  python taxogenomics.py <lien LPSN> --steps tygs,tables,article
=====================================================================
"""


def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def match_strain(name, gt):
    n = norm(name)
    for _, r in gt.iterrows():
        if norm(r["species"]) and norm(r["species"]) in n:
            return r["id"]
    for _, r in gt.iterrows():
        des = [r.get("strain", "")] + str(r.get("lpsn_type_strains", "")).split(";") + [r.get("assembly", "")]
        for d in des:
            d = norm(d)
            if len(d) >= 4 and d in n:
                return r["id"]
    return None


def parse_ci(s):
    nums = re.findall(r"\d+(?:\.\d+)?", str(s))
    return (float(nums[0]), float(nums[1])) if len(nums) >= 2 else (None, None)


def read_tygs_tables(ctx, gt):
    resdir = ctx.p("tygs", "resultats")
    resdir.mkdir(exist_ok=True)
    frames = []
    for f in resdir.rglob("*"):
        if not f.is_file():
            continue
        try:
            if f.suffix.lower() in (".html", ".htm"):
                frames += pd.read_html(f)
            elif f.suffix.lower() in (".csv",):
                frames.append(pd.read_csv(f, sep=None, engine="python"))
            elif f.suffix.lower() in (".tsv", ".txt") and "\t" in f.read_text(errors="ignore")[:2000]:
                frames.append(pd.read_csv(f, sep="\t"))
            elif f.suffix.lower() in (".xlsx", ".xls"):
                frames += list(pd.read_excel(f, sheet_name=None).values())
        except Exception as e:
            log.debug(f"  lecture {f}: {e}")
    out = {}
    for df in frames:
        if isinstance(df.columns, pd.MultiIndex):
            df.columns = [" ".join(str(x) for x in c if "Unnamed" not in str(x)) for c in df.columns]
        cols = [str(c) for c in df.columns]
        c_d4 = [c for c in cols if "dDDH" in c and "d4" in c]
        c_ci = [c for c in cols if ("C.I." in c or "CI" in c) and "d4" in c]
        c_q = [c for c in cols if "query" in c.lower()]
        c_s = [c for c in cols if "subject" in c.lower() or "reference" in c.lower()]
        if not (c_d4 and c_q and c_s):
            continue
        c_gc = [c for c in cols if "G+C" in c]
        for _, r in df.iterrows():
            a, b = match_strain(r[c_q[0]], gt), match_strain(r[c_s[0]], gt)
            if not a or not b or a == b:
                continue
            try:
                v = float(str(r[c_d4[0]]).replace(",", "."))
            except ValueError:
                continue
            lo, hi = parse_ci(r[c_ci[0]]) if c_ci else (None, None)
            rec = {"dDDH_d4": v, "CI_low": lo, "CI_high": hi,
                   "GC_diff": r[c_gc[0]] if c_gc else ""}
            out[(a, b)] = rec
            out.setdefault((b, a), rec)
    return out


def step_tygs(ctx):
    gt = ctx.analysis_set()
    gi = pd.read_csv(ctx.p("infos", "genres_LPSN.tsv"), sep="\t", dtype=str).fillna("")
    sub = ctx.p("tygs", "a_soumettre")
    clusters = json.load(open(ctx.p("ogri", "clusters_candidats.json"))) if ctx.p("ogri", "clusters_candidats.json").exists() else []
    focal = list(gt.loc[gt["focal"] == "oui", "id"]) if "focal" in gt else []
    local = list(gt.loc[gt.get("local", pd.Series([""] * len(gt), index=gt.index)) == "oui", "id"])
    pick = list(dict.fromkeys([i for c in clusters for i in c] + focal)) or list(gt.loc[gt.role == "ingroup", "id"])
    pick = list(dict.fromkeys(pick + local))  # vos génomes (et groupe externe déposé) : à téléverser dans TYGS
    if sub.exists():
        shutil.rmtree(sub)
    for k in range(0, len(pick), 20):
        lot = sub / f"lot_{k // 20 + 1}"
        lot.mkdir(parents=True)
        for i in pick[k:k + 20]:
            if genome_file(ctx, i).exists():
                shutil.copy(genome_file(ctx, i), lot / genome_file(ctx, i).name)
    links = "\n".join(f"   {r['genus']} : {r['tygs_link']}" for _, r in gi.iterrows() if r["tygs_link"]) or "   (aucun lien)"
    ctx.p("tygs", "INSTRUCTIONS_TYGS.txt").write_text(TYGS_HELP.format(links=links))
    ctx.p("tygs", "resultats").mkdir(exist_ok=True)
    res = read_tygs_tables(ctx, gt)
    if not res:
        log.warning("[TYGS] Pas encore de résultats TYGS dans 04_TYGS/resultats/.\n"
                    "        -> Suivez 04_TYGS/INSTRUCTIONS_TYGS.txt puis relancez "
                    "avec --steps tygs,tables,article")
        return "pending"
    rows = [{"id_1": a, "id_2": b, **v} for (a, b), v in res.items()]
    pd.DataFrame(rows).to_csv(ctx.p("tygs", "dDDH_TYGS_extrait.tsv"), sep="\t", index=False)
    # arbre GBDP éventuel
    for f in ctx.p("tygs", "resultats").rglob("*"):
        if f.suffix.lower() in (".nwk", ".newick", ".tree", ".tre") or (f.suffix.lower() == ".txt" and f.read_text(errors="ignore").lstrip().startswith("(")):
            try:
                t = Phylo.read(f, "newick")
            except Exception:
                continue
            for c in t.get_terminals():
                c.name = match_strain(c.name.replace("_", " "), gt) or c.name
            Phylo.write(t, ctx.p("fig", "Fig1_GBDP_TYGS.nwk"), "newick")
            draw_tree(ctx.p("fig", "Fig1_GBDP_TYGS.nwk"), tree_labels(gt, genome_acc=True), ctx.p("fig", "Fig1_GBDP_TYGS.png"),
                      outgroup=None, support_kind="bootstrap", min_support=50, highlight=focal)
            break
    log.info(f"[TYGS] {len(rows) // 2} comparaisons dDDH lues -> 04_TYGS/dDDH_TYGS_extrait.tsv")
    return "ok"


# =====================================================================
#  ÉTAPE 9 : tableaux
# =====================================================================

def load_ogri(ctx):
    ani = pd.read_csv(ctx.p("ogri", "ANI_matrice.tsv"), sep="\t", index_col=0)
    aai = pd.read_csv(ctx.p("ogri", "AAI_matrice.tsv"), sep="\t", index_col=0)
    ddh = {}
    f = ctx.p("tygs", "dDDH_TYGS_extrait.tsv")
    if f.exists():
        for _, r in pd.read_csv(f, sep="\t").iterrows():
            ddh[(r["id_1"], r["id_2"])] = r.to_dict()
    return ani, aai, ddh


def ddh_get(ddh, a, b):
    return ddh.get((a, b)) or ddh.get((b, a))


def ddh_txt(ddh, a, b):
    """dDDH au format du modèle : « 47.2 [44.6 - 49.8] »."""
    v = ddh_get(ddh, a, b)
    if not v:
        return "n.d."
    s = fnum(v["dDDH_d4"], 1)
    if v.get("CI_low") is not None and not pd.isna(v.get("CI_low")):
        s += f" [{fnum(v['CI_low'], 1)} - {fnum(v['CI_high'], 1)}]"
    return s


def ani_pair(ani, a, b):
    vals = [ani.loc[a, b] if a in ani.index and b in ani.columns else np.nan,
            ani.loc[b, a] if b in ani.index and a in ani.columns else np.nan]
    vals = [v for v in vals if not pd.isna(v)]
    return float(np.mean(vals)) if vals else np.nan


def aai_pair(aai, a, b):
    if a in aai.index and b in aai.columns and not pd.isna(aai.loc[a, b]):
        return float(aai.loc[a, b])
    if b in aai.index and a in aai.columns and not pd.isna(aai.loc[b, a]):
        return float(aai.loc[b, a])
    return np.nan


def rrna_seq(ctx, i):
    f = ctx.p("rrna", "Sanger_mes_souches", f"{i}.fasta")
    if f.exists():
        return next(SeqIO.parse(f, "fasta")).seq
    f = ctx.p("rrna", "deposees_NCBI", f"{i}.fasta")
    if f.exists():
        return next(SeqIO.parse(f, "fasta")).seq
    f = ctx.p("rrna", "extraites_des_genomes", f"{i}_16S.fasta")
    if f.exists():
        cps = list(SeqIO.parse(f, "fasta"))
        return max(cps, key=lambda x: len(x.seq)).seq if cps else None
    return None


def rrna_identity(ctx, a, b):
    """Similarité 16S entre deux souches (séquence déposée ; sinon copie extraite du génome)."""
    sa, sb = rrna_seq(ctx, a), rrna_seq(ctx, b)
    if sa is None or sb is None:
        return None
    return pair_identity(sa, sb)


def closest_to(ctx, i, gt):
    """Espèce décrite la plus proche d'un génome (ANI) avec ANI/AAI/dDDH."""
    ani, aai, ddh = load_ogri(ctx)
    cands = [j for j in gt.loc[gt.role == "ingroup", "id"] if j in ani.index and j != i]
    if not cands:
        return None

    def score(j):  # ANI d'abord ; AAI si FastANI ne donne rien (génomes très éloignés, ANI < ~75 %)
        a_ = ani_pair(ani, i, j)
        b_ = aai_pair(aai, i, j)
        return (0 if pd.isna(a_) else a_, 0 if pd.isna(b_) else b_)
    best = max(cands, key=score)
    return {"ref": best, "ANI": ani_pair(ani, i, best), "AAI": aai_pair(aai, i, best),
            "dDDH": (float(ddh_get(ddh, i, best)["dDDH_d4"]) if ddh_get(ddh, i, best) else None),
            "dDDH_txt": ddh_txt(ddh, i, best), "r16": rrna_identity(ctx, i, best)}


def user_singletons(ctx, gt, clusters):
    inc = {i for c in clusters for i in c}
    return [u for u in gt.loc[gt.role == "user", "id"] if u not in inc]


def classify_cluster(ctx, members, gt):
    """Interprétation selon les seuils (paires : membre le plus ancien vs autres). Textes en anglais."""
    ani, aai, ddh = load_ogri(ctx)
    th = ctx.th
    g = gt.set_index("id")
    senior = members[0]
    res = []
    for m in members[1:]:
        d = ddh_get(ddh, m, senior)
        dv = float(d["dDDH_d4"]) if d else None
        a_ = ani_pair(ani, m, senior)
        aa = aai_pair(aai, m, senior)
        r16 = rrna_identity(ctx, m, senior)
        if dv is None:
            verdict = "dDDH not available (TYGS): provisional conclusion based on ANI/AAI"
            kind = "synonym?" if a_ >= float(th.get("ani_species", 95)) else "distinct"
        elif dv >= float(th.get("dddh_subspecies", 79)):
            verdict, kind = "same species -> later heterotypic synonym", "synonym"
        elif dv >= float(th.get("dddh_species", 70)):
            verdict, kind = "same species, subspecies-level divergence (dDDH 70–79%)", "subspecies"
        else:
            verdict, kind = ("conflicting signals (ANI/AAI above threshold but dDDH < 70%): species retained"
                             if a_ >= float(th.get("ani_species", 95)) else "distinct species"), "distinct"
        if g.loc[m, "role"] == "user":
            same = (dv is not None and dv >= float(th.get("dddh_species", 70))) or \
                   (dv is None and a_ >= float(th.get("ani_species", 95)))
            kind = "user_member" if same else "user_new"
            verdict = (f"your strain belongs to the species {g.loc[senior, 'species']}" if same else
                       "your strain differs from all described species: candidate novel species")
        elif g.loc[m, "year"] == g.loc[senior, "year"] and kind != "distinct":
            verdict += " — WARNING: same publication year, check the date of valid publication for priority"
        res.append({"junior": m, "senior": senior, "dDDH": dv, "dDDH_txt": ddh_txt(ddh, m, senior),
                    "ANI": a_, "AAI": aa, "r16": r16, "kind": kind, "verdict": verdict,
                    "year_senior": g.loc[senior, "year"], "year_junior": g.loc[m, "year"]})
    return res


# ---------------------------------------------------------------------
#  Références (numérotées dans l'ordre de citation, format du modèle)
# ---------------------------------------------------------------------

METHOD_REFS = {
    "lpsn": ("Parte AC, Sardà Carbasse J, Meier-Kolthoff JP, Reimer LC, Göker M. List of Prokaryotic names with Standing in Nomenclature (LPSN) moves to the DSMZ. Int J Syst Evol Microbiol 2020;70:5607–5612.", "10.1099/ijsem.0.004332"),
    "ncbi_datasets": ("O'Leary NA, Cox E, Holmes JB, Anderson WR, Falk R, et al. Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. Sci Data 2024;11:732.", "10.1038/s41597-024-03571-y"),
    "europepmc": ("Europe PMC Consortium. Europe PMC: a full-text literature database for the life sciences and platform for innovation. Nucleic Acids Res 2015;43:D1042–D1048.", "10.1093/nar/gku1061"),
    "barrnap": ("Seemann T. barrnap: BAsic Rapid Ribosomal RNA Predictor. https://github.com/tseemann/barrnap.", "https://github.com/tseemann/barrnap"),
    "biopython": ("Cock PJA, Antao T, Chang JT, Chapman BA, Cox CJ, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 2009;25:1422–1423.", "10.1093/bioinformatics/btp163"),
    "muscle5": ("Edgar RC. Muscle5: high-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. Nat Commun 2022;13:6968.", "10.1038/s41467-022-34630-w"),
    "iqtree2": ("Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. Mol Biol Evol 2020;37:1530–1534.", "10.1093/molbev/msaa015"),
    "modelfinder": ("Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. ModelFinder: fast model selection for accurate phylogenetic estimates. Nat Methods 2017;14:587–589.", "10.1038/nmeth.4285"),
    "ufboot2": ("Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS. UFBoot2: improving the ultrafast bootstrap approximation. Mol Biol Evol 2018;35:518–522.", "10.1093/molbev/msx281"),
    "shalrt": ("Guindon S, Dufayard J-F, Lefort V, Anisimova M, Hordijk W, et al. New algorithms and methods to estimate maximum-likelihood phylogenies: assessing the performance of PhyML 3.0. Syst Biol 2010;59:307–321.", "10.1093/sysbio/syq010"),
    "felsenstein1981": ("Felsenstein J. Evolutionary trees from DNA sequences: a maximum likelihood approach. J Mol Evol 1981;17:368–376.", "10.1007/BF01734359"),
    "saitou1987": ("Saitou N, Nei M. The neighbor-joining method: a new method for reconstructing phylogenetic trees. Mol Biol Evol 1987;4:406–425.", "10.1093/oxfordjournals.molbev.a040454"),
    "rapidnj": ("Simonsen M, Mailund T, Pedersen CNS. Rapid neighbour-joining. In: Crandall KA, Lagergren J (editors). Algorithms in Bioinformatics. Berlin, Heidelberg: Springer; 2008. pp. 113–122.", "10.1007/978-3-540-87361-7_10"),
    "kimura1980": ("Kimura M. A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences. J Mol Evol 1980;16:111–120.", "10.1007/BF01731581"),
    "fitch1971": ("Fitch WM. Toward defining the course of evolution: minimum change for a specific tree topology. Syst Zool 1971;20:406–416.", "10.2307/2412116"),
    "mpboot": ("Hoang DT, Vinh LS, Flouri T, Stamatakis A, von Haeseler A, et al. MPBoot: fast phylogenetic maximum parsimony tree inference and bootstrap approximation. BMC Evol Biol 2018;18:11.", "10.1186/s12862-018-1131-3"),
    "felsenstein1985": ("Felsenstein J. Confidence limits on phylogenies: an approach using the bootstrap. Evolution 1985;39:783–791.", "10.1111/j.1558-5646.1985.tb00420.x"),
    "ggdc2013": ("Meier-Kolthoff JP, Auch AF, Klenk H-P, Göker M. Genome sequence-based species delimitation with confidence intervals and improved distance functions. BMC Bioinformatics 2013;14:60.", "10.1186/1471-2105-14-60"),
    "tygs2019": ("Meier-Kolthoff JP, Göker M. TYGS is an automated high-throughput platform for state-of-the-art genome-based taxonomy. Nat Commun 2019;10:2182.", "10.1038/s41467-019-10210-3"),
    "tygs2022": ("Meier-Kolthoff JP, Sardà Carbasse J, Peinado-Olarte RL, Göker M. TYGS and LPSN: a database tandem for fast and reliable genome-based classification and nomenclature of prokaryotes. Nucleic Acids Res 2022;50:D801–D807.", "10.1093/nar/gkab902"),
    "subspecies2014": ("Meier-Kolthoff JP, Hahnke RL, Petersen J, Scheuner C, Michael V, et al. Complete genome sequence of DSM 30083T, the type strain (U5/41T) of Escherichia coli, and a proposal for delineating subspecies in microbial taxonomy. Stand Genomic Sci 2014;9:2.", "10.1186/1944-3277-9-2"),
    "fastme": ("Lefort V, Desper R, Gascuel O. FastME 2.0: a comprehensive, accurate, and fast distance-based phylogeny inference program. Mol Biol Evol 2015;32:2798–2800.", "10.1093/molbev/msv150"),
    "farris1972": ("Farris JS. Estimating phylogenetic trees from distance matrices. Am Nat 1972;106:645–668.", "10.1086/282802"),
    "phyd3": ("Kreft Ł, Botzki A, Coppens F, Vandepoele K, Van Bel M. PhyD3: a phylogenetic tree viewer with extended phyloXML support for functional genomics data visualization. Bioinformatics 2017;33:2946–2947.", "10.1093/bioinformatics/btx324"),
    "fastani": ("Jain C, Rodriguez-R LM, Phillippy AM, Konstantinidis KT, Aluru S. High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. Nat Commun 2018;9:5114.", "10.1038/s41467-018-07641-9"),
    "fastaai": ("Gerhardt K, Ruiz-Perez CA, Rodriguez-R LM, Jain C, Tiedje JM, et al. FastAAI: efficient estimation of genome average amino acid identity and phylum-level relationships using tetramers of universal proteins. Nucleic Acids Res 2025;53:gkaf348.", "https://github.com/cruizperez/FastAAI"),
    "diamond": ("Buchfink B, Reuter K, Drost H-G. Sensitive protein alignments at tree-of-life scale using DIAMOND. Nat Methods 2021;18:366–368.", "10.1038/s41592-021-01101-x"),
    "konstantinidis2005": ("Konstantinidis KT, Tiedje JM. Towards a genome-based taxonomy for prokaryotes. J Bacteriol 2005;187:6258–6264.", "10.1128/JB.187.18.6258-6264.2005"),
    "scipy": ("Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat Methods 2020;17:261–272.", "10.1038/s41592-019-0686-2"),
    "matplotlib": ("Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng 2007;9:90–95.", "10.1109/MCSE.2007.55"),
    "easycgtree": ("Zhang D-F, He W, Shao Z, Ahmed I, Zhang Y, et al. EasyCGTree: a pipeline for prokaryotic phylogenomic analysis based on core gene sets. BMC Bioinformatics 2023;24:390.", "10.1186/s12859-023-05527-2"),
    "gtdb_bac120": ("Parks DH, Chuvochina M, Waite DW, Rinke C, Skarshewski A, et al. A standardized bacterial taxonomy based on genome phylogeny substantially revises the tree of life. Nat Biotechnol 2018;36:996–1004.", "10.1038/nbt.4229"),
    "astral_w": ("Zhang C, Mirarab S. Weighting by gene tree uncertainty improves accuracy of quartet-based species trees. Mol Biol Evol 2022;39:msac215.", "10.1093/molbev/msac215"),
    "phylip": ("Felsenstein J. PHYLIP (Phylogeny Inference Package) version 3.6. Distributed by the author. Seattle: Department of Genome Sciences, University of Washington; 2005.", "https://phylipweb.github.io/phylip/"),
    "ubcg": ("Na S-I, Kim YO, Yoon S-H, Ha S-M, Baek I, et al. UBCG: up-to-date bacterial core gene set and pipeline for phylogenomic tree reconstruction. J Microbiol 2018;56:280–285.", "10.1007/s12275-018-8014-6"),
    "prodigal": ("Hyatt D, Chen G-L, LoCascio PF, Land ML, Larimer FW, et al. Prodigal: prokaryotic gene recognition and translation initiation site identification. BMC Bioinformatics 2010;11:119.", "10.1186/1471-2105-11-119"),
    "hmmer": ("Eddy SR. Accelerated profile HMM searches. PLoS Comput Biol 2011;7:e1002195.", "10.1371/journal.pcbi.1002195"),
    "trimal": ("Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T. trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics 2009;25:1972–1973.", "10.1093/bioinformatics/btp348"),
    "fasttree2": ("Price MN, Dehal PS, Arkin AP. FastTree 2 – approximately maximum-likelihood trees for large alignments. PLoS ONE 2010;5:e9490.", "10.1371/journal.pone.0009490"),
    "itol": ("Letunic I, Bork P. Interactive Tree of Life (iTOL) v6: recent updates to the phylogenetic tree display and annotation tool. Nucleic Acids Res 2024;52:W78–W82.", "10.1093/nar/gkae268"),
    "checkm": ("Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW. CheckM: assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. Genome Res 2015;25:1043–1055.", "10.1101/gr.186072.114"),
    "chun2018": ("Chun J, Oren A, Ventosa A, Christensen H, Arahal DR, et al. Proposed minimal standards for the use of genome data for the taxonomy of prokaryotes. Int J Syst Evol Microbiol 2018;68:461–466.", "10.1099/ijsem.0.002516"),
    "riesco2024": ("Riesco R, Trujillo ME. Update on the proposed minimal standards for the use of genome data for the taxonomy of prokaryotes. Int J Syst Evol Microbiol 2024;74:006300.", "10.1099/ijsem.0.006300"),
    "kim2014": ("Kim M, Oh H-S, Park S-C, Chun J. Towards a taxonomic coherence between average nucleotide identity and 16S rRNA gene sequence similarity for species demarcation of prokaryotes. Int J Syst Evol Microbiol 2014;64:346–351.", "10.1099/ijs.0.059774-0"),
    "icnp2023": ("Oren A, Arahal DR, Göker M, Moore ERB, Rossello-Mora R, et al. International Code of Nomenclature of Prokaryotes. Prokaryotic Code (2022 Revision). Int J Syst Evol Microbiol 2023;73:005585.", "10.1099/ijsem.0.005585"),
    # méthodes de laboratoire du modèle (sections à compléter)
    "sasser1990": ("Sasser M. Identification of bacteria by gas chromatography of cellular fatty acids. MIDI Technical Note 101. Newark, DE: MIDI Inc; 1990.", ""),
    "schleifer1972": ("Schleifer KH, Kandler O. Peptidoglycan types of bacterial cell walls and their taxonomic implications. Bacteriol Rev 1972;36:407–477.", "10.1128/br.36.4.407-477.1972"),
    "minnikin1984": ("Minnikin DE, O'Donnell AG, Goodfellow M, Alderson G, Athalye M, et al. An integrated procedure for the extraction of bacterial isoprenoid quinones and polar lipids. J Microbiol Methods 1984;2:233–241.", "10.1016/0167-7012(84)90018-6"),
    "tindall2007": ("Tindall BJ, Sikorski J, Smibert RA, Krieg NR. Phenotypic characterization and the principles of comparative systematics. In: Reddy CA, Beveridge TJ, Breznak JA, Marzluf GA, Schmidt TM, et al. (editors). Methods for General and Molecular Microbiology. Washington, DC: ASM Press; 2007. pp. 330–393.", ""),
}

TBC = "[TO BE COMPLETED]"


def tbc(what=""):
    return f"[TO BE COMPLETED: {what}]" if what else TBC


class RefBook:
    """Numérote les références dans l'ordre de première citation ([1], [2, 3], [4–7])."""

    def __init__(self, bib):
        self.order, self.extra = [], {}
        self.bib = bib

    def text(self, k):
        if k in METHOD_REFS:
            return METHOD_REFS[k][0]
        if k in self.extra:
            return self.extra[k]
        if self.bib is not None and k in self.bib.index:
            return str(self.bib.loc[k, "reference"])
        return None

    def cite(self, *keys):
        nums = []
        for k in keys:
            if not k or self.text(k) is None:
                continue
            if k not in self.order:
                self.order.append(k)
            nums.append(self.order.index(k) + 1)
        if not nums:
            return ""
        nums = sorted(set(nums))
        out, i = [], 0
        while i < len(nums):
            j = i
            while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                j += 1
            out.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else ", ".join(str(x) for x in nums[i:j + 1]))
            i = j + 1
        return "[" + ", ".join(out) + "]"

    def listing(self):
        return [f"{n}.\t{self.text(k)}" for n, k in enumerate(self.order, 1)]


# ---------------------------------------------------------------------
#  Données communes aux tableaux et au manuscrit
# ---------------------------------------------------------------------

def strain_of(r):
    """Souche d'une ligne du jeu d'analyse (pour vos génomes : dernier mot du nom de fichier)."""
    s = str(r.get("strain", "") or "")
    if s and s != "nan":
        return s
    if r.get("role") == "user":
        return str(r["species"]).split()[-1]
    return ""


def md_species(name):
    """Nom en italique (*…*) : binôme, « sp. », « sp. nov. », « subsp. »."""
    w = str(name).split()
    if not w:
        return ""
    if len(w) >= 2 and w[1] in ("sp.",):
        rest = " ".join(w[2:])
        return f"*{w[0]}* sp." + (f" {rest}" if rest else "")
    if "subsp." in w:
        k = w.index("subsp.")
        return f"*{' '.join(w[:k])}* subsp. *{' '.join(w[k + 1:])}*"
    return f"*{' '.join(w[:2])}*" + (" " + " ".join(w[2:]) if len(w) > 2 else "")


def md_abbr(name):
    w = str(name).split()
    if len(w) >= 2 and w[1] not in ("sp.",):
        return f"*{w[0][0]}. {' '.join(w[1:])}*"
    return md_species(name)


def Tm(strain):
    """Souche type avec T en exposant (marquage ^{T})."""
    s = strain_T(strain)
    return s[:-1] + "^{T}" if s.endswith("T") else s


_GSTATS = {}


def genome_stats_user(ctx, r):
    """Taille / G+C / contigs pour vos génomes (calculés sur le FASTA, mis en cache)."""
    rid = r["id"] if "id" in r else r.name
    f = genome_file(ctx, rid)
    if str(f) in _GSTATS:
        return _GSTATS[str(f)]
    try:
        _GSTATS[str(f)] = fasta_stats(f) if f.exists() else {}
    except Exception:
        _GSTATS[str(f)] = {}
    return _GSTATS[str(f)]


def taxo_data(ctx):
    gt = ctx.analysis_set().copy()
    gt["strain2"] = [strain_of(r) for _, r in gt.iterrows()]
    g = gt.set_index("id")
    ani, aai, ddh = load_ogri(ctx)
    cf = ctx.p("ogri", "clusters_candidats.json")
    clusters = json.load(open(cf)) if cf.exists() else []
    groups = [c for c in clusters if len(c) > 1]
    interps = [classify_cluster(ctx, grp, gt) for grp in groups]
    singles = user_singletons(ctx, gt, clusters)
    novel, member = [], []
    for res in interps:
        for r in res:
            if r["kind"] == "user_new":
                novel.append(r["junior"])
            elif r["kind"] == "user_member":
                member.append((r["junior"], r["senior"]))
    for u in singles:
        c = closest_to(ctx, u, gt)
        if c and not (c["ANI"] >= float(ctx.th.get("ani_species", 95))):
            novel.append(u)
        elif c:
            member.append((u, c["ref"]))
    novel = list(dict.fromkeys(novel))
    reclass = [r for res in interps for r in res if r["kind"] in ("synonym", "synonym?", "subspecies")]
    mode = "novel" if novel else ("reclass" if reclass else ("member" if member else "survey"))
    ing = [i for i in gt.loc[gt.role == "ingroup", "id"]]
    og = list(gt.loc[gt.role == "outgroup", "id"])
    bibf = ctx.p("articles", "bibliography.tsv")
    bib = pd.read_csv(bibf, sep="\t", dtype=str).fillna("").drop_duplicates("key").set_index("key") if bibf.exists() else None
    descf = ctx.p("articles", "species_descriptions.tsv")
    desc = (pd.read_csv(descf, sep="\t", dtype=str).fillna("").set_index("species")["key"].to_dict()
            if descf.exists() else {})
    ltf = ctx.p("articles", "Literature_traits.xlsx")
    lit = pd.read_excel(ltf, dtype=str).fillna("").set_index("Species") if ltf.exists() else pd.DataFrame()
    gpf = ctx.p("articles", "genus_publications.tsv")
    gpubs = pd.read_csv(gpf, sep="\t", dtype=str).fillna("") if gpf.exists() and gpf.stat().st_size > 1 else pd.DataFrame()
    gif = ctx.p("infos", "genres_LPSN.tsv")
    ginfo = pd.read_csv(gif, sep="\t", dtype=str).fillna("") if gif.exists() else pd.DataFrame()
    t16 = ctx.p("rrna", "comparaison_16S_depot_vs_genome.tsv")
    r16 = pd.read_csv(t16, sep="\t", dtype=str).fillna("").set_index("id") if t16.exists() else pd.DataFrame()
    return dict(gt=gt, g=g, ani=ani, aai=aai, ddh=ddh, clusters=clusters, groups=groups, interps=interps,
                singles=singles, novel=novel, member=member, reclass=reclass, mode=mode, ing=ing, og=og,
                bib=bib, desc=desc, lit=lit, gpubs=gpubs, ginfo=ginfo, r16=r16)


def label_md(D, i, novel_style=False):
    """Libellé d'une souche : *Genus species* STRAIN^{T} ; vos génomes : STRAIN^{T} (nouvelle espèce) ou *Genus* sp. STRAIN."""
    r = D["g"].loc[i]
    st = r["strain2"]
    if r["role"] == "user":
        return f"{st}^{{T}}" if (novel_style and i in D["novel"]) else md_species(r["species"])
    return f"{md_species(r['species'])} {Tm(st)}".strip()


def ranked_by_ani(D, focal):
    """Souches types (ingroup) triées par ANI décroissante avec la/les souche(s) focale(s)."""
    def best(j):
        v = [ani_pair(D["ani"], f, j) for f in focal]
        v = [x for x in v if not pd.isna(x)]
        w = [aai_pair(D["aai"], f, j) for f in focal]
        w = [x for x in w if not pd.isna(x)]
        return (max(v) if v else 0, max(w) if w else 0)
    return sorted([j for j in D["ing"] if j not in focal], key=best, reverse=True)


def rank_16S(ctx, D, focal):
    out = []
    for j in D["ing"]:
        if j == focal:
            continue
        r = rrna_identity(ctx, focal, j)
        if r and not pd.isna(r[0]):
            out.append((j, r[0], r[1]))
    return sorted(out, key=lambda x: -x[1])


# ---------------------------------------------------------------------
#  Tableaux (format du modèle IJSEM)
# ---------------------------------------------------------------------

def table1_rows(ctx, D, order):
    """Tableau 1 : caractéristiques des gènes 16S et des génomes."""
    rows = []
    for i in order:
        r = D["g"].loc[i]
        x = D["r16"].loc[i] if i in D["r16"].index else {}
        if r["role"] == "user":
            st = genome_stats_user(ctx, r)
            seq = rrna_seq(ctx, i)
            size = st.get("size_bp", r.get("size_bp", ""))
            gc = st.get("gc", r.get("gc", ""))
            acc16, len16 = "pending", (str(len(seq)) if seq is not None else "n.d.")
            asm, level = "pending", "Contig"
            genes, comp, cont = "n.d.", "n.d.", "n.d."
        else:
            size, gc = r.get("size_bp", ""), r.get("gc", "")
            if str(size) in ("", "nan") or str(gc) in ("", "nan"):
                st = genome_stats_user(ctx, r)
                size, gc = st.get("size_bp", size), st.get("gc", gc)
            acc16 = r.get("acc_16S", "") or "n.d."
            len16 = (x.get("len_deposit", "") if len(x) else "") or "n.d."
            asm, level = r["assembly"], (r.get("level", "") if str(r.get("level", "")) not in ("", "nan") else "n.d.")
            genes = r.get("genes", "") if str(r.get("genes", "")) not in ("", "nan") else "n.d."
            comp, cont = fnum(r.get("checkm_completeness", ""), 2), fnum(r.get("checkm_contamination", ""), 2)
        try:
            size_mb = fnum(float(size) / 1e6, 1)
        except (TypeError, ValueError):
            size_mb = "n.d."
        rows.append([label_md(D, i, novel_style=True), acc16, len16, accession_genome({"assembly": asm, "role": r["role"]}) if asm != "pending" else "pending",
                     size_mb, level, fnum(gc, 1), str(genes).replace(".0", ""), comp, cont])
        rows[-1] = [("n.d." if x in ("–", "", "nan") else x) for x in rows[-1]]
    return rows


TABLE1_TOP = [("Species", 1), ("16S rRNA gene sequences", 2), ("Genomic features", 7)]
TABLE1_SUB = ["Species", "Accession number", "Length (bp)", "GenBank assembly accession", "Size (Mb)", "Assembly level",
              "GC %", "Genes", "Completeness (%)\\*", "Contamination (%)\\*"]
TABLE1_W = [7.8, 2.0, 1.5, 3.0, 1.25, 2.25, 1.25, 1.25, 2.25, 2.5]


def table4_block(D, focal, others, og):
    """Tableau 4 : dDDH (d4), ANI et AAI entre la/les souche(s) focale(s) et les souches types."""
    top = [("Species", 1)] + [(label_md(D, f, novel_style=True), 3) for f in focal]
    sub = ["Species"] + ["dDDH (d4)\\*", "ANI", "AAI"] * len(focal)
    rows = []
    for j in others + og:
        lab = label_md(D, j) + ("\\*\\*" if j in og else "")
        row = [lab]
        for f in focal:
            if j == f:
                row += ["–", "–", "–"]
                continue
            a_ = ani_pair(D["ani"], f, j)
            row += [ddh_txt(D["ddh"], f, j), fnum(a_, 1) if not pd.isna(a_) else "<75", fnum(aai_pair(D["aai"], f, j), 1)]
        rows.append(row)
    return top, sub, rows


TRAIT_ROWS_PHENO = ["Isolation source", "Gram stain", "Cell morphology", "Motility", "Oxygen requirement", "Colony colour",
                    "Catalase", "Oxidase", "Temperature range (°C)", "pH range", "NaCl range (%, w/v)"]
TRAIT_ROWS_CHEMO = ["Cell-wall diamino acid", "Menaquinones", "Polar lipids", "Major fatty acids"]


def traits_table(ctx, D, cols, rows_keys, rb=None, add_gc=False):
    """Tableaux 2/3 : caractères différentiels (souche(s) de l'étude : à compléter ; autres : descriptions originales)."""
    head = ["Characteristic"]
    for i in cols:
        r = D["g"].loc[i]
        lab = label_md(D, i, novel_style=True)
        if r["role"] != "user" and rb is not None:
            k = D["desc"].get(r["species"], "")
            c = rb.cite(k) if k else ""
            lab += (f" {c}" if c else "")
        head.append(lab)
    body = []
    for key in rows_keys:
        row = [key]
        for i in cols:
            r = D["g"].loc[i]
            if r["role"] == "user":
                row.append(TBC)
            else:
                v = D["lit"].loc[r["species"], key] if (len(D["lit"]) and r["species"] in D["lit"].index and key in D["lit"].columns) else ""
                row.append(v if v else "ND")
        body.append(row)
    if add_gc:
        row = ["DNA G+C content (mol%, genome)"]
        for i in cols:
            r = D["g"].loc[i]
            gc = genome_stats_user(ctx, r).get("gc", "") if r["role"] == "user" else r.get("gc", "")
            row.append(fnum(gc, 1))
        body.append(row)
    return head, body


def add_rich(par, text, bold_all=False, size=None, italic_species=False, species_names=None, italic_all=False):
    """Texte enrichi : *italique*, ^{exposant}, [TO BE COMPLETED…]/[VERIFY…] surlignés en jaune."""
    from docx.shared import Pt
    from docx.enum.text import WD_COLOR_INDEX
    if italic_species and "*" not in text:
        text = re.sub(r"\b([A-Z][a-z]+ [a-z]{3,}(?: subsp\. [a-z]+)?)\b(?=\s|$|,|\)|\.)",
                      lambda m: f"*{m.group(1)}*" if not m.group(1).split()[1] in ("et", "and", "sp", "the") else m.group(1), text)
    text = str(text).replace("\\*", "\x00")  # « \* » = astérisque littéral (notes de tableaux)
    parts = re.split(r"(\*[^*]+\*|\^\{[^}]+\}|\[(?:TO BE COMPLETED|TO BE ADAPTED|VERIFY)[^\]]*\])", text)
    for part in parts:
        if not part:
            continue
        hl = False
        if part.startswith("*") and part.endswith("*") and len(part) > 1:
            run_ = par.add_run(part[1:-1].replace("\x00", "*"))
            run_.italic = True
        elif part.startswith("^{"):
            run_ = par.add_run(part[2:-1].replace("\x00", "*"))
            run_.font.superscript = True
        else:
            run_ = par.add_run(part.replace("\x00", "*"))
            hl = bool(re.match(r"\[(?:TO BE COMPLETED|TO BE ADAPTED|VERIFY)", part))
        if hl:
            run_.font.highlight_color = WD_COLOR_INDEX.YELLOW
        if bold_all:
            run_.bold = True
        if italic_all:
            run_.italic = True
        if size:
            run_.font.size = Pt(size)
    return par


def docx_table(doc, number, caption, top, sub, rows, notes=(), font_size=9, widths=None):
    """Tableau Word au format du modèle : légende « Table n … », en-tête sur deux lignes fusionnées, notes."""
    from docx.shared import Pt
    p = doc.add_paragraph(style="Normal")
    add_rich(p, f"Table {number} ", bold_all=True)
    add_rich(p, caption)
    ncol = len(sub)
    two = top is not None and any(sp_ > 1 for _, sp_ in top)
    t = doc.add_table(rows=2 if two else 1, cols=ncol)
    t.style = "Table Grid"
    if two:
        c = 0
        for lab, span in top:
            cell = t.rows[0].cells[c]
            if span > 1:
                cell = cell.merge(t.rows[0].cells[c + span - 1])
            cell.text = ""
            add_rich(cell.paragraphs[0], lab, bold_all=True, size=font_size)
            c += span
        for j, lab in enumerate(sub):
            if top[0][0] == lab and j == 0:
                t.rows[0].cells[0].merge(t.rows[1].cells[0])
                continue
            cell = t.rows[1].cells[j]
            cell.text = ""
            add_rich(cell.paragraphs[0], lab, bold_all=True, size=font_size)
    else:
        for j, lab in enumerate(sub):
            cell = t.rows[0].cells[j]
            cell.text = ""
            add_rich(cell.paragraphs[0], lab, bold_all=True, size=font_size)
    for row in rows:
        cells = t.add_row().cells
        for j, v in enumerate(row):
            cells[j].text = ""
            add_rich(cells[j].paragraphs[0], str(v), size=font_size)
    if widths is None:  # 1re colonne large (noms d'espèces), autres colonnes réparties
        first = 7.0 if ncol <= 4 else 5.0
        widths = [first] + [max(1.2, (16.5 - first) / max(ncol - 1, 1))] * (ncol - 1)
    from docx.shared import Cm
    t.autofit = False
    for j, col in enumerate(t.columns):
        if j < len(widths):
            col.width = Cm(widths[j])  # grille du tableau (lue par LibreOffice)
    for row in t.rows:
        for j, c in enumerate(row.cells):
            if j < len(widths):
                c.width = Cm(widths[j])
            for par_ in c.paragraphs:  # interligne simple dans les cellules
                par_.paragraph_format.line_spacing = 1.0
                par_.paragraph_format.space_after = Cm(0)
    for n_ in notes:
        q = doc.add_paragraph(style="Normal")
        add_rich(q, n_, size=font_size)
    doc.add_paragraph()
    return t


def set_orientation(doc, landscape):
    """Nouvelle section (nouvelle page) en paysage ou portrait, comme le Tableau 1 du modèle."""
    from docx.enum.section import WD_ORIENT, WD_SECTION
    prev = doc.sections[-1]
    sec = doc.add_section(WD_SECTION.NEW_PAGE)
    w, h = prev.page_width, prev.page_height
    if landscape:
        sec.orientation = WD_ORIENT.LANDSCAPE
        sec.page_width, sec.page_height = max(w, h), min(w, h)
    else:
        sec.orientation = WD_ORIENT.PORTRAIT
        sec.page_width, sec.page_height = min(w, h), max(w, h)
    return sec


def andjoin(xs):
    xs = [x for x in xs if x]
    return xs[0] if len(xs) == 1 else (", ".join(xs[:-1]) + " and " + xs[-1] if xs else "")


def lc(k):
    return k if k.startswith("Gram") else (k[0].lower() + k[1:] if len(k) > 1 and k[1].islower() else k)


def growth_txt(L):
    """« growth at 5–35 °C (optimum 25–30 °C), pH 5–10 (optimum pH 7–8) and 0–13% (w/v) NaCl »."""
    out = []
    t = L.get("Temperature range (°C)", "")
    if t:
        out.append("growth at " + re.sub(r"(\d)(?=\)|$)", r"\1 °C", t))
    ph = L.get("pH range", "")
    if ph:
        out.append("pH " + ph.replace("(optimum ", "(optimum pH "))
    na = L.get("NaCl range (%, w/v)", "")
    if na:
        out.append(re.sub(r"(\d)(?=\)|$)", r"\1%", na) + " (w/v) NaCl")
    return andjoin(out)


def plain(s):
    """Retire le balisage (*, ^{}) pour Excel."""
    s = str(s).replace("\\*", "\x00")
    return re.sub(r"\^\{([^}]*)\}", r"\1", s).replace("*", "").replace("\x00", "*")


def xlsx_table(xw, sheet, top, sub, rows):
    if top is not None and any(sp_ > 1 for _, sp_ in top):
        cols, k = [], 0
        for lab, span in top:
            for _ in range(span):
                cols.append((plain(lab), plain(sub[k])))
                k += 1
        df = pd.DataFrame([[plain(v) for v in r] for r in rows], columns=pd.MultiIndex.from_tuples(cols))
        df = df.set_index(cols[0])
        df.index.name = plain(sub[0])
        df.to_excel(xw, sheet_name=sheet[:31])
    else:
        pd.DataFrame([[plain(v) for v in r] for r in rows], columns=[plain(c) for c in sub]).to_excel(xw, sheet_name=sheet[:31], index=False)


def table_plan(ctx, D, rb=None):
    """Construit les tableaux 1–4 (contenu identique dans Tables.docx et dans le manuscrit)."""
    mode = D["mode"]
    nmax = int(ctx.cfg.get("table_max_rows", 30))
    if mode == "novel":
        focal = D["novel"][:1]
    elif mode == "reclass":
        focal = []
        for r in D["reclass"]:
            focal += [r["senior"], r["junior"]]
        focal = list(dict.fromkeys(focal))
    elif mode == "member":
        focal = [D["member"][0][0]]
    else:
        focal = []
    others = ranked_by_ani(D, focal) if focal else sorted(D["ing"], key=lambda i: D["g"].loc[i, "species"])
    users = [u for u in D["gt"].loc[D["gt"].role == "user", "id"] if u not in focal]
    order1 = focal + users + others + D["og"]
    t1 = (TABLE1_TOP, TABLE1_SUB, table1_rows(ctx, D, order1))
    t4 = []
    if focal:
        t4.append(table4_block(D, focal if mode != "reclass" else focal[:2], others[:nmax], D["og"]))
        if mode == "reclass" and len(focal) > 2:
            for k in range(2, len(focal), 2):
                t4.append(table4_block(D, focal[k:k + 2], ranked_by_ani(D, focal[k:k + 2])[:nmax], D["og"]))
    cmp_cols = (focal + others[:3]) if mode in ("novel", "member") else (focal or others[:4])
    t2 = traits_table(ctx, D, cmp_cols, TRAIT_ROWS_PHENO, rb, add_gc=True)
    t3 = traits_table(ctx, D, cmp_cols, TRAIT_ROWS_CHEMO, rb)
    return dict(focal=focal, others=others, t1=t1, t2=t2, t3=t3, t4=t4, cmp_cols=cmp_cols)


def table_captions(D, plan):
    mode, focal = D["mode"], plan["focal"]
    genus = f"*{D['g'].loc[D['ing'][0], 'species'].split()[0]}*" if D["ing"] else "*Genus*"
    fl = label_md(D, focal[0], novel_style=True) if focal else ""
    og = label_md(D, D["og"][0]) if D["og"] else ""
    c1 = ("Characteristics of the 16S rRNA genes and the genome sequences used in this study",
          ["\\*Quality analysis (CheckM) as reported by NCBI for GenBank assemblies [checkm]. "
           "n.d., not determined; pending, accession number to be assigned after deposition in GenBank."])
    if mode == "novel":
        c2 = f"Differential characteristics of strain {fl} and the type strains of the nearest recognized species of the genus {genus}"
        c3 = f"Differential chemotaxonomic characteristics of strain {fl} in comparison with the closely related type strains"
        c4 = f"dDDH, ANI and AAI values (%) for pairwise comparisons of strain {fl} and the type strains of the genus {genus}"
    elif mode == "reclass":
        c2 = f"Differential characteristics of the type strains of the species of the genus {genus} studied"
        c3 = "Chemotaxonomic characteristics of the type strains studied"
        c4 = f"dDDH, ANI and AAI values (%) for pairwise comparisons between the type strains studied and the type strains of the genus {genus}"
    else:
        c2 = f"Characteristics of the type strains of the genus {genus} studied"
        c3 = "Chemotaxonomic characteristics of the type strains studied"
        c4 = f"dDDH, ANI and AAI values (%) for pairwise comparisons of strain {fl} and the type strains of the genus {genus}"
    n2 = ("Data for the reference type strains were extracted automatically from the original species descriptions "
          "(reference given after each name) [VERIFY against the original articles]; data for the strain(s) of this "
          "study are to be completed. +, positive; −, negative; ND, no data available. G+C contents were calculated "
          "from the genome sequences.")
    n3 = ("Data for the reference type strains were extracted automatically from the original species descriptions "
          "[VERIFY against the original articles]. ND, no data available.")
    n4 = ["\\* Formula d4 is independent of genome length and is thus robust against the use of incomplete draft genomes.",
          (f"\\*\\* {og} was used as an outgroup." if og else ""),
          "<75, ANI below the detection limit of FastANI (distantly related genomes)."]
    if not D["ddh"]:
        n4.append("n.d., not determined (TYGS results not yet imported) [TO BE COMPLETED: dDDH values from TYGS].")
    return dict(c1=c1, c2=(c2, [n2]), c3=(c3, [n3]), c4=(c4, [x for x in n4 if x]))


def step_tables(ctx):
    D = taxo_data(ctx)
    gt = D["gt"]
    out = ctx.d["tab"]
    plan = table_plan(ctx, D)
    cap = table_captions(D, plan)
    from docx import Document
    doc = Document(str(Path(__file__).with_name("ijsem_template.docx"))) if Path(__file__).with_name("ijsem_template.docx").exists() else Document()
    doc.core_properties.author = ""
    doc.add_paragraph(f"Tables — {ctx.name}", style="Heading 1")
    rb = RefBook(D["bib"])
    rb_note = lambda s: s.replace("[checkm]", rb.cite("checkm"))
    set_orientation(doc, landscape=True)
    docx_table(doc, 1, cap["c1"][0], *plan["t1"], notes=[rb_note(n) for n in cap["c1"][1]], widths=TABLE1_W)
    set_orientation(doc, landscape=False)
    h2, b2 = plan["t2"]
    docx_table(doc, 2, cap["c2"][0], None, h2, b2, notes=cap["c2"][1])
    h3, b3 = plan["t3"]
    docx_table(doc, 3, cap["c3"][0], None, h3, b3, notes=cap["c3"][1])
    for k, blk in enumerate(plan["t4"]):
        num = "4" if len(plan["t4"]) == 1 else f"4{'abcdefghij'[k]}"
        docx_table(doc, num, cap["c4"][0], *blk, notes=cap["c4"][1])
    doc.save(out / "Tables.docx")
    with pd.ExcelWriter(out / "Table1_16S_and_genome_characteristics.xlsx") as xw:
        xlsx_table(xw, "Table 1", *plan["t1"])
    with pd.ExcelWriter(out / "OGRI_tables.xlsx") as xw:
        for k, blk in enumerate(plan["t4"]):
            xlsx_table(xw, f"Table 4{'abcdefghij'[k] if len(plan['t4']) > 1 else ''}", *blk)
        if not plan["t4"]:
            pd.DataFrame({"info": ["No focal strain or candidate group detected"]}).to_excel(xw, sheet_name="Table 4", index=False)
    with pd.ExcelWriter(out / "Differential_characteristics.xlsx") as xw:
        xlsx_table(xw, "Table 2 phenotypic", None, *plan["t2"])
        xlsx_table(xw, "Table 3 chemotaxonomic", None, *plan["t3"])
    # matrices complètes
    ani, aai, ddh = D["ani"], D["aai"], D["ddh"]
    lab = {i: plain(label_md(D, i)) for i in gt["id"]}
    with pd.ExcelWriter(out / "Full_matrices_ANI_AAI_dDDH.xlsx") as xw:
        ani.rename(index=lab, columns=lab).round(2).to_excel(xw, sheet_name="ANI")
        aai.rename(index=lab, columns=lab).round(2).to_excel(xw, sheet_name="AAI")
        if ddh:
            ids = list(ani.index)
            m = pd.DataFrame("", index=ids, columns=ids)
            for (a, b), v in ddh.items():
                if a in m.index and b in m.columns:
                    m.loc[a, b] = ddh_txt(ddh, a, b)
            m.rename(index=lab, columns=lab).to_excel(xw, sheet_name="dDDH_d4")
    # interprétation (anglais)
    interp = []
    for res in D["interps"]:
        for r in res:
            code = {"synonym": "synonym", "synonym?": "provisional", "subspecies": "subspecies", "distinct": "distinct",
                    "user_member": "member", "user_new": "novel"}[r["kind"]]
            interp.append({"Genome (later name)": lab[r["junior"]], "Compared with (earlier name, priority)": lab[r["senior"]],
                           "Year (earlier)": str(r["year_senior"]).replace("9999", ""),
                           "Year (later)": str(r["year_junior"]).replace("9999", ""),
                           "ANI (%)": fnum(r["ANI"], 2), "AAI (%)": fnum(r["AAI"], 2), "dDDH d4 (%)": r["dDDH_txt"],
                           "16S rRNA (%)": fnum(r["r16"][0], 2) if r["r16"] else "n.d.",
                           "Interpretation": r["verdict"], "Code": code})
    for u in D["singles"]:
        c = closest_to(ctx, u, gt)
        if c:
            nov = not (c["ANI"] >= float(ctx.th.get("ani_species", 95)))
            interp.append({"Genome (later name)": lab[u] + " (your genome)",
                           "Compared with (earlier name, priority)": lab[c["ref"]] + " (closest)",
                           "ANI (%)": fnum(c["ANI"], 2) if not pd.isna(c["ANI"]) else "< 75 (not measurable)",
                           "AAI (%)": fnum(c["AAI"], 2), "dDDH d4 (%)": c["dDDH_txt"],
                           "16S rRNA (%)": fnum(c["r16"][0], 2) if c["r16"] else "n.d.",
                           "Interpretation": ("below the species thresholds: candidate novel species (to be confirmed with TYGS dDDH)"
                                              if nov else "to be examined"), "Code": "novel" if nov else "examine"})
    pd.DataFrame(interp).to_excel(out / "Taxonomic_interpretation.xlsx", index=False)
    for old_ in ("Interpretation_taxonomique.xlsx", "Matrices_completes_ANI_AAI_dDDH.xlsx", "Tableaux_OGRI.xlsx",
                 "Tableau_caracteristiques_genomiques_et_16S.xlsx", "Tableaux.docx"):
        try:
            (out / old_).unlink(missing_ok=True)
        except OSError:  # fichier ouvert dans Word/Excel sous Windows : on le laisse
            log.warning(f"[Tableaux] Ancien fichier {old_} ouvert ailleurs : non supprimé (fermez-le, vous pourrez le supprimer)")
    log.info("[Tableaux] -> 07_Tableaux/")


# =====================================================================
#  ÉTAPE 10 : manuscrit IJSEM (modèle MS_H202) + fichier des références des méthodes
# =====================================================================

def tool_versions(ctx):
    f = ctx.p("infos", "versions_outils.tsv")

    def pipv(pkg):
        try:
            from importlib.metadata import version
            return version(pkg)
        except Exception:
            return "?"
    v = {
        "FastANI": tool_version(["fastANI", "--version"]),
        "FastAAI": pipv("FastAAI"),
        "DIAMOND": tool_version(["diamond", "version"]),
        "MUSCLE": re.sub(r"\.(linux|osx|win)\w*$", "", tool_version(["muscle", "-version"])),
        "IQ-TREE": tool_version([which("iqtree2", "iqtree", "iqtree3") or "iqtree", "--version"]),
        "RapidNJ": "2.3.2",
        "MPBoot": tool_version([which("mpboot", "mpboot-avx") or "mpboot", "-h"]),
        "barrnap": tool_version(["barrnap", "--version"]),
        "EasyCGTree": "4.2",
        "Prodigal": tool_version(["prodigal", "-v"]),
        "HMMER": tool_version(["hmmsearch", "-h"]),
        "trimAl": tool_version(["trimal", "--version"]),
        "FastTree": tool_version([which("FastTree", "fasttree") or "FastTree"]),
        "Biopython": pipv("biopython"),
        "SciPy": pipv("scipy"),
        "Matplotlib": pipv("matplotlib"),
        "pandas": pipv("pandas"),
        "python-docx": pipv("python-docx"),
        "Python": sys.version.split()[0],
        "pipeline": VERSION,
    }
    pd.Series(v).to_csv(f, sep="\t", header=False)
    return v


def step_date(ctx, step):
    f = ctx.done_flag(step)
    return dt.datetime.fromtimestamp(f.stat().st_mtime).strftime("%d %B %Y") if f.exists() else dt.date.today().strftime("%d %B %Y")


_CIT = re.compile(r"\[(\d+(?:\s*[–-]\s*\d+)?(?:\s*,\s*\d+(?:\s*[–-]\s*\d+)?)*)\]")


def renumber_citations(text, old_rb, new_rb):
    """« [3, 5–7] » (numérotation du manuscrit) -> numérotation propre au document de méthodologie."""
    def rep(m):
        keys = []
        for part in m.group(1).split(","):
            ab = re.split(r"\s*[–-]\s*", part.strip())
            lo, hi = int(ab[0]), int(ab[-1])
            keys += [old_rb.order[k - 1] for k in range(lo, hi + 1) if 0 < k <= len(old_rb.order)]
        return new_rb.cite(*keys) or m.group(0)
    return _CIT.sub(rep, text)


def methods_references(ctx, v, methods=None):
    """Fichier des références de chaque manipulation (outil, version, paramètres, référence, date)."""
    th = ctx.th
    bs = int(ctx.cfg.get("bootstrap", 1000))
    R = lambda k: METHOD_REFS[k][0]
    U = lambda k: (("https://doi.org/" + METHOD_REFS[k][1]) if METHOD_REFS[k][1] and not METHOD_REFS[k][1].startswith("http") else METHOD_REFS[k][1])
    rows = [
        ("Taxon list and nomenclature", "LPSN", "online (accessed)", f"source: {ctx.url}; correct names only", "lpsn", "lpsn"),
        ("Type-strain genome retrieval", "NCBI Datasets API", "v2", "type material only; current assemblies; best assembly level/N50", "ncbi_datasets", "lpsn"),
        ("16S rRNA gene retrieval", "NCBI Entrez (efetch)", "online", "accession numbers from LPSN", "ncbi_datasets", "rrna16s"),
        ("16S rRNA gene of the strains of this study", "Sanger sequences (mes_genomes/16S_Sanger)", "—",
         "used in priority for the 16S trees; otherwise genome-extracted copy (see 16S_sequence_sources)", "", "rrna16s"),
        ("16S rRNA gene extraction from genomes", "barrnap", v.get("barrnap", "?"), "--kingdom bac; full-length copies", "barrnap", "rrna16s"),
        ("16S rRNA gene pairwise similarity", "Biopython PairwiseAligner", v.get("Biopython", "?"), "global alignment; identity over overlapping positions", "biopython", "rrna16s"),
        ("Literature search", "Europe PMC REST API + Unpaywall", "online", f"max {ctx.cfg.get('max_articles', 400)} references; open-access PDFs", "europepmc", "articles"),
        ("ANI", "FastANI", v.get("FastANI", "?"), "k-mer 16; fragment length 3000 bp; minimum fraction 0.2; reciprocal values averaged", "fastani", "ani"),
        ("AAI (estimation)", "FastAAI", v.get("FastAAI", "?"), "universal single-copy protein tetramers", "fastaai", "ani"),
        ("AAI (exact, values > 90%)", "DIAMOND (reciprocal best hits)", v.get("DIAMOND", "?"), "blastp; identity ≥30%; alignment ≥70% of the shorter protein", "diamond", "ani"),
        ("Gene prediction for AAI/core genome", "Prodigal", v.get("Prodigal", "?"), "default (single genome mode)", "prodigal", "ani"),
        ("ANI/AAI heatmap", "SciPy + Matplotlib", f"{v.get('SciPy', '?')} / {v.get('Matplotlib', '?')}", "hierarchical clustering: average linkage, Euclidean distance on ANI profiles", "scipy", "ani"),
        ("16S alignment", "MUSCLE", v.get("MUSCLE", "?"), "-align (default)", "muscle5", "trees16s"),
        ("16S ML tree", "IQ-TREE + ModelFinder", v.get("IQ-TREE", "?"), f"-m MFP; UFBoot2 {bs} replicates; SH-aLRT {bs} replicates", "iqtree2", "trees16s"),
        ("16S NJ tree", "RapidNJ", v.get("RapidNJ", "?"), f"Kimura 2-parameter distances; {bs} bootstrap replicates", "rapidnj", "trees16s"),
        ("16S MP tree", "MPBoot", v.get("MPBoot", "?"), f"-bb {bs} (bootstrap approximation)", "mpboot", "trees16s"),
        ("Core-genome phylogeny", "EasyCGTree", v.get("EasyCGTree", "?"),
         (lambda c: f"marker set {c['hmm']}; {CORE_APPROACH[c['tree']]}; {CORE_APP[c['tree_app']]}; trimAl {c['trim']}; "
                    f"{c.get('n_genes') or '?'} core genes")(core_saved(ctx)), "easycgtree", "coretree"),
        ("Core-gene detection", "HMMER (hmmsearch)", v.get("HMMER", "?"), f"{core_saved(ctx)['hmm']} profile HMMs; e-value 1e-10; gene and genome cut-offs 0.8", "hmmer", "coretree"),
        ("Alignment trimming", "trimAl", v.get("trimAl", "?"), f"{core_saved(ctx)['trim']} mode", "trimal", "coretree"),
        ((lambda c: ("Core-genome ML tree", "FastTree", v.get("FastTree", "?"), "JTT+CAT; SH-like local supports", "fasttree2", "coretree")
          if c["tree_app"] == "fasttree" else
          ("Core-genome ML tree", "IQ-TREE 2 (EasyCGTree)", "bundled", f"ModelFinder; UFBoot2 {bs}; SH-aLRT {bs}", "iqtree2", "coretree"))(core_saved(ctx))),
        *([("Core-genome species tree", "ASTRAL (weighted)", "bundled with EasyCGTree", "gene trees summarised; local posterior probabilities", "astral_w", "coretree")]
          if core_saved(ctx)["tree"] == "st" else
          [("Core-genome consensus tree", "Consense (PHYLIP)", "bundled with EasyCGTree", "majority-rule consensus of gene trees", "phylip", "coretree")]
          if core_saved(ctx)["tree"] == "cs" else []),
        ("dDDH and GBDP tree", "TYGS (GGDC)", "online", "formula d4 (reported) / d5 (tree); 100 pseudo-bootstrap replicates; FastME 2.1.6.1", "tygs2019", "tygs"),
        ("Species thresholds", "—", "—", f"ANI {th.get('ani_species', 95)}%; AAI {th.get('aai_species', 95)}%; dDDH {th.get('dddh_species', 70)}% (subspecies {th.get('dddh_subspecies', 79)}%); 16S {th.get('rrna16s_species', 98.65)}%", "riesco2024", "tables"),
        ("Figures (trees, heatmap)", "Matplotlib (SVG/PDF/PNG)", v.get("Matplotlib", "?"), "editable SVG text (Inkscape)", "matplotlib", "ani"),
        ("Tables and manuscript", "python-docx", v.get("python-docx", "?"), "IJSEM model layout", "", "article"),
    ]
    if ctx.p("chemo", "chemotaxonomy_results.json").exists():
        rows += [
            ("Chemotaxonomy: genome annotation", "BV-BRC (RASTtk annotations; Comprehensive Genome Analysis for the query strain)", "online",
             "public BV-BRC annotations of the reference type strains", "bvbrc", "chemotax"),
            ("Chemotaxonomy: pathways", "KEGG maps 00061, 01040, 00071, 00062, 00592, 00564, 00565, 00550, 00130", "online",
             "EC-number counts per pathway (strain × gene matrix)", "kegg", "chemotax"),
            ("Chemotaxonomy: PCA, distances, Ward", "NumPy / SciPy", f"{v.get('SciPy', '?')}",
             f"z-scores on reference strains; K = components ≥{100 * float(ctx.cfg.get('chemotax_variance', 0.8)):.0f}% variance; Ward linkage", "pca", "chemotax"),
            ("Chemotaxonomy: PCoA", "SciPy", f"{v.get('SciPy', '?')}", "Bray–Curtis dissimilarities; negative eigenvalues discarded", "braycurtis", "chemotax"),
        ]
    out = []
    for step, soft, ver, par, rk, sk in rows:
        out.append({"Step": step, "Software / database": soft, "Version": ver, "Key parameters": par,
                    "Reference": R(rk) if rk else "", "DOI / URL": U(rk) if rk else "",
                    "Date of analysis": step_date(ctx, sk), "_key": rk})
    df = pd.DataFrame(out)
    src16 = ctx.p("rrna", "16S_sequence_sources.tsv")
    src16 = pd.read_csv(src16, sep="\t", dtype=str).fillna("") if src16.exists() else pd.DataFrame()
    with pd.ExcelWriter(ctx.p("article", "Methods_references.xlsx")) as xw:
        df.drop(columns=["_key"]).to_excel(xw, sheet_name="Methods", index=False)
        if len(src16):
            src16.to_excel(xw, sheet_name="16S sources", index=False)
    # ---- document Word de méthodologie (texte + tableau + références numérotées)
    from docx import Document
    from docx.shared import Cm, Pt
    tmpl = Path(__file__).with_name("ijsem_template.docx")
    doc = Document(str(tmpl)) if tmpl.exists() else Document()
    doc.core_properties.author = ""
    styles = {x.name for x in doc.styles}
    st = lambda n: n if n in styles else "Normal"
    old_rb = methods[1] if methods else None
    rb = RefBook(old_rb.bib if old_rb is not None else None)
    if old_rb is not None:
        rb.extra.update(old_rb.extra)
    doc.add_paragraph(f"Methodology and references — {ctx.name}", style=st("Article title"))
    p_ = doc.add_paragraph(style=st("Normal"))
    add_rich(p_, f"Analyses generated with the TAXOGENOMICS pipeline v{VERSION} on {dt.date.today().strftime('%d %B %Y')} "
                 f"from {ctx.url}. Part 1 is the Materials and methods text of the manuscript, ready to cite, with the "
                 f"software versions and numbered references; Part 2 details every step (software, version, parameters, "
                 f"date); the reference list at the end covers both parts.")
    if methods and methods[0]:
        from docx.enum.text import WD_COLOR_INDEX
        doc.add_paragraph("Part 1 — Materials and methods (text to cite in the article)", style=st("Heading 1"))
        for sty, runs in methods[0]:
            q = doc.add_paragraph(style=st(sty))
            for txt, it, bd, sup, hl in runs:
                r_ = q.add_run(renumber_citations(txt, old_rb, rb))
                r_.italic, r_.bold, r_.font.superscript = it or None, bd or None, sup or None
                if hl:
                    r_.font.highlight_color = WD_COLOR_INDEX.YELLOW
        doc.add_paragraph("Part 2 — Detailed list of analyses, software versions and parameters", style=st("Heading 1"))
    sections = [
        ("Data retrieval", ["Taxon list and nomenclature", "Type-strain genome retrieval", "16S rRNA gene retrieval", "Literature search"]),
        ("16S rRNA gene analyses", ["16S rRNA gene of the strains of this study", "16S rRNA gene extraction from genomes", "16S rRNA gene pairwise similarity", "16S alignment",
                                    "16S ML tree", "16S NJ tree", "16S MP tree"]),
        ("Overall genome relatedness indices", ["ANI", "AAI (estimation)", "AAI (exact, values > 90%)",
                                                "Gene prediction for AAI/core genome", "ANI/AAI heatmap", "dDDH and GBDP tree", "Species thresholds"]),
        ("Core-genome phylogeny", ["Core-genome phylogeny", "Core-gene detection", "Alignment trimming", "Core-genome ML tree",
                                   "Core-genome species tree", "Core-genome consensus tree"]),
        ("In silico chemotaxonomy", ["Chemotaxonomy: genome annotation", "Chemotaxonomy: pathways", "Chemotaxonomy: PCA, distances, Ward", "Chemotaxonomy: PCoA"]),
        ("Figures, tables and manuscript", ["Figures (trees, heatmap)", "Tables and manuscript"]),
    ]
    byname = {r["Step"]: r for r in out}
    for title, steps_ in sections:
        doc.add_paragraph(title, style=st("Heading 2"))
        for nm in steps_:
            r = byname.get(nm)
            if not r:
                continue
            c = rb.cite(r["_key"]) if r["_key"] else ""
            vv = str(r["Version"])
            ver = (f" {vv}" if vv.startswith("v") else f" v{vv}") if vv not in ("—", "online", "online (accessed)", "?", "") else (" (online)" if "online" in vv else "")
            soft = "" if r["Software / database"] == "—" else f"{r['Software / database']}{ver}; "
            p_ = doc.add_paragraph(style=st("Normal"))
            add_rich(p_, f"{nm}: ", bold_all=True)
            add_rich(p_, soft.rstrip("; ") + (("; " if soft else "") + r["Key parameters"] if r["Key parameters"] else "")
                     + f"; date of analysis: {r['Date of analysis']}" + (f" {c}" if c else "") + ".")
    if len(src16):
        doc.add_paragraph("Origin of the 16S rRNA gene sequences used for the trees", style=st("Heading 2"))
        n_ext = src16["16S source used for trees"].str.startswith("Extracted").sum()
        p_ = doc.add_paragraph(style=st("Normal"))
        add_rich(p_, "Priority order: Sanger sequences of the strains of this study (mes_genomes/16S_Sanger), then 16S rRNA gene "
                     "sequences deposited in GenBank for the type strains, and only when neither was available, the longest 16S "
                     f"rRNA gene copy extracted from the genome assembly with barrnap. {int(n_ext)} sequence(s) were extracted "
                     f"from genome assemblies" + (" [VERIFY]." if n_ext else "."))
        docx_table(doc, "S1", "16S rRNA gene sequence used for each strain", None, list(src16.columns),
                   src16.values.tolist(), font_size=8, widths=[5.0, 1.6, 3.6, 3.2, 1.4, 3.2])
    doc.add_paragraph("Summary table", style=st("Heading 2"))
    docx_table(doc, "S2", "Analyses performed, software, versions, parameters and dates", None,
               ["Step", "Software / database", "Version", "Key parameters", "Date of analysis"],
               df[["Step", "Software / database", "Version", "Key parameters", "Date of analysis"]].values.tolist(),
               font_size=8, widths=[3.6, 3.4, 2.0, 5.5, 2.5])
    doc.add_paragraph("References", style=st("Bibliography"))
    for k_, key in enumerate(rb.order, 1):
        doi = METHOD_REFS[key][1] if key in METHOD_REFS else (rb.bib.loc[key, "doi"] if rb.bib is not None and key in rb.bib.index else "")
        link = ("https://doi.org/" + doi) if doi and not str(doi).startswith("http") else doi
        doc.add_paragraph(f"{k_}.\t{rb.text(key)}" + (f" {link}" if link else ""), style=st("Bibliography"))
    doc.save(ctx.p("article", "Methodology_and_references.docx"))
    ctx.p("article", "Methods_references.docx").unlink(missing_ok=True)
    return df


HABITATS = [
    (r"\bsoil|rhizospher|desert|sand\b|compost", "soil"),
    (r"marine|sea\b|seawater|ocean|coral|sponge|sediment|coastal|mangrove", "marine environments"),
    (r"salt|saline|saltern|brine|hypersaline", "saline environments"),
    (r"plant|root|leaf|leaves|stem|endophyt|seed|tobacco|flower", "plants"),
    (r"cheese|milk|dairy|food|fermented|meat|fish sauce|kimchi", "foods"),
    (r"human|clinical|patient|blood|urine|skin|wound|hospital", "human clinical specimens"),
    (r"insect|animal|faeces|feces|gut|intestin|larva|bird|fish\b|cattle|tick", "animals"),
    (r"\bair\b|dust|aerosol", "air"),
    (r"lake|river|freshwater|pond|groundwater|spring", "freshwater"),
    (r"glacier|ice\b|permafrost|antarctic|arctic|snow", "cold environments"),
    (r"sludge|wastewater|sewage|bioreactor|activated", "wastewater and sludge"),
    (r"mine|oil|petroleum|contaminated|polluted", "contaminated sites"),
]


def habitat_sentence(D, rb, genus_md):
    classes = defaultdict(list)
    for sp_ in D["g"].loc[D["ing"], "species"]:
        src = ""
        if len(D["lit"]) and sp_ in D["lit"].index:
            src = D["lit"].loc[sp_, "Isolation source"]
        if not src:
            iso = D["gt"].loc[D["gt"].species == sp_, "isolation_source"]
            src = str(iso.iloc[0]) if len(iso) and str(iso.iloc[0]).lower() not in ("missing", "nan", "not applicable", "") else ""
        if not src:
            continue
        for pat, lab in HABITATS:
            if re.search(pat, src, re.I):
                classes[lab].append(D["desc"].get(sp_, ""))
                break
    if not classes:
        return f"Species of the genus {genus_md} have been isolated from {tbc('habitats, with references')}."
    items = sorted(classes.items(), key=lambda kv: -len(kv[1]))
    parts = []
    for lab, keys in items:
        c = rb.cite(*[k for k in keys if k])
        parts.append(lab + (f" {c}" if c else ""))
    txt = ", ".join(parts[:-1]) + (", and " if len(parts) > 1 else "") + parts[-1]
    return f"Species belonging to the genus {genus_md} were isolated from various environments worldwide. These included {txt}."


def chemo_sentence(D, rb):
    if not len(D["lit"]):
        return f"Chemotaxonomically, {tbc('cell-wall diamino acid, menaquinones, polar lipids and major fatty acids of the genus, with references')}."
    lit = D["lit"][D["lit"].index.isin(D["g"].loc[D["ing"], "species"])]

    def common(col, split=True, min_frac=0.5):
        cnt, keys, n = defaultdict(int), defaultdict(list), 0
        for sp_, r in lit.iterrows():
            v = str(r.get(col, ""))
            if not v:
                continue
            n += 1
            for x in ([y.strip() for y in v.split(",")] if split else [v]):
                if x:
                    cnt[x] += 1
                    keys[x].append(D["desc"].get(sp_, ""))
        sel = [x for x, c in sorted(cnt.items(), key=lambda kv: -kv[1]) if n and c / n >= min_frac]
        ks = sorted({k for x in sel for k in keys[x] if k})
        return sel, ks, n
    out = []
    dap, k1, n1 = common("Cell-wall diamino acid", split=False)
    if dap:
        out.append(f"the cell-wall peptidoglycan contains {dap[0]} as the diagnostic diamino acid {rb.cite(*k1)}".rstrip())
    mk, k2, n2 = common("Menaquinones")
    if mk:
        out.append(f"the predominant menaquinone{'s are' if len(mk) > 1 else ' is'} {andjoin(mk[:3])} {rb.cite(*k2)}".rstrip())
    pl, k3, n3 = common("Polar lipids")
    if pl:
        out.append(f"the polar lipid profile includes {andjoin([x + ('s' if x.endswith('lipid') else '') for x in pl[:5]])} {rb.cite(*k3)}".rstrip())
    fa, k4, n4 = common("Major fatty acids", min_frac=0.4)
    if fa:
        out.append(f"the major fatty acids are {andjoin(fa[:4])} {rb.cite(*k4)}".rstrip())
    if not out:
        return f"Chemotaxonomically, {tbc('cell-wall diamino acid, menaquinones, polar lipids and major fatty acids of the genus, with references')}."
    return ("Chemotaxonomically, " + "; ".join(out) + ". [VERIFY: compiled automatically from the original descriptions]")


def tree_files(ctx):
    return {"ML": ctx.p("rrna", "phylogenie_16S", "ML_iqtree.treefile"),
            "NJ": ctx.p("rrna", "phylogenie_16S", "NJ_rapidnj.nwk"),
            "MP": ctx.p("rrna", "phylogenie_16S", "MP_mpboot.treefile"),
            "core": ctx.p("fig", "Fig4_core_genome_bac120.nwk"),
            "GBDP": ctx.p("fig", "Fig1_GBDP_TYGS.nwk")}


def sister_clade(tree_file, leaf, og=None):
    """Plus petit clade contenant la feuille et au moins une autre : (autres feuilles, support)."""
    try:
        t = Phylo.read(tree_file, "newick")
        names = {c.name for c in t.get_terminals()}
        if leaf not in names:
            return None, None
        if og and og in names:
            t.root_with_outgroup(og)
        path = t.get_path(leaf)
        for cl in reversed(path[:-1]):
            others = [c.name for c in cl.get_terminals() if c.name != leaf]
            if others:
                txt, _ = support_value(cl)
                return others, txt
        return None, None
    except Exception:
        return None, None


def scale_of(ctx, fig):
    f = ctx.p("fig", fig + ".scale.txt")
    return f.read_text().strip() if f.exists() else "0.01"


def core_marker_txt(hmm, rb):
    if hmm == "bac120":
        return f"the bac120 set of 120 conserved bacterial single-copy marker genes {rb.cite('gtdb_bac120')}"
    if hmm.startswith("ubcg"):
        return f"the UBCG set of up-to-date bacterial core genes ({hmm}) {rb.cite('ubcg')}"
    return f"the {hmm} profile HMM set provided with EasyCGTree"


def core_methods_text(ctx, D, rb, v, fl, og_md):
    cs = core_saved(ctx)
    hmm, approach, app, trim = cs["hmm"], cs["tree"], cs["tree_app"], cs["trim"]
    n = cs.get("n_genes") or "[n]"
    bs = int(ctx.cfg.get("bootstrap", 1000))
    aim = f"novelty of strain {fl}" if fl else "phylogenomic relationships"
    t = (f"To further confirm the {aim}, a core-genome phylogenomic tree was reconstructed with EasyCGTree "
         f"v{v.get('EasyCGTree', '?')} {rb.cite('easycgtree')} from {len(D['gt'])} genomes, including {og_md} as an outgroup. "
         f"Open reading frames were predicted with Prodigal {rb.cite('prodigal')}, and {core_marker_txt(hmm, rb)} was identified "
         f"with HMMER {rb.cite('hmmer')} (e-value 1e-10; genes present in ≥80% of the genomes and genomes containing ≥80% of "
         f"the genes were retained). Each orthologous protein set was aligned with MUSCLE {rb.cite('muscle5')} and trimmed with "
         f"trimAl {rb.cite('trimal')} (‘{trim}’ mode). ")
    app_txt = (f"FastTree2 under the JTT (Jones–Taylor–Thornton) + CAT model {rb.cite('fasttree2')}" if app == "fasttree" else
               f"IQ-TREE 2 {rb.cite('iqtree2')} with the best-fit model selected by ModelFinder {rb.cite('modelfinder')}, {bs} "
               f"ultrafast bootstrap {rb.cite('ufboot2')} and {bs} SH-aLRT replicates {rb.cite('shalrt')}")
    if approach == "sm":
        t += f"The concatenated alignment of {n} core genes (supermatrix) was used to construct a maximum-likelihood tree with {app_txt}."
    elif approach == "st":
        t += (f"A maximum-likelihood gene tree was inferred for each of the {n} core genes with {app_txt}, and the gene trees "
              f"were summarised into a species tree (supertree) with weighted ASTRAL {rb.cite('astral_w')}.")
    else:
        t += (f"A maximum-likelihood gene tree was inferred for each of the {n} core genes with {app_txt}, and a majority-rule "
              f"consensus tree was computed with Consense (PHYLIP) {rb.cite('phylip')}.")
    t += f" Trees were drawn with Matplotlib and can also be visualized with the Interactive Tree of Life (iTOL) {rb.cite('itol')}."
    return t


def core_caption(ctx, D, rb, who, G, og_md):
    cs = core_saved(ctx)
    n = cs.get("n_genes") or "[n]"
    app = f"FastTree2 (JTT+CAT) {rb.cite('fasttree2')}" if cs["tree_app"] == "fasttree" else f"IQ-TREE 2 {rb.cite('iqtree2')}"
    head = {"sm": f"Maximum-likelihood core-genes phylogenomic tree. The phylogeny is built from the concatenated alignment of {n} core proteins",
            "st": f"Core-genes species tree (supertree) summarising {n} maximum-likelihood gene trees",
            "cs": f"Majority-rule consensus of {n} maximum-likelihood core-gene trees"}[cs["tree"]]
    sup = ("Numbers at the nodes are ASTRAL local posterior probabilities." if cs["tree"] == "st" else
           "Numbers at the nodes are the percentages of gene trees supporting each node." if cs["tree"] == "cs" else
           "Numbers at the nodes are ultrafast bootstrap support values (%)." if cs["tree_app"] == "iqtree" else
           "Numbers at the nodes are SH-like local support values.")
    tail = (f" Bar, {scale_of(ctx, 'Fig4_core_genome_bac120')} substitutions per amino acid position." if cs["tree"] == "sm" else "")
    return (f"{head} ({cs['hmm']} marker set) inferred with EasyCGTree {rb.cite('easycgtree')} and {app}"
            + (" and ASTRAL " + rb.cite('astral_w') if cs['tree'] == 'st' else "") + f". This illustrates the evolutionary "
            f"relationship between {who} and all type species of the genus {G}. {sup} {og_md} was used as an outgroup. "
            f"GenBank assembly accession numbers are given in parentheses.{tail}")


def step_article(ctx):
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    cfg = ctx.cfg
    v = tool_versions(ctx)
    D = taxo_data(ctx)
    g, gt, mode = D["g"], D["gt"], D["mode"]
    rb = RefBook(D["bib"])
    plan = table_plan(ctx, D, rb=None)
    cap = table_captions(D, plan)
    th = ctx.th
    today = dt.date.today()
    genus_name = g.loc[D["ing"][0], "species"].split()[0] if D["ing"] else ctx.name
    G = f"*{genus_name}*"
    focal = plan["focal"]
    f0 = focal[0] if focal else None
    og = D["og"][0] if D["og"] else None
    og_md = label_md(D, og) if og else tbc("outgroup")
    model = ctx.p("rrna", "phylogenie_16S", "modele_ML.txt").read_text().strip() if ctx.p("rrna", "phylogenie_16S", "modele_ML.txt").exists() else ""
    ncore = ctx.p("fig", "core_genome_nb_genes.txt").read_text().strip() if ctx.p("fig", "core_genome_nb_genes.txt").exists() else "120"
    bs = int(cfg.get("bootstrap", 1000))
    epithet = str(cfg.get("new_species_epithet", "") or "").strip() or "[epithet]"
    tmpl = Path(__file__).with_name("ijsem_template.docx")
    doc = Document(str(tmpl)) if tmpl.exists() else Document()
    doc.core_properties.author = ""
    doc.core_properties.title = ""
    styles = {s.name for s in doc.styles}

    def S(name, fallback="Normal"):
        return name if name in styles else fallback

    def P(text="", style="New paragraph", bold=False, italic=False, align=None):
        p = doc.add_paragraph(style=S(style))
        add_rich(p, text, bold_all=bold, italic_all=italic)
        if align is not None:
            p.alignment = align
        return p

    def H1(t):
        return doc.add_paragraph(t, style=S("Heading 1"))

    def H2(t):
        return doc.add_paragraph(t, style=S("Heading 2"))

    def sub(t):  # sous-titres en gras dans Résultats (comme le modèle)
        return P(t, style="Paragraph", bold=True)

    # ---------------- noms
    fl = label_md(D, f0, novel_style=True) if f0 else ""
    fstrain = g.loc[f0, "strain2"] if f0 is not None else ""
    newsp = f"*{genus_name} {epithet}* sp. nov." if mode == "novel" else ""
    nov_md = f"strain {fl}" if mode == "novel" else ""

    def full(i):
        return f"{md_species(g.loc[i, 'species'])} {g.loc[i, 'authority']}".strip()

    def short(i):
        return f"{md_abbr(g.loc[i, 'species'])} {Tm(g.loc[i, 'strain2'])}".strip()

    # ---------------- statistiques génomiques
    def gstats(i):
        r = g.loc[i]
        st = genome_stats_user(ctx, r) if r["role"] == "user" else {}
        size = st.get("size_bp", r.get("size_bp", ""))
        gc = st.get("gc", r.get("gc", ""))
        try:
            size = float(size)
        except (TypeError, ValueError):
            size = float("nan")
        return size, gc, st
    # 16S
    rk16 = rank_16S(ctx, D, f0) if (f0 and mode in ("novel", "member")) else []
    seq16 = rrna_seq(ctx, f0) if f0 else None
    # OGRI vs toutes les souches types
    if f0:
        a_all = [ani_pair(D["ani"], f0, j) for j in plan["others"]]
        b_all = [aai_pair(D["aai"], f0, j) for j in plan["others"]]
        d_all = [float(ddh_get(D["ddh"], f0, j)["dDDH_d4"]) for j in plan["others"] if ddh_get(D["ddh"], f0, j)]
        a_all = [x for x in a_all if not pd.isna(x)]
        b_all = [x for x in b_all if not pd.isna(x)]
    closest = plan["others"][0] if (f0 and plan["others"]) else None

    def rng(xs, nd=1):
        return f"{min(xs):.{nd}f}–{max(xs):.{nd}f}%" if xs else "n.d."

    # ---------------- arbres
    trees = tree_files(ctx)

    def clade_phrase(leaf):
        res = {}
        for k, f in trees.items():
            if f.exists():
                o, sup = sister_clade(f, leaf, og)
                if o:
                    res[k] = (o, sup)
        return res

    # =========================================================== TITRE / EN-TÊTE
    if mode == "novel":
        title = f"{newsp}, a novel {tbc('short description')} isolated from {tbc('isolation source, country')}"
    elif mode == "reclass":
        bits = []
        for r in D["reclass"]:
            bits.append(f"{full(r['junior'])} as a later heterotypic synonym of {full(r['senior'])}")
        title = ("Genome-based reclassification of " + " and ".join(bits[:2])) if len(bits) <= 2 else \
            f"Genome-based reclassification of several species of the genus {G}"
    else:
        title = f"Genome-based taxonomic analysis of the genus {G} {tbc('title')}"
    P(title, style="Article title")
    P(cfg.get("authors", tbc("authors, e.g. Name1,2 • Name2,3")), style="Normal")
    P("Author affiliation", style="Normal", bold=True)
    for a in (cfg.get("affiliations") or [tbc("affiliations")]):
        P(re.sub(r"^(\d+)\s*", r"^{\1}", str(a)), style="Normal")
    H2("Correspondence")
    ca, ce = str(cfg.get("corresponding_author", "") or "").strip(), str(cfg.get("corresponding_email", "") or "").strip()
    P((f"{ca}: {ce}" if ca else ce) if ce else tbc("corresponding author and e-mail"), style="Normal")
    H2("Keywords ")
    kw = cfg.get("keywords") or ([f"{genus_name} {epithet} sp. nov.", "taxono-genomics", tbc("habitat keyword")] if mode == "novel"
                                 else [genus_name, "genome-based reclassification", "heterotypic synonym", "OGRI"])
    kw_txt = ", ".join(kw) + "."
    P(kw_txt.replace(f"{genus_name} {epithet} sp. nov.", newsp) if mode == "novel" else kw_txt.replace(genus_name, G, 1), style="Normal")
    P("Abbreviations", bold=True)
    P("dDDH, digital DNA–DNA hybridization; ANI, average nucleotide identity; AAI, average amino acid identity; "
      "GBDP, Genome BLAST Distance Phylogeny; GGDC, Genome-to-Genome Distance Calculator; LPSN, List of Prokaryotic "
      "names with Standing in Nomenclature; ML, maximum-likelihood; MP, maximum-parsimony; NJ, neighbour-joining; "
      "OGRI, overall genome relatedness indices; TYGS, Type (Strain) Genome Server.")
    P("Accession numbers", bold=True)
    if mode == "novel":
        P(f"The GenBank accession number for the 16S rRNA gene sequence of strain {fl} is {tbc('16S accession')} and its draft "
          f"genome was deposited in GenBank under the accession number {tbc('genome accession')}.")
    else:
        P("The GenBank accession numbers of the 16S rRNA gene and genome sequences analysed in this study are listed in Table 1.")
    H2("ORCID identifiers")
    P(cfg.get("orcid", "") or f"16-digit ORCID of the authors: {tbc('ORCID')}", style="Normal")

    # =========================================================== ABSTRACT
    H1("Abstract ")
    if mode == "novel":
        top16 = rk16[0] if rk16 else None
        s, gc, _ = gstats(f0)
        abs_ = (f"A novel {tbc('bacterium')}, designated {fl}, was isolated from {tbc('isolation source and location')} and its "
                f"taxonomic position was determined by a genome-based polyphasic approach. ")
        if top16:
            abs_ += (f"Phylogenetic analysis of the 16S rRNA gene sequence revealed that strain {fl} belonged to the genus {G} "
                     f"and showed the highest sequence similarity to {short(top16[0])} ({top16[1]:.2f}%). ")
        abs_ += ("Comparative genomic analysis based on digital DNA–DNA hybridization (dDDH), average nucleotide identity "
                 "(ANI) and average amino acid identity (AAI) showed values below the recommended species cut-off thresholds "
                 f"of 70% (dDDH) and 95–96% (ANI and AAI), suggesting that strain {fl} represents a novel species. "
                 f"{tbc('main phenotypic and chemotaxonomic features: cell-wall diamino acid, polar lipids, menaquinones, major fatty acids')}. "
                 f"The genome size of strain {fl} was estimated to be {fnum(s / 1e6, 1)} Mbp, with a G+C content of {fnum(gc, 1)}%. "
                 f"Based on these findings, strain {fl} is proposed as a representative of a novel species within the genus {G}, "
                 f"named {newsp} The type strain is {fl} (= {tbc('culture collection numbers')}). ")
    elif mode == "reclass":
        sent = []
        for r in D["reclass"]:
            sent.append(f"the type strains of {md_abbr(g.loc[r['senior'], 'species'])} ({Tm(g.loc[r['senior'], 'strain2'])}) and "
                        f"{md_abbr(g.loc[r['junior'], 'species'])} ({Tm(g.loc[r['junior'], 'strain2'])}) shared "
                        + (f"a dDDH value of {r['dDDH_txt']}%, " if r["dDDH"] is not None else "")
                        + f"ANI of {r['ANI']:.1f}% and AAI of {fnum(r['AAI'], 1)}%"
                        + (f", and 16S rRNA gene sequence similarity of {r['r16'][0]:.2f}%" if r["r16"] else ""))
        abs_ = (f"The taxonomic relationships among the type strains of the genus {G} were re-evaluated using a genome-based "
                f"approach combining digital DNA–DNA hybridization (dDDH), average nucleotide identity (ANI), average amino "
                f"acid identity (AAI), 16S rRNA gene phylogenies and core-genome phylogenomics. Pairwise comparisons showed "
                f"that " + "; ".join(sent) + ", values above the recommended species cut-off thresholds of 70% (dDDH) and "
                f"95–96% (ANI and AAI). These results were supported by the 16S rRNA gene and phylogenomic trees. On the basis "
                f"of the priority of publication, we propose the reclassification of "
                + "; ".join(f"{full(r['junior'])} as a later heterotypic synonym of {full(r['senior'])}" for r in D["reclass"]) + ".")
        if not D["ddh"]:
            abs_ += f" {tbc('dDDH values from TYGS')}"
    else:
        abs_ = (f"{tbc('abstract')} Genome-based analyses (dDDH, ANI, AAI, 16S rRNA gene and core-genome phylogenies) of "
                f"{len(D['ing'])} type strains of the genus {G} are reported.")
    P(abs_, style="Paragraph")
    p = doc.add_paragraph(style=S("Paragraph"))
    add_rich(p, "Keywords ", bold_all=True)
    add_rich(p, kw_txt.replace(f"{genus_name} {epithet} sp. nov.", newsp) if mode == "novel" else kw_txt)

    # =========================================================== INTRODUCTION
    H1("Introduction")
    gi = D["ginfo"].iloc[0] if len(D["ginfo"]) else {}
    parent = f"a member of the family *{str(gi.get('parent_slug', '')).capitalize()}*" if gi is not None and gi.get("parent_kind") == "family" else ""
    auth = str(gi.get("genus_full", "") or "").replace(genus_name, "").strip() if gi is not None else ""
    auth_txt = re.sub(r"\s+(\d{4})$", r" (\1)", auth) if auth else tbc("authors (year)")
    gp = D["gpubs"]
    prop_key = gp.loc[gp.kind == "proposal", "key"].tolist() if len(gp) else []
    if prop_key and not prop_key[0] and len(gp):
        rb.extra["genus_prop"] = lpsn_citation_fix(gp.loc[gp.kind == "proposal", "citation"].iloc[0])
        prop_key = ["genus_prop"]
    em = gp[gp.kind == "emendation"] if len(gp) else pd.DataFrame()
    for k_, (_, e) in enumerate(em.iterrows()):
        if not e["key"] and e["citation"]:
            rb.extra[f"emend_{k_}"] = lpsn_citation_fix(e["citation"])
    intro = f"The genus {G}" + (f", {parent}," if parent else "") + f" was proposed by {auth_txt} {rb.cite(*prop_key)}".rstrip()
    if len(em):
        cites = []
        for k_, (_, e) in enumerate(em.iterrows()):
            key = e["key"] or (f"emend_{k_}" if e["citation"] else "")
            who = re.sub(r"\s+(\d{4})$", r" (\1)", e["who"])
            cites.append(f"{who} {rb.cite(key)}".strip())
        intro += " and was later emended by " + (", ".join(cites[:-1]) + " and " + cites[-1] if len(cites) > 1 else cites[0])
    sp_tab = ctx.species_table()
    n_sp = len(sp_tab[sp_tab["genus"] == genus_name]) if "genus" in sp_tab else len(sp_tab)
    ts = str(gi.get("type_species_slug", "") or "") if gi is not None else ""
    ts_name = ts.replace("-", " ").capitalize() if ts else ""
    intro += (f". To date, this genus contains {n_sp} species with validly published names"
              + (f", including {md_species(ts_name)} as the type species" if ts_name else "")
              + f", according to the List of Prokaryotic Names with Standing in Nomenclature (LPSN) {rb.cite('lpsn')} "
              f"(https://lpsn.dsmz.de/genus/{genus_name.lower()}, {today.day} {today.strftime('%B %Y')}). ")
    intro += habitat_sentence(D, rb, G) + " " + chemo_sentence(D, rb)
    P(intro)
    if mode == "novel":
        P(f"In continuation of our previous investigations {tbc('context of the study')}, strain {fl} was isolated from "
          f"{tbc('sample and location')}. A taxono-genomic approach was applied to assess the taxonomic status of strain "
          f"{fl}, which was found to represent a novel species within the genus {G}.")
    elif mode == "reclass":
        txt = []
        for r in D["reclass"]:
            for i in (r["senior"], r["junior"]):
                k = D["desc"].get(g.loc[i, "species"], "")
                src = D["lit"].loc[g.loc[i, "species"], "Isolation source"] if (len(D["lit"]) and g.loc[i, "species"] in D["lit"].index) else ""
                txt.append(f"{full(i)} was described on the basis of strain {Tm(g.loc[i, 'strain2'])}"
                           + (f", isolated from {src}" if src else "") + (f" {rb.cite(k)}" if k else f" {tbc('reference')}"))
        P("; ".join(dict.fromkeys(txt)) + f". Genome-based analyses using overall genome relatedness indices (OGRI) are now "
          f"routinely used to circumscribe prokaryotic species {rb.cite('chun2018', 'riesco2024')}. In the present study, the "
          f"taxonomic relationships between these type strains were re-evaluated using dDDH, ANI, AAI, 16S rRNA gene "
          f"phylogenies and core-genome phylogenomics.")
    else:
        P(f"{tbc('aim of the study')}")

    # =========================================================== MATERIALS AND METHODS
    H1("Materials and methods")
    ref_strains = " and ".join(short(i) for i in plan["others"][:2]) if plan["others"] else tbc("reference strain(s)")
    if mode == "novel":
        H2("Isolation and cultivation")
        P(f"Strain {fl} was isolated from {tbc('sample')} collected in {tbc('location, country')} ({tbc('GPS coordinates')}). "
          f"The isolation process involved {tbc('isolation medium, supplements, incubation temperature and duration')}. "
          f"The isolated colony was purified and preserved on {tbc('maintenance medium')} at {tbc('temperature')}.", style="Paragraph")
        H2("Morphological and phenotypic characterization")
        P(f"[TO BE ADAPTED] The morphological features of strain {fl} were observed on {tbc('media')} after {tbc('incubation time')} "
          f"at {tbc('temperature')}. The reference strain{'s' if len(plan['others'][:2]) > 1 else ''} {ref_strains} "
          f"{'were' if len(plan['others'][:2]) > 1 else 'was'} studied in parallel. {tbc('physiological tests: carbon and nitrogen sources, degradation tests, enzymatic activities, growth at different temperatures, pH values and NaCl concentrations')}.",
          style="Normal")
        H2("Chemotaxonomic analysis")
        P(f"[TO BE ADAPTED] Comparative chemotaxonomic analyses of {tbc('whole-cell sugars, polar lipids, menaquinones and fatty acid profiles')} "
          f"were performed for strain {fl} and its close phylogenomic neighbour, {short(closest) if closest else tbc('reference strain')}. "
          f"Biomass was obtained by cultivating these strains in {tbc('medium and conditions')}. The fatty acids were prepared "
          f"according to the standard MIDI protocol {rb.cite('sasser1990')}. The isomeric form of diaminopimelic acid in the "
          f"peptidoglycan was determined by the methods of Schleifer and Kandler (1972) {rb.cite('schleifer1972')}. The polar "
          f"lipids were extracted and separated by two-dimensional thin-layer chromatography according to Minnikin et al. (1984) "
          f"{rb.cite('minnikin1984')}, and specific spray reagents were used to detect defined functional groups {rb.cite('tindall2007')}. "
          f"{tbc('menaquinone analysis')}.", style="Normal")
    else:
        H2("Genome and 16S rRNA gene sequence data")
        P(f"The list of species of the genus {G} with validly published and correct names was retrieved from the LPSN "
          f"{rb.cite('lpsn')} on {step_date(ctx, 'lpsn')}. Genome assemblies of the type strains were downloaded from the NCBI "
          f"GenBank database (type-material assemblies only) using the NCBI Datasets API {rb.cite('ncbi_datasets')}; when several "
          f"assemblies were available for a type strain, the assembly with the highest assembly level and contiguity was "
          f"retained. The 16S rRNA gene sequences of the type strains were retrieved from GenBank using the accession numbers "
          f"given in the LPSN, and full-length 16S rRNA gene copies were extracted from each genome assembly with barrnap "
          f"v{v.get('barrnap', '?')} {rb.cite('barrnap')} to check the authenticity of the genome sequences. Accession numbers "
          f"are listed in Table 1.", style="Paragraph")
        H2("Phenotypic and chemotaxonomic data")
        P(f"Phenotypic and chemotaxonomic data of the type strains were compiled from the original species descriptions "
          f"(Tables 2 and 3). [VERIFY: values were extracted automatically and must be checked against the original articles]",
          style="Paragraph")
    H2("16S rRNA gene phylogeny")
    src16 = ctx.p("rrna", "16S_sequence_sources.tsv")
    src16 = pd.read_csv(src16, sep="\t", dtype=str).fillna("") if src16.exists() else pd.DataFrame()
    lab2src = dict(zip(src16["Strain"], src16["16S source used for trees"])) if len(src16) else {}
    f_src = lab2src.get(g.loc[f0, "label"], "") if f0 is not None else ""
    if mode == "novel":
        if f_src == "Sanger":
            P(f"Genomic DNA of strain {fl} was extracted {tbc('method')} and the 16S rRNA gene was amplified by PCR "
              f"{tbc('primers, e.g. 27F/1492R, and reference')} and sequenced by the Sanger method {tbc('sequencing provider and primers')}. "
              f"The nearly complete 16S rRNA gene sequence ({len(seq16) if seq16 is not None else tbc('length')} nucleotides) of strain "
              f"{fl} was used for the phylogenetic analyses. Its authenticity was checked against the 16S rRNA gene copies extracted "
              f"from the genome assembly with barrnap v{v.get('barrnap', '?')} {rb.cite('barrnap')}. Pairwise 16S rRNA gene "
              f"sequence similarities with the type strains of the genus {G} were calculated from global pairwise alignments with "
              f"Biopython v{v.get('Biopython', '?')} {rb.cite('biopython')}.", style="Paragraph")
        else:
            P(f"No Sanger 16S rRNA gene sequence was available for strain {fl}; the 16S rRNA gene sequence "
              f"({len(seq16) if seq16 is not None else tbc('length')} nucleotides) used in this study was therefore extracted from "
              f"the genome assembly with barrnap v{v.get('barrnap', '?')} {rb.cite('barrnap')} "
              f"{tbc('replace by the Sanger sequence if available')}. Pairwise 16S rRNA gene sequence similarities with the type "
              f"strains of the genus {G} were calculated from global pairwise alignments with Biopython "
              f"v{v.get('Biopython', '?')} {rb.cite('biopython')}.", style="Paragraph")
    gen16 = [x for x, k in lab2src.items() if str(k).startswith("Extracted") and not (f0 is not None and x == g.loc[f0, "label"])]
    if gen16:
        P(f"For {andjoin([md_species(' '.join(x.split()[:2])) + ' ' + ' '.join(x.split()[2:]) for x in gen16])}, no suitable "
          f"deposited 16S rRNA gene sequence was available, and the sequence extracted from the genome assembly was used "
          f"(see 16S_sequence_sources).", style="Paragraph")
    P(f"The phylogenetic relationships {('of strain ' + fl + ' with') if mode == 'novel' else 'among'} the type strains of the "
      f"genus {G} were studied based on 16S rRNA gene sequences. Sequences were aligned with MUSCLE v{v.get('MUSCLE', '?')} "
      f"{rb.cite('muscle5')}. Phylogenetic analysis was performed using the maximum-likelihood {rb.cite('felsenstein1981')}, "
      f"neighbour-joining {rb.cite('saitou1987')} and maximum-parsimony {rb.cite('fitch1971')} algorithms. The maximum-likelihood "
      f"tree was inferred with IQ-TREE v{v.get('IQ-TREE', '?')} {rb.cite('iqtree2')} under the best-fit model selected by "
      f"ModelFinder {rb.cite('modelfinder')}{(' (' + model + ')') if model else ''}, with branch supports estimated from {bs} "
      f"ultrafast bootstrap replicates {rb.cite('ufboot2')} and {bs} SH-aLRT replicates {rb.cite('shalrt')}. The neighbour-joining "
      f"tree was built with RapidNJ {rb.cite('rapidnj')} using Kimura 2-parameter distances {rb.cite('kimura1980')}, and the "
      f"maximum-parsimony tree with MPBoot v{v.get('MPBoot', '?')} {rb.cite('mpboot')}; bootstrap values were determined based "
      f"on {bs} replications {rb.cite('felsenstein1985')}. {og_md} was used as an outgroup.", style="Paragraph")
    H2("Genome sequencing and analysis ")
    if mode == "novel":
        P(f"{tbc('genomic DNA extraction, sequencing platform, read length and coverage')}. The sequencing reads of strain {fl} "
          f"were de novo assembled using {tbc('assembler and version')}. The quality (completeness and contamination rates) of "
          f"the genome sequence and its annotation were determined via {tbc('PGAP / CheckM version')} {rb.cite('checkm')}.",
          style="Paragraph")
        P(f"Genome sequences of the type strains of the genus {G} were retrieved from the NCBI GenBank database (type-material "
          f"assemblies only) using the NCBI Datasets API {rb.cite('ncbi_datasets')} on {step_date(ctx, 'genomes')}.", style="Paragraph")
    P(f"To evaluate {('whether strain ' + fl + ' represents a new species') if mode == 'novel' else 'species boundaries'}, overall "
      f"genome similarity was assessed through pairwise digital DNA–DNA hybridization (dDDH) values, calculated using the "
      f"recommended settings of the Genome-to-Genome Distance Calculator (GGDC) on the TYGS server {rb.cite('ggdc2013', 'tygs2022')}; "
      f"values obtained with formula d4 are reported. Average nucleotide identity (ANI) values were computed with FastANI "
      f"v{v.get('FastANI', '?')} {rb.cite('fastani')}, and average amino acid identity (AAI) values with FastAAI "
      f"v{v.get('FastAAI', '?')} {rb.cite('fastaai')}; for pairs above the FastAAI estimation range (>90%), AAI was calculated "
      f"from reciprocal best hits obtained with DIAMOND v{v.get('DIAMOND', '?')} {rb.cite('diamond')} (identity ≥30%, alignment "
      f"≥70% of the shorter protein) {rb.cite('konstantinidis2005')}. ANI and AAI values were displayed as a heatmap with rows "
      f"ordered by hierarchical clustering (average linkage, Euclidean distance) of the ANI values, using SciPy "
      f"v{v.get('SciPy', '?')} {rb.cite('scipy')} and Matplotlib v{v.get('Matplotlib', '?')} {rb.cite('matplotlib')}.",
      style="Paragraph")
    P(f"The phylogenomic tree was generated using FastME {rb.cite('fastme')} from the Genome BLAST Distance Phylogeny (GBDP) "
      f"using the Type (Strain) Genome Server (TYGS) {rb.cite('tygs2019')}. The tree was rooted at the midpoint "
      f"{rb.cite('farris1972')} and visualized with PhyD3 {rb.cite('phyd3')}. Branch supports were inferred from 100 "
      f"pseudo-bootstrap replicates.")
    H2("Core genes-based phylogeny")
    P(core_methods_text(ctx, D, rb, v, fl if mode == "novel" else "", og_md), style="Normal")
    CH = chemo_load(ctx)
    CHT = chemo_texts(ctx, CH[0], CH[1], CH[2], rb) if CH else None
    if CHT:
        H2("In silico chemotaxonomic analysis")
        figdot = "Fig. S4" if mode == "novel" else "Fig. S3"
        for t_ in CHT["methods"]:
            P(t_.replace("Fig. X", "Fig. 5").replace("Fig. S1", figdot), style="Paragraph")

    # =========================================================== RESULTS AND DISCUSSION
    H1("Results and discussion")
    P(f"The present report assessed the taxonomic status of {('strain ' + fl) if mode == 'novel' else 'the type strains studied'} "
      f"based on modern polyphasic taxonomic studies including {'phenotypic, chemotaxonomic, ' if mode == 'novel' else ''}"
      f"phylogenetic and phylogenomic analyses.")
    sub("Morphological, physiological and chemotaxonomic characteristics")
    if mode == "novel":
        P(f"{tbc('morphology, growth on media, colour of colonies/mycelium, growth ranges (temperature, pH, NaCl) and main physiological features of strain ' + plain(fl))} "
          f"Detailed physiological characteristics are provided in Table 2 and the species description.", style="Paragraph")
        P(f"{tbc('chemotaxonomic characteristics: cell-wall diamino acid, whole-cell sugars, polar lipids (Fig. S3), major fatty acids (Table 3) and menaquinones')}")
        refs_cmp = [i for i in plan["cmp_cols"] if g.loc[i, "role"] != "user"]
        if refs_cmp:
            bits = []
            for i in refs_cmp:
                sp_ = g.loc[i, "species"]
                L = D["lit"].loc[sp_] if (len(D["lit"]) and sp_ in D["lit"].index) else None
                if L is None:
                    continue
                gtx = growth_txt(L)
                chem = L.get("Menaquinones", "")
                if gtx or chem:
                    bits.append(f"{short(i)} ({'; '.join(x for x in (gtx, ('menaquinones ' + andjoin(chem.split(', '))) if chem else '') if x)}) "
                                f"{rb.cite(D['desc'].get(sp_, ''))}".strip())
            if bits:
                P("For comparison, the original descriptions of the closest type strains report the following characteristics: "
                  + "; ".join(bits) + " (Tables 2 and 3). [VERIFY]")
    else:
        lines = []
        for i in plan["cmp_cols"]:
            sp_ = g.loc[i, "species"]
            L = D["lit"].loc[sp_] if (len(D["lit"]) and sp_ in D["lit"].index) else None
            if L is None:
                continue
            feats = [f"{lc(k)}: {L[k]}" for k in TRAIT_ROWS_PHENO + TRAIT_ROWS_CHEMO if L.get(k) and k != "Isolation source"]
            if feats:
                lines.append(f"{short(i)} — " + "; ".join(feats) + f" {rb.cite(D['desc'].get(sp_, ''))}".rstrip())
        P(("According to the original descriptions, the type strains studied share the following characteristics: "
           + " | ".join(lines) + " (Tables 2 and 3). " if lines else "") + tbc("comparison and discussion of the phenotypic differences")
          + " [VERIFY]", style="Paragraph")
    sub("Phylogenetic characteristics")
    if mode in ("novel", "member") and f0:
        if rk16:
            a1 = rk16[0]
            follow = f", followed by {short(rk16[1][0])} ({rk16[1][1]:.2f}%)" if len(rk16) > 1 else ""
            last = rk16[1][1] if len(rk16) > 1 else a1[1]
            P(f"The 16S rRNA gene sequence ({len(seq16) if seq16 is not None else '?'} bp; GenBank accession number "
              f"{tbc('accession') if mode == 'novel' else (g.loc[f0, 'acc_16S'] or 'n.d.')}) of strain {fl} was obtained. "
              f"Phylogenetic analysis based on the 16S rRNA gene sequence revealed that {fl} is closely related "
              f"to members of the genus {G}, with the highest sequence similarity found with {short(a1[0])} ({a1[1]:.2f}%){follow}. "
              f"All other type strains had lower than {last:.2f}% similarity.")
        cp = clade_phrase(f0)
        p16 = [k for k in ("ML", "NJ", "MP") if k in cp]
        if p16:
            sets = {k: set(cp[k][0]) for k in p16}
            same = len({frozenset(s_) for s_ in sets.values()}) == 1
            nb = cp[p16[0]][0]
            nb_txt = (andjoin([short(x) for x in nb[:3] if x in g.index]) if len(nb) <= 3 else
                      ", ".join(short(x) for x in nb[:3] if x in g.index) + f" and {len(nb) - 3} other type strains")

            def supfmt(x):
                try:
                    return "/".join(f"{float(y):g}" for y in str(x).split("/"))
                except ValueError:
                    return str(x)
            sup = "; ".join(f"{k} {supfmt(cp[k][1])}" for k in p16 if cp[k][1])
            P(f"Phylogenetic trees based on 16S rRNA gene sequences, using maximum-likelihood (Fig. 3), neighbour-joining "
              f"(Fig. S1) and maximum-parsimony (Fig. S2) algorithms, indicated that strain {fl} "
              + (f"was in the same clade as {nb_txt}" + (f" (supports {sup})" if sup else "") + " in all three trees."
                 if same else f"clustered with {nb_txt} in the maximum-likelihood tree; the topology differed in the other "
                              f"trees {tbc('discuss')}."))
    else:
        for r in D["reclass"] + [r for res in D["interps"] for r in res if r["kind"] == "distinct"][:3]:
            ok = cluster_txt(ctx, r["senior"], r["junior"])
            s16 = f"Their 16S rRNA gene sequences shared {r['r16'][0]:.2f}% similarity. " if r["r16"] else ""
            P(f"{s16}In the 16S rRNA gene trees (Fig. 3, Figs S1 and S2) and the core-genome tree (Fig. 4), "
              f"{short(r['senior'])} and {short(r['junior'])} {ok}.")
    sub("Genomic characteristics")
    if mode == "novel":
        s, gc, st = gstats(f0)
        auth16 = ""
        if f_src == "Sanger" and len(D["r16"]) and f0 in D["r16"].index and D["r16"].loc[f0, "identity_max"]:
            auth16 = (f"The authenticity of strain {fl} was confirmed after comparing the 16S rRNA gene sequence derived from the "
                      f"genomic sequence with that generated by PCR reaction ({D['r16'].loc[f0, 'identity_max']}% identity). ")
        elif f_src != "Sanger":
            auth16 = f"{tbc('authenticity: comparison of the Sanger and genome-derived 16S rRNA gene sequences')} "
        P(f"{auth16}After assembly, the "
          f"genome of strain {fl} is approximately {fnum(s / 1e6, 1)} Mbp ({int(s):,} bp) in size"
          + (f", in {st.get('contigs')} contigs (N50 {fnum(st.get('n50', 0) / 1000, 1)} kb)" if st.get("contigs") else "")
          + f", with a DNA G+C content of {fnum(gc, 1)}% (Table 1). The genome sequence of the strain had a completeness of "
          f"{tbc('%')} and a contamination level of {tbc('%')}. These values are within the acceptable thresholds for taxonomy "
          f"assignments, which are defined as ≥95% completeness with ≤5% contamination {rb.cite('checkm', 'riesco2024')} (Table 1). "
          f"{tbc('number of genes, CDSs, pseudogenes, tRNA, rRNA and ncRNA genes (PGAP)')}")
        cp = clade_phrase(f0)
        ph = [k for k in ("GBDP", "core") if k in cp]
        nb = cp[ph[0]][0] if ph else []
        nb_txt = (andjoin([short(x) for x in nb[:2] if x in g.index]) + (f" and {len(nb) - 2} other type strains" if len(nb) > 2 else "")) if nb else ""
        P(f"To clarify the phylogenetic position of strain {fl} further, whole-genome and core-genome phylogenomic analyses were "
          f"performed using the GBDP and EasyCGTree approaches, respectively. In the phylogenomic trees (Fig. 1; Fig. 4), strain "
          f"{fl} " + (f"formed a distinct subclade with {nb_txt}" + (" (Fig. 4 only; GBDP tree to be imported from TYGS)" if "GBDP" not in cp else "")
                      if nb_txt else tbc("position in the phylogenomic trees")) + ". "
          f"Overall genome relatedness indices (OGRI), on the other hand, are widely recognised as reliable criteria for the "
          f"delineation of prokaryotic species {rb.cite('riesco2024')}. The dDDH, ANI and AAI values between the genome sequence of "
          f"strain {fl} and all species of the genus {G} "
          + (f"ranged from {rng(d_all)}, {rng(a_all)} and {rng(b_all)}, respectively, which is " if a_all else "are ")
          + f"substantially lower than the established species delineation thresholds (70% for dDDH, 95–96% for ANI and 95% "
          f"for AAI) {rb.cite('ggdc2013', 'fastani', 'konstantinidis2005')}, which supported the distinct taxonomic status of "
          f"strain {fl} (Table 4; Fig. 2)."
          + ("" if D["ddh"] else f" {tbc('dDDH values from TYGS')}")
          + f" Therefore, genomic evidence (including dDDH, ANI and AAI values, together with phylogenetic and phylogenomic "
          f"analyses) strongly supported the classification of strain {fl} as a novel species within the genus {G}.")
    elif mode == "reclass":
        P(f"The genome sizes of the type strains studied ranged from "
          f"{fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'size_bp'], errors='coerce').min() / 1e6, 1)} to "
          f"{fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'size_bp'], errors='coerce').max() / 1e6, 1)} Mbp, with G+C contents "
          f"of {fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'gc'], errors='coerce').min(), 1)}–"
          f"{fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'gc'], errors='coerce').max(), 1)}%; all genome assemblies met the "
          f"quality criteria (≥95% completeness, ≤5% contamination) recommended for taxonomic purposes {rb.cite('checkm', 'riesco2024')} (Table 1).")
        for r in D["reclass"]:
            P(f"The type strains {short(r['senior'])} and {short(r['junior'])} shared "
              + (f"a dDDH value of {r['dDDH_txt']}%, " if r["dDDH"] is not None else f"{tbc('dDDH (TYGS)')}, ")
              + f"an ANI value of {r['ANI']:.1f}% and an AAI value of {fnum(r['AAI'], 1)}% (Table 4; Fig. 2), above the "
              f"established species delineation thresholds (70% for dDDH, 95–96% for ANI and 95% for AAI) "
              f"{rb.cite('ggdc2013', 'fastani', 'konstantinidis2005')}."
              + (f" The dDDH value falls within the 70–79% range proposed for subspecies delineation {rb.cite('subspecies2014')}."
                 if r["kind"] == "subspecies" else ""))
            P(f"Therefore, in accordance with the Rules of the International Code of Nomenclature of Prokaryotes "
              f"{rb.cite('icnp2023')}, and given that {full(r['senior'])} has priority over {full(r['junior'])}, we propose the "
              f"reclassification of {full(r['junior'])} as a later heterotypic synonym of {full(r['senior'])}.")
    else:
        for u, ref in D["member"]:
            c = closest_to(ctx, u, gt)
            P(f"Strain {md_species(g.loc[u, 'species'])} shared an ANI value of {fnum(c['ANI'], 1)}%, an AAI value of "
              f"{fnum(c['AAI'], 1)}% and " + (f"a dDDH value of {c['dDDH_txt']}%" if c["dDDH"] is not None else tbc("dDDH (TYGS)"))
              + f" with {short(ref)}, indicating that it belongs to this species (Table 4).")
        if not D["member"]:
            P(f"No pair of type strains exceeded the species delineation thresholds. {tbc('discussion')}")
    if CHT:
        sub("In silico chemotaxonomic analysis")
        for t_ in CHT["results"]:
            P(t_.replace("Fig. X", "Fig. 5").replace("Fig. S1", figdot), style="Paragraph")
    H2("Conclusion")
    if mode == "novel":
        P(f"In conclusion, the polyphasic taxonomic analysis presented above supports the classification of strain {fl} as the "
          f"type strain of a novel species within the genus {G}, for which the name {newsp.rstrip('.')}. is proposed.", style="Paragraph")
    elif mode == "reclass":
        P("In conclusion, the genome-based evidence presented above supports the reclassification of "
          + "; ".join(f"{full(r['junior'])} as a later heterotypic synonym of {full(r['senior'])}" for r in D["reclass"]) + ".",
          style="Paragraph")
    else:
        P(tbc("conclusion"), style="Paragraph")

    # =========================================================== DESCRIPTIONS
    if mode == "novel":
        s, gc, _ = gstats(f0)
        H1(f"Description of {genus_name} {epithet} sp. nov.")
        P(f"{md_species(genus_name + ' ' + epithet)} ({tbc('etymology: pronunciation, Latin form and meaning')}).")
        P(f"{tbc('cell morphology, Gram reaction, oxygen requirement, colony/mycelium characteristics, growth ranges and optima (temperature, pH, NaCl), substrates used, enzymatic activities, chemotaxonomic features')} "
          f"The G+C content of the DNA is {fnum(gc, 1)}% (WGS), its approximate size {fnum(s / 1e6, 1)} Mbp.")
        P(f"The type strain, {fl} (= {tbc('culture collection numbers')}) was isolated from {tbc('isolation source, location, country')}. "
          f"The 16S rRNA gene sequence and the genome sequence accession numbers in the GenBank are {tbc('16S accession')} and "
          f"{tbc('genome accession')}, respectively.")
    elif mode == "reclass":
        for r in D["reclass"]:
            sen, jun = r["senior"], r["junior"]
            H1(f"Emended description of {g.loc[sen, 'species']} {g.loc[sen, 'authority']}")
            P(f"Synonym: {full(jun)}.")
            k = D["desc"].get(g.loc[sen, "species"], "")
            size = fnum(float(g.loc[sen, 'size_bp']) / 1e6, 2) if str(g.loc[sen, 'size_bp']) not in ("", "nan") else "?"
            P(f"The description is as given by {tbc('authors (year)')} {rb.cite(k) if k else tbc('reference')} with the following "
              f"amendments. {tbc('characteristics variable between the type strains')} The genome size of the type strain is "
              f"{size} Mbp and its G+C content is {fnum(g.loc[sen, 'gc'], 1)}% (WGS).")
            P(f"The type strain is {str(g.loc[sen, 'lpsn_type_strains']).replace('; ', ' = ')}. The GenBank accession number of "
              f"the 16S rRNA gene sequence of the type strain is {g.loc[sen, 'acc_16S']} and that of the genome sequence is "
              f"{g.loc[sen, 'assembly']}.")

    # =========================================================== TABLES
    H2("Tables")
    rbn = lambda s: s.replace("[checkm]", rb.cite("checkm"))
    set_orientation(doc, landscape=True)
    docx_table(doc, 1, cap["c1"][0], *plan["t1"], notes=[rbn(n) for n in cap["c1"][1]], widths=TABLE1_W)
    set_orientation(doc, landscape=False)
    plan_rb = table_plan(ctx, D, rb=rb)  # en-têtes des tableaux 2/3 avec les numéros de références
    docx_table(doc, 2, cap["c2"][0], None, *plan_rb["t2"], notes=cap["c2"][1])
    docx_table(doc, 3, cap["c3"][0], None, *plan_rb["t3"], notes=cap["c3"][1])
    for k, blk in enumerate(plan["t4"]):
        num = "4" if len(plan["t4"]) == 1 else f"4{'abcdefghij'[k]}"
        docx_table(doc, num, cap["c4"][0], *blk, notes=cap["c4"][1])

    # =========================================================== FIGURE CAPTIONS
    P("Figure captions", style="Normal", bold=True)
    who = f"strain {fl}" if mode == "novel" else "the type strains studied"
    rel = (f"This illustrates the taxonomic position of strain {fl} relative to the other species of the genus."
           if mode == "novel" else f"This illustrates the relationships among the type strains of the genus {G}.")
    caps = [
        ("Fig. 1", f"Phylogenomic tree based on genome sequences in the TYGS tree inferred with FastME 2.1.6.1 {rb.cite('fastme')} "
                   f"from the Genome BLAST Distance Phylogeny approach (GBDP). The branch lengths are scaled in terms of GBDP "
                   f"distance formula d5. This illustrates the evolutionary relationship between {who} and all type species of "
                   f"the genus {G}. The numbers above the branches are GBDP pseudo-bootstrap support values from 100 "
                   f"replications. The tree was rooted at the midpoint {rb.cite('farris1972')}. {og_md} was used as an outgroup. "
                   f"GenBank assembly accession numbers are given in parentheses."
                   + ("" if ctx.p("fig", "Fig1_GBDP_TYGS.png").exists() else f" {tbc('import the TYGS results to generate this figure')}")),
        ("Fig. 2", f"Heatmap of pairwise ANI (upper triangle) and AAI (lower triangle) values (%) between {who} and the type "
                   f"strains of the genus {G}. Rows and columns are ordered according to hierarchical clustering (average "
                   f"linkage, Euclidean distance) of the ANI values; the dendrogram is shown on the left. Values ≥95% "
                   f"correspond to the species delineation threshold (dashed line on the colour scale). n.d., ANI not "
                   f"determined (below the FastANI detection limit of about 75%). GenBank assembly accession numbers are "
                   f"given in parentheses."),
        ("Fig. 3", f"Phylogenetic tree for species of the genus {G} calculated from almost complete 16S rRNA gene sequences "
                   f"using the maximum-likelihood method {rb.cite('iqtree2', 'felsenstein1981')}{(' (' + model + ' model)') if model else ''}. "
                   f"{rel} Numbers at the nodes are SH-aLRT/ultrafast bootstrap support values (%) from {bs} replicates "
                   f"(only values ≥{ctx.cfg.get('show_support_min', 70)}% are shown). {og_md} was used as an outgroup. GenBank "
                   f"accession numbers are given in parentheses. Bar, {scale_of(ctx, 'Fig3_16S_ML')} substitutions per nucleotide position."),
        ("Fig. 4", core_caption(ctx, D, rb, who, G, og_md)),
    ]
    if CHT:
        caps.append(("Fig. 5", CHT["legends"][0]))
    for lab, txt in caps:
        p = doc.add_paragraph(style=S("Normal"))
        add_rich(p, lab + " ", bold_all=True)
        add_rich(p, txt)
    H1("Supplementary material captions")
    scaps = [
        ("Fig. S1", f"Phylogenetic tree for species of the genus {G} calculated from almost complete 16S rRNA gene sequences "
                    f"using the neighbour-joining method {rb.cite('saitou1987', 'kimura1980')}. {rel} Numbers at nodes are "
                    f"bootstrap values, expressed as percentages of {bs} resamplings (only values ≥{ctx.cfg.get('show_support_min', 70)}% "
                    f"are shown). {og_md} was used as an outgroup. Bar, {scale_of(ctx, 'FigS1_16S_NJ')} substitutions per nucleotide position."),
        ("Fig. S2", f"Phylogenetic tree for species of the genus {G} calculated from almost complete 16S rRNA gene sequences "
                    f"using the maximum-parsimony method {rb.cite('fitch1971', 'mpboot')}. {rel} Numbers at nodes are bootstrap "
                    f"values, expressed as percentages of {bs} resamplings (only values ≥{ctx.cfg.get('show_support_min', 70)}% are "
                    f"shown). {og_md} was used as an outgroup. Bar, {scale_of(ctx, 'FigS2_16S_MP')} substitutions per site."),
    ]
    if CHT:
        scaps.append(("Fig. S4" if mode == "novel" else "Fig. S3", CHT["legends"][1]))
    if mode == "novel":
        scaps.append(("Fig. S3", f"Two-dimensional thin-layer chromatogram of the polar lipids of strain {fl} {tbc('staining reagents')}."))
    for lab, txt in scaps:
        p = doc.add_paragraph(style=S("Normal"))
        add_rich(p, lab + " ", bold_all=True)
        add_rich(p, txt)

    # =========================================================== DÉCLARATIONS
    H1("Acknowledgements")
    P(cfg.get("acknowledgements", "") or tbc("acknowledgements"))
    H1("Statements and declarations")
    for lab, txt in [("Funding", cfg.get("funding", "") or tbc("funding")),
                     ("Competing interests", "The authors have no relevant competing interests."),
                     ("Author Contributions", cfg.get("author_contributions", "") or tbc("author contributions"))]:
        P(lab, style="Normal", bold=True)
        P(txt, style="Normal")
    H2("Conflict of interest ")
    P("The authors declare that they have no conflicts of interest.", style="Paragraph")
    P("Data availability", style="Normal", bold=True)
    if mode == "novel":
        P(f"The GenBank accession numbers for the 16S rRNA gene sequence of strain {fl} is {tbc('16S accession')} and its draft "
          f"genome was deposited in GenBank under the accession number {tbc('genome accession')}. The accession numbers of all "
          f"other sequences analysed are listed in Table 1.", style="Normal")
    else:
        P("All genome and 16S rRNA gene sequences analysed in this study are publicly available in GenBank under the accession "
          "numbers listed in Table 1.", style="Normal")
    P("Ethical statement", style="Normal", bold=True)
    P("This study does not describe any experimental work related to human or animals.", style="Footnotes")

    # paragraphes « Materials and methods » (repris, avec leurs références, dans le document de méthodologie)
    mpar, inside = [], False
    for par_ in doc.paragraphs:
        if par_.style.name == S("Heading 1") and par_.text.strip().startswith("Materials and methods"):
            inside = True
            continue
        if inside and par_.style.name == S("Heading 1"):
            break
        if inside and par_.text.strip():
            mpar.append((par_.style.name, [(r_.text, bool(r_.italic), bool(r_.bold), bool(r_.font.superscript),
                                            r_.font.highlight_color is not None) for r_ in par_.runs]))
    # =========================================================== RÉFÉRENCES
    doc.add_paragraph("References", style=S("Bibliography"))
    for line in rb.listing():
        P(line, style="Bibliography")
    out = ctx.p("article", f"Manuscript_IJSEM_{safe_id(ctx.name)}.docx")
    doc.save(out)
    for old_ in ctx.d["article"].glob("Manuscrit_IJSEM_*.docx"):
        try:
            old_.unlink()
        except OSError:
            log.warning(f"[Article] Ancien fichier {old_.name} ouvert ailleurs : non supprimé")
    pd.DataFrame({"No.": range(1, len(rb.order) + 1), "Key": rb.order,
                  "Reference": [rb.text(k) for k in rb.order]}).to_csv(ctx.p("article", "Manuscript_references.tsv"), sep="\t", index=False)
    methods_references(ctx, v, methods=(mpar, rb))
    (ctx.p("article", "README.txt")).write_text(
        "Manuscript generated automatically following the IJSEM model (MS_H202).\n"
        f"Mode: {mode} ({'novel species description' if mode == 'novel' else 'reclassification' if mode == 'reclass' else 'genome-based analysis'}).\n"
        "Yellow highlights [TO BE COMPLETED], [TO BE ADAPTED] and [VERIFY] mark the passages to write or check.\n"
        "Figures are provided separately in 06_Figures (PNG, PDF and editable SVG), as required for submission.\n"
        "Methodology_and_references.docx (and Methods_references.xlsx) lists every analysis with software, version, parameters, date and reference.\n")
    log.info(f"[Article] -> {out.relative_to(ctx.base)} (mode {mode}, {len(rb.order)} références)")


def pair_clade(tree_file, a, b, og=None):
    """(forme un clade exclusif ?, support du nœud) pour une paire dans un arbre."""
    try:
        t = Phylo.read(tree_file, "newick")
        if og and og in {c.name for c in t.get_terminals()}:
            t.root_with_outgroup(og)
        ca = t.common_ancestor(a, b)
        names = {c.name for c in ca.get_terminals()}
        txt, nums = support_value(ca)
        return names == {a, b}, txt
    except Exception:
        return None, None


def cluster_txt(ctx, a, b):
    gt = ctx.analysis_set()
    og = list(gt.loc[gt.role == "outgroup", "id"])
    og = og[0] if og else None
    trees = [("16S ML (Fig. 3)", ctx.p("rrna", "phylogenie_16S", "ML_iqtree.treefile")),
             ("16S NJ (Fig. S1)", ctx.p("rrna", "phylogenie_16S", "NJ_rapidnj.nwk")),
             ("16S MP (Fig. S2)", ctx.p("rrna", "phylogenie_16S", "MP_mpboot.treefile")),
             ("core-genome (Fig. 4)", ctx.p("fig", "Fig4_core_genome_bac120.nwk"))]
    yes, no = [], []
    for nm_, f in trees:
        if not f.exists():
            continue
        ok, sup = pair_clade(f, a, b, og)
        if ok:
            yes.append(f"{nm_}{' [support ' + sup + ']' if sup else ''}")
        elif ok is False:
            no.append(nm_)
    if yes and not no:
        return "formed a single clade to the exclusion of all other type strains in every tree: " + "; ".join(yes)
    if yes:
        return ("formed an exclusive clade in the " + "; ".join(yes) + " tree(s) but not in the " + ", ".join(no)
                + f" tree(s) {tbc('discuss')}")
    return f"did not form an exclusive clade in the trees {tbc('discuss')}"


def alignment_pdf(aln_fasta, names, out_pdf, title, subtitle, block=213, name_w=52, fs=4.5):
    """Alignement en texte brut (police à chasse fixe), format du Dataset S2 de la collègue :
    page US Letter paysage, blocs de 213 positions « position a-b », identifiants Genre_espece__SOUCHE__ACCESSION."""
    from matplotlib.backends.backend_pdf import PdfPages
    recs = list(SeqIO.parse(aln_fasta, "fasta"))
    if not recs:
        return
    L = max(len(r.seq) for r in recs)
    rows = [(names.get(r.id, r.id)[:name_w].ljust(name_w + 1), str(r.seq).upper().ljust(L, "-")) for r in recs]
    W, H = 11.0, 8.5                         # pouces (792 x 612 pt)
    lh = fs * 1.18 / 72 / H                   # hauteur de ligne (fraction de page)
    top, bottom, x0 = 1 - 0.5 / H, 0.45 / H, 0.5 / W
    mono = {"family": "monospace", "size": fs}
    blocks = [(c, min(c + block, L)) for c in range(0, L, block)]
    with PdfPages(out_pdf) as pdf:
        fig, y, first = None, top, True

        def new_page():
            f = plt.figure(figsize=(W, H))
            return f, top
        fig, y = new_page()
        fig.text(x0, y, title, fontdict={"family": "monospace", "size": 7.5}, va="top")
        y -= 11 / 72 / H
        fig.text(x0, y, subtitle, fontdict={"family": "monospace", "size": 5}, va="top")
        y -= 16 / 72 / H
        for c0, c1 in blocks:
            need = (len(rows) + 2) * lh
            if y - need < bottom:
                pdf.savefig(fig)
                plt.close(fig)
                fig, y = new_page()
            fig.text(x0, y, " " * (name_w + 1) + f"position {c0 + 1}-{c1}", fontdict=mono, va="top")
            y -= lh
            for nm, sq in rows:
                fig.text(x0, y, nm + sq[c0:c1], fontdict=mono, va="top")
                y -= lh
            y -= lh
        pdf.savefig(fig)
        plt.close(fig)


def alignment_ids(ctx, gt):
    """Identifiants « Genre_espece__SOUCHE__ACCESSION » (accession 16S, « Sanger » ou « genome »)."""
    src = ctx.p("rrna", "16S_sequence_sources.tsv")
    src = pd.read_csv(src, sep="\t", dtype=str).fillna("") if src.exists() else pd.DataFrame()
    by = dict(zip(src["Strain"], src["16S source used for trees"])) if len(src) else {}
    out = {}
    for _, r in gt.iterrows():
        kind = by.get(r["label"], "")
        tag = "Sanger" if kind == "Sanger" else ("genome" if kind.startswith("Extracted") or not r.get("acc_16S") else r["acc_16S"])
        sp_ = re.sub(r"\s+", "_", str(r["species"]).replace("sp. ", "sp_").replace(".", "").strip())
        st = re.sub(r"[^\w.\-]+", "_", strain_of(r)).strip("_") if r["role"] != "user" else ""
        out[r["id"]] = "__".join(x for x in (sp_, st, tag) if x)
    return out


def alignment_pdf_for(ctx):
    aln = ctx.p("rrna", "Dataset_S2_alignement_16S.fasta")
    if not aln.exists():
        return
    gt = ctx.analysis_set()
    ids = alignment_ids(ctx, gt)
    recs = list(SeqIO.parse(aln, "fasta"))
    # même alignement en FASTA avec les identifiants explicites
    with open(ctx.p("rrna", "Dataset_S2_16S_alignment.fasta"), "w") as fo:
        for r in recs:
            fo.write(f">{ids.get(r.id, r.id)}\n{str(r.seq)}\n")
    L = max(len(r.seq) for r in recs)
    out = ctx.p("rrna", "Dataset_S2_16S_alignment.pdf")
    alignment_pdf(aln, ids, out,
                  title=f"Dataset S2. Multiple sequence alignment of the 16S rRNA gene sequences used to build Fig. 3, "
                        f"Fig. S1 and Fig. S2 ({len(recs)} taxa).",
                  subtitle=f'{len(recs)} sequences, {L} aligned positions. "-" = gap. Sequence identifiers as deposited '
                           f'(accession in the header; "Sanger" = sequence of this study; "genome" = extracted from the genome assembly).')
    ctx.p("rrna", "Alignment_16S.pdf").unlink(missing_ok=True)
    log.info(f"[16S] Alignement lisible -> 02_Sequences_16S_rRNA/{out.name}")


# =====================================================================
#  ÉTAPE : chimiotaxonomie in silico (profils EC des voies KEGG, méthode de la collègue)
# =====================================================================

CHEMO_PATHWAYS = {"00061": "Fatty acid biosynthesis", "01040": "Biosynthesis of unsaturated fatty acids",
                  "00071": "Fatty acid metabolism", "00062": "Fatty acid elongation",
                  "00592": "alpha-Linolenic acid metabolism", "00564": "Glycerophospholipid metabolism",
                  "00565": "Ether lipid metabolism", "00550": "Peptidoglycan biosynthesis",
                  "00130": "Ubiquinone and other terpenoid-quinone biosynthesis"}
CHEMO_CLASS = {"00061": "cellular fatty acids", "01040": "cellular fatty acids", "00071": "cellular fatty acids",
               "00062": "cellular fatty acids", "00592": "cellular fatty acids", "00564": "polar lipids",
               "00565": "polar lipids", "00550": "peptidoglycan", "00130": "respiratory quinones"}
CHEMO_EC_FALLBACK = {
    '00061': ['1.1.1.100', '1.14.19.2', '1.3.1.-', '1.3.1.9', '2.3.1.-', '2.3.1.179', '2.3.1.180', '2.3.1.39', '2.3.1.41', '2.3.1.86', '3.1.2.-', '4.2.1.59', '4.2.1.-', '6.3.4.14', '6.4.1.2'],
    '01040': ['3.1.2.-', '3.1.1.2', '3.1.2.2'],
    '00071': ['1.1.1.1', '1.1.1.35', '1.2.1.3', '1.14.14.1', '1.14.15.3', '1.3.3.6', '1.3.8.1', '1.3.8.6', '1.3.8.8', '1.3.99.-', '2.3.1.16', '2.3.1.21', '2.3.1.9', '4.2.1.17', '5.1.2.3', '6.2.1.3'],
    '00062': ['1.1.1.35', '2.3.1.16', '3.1.2.2', '4.2.1.17'],
    '00592': ['1.-.-.-', '1.3.3.6', '2.3.1.16', '3.1.2.-', '4.1.2.-', '4.2.1.17', '5.3.3.-'],
    '00564': ['1.1.1.94', '1.1.5.3', '2.1.1.17', '2.3.1.-', '2.3.1.51', '2.7.7.39', '2.7.7.41', '2.7.8.-', '2.7.8.5', '2.7.8.8', '3.1.1.-', '3.1.1.5', '3.1.4.3', '3.1.4.46', '4.1.1.65', '4.3.1.7'],
    '00550': ['2.3.2.16', '2.4.1.-', '2.4.1.129', '2.4.1.227', '2.5.1.7', '2.7.8.13', '3.4.-.-', '3.4.16.4', '3.6.1.27', '6.3.2.10', '6.3.2.13', '6.3.2.4', '6.3.2.7', '6.3.2.8', '6.3.2.9'],
    '00565': ['2.3.1.-', '2.5.1.26', '3.1.3.-', '3.1.4.-', '3.1.4.3', '3.1.4.4'],
    '00130': ['1.13.11.27', '1.14.-.-', '1.14.13.-', '1.6.5.2', '2.1.1.-', '2.6.5.2', '2.1.1.163', '2.1.1.64', '2.2.1.9', '2.5.1.-', '2.5.1.39', '2.5.1.74', '3.1.2.28', '3.2.1.-', '3.2.2.26', '4.1.1.-', '4.1.3.36', '4.1.99.-', '4.2.1.113', '4.2.99.20', '5.4.4.2', '6.2.1.12', '6.2.1.26'],
}
CHEMO_MARKERS = [  # enzymes diagnostiques (Table S1 de la collègue)
    ("Menaquinone, classical pathway", "menD", "SEPHCHC synthase", "2.2.1.9", "Menaquinones via o-succinylbenzoate"),
    ("Menaquinone, classical pathway", "menH", "SHCHC synthase", "4.2.99.20", ""),
    ("Menaquinone, classical pathway", "menC", "o-Succinylbenzoate synthase", "4.2.1.113", ""),
    ("Menaquinone, classical pathway", "menE", "o-Succinylbenzoate-CoA ligase", "6.2.1.26", ""),
    ("Menaquinone, classical pathway", "menB", "Naphthoate synthase", "4.1.3.36", ""),
    ("Menaquinone, classical pathway", "menA", "DHNA polyprenyltransferase", "2.5.1.74", ""),
    ("Polar lipids", "pssA", "Phosphatidylserine synthase", "2.7.8.8", "Phosphatidylethanolamine"),
    ("Polar lipids", "psd", "Phosphatidylserine decarboxylase", "4.1.1.65", ""),
    ("Polar lipids", "pldB", "Lysophospholipase", "3.1.1.5", ""),
    ("Polar lipids", "tagD", "Glycerol-3-phosphate cytidylyltransferase", "2.7.7.39", ""),
    ("Fatty acids", "fabH", "3-Oxoacyl-ACP synthase III", "2.3.1.180", "Branched-chain fatty acid initiation"),
    ("Fatty acids", "fabZ", "3-Hydroxyacyl-ACP dehydratase", "4.2.1.59", ""),
    ("Fatty acids", "fadE", "Long-chain acyl-CoA dehydrogenase", "1.3.8.8", ""),
    ("Fatty acids", "gcdH", "Glutaryl-CoA dehydrogenase", "1.3.8.6", ""),
    ("Fatty acids", "tesA", "Acyl-CoA thioesterase (palmitoyl-CoA hydrolase)", "3.1.2.2", ""),
    ("Fatty acids", "4CL", "4-Coumarate-CoA ligase", "6.2.1.12", ""),
]
BVBRC_API = "https://www.bv-brc.org/api"
CHEMO_REFS = {
    "bvbrc": ("Olson RD, Assaf R, Brettin T, Conrad N, Cucinell C, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. Nucleic Acids Res 2023;51:D678–D689.", "10.1093/nar/gkac1003"),
    "kegg": ("Kanehisa M, Furumichi M, Sato Y, Kawashima M, Ishiguro-Watanabe M. KEGG for taxonomy-based analysis of pathways and genomes. Nucleic Acids Res 2023;51:D587–D592.", "10.1093/nar/gkac963"),
    "numpy": ("Harris CR, Millman KJ, van der Walt SJ, Gommers R, Virtanen P, et al. Array programming with NumPy. Nature 2020;585:357–362.", "10.1038/s41586-020-2649-2"),
    "pca": ("Jolliffe IT, Cadima J. Principal component analysis: a review and recent developments. Phil Trans R Soc A 2016;374:20150202.", "10.1098/rsta.2015.0202"),
    "ward1963": ("Ward JH. Hierarchical grouping to optimize an objective function. J Am Stat Assoc 1963;58:236–244.", "10.1080/01621459.1963.10500845"),
    "murtagh2014": ("Murtagh F, Legendre P. Ward's hierarchical agglomerative clustering method: which algorithms implement Ward's criterion? J Classif 2014;31:274–295.", "10.1007/s00357-014-9161-z"),
    "braycurtis": ("Bray JR, Curtis JT. An ordination of the upland forest communities of southern Wisconsin. Ecol Monogr 1957;27:325–349.", "10.2307/1942268"),
    "gower1966": ("Gower JC. Some distance properties of latent root and vector methods used in multivariate analysis. Biometrika 1966;53:325–338.", "10.1093/biomet/53.3-4.325"),
}
METHOD_REFS.update(CHEMO_REFS)


def bvbrc_get(ctx, query, tries=3):
    for k in range(tries):
        try:
            r = ctx.sess.get(f"{BVBRC_API}/{query}", headers={"Accept": "application/json"}, timeout=120)
            if r.status_code == 200:
                return r.json()
        except Exception:
            pass
        time.sleep(2 + 3 * k)
    return None


def kegg_ec_maps(ctx):
    """EC de chaque carte KEGG (REST KEGG ; à défaut, liste intégrée)."""
    f = ctx.p("infos", "kegg_ec_maps.json")
    if f.exists():
        return json.loads(f.read_text())
    out = {p: set(v) for p, v in CHEMO_EC_FALLBACK.items()}
    for p in CHEMO_PATHWAYS:
        try:
            r = ctx.sess.get(f"https://rest.kegg.jp/link/ec/map{p}", timeout=60)
            if r.status_code == 200:
                out[p] |= {ln.split("ec:")[-1].strip() for ln in r.text.splitlines() if "ec:" in ln}
        except Exception:
            pass
    out = {p: sorted(v) for p, v in out.items()}
    f.write_text(json.dumps(out))
    return out


def chemo_reference_set(ctx, genera):
    """Souches types (NCBI, matériel type) de chaque genre : une assemblée par espèce."""
    rows = []
    for gname in genera:
        cands = defaultdict(list)
        try:
            reps = ncbi_type_reports(ctx, gname)
        except Exception as e:
            log.warning(f"[Chimio] {gname} : NCBI inaccessible ({e})")
            continue
        for rep in reps:
            s_ = summarise_report(rep)
            sp_ = s_["species_ncbi"]
            if not sp_.startswith(gname + " ") or " sp." in s_["organism_ncbi"] + " ":
                continue
            cands[" ".join(s_["organism_ncbi"].replace("[", "").replace("]", "").split()[:4]) if "subsp." in s_["organism_ncbi"] else sp_].append(s_)
        nmax = int(ctx.cfg.get("chemotax_max_per_genus", 40))
        sel = [pick_best(v) | {"name": k} for k, v in sorted(cands.items())][:nmax]
        for s_ in sel:
            rows.append({"genus": gname, "name": s_["name"], "strain": s_["strain"], "assembly": s_["assembly"],
                         "paired": s_["paired"]})
        log.info(f"[Chimio] {gname} : {len(sel)} souche(s) type(s) avec génome")
    return pd.DataFrame(rows)


def chemo_bvbrc_ids(ctx, ref):
    """Assemblée NCBI -> identifiant de génome BV-BRC (GCA puis GCF)."""
    accs = [a for a in list(ref["assembly"]) + list(ref["paired"]) if a]
    found = {}
    for k in range(0, len(accs), 40):
        chunk = accs[k:k + 40]
        js = bvbrc_get(ctx, f"genome/?in(assembly_accession,({','.join(chunk)}))&select(genome_id,assembly_accession,genome_name,cds)&limit(1000)")
        best = {}
        for x in js or []:  # plusieurs enregistrements possibles (ex. plasmide seul) : on garde le plus complet
            try:
                ncds = int(x.get("cds") or 0)
            except ValueError:
                ncds = 0
            if ncds >= 500 and ncds > best.get(x["assembly_accession"], (0, ""))[0]:
                best[x["assembly_accession"]] = (ncds, x["genome_id"])
        found.update({k: v[1] for k, v in best.items()})
    ref["bvbrc_id"] = [found.get(a) or found.get(p) or "" for a, p in zip(ref["assembly"], ref["paired"])]
    return ref


def chemo_counts_bvbrc(ctx, gid, cache_dir):
    f = cache_dir / f"{gid}.json"
    if f.exists():
        return json.loads(f.read_text())
    rows = []
    for p in CHEMO_PATHWAYS:  # une requête par voie (le filtre in() de l'API perd des lignes)
        js = bvbrc_get(ctx, f"pathway/?and(eq(genome_id,{gid}),eq(pathway_id,{p}))&select(pathway_id,ec_number,patric_id)&limit(25000)")
        if js is None:
            return None
        rows += js
    cnt = defaultdict(int)
    for x in rows:
        cnt[f"{x['pathway_id']}|{str(x['ec_number']).strip().rstrip('.')}"] += 1
    f.write_text(json.dumps(cnt))
    return cnt


def chemo_counts_export(path, ecmaps):
    """Export d'annotation BV-BRC (onglet Features ou Pathways, CSV/TSV/XLSX) -> comptes (voie|EC)."""
    p = Path(path)
    try:
        df = pd.read_excel(p, dtype=str) if p.suffix.lower() in (".xlsx", ".xls") else \
            pd.read_csv(p, sep=None, engine="python", dtype=str)
    except Exception:
        return None
    df = df.fillna("")
    cols = {c.lower().replace(" ", "_"): c for c in df.columns}
    cnt = defaultdict(int)
    if "pathway_id" in cols and ("ec_number" in cols or "ec" in cols):
        ecc = cols.get("ec_number", cols.get("ec"))
        for pid, ec in zip(df[cols["pathway_id"]], df[ecc]):
            pid = re.sub(r"\D", "", str(pid)).zfill(5)
            if pid in CHEMO_PATHWAYS and ec:
                cnt[f"{pid}|{str(ec).strip().rstrip('.')}"] += 1
        return cnt
    rx = re.compile(r"EC[\s:]*(\d+\.(?:\d+|-)\.(?:\d+|-)\.(?:n?\d+|-))")
    for _, r in df.iterrows():
        for ec in set(rx.findall(" ".join(map(str, r.values)))):
            for pid, ecs in ecmaps.items():
                if ec in ecs:
                    cnt[f"{pid}|{ec}"] += 1
    return cnt


def user_annotation_files(ctx):
    d = user_genome_dir(ctx)
    return {f: f for f in d.iterdir() if f.is_file() and re.search(r"[_\-\s]BV-?BRC\.(tsv|csv|txt|xlsx|xls)$", f.name, re.I)}


def conf_ellipse(ax, pts, color):
    from matplotlib.patches import Ellipse
    if len(pts) < 3:
        return
    cov = np.cov(pts.T)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    ang = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    w, h = 2 * np.sqrt(np.maximum(vals, 0) * 5.991)
    ax.add_patch(Ellipse(pts.mean(0), w, h, angle=ang, color=color, alpha=0.2, lw=0))


def step_chemotax(ctx):
    """Chimiotaxonomie in silico : profils de gènes (EC) des voies KEGG des acides gras, lipides polaires,
    peptidoglycane et quinones ; PCA, PCoA Bray–Curtis, distances aux centroïdes des genres, Ward, marqueurs."""
    genera_cfg = [g.strip().capitalize() for g in re.split(r"[,;\n]+", str(ctx.cfg.get("chemotax_genera", "") or "")) if g.strip()]
    gt = ctx.analysis_set()
    target = gt.loc[gt.role == "ingroup", "species"].iloc[0].split()[0] if (gt.role == "ingroup").any() else ctx.name
    if not genera_cfg:
        (ctx.d["chemo"] / "A_LIRE.txt").write_text(
            "Chimiotaxonomie in silico non lancée : indiquez les genres voisins à comparer\n"
            "(option chemotax_genera dans config.yaml, ou champ « Genres voisins » du site), par exemple :\n"
            "chemotax_genera: \"Saccharopolyspora, Lentzea, Saccharothrix, Nocardiopsis\"\n")
        log.info("[Chimio] Aucun genre voisin indiqué (chemotax_genera) : étape ignorée")
        return
    genera = [target] + [g for g in genera_cfg if g != target]
    cache = ctx.d["chemo"] / "cache_BV-BRC"
    cache.mkdir(exist_ok=True)
    ecmaps = kegg_ec_maps(ctx)
    ref = chemo_reference_set(ctx, genera)
    if ref.empty:
        raise RuntimeError("Aucune souche type trouvée pour les genres indiqués")
    ref = chemo_bvbrc_ids(ctx, ref)
    counts, report = {}, []
    for _, r in ref.iterrows():
        if not r["bvbrc_id"]:
            report.append({"Strain": r["name"], "Genus": r["genus"], "Assembly": r["assembly"], "Annotation": "",
                           "Status": "excluded: genome not found in BV-BRC"})
            continue
        c = chemo_counts_bvbrc(ctx, r["bvbrc_id"], cache)
        if c is None:
            report.append({"Strain": r["name"], "Genus": r["genus"], "Assembly": r["assembly"], "Annotation": r["bvbrc_id"],
                           "Status": "excluded: BV-BRC query failed"})
            continue
        counts[r["name"]] = c
        report.append({"Strain": r["name"], "Genus": r["genus"], "Assembly": r["assembly"],
                       "Annotation": f"BV-BRC genome {r['bvbrc_id']}", "Status": "included"})
    genus_of = dict(zip(ref["name"], ref["genus"]))
    # vos souches : export d'annotation BV-BRC déposé dans mes_genomes (<nom>_BVBRC.tsv/.csv/.xlsx)
    queries = []
    users = gt[gt.role == "user"]
    ann = user_annotation_files(ctx)
    for _, u in users.iterrows():
        stem = safe_id(u["species"])
        hit = [f for f in ann if safe_id(re.sub(r"[_\-\s]BV-?BRC$", "", f.stem, flags=re.I)) == stem]
        lab = u["species"].replace(" sp. ", " sp. ") if " sp. " in u["species"] else u["species"]
        if not hit:
            report.append({"Strain": lab, "Genus": "query", "Assembly": "local genome", "Annotation": "",
                           "Status": f"excluded: no BV-BRC annotation file ({stem}_BVBRC.tsv) in mes_genomes"})
            continue
        c = chemo_counts_export(hit[0], ecmaps)
        if not c:
            report.append({"Strain": lab, "Genus": "query", "Assembly": "local genome", "Annotation": hit[0].name,
                           "Status": "excluded: annotation file not readable / no EC numbers"})
            continue
        counts[lab] = c
        queries.append(lab)
        report.append({"Strain": lab, "Genus": "query", "Assembly": "local genome",
                       "Annotation": f"BV-BRC export ({hit[0].name})", "Status": "included (query strain)"})
    pd.DataFrame(report).to_csv(ctx.d["chemo"] / "chemotaxonomy_strains_report.tsv", sep="\t", index=False)
    refs_in = [n for n in counts if n not in queries]
    if len(refs_in) < 5 or len({genus_of[n] for n in refs_in}) < 2:
        raise RuntimeError("Trop peu de souches de référence annotées dans BV-BRC (au moins 5, dans 2 genres)")
    # matrice souche x gène (voie|EC) — lignes : liste KEGG intégrée + toutes les EC observées
    keys = [f"{p}|{e}" for p, ecs in CHEMO_EC_FALLBACK.items() for e in ecs]
    for c in counts.values():
        keys += [k for k in c if k not in keys and k.split("|")[0] in CHEMO_PATHWAYS]
    keys = sorted(dict.fromkeys(keys), key=lambda k: (list(CHEMO_PATHWAYS).index(k.split("|")[0]), keys.index(k)))
    order = queries + sorted(refs_in, key=lambda n: (genera.index(genus_of[n]), n))
    M = pd.DataFrame({n: [int(counts[n].get(k, 0)) for k in keys] for n in order}, index=keys)
    ds = pd.DataFrame({"Pathway name": [CHEMO_PATHWAYS[k.split("|")[0]] for k in keys],
                       "Pathway ID": [str(int(k.split("|")[0])) for k in keys], "EC number": [k.split("|")[1] for k in keys]})
    ds = pd.concat([ds, M.reset_index(drop=True)], axis=1)
    ds.loc[ds["Pathway ID"].duplicated(), ["Pathway name", "Pathway ID"]] = ""
    ds.to_excel(ctx.d["chemo"] / "DatasetS1_chemotax_matrix.xlsx", index=False)
    # ---- statistiques
    X = M.T.astype(float)                       # souches x gènes
    R = X.loc[refs_in]
    keep = R.std(ddof=0) > 0
    R, Xk = R.loc[:, keep], X.loc[:, keep]
    mu, sd = R.mean(), R.std(ddof=0)
    Zr = ((R - mu) / sd).values
    U, Sv, Vt = np.linalg.svd(Zr - Zr.mean(0), full_matrices=False)
    var = Sv ** 2 / (Sv ** 2).sum()
    cum = np.cumsum(var)
    K = int(np.searchsorted(cum, float(ctx.cfg.get("chemotax_variance", 0.80))) + 1)
    proj = lambda Z: (Z - Zr.mean(0)) @ Vt.T
    Pall = pd.DataFrame(proj(((Xk - mu) / sd).values), index=Xk.index)
    gen_arr = {g: [n for n in refs_in if genus_of[n] == g] for g in genera if any(genus_of[n] == g for n in refs_in)}
    cent = {g: Pall.loc[v].values.mean(0) for g, v in gen_arr.items()}
    within = {g: np.linalg.norm(Pall.loc[v].values[:, :K] - cent[g][:K], axis=1) for g, v in gen_arr.items()}
    from scipy.spatial.distance import pdist, squareform
    from scipy.cluster.hierarchy import linkage, dendrogram
    Dbc = squareform(pdist(X.values, metric="braycurtis"))
    n_ = len(Dbc)
    J = np.eye(n_) - np.ones((n_, n_)) / n_
    Bm = -0.5 * J @ (Dbc ** 2) @ J
    ev, evec = np.linalg.eigh(Bm)
    idx = ev.argsort()[::-1]
    ev, evec = ev[idx], evec[:, idx]
    pos = ev > 1e-12
    pco = evec[:, pos] * np.sqrt(ev[pos])
    pco_var = ev[pos] / ev[pos].sum()
    Pco = pd.DataFrame(pco[:, :2], index=X.index)
    pco_cent = {g: Pco.loc[v].values.mean(0) for g, v in gen_arr.items()}
    res = {"K": K, "cumK": float(cum[K - 1]), "pc1": float(var[0]), "pc2": float(var[1]),
           "pco1": float(pco_var[0]), "pco2": float(pco_var[1]), "n_genes": int(len(keys)), "n_ref": len(refs_in),
           "genera": {g: len(v) for g, v in gen_arr.items()}, "queries": {}}
    Kmax = min(len(var), K + 5)
    for q in queries:
        d = {g: float(np.linalg.norm(Pall.loc[q].values[:K] - cent[g][:K])) for g in gen_arr}
        dk = {g: [float(np.linalg.norm(Pall.loc[q].values[:k] - cent[g][:k])) for k in range(2, Kmax + 1)] for g in gen_arr}
        near = sorted(d, key=d.get)
        res["queries"][q] = {"dist": d, "nearest": near, "within": {g: [float(within[g].mean()), float(within[g].std())] for g in gen_arr},
                             "pc": [float(Pall.loc[q, 0]), float(Pall.loc[q, 1])],
                             "pco_d": {g: float(np.linalg.norm(Pco.loc[q].values - pco_cent[g])) for g in gen_arr},
                             "always_nearest": all(min(dk, key=lambda g: dk[g][i]) == near[0] for i in range(len(range(2, Kmax + 1)))),
                             "dk": dk}
    Zw = linkage(Pall.values[:, :K], method="ward")
    # ---- marqueurs (Table S1 + enzymes les plus discriminantes, calculées)
    def present(n, ec):
        return any(counts[n].get(f"{p}|{ec}", 0) > 0 for p in CHEMO_PATHWAYS)
    mrows = []
    for path_, gene, prod, ec, trait in CHEMO_MARKERS:
        row = {"Pathway": path_, "Gene": gene, "Product": prod, "EC": ec, "Predicted trait": trait}
        for q in queries:
            row[q] = "+" if present(q, ec) else "−"
        for g, v in gen_arr.items():
            row[g] = f"{sum(present(n, ec) for n in v)}/{len(v)}"
        mrows.append(row)
    tS1 = pd.DataFrame(mrows)
    tS1.to_excel(ctx.d["chemo"] / "TableS1_chemotax_markers.xlsx", index=False)
    disc = []
    gl = list(gen_arr)
    if len(gl) >= 2:
        g0 = target if target in gen_arr else gl[0]
        others = [g for g in gl if g != g0]
        ecs_all = sorted({k.split("|")[1] for k in keys if not k.split("|")[1].endswith("-")})
        for ec in ecs_all:
            f0 = np.mean([present(n, ec) for n in gen_arr[g0]])
            for g in others:
                f1 = np.mean([present(n, ec) for n in gen_arr[g]])
                disc.append({"EC": ec, "Pathway(s)": "; ".join(CHEMO_PATHWAYS[p] for p in CHEMO_PATHWAYS if f"{p}|{ec}" in keys),
                             f"% {g0}": round(100 * f0), "Compared genus": g, "% compared genus": round(100 * f1),
                             "Difference (points)": round(100 * (f0 - f1)),
                             **{q: ("+" if present(q, ec) else "−") for q in queries}})
        pd.DataFrame(disc).assign(absd=lambda d: d["Difference (points)"].abs()).sort_values("absd", ascending=False) \
            .drop(columns="absd").head(40).to_excel(ctx.d["chemo"] / "TableS2_discriminating_enzymes.xlsx", index=False)
    (ctx.d["chemo"] / "chemotaxonomy_results.json").write_text(json.dumps(res, indent=1))
    chemo_figures(ctx, X, Pall, Pco, cent, pco_cent, gen_arr, genus_of, queries, res, Zw, var, pco_var, K, Kmax, tS1, target)
    chemo_sections(ctx, res, tS1, gen_arr, queries, target)
    log.info(f"[Chimio] {len(refs_in)} souches de référence, {len(queries)} souche(s) étudiée(s), {len(keys)} gènes, "
             f"K = {K} -> 09_Chemotaxonomy/")


GENUS_COLORS = ["#6a3d9a", "#e31a1c", "#b15928", "#33a02c", "#1f78b4", "#ff7f00", "#a6cee3", "#fb9a99", "#b2df8a", "#cab2d6"]


def chemo_figures(ctx, X, Pall, Pco, cent, pco_cent, gen_arr, genus_of, queries, res, Zw, var, pco_var, K, Kmax, tS1, target):
    from scipy.cluster.hierarchy import dendrogram
    col = {g: GENUS_COLORS[k % len(GENUS_COLORS)] for k, g in enumerate(gen_arr)}
    q0 = queries[0] if queries else None
    fig = plt.figure(figsize=(17, 11.5))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.35], hspace=0.38, wspace=0.32)
    # (A) PCA
    for k, (P, title, cc, xl, yl) in enumerate([
            (Pall.iloc[:, :2], "(A) PCA ordination", cent, f"PC1 ({100 * var[0]:.1f}%)", f"PC2 ({100 * var[1]:.1f}%)"),
            (Pco, "(B) PCoA ordination (Bray–Curtis)", pco_cent, f"PCoA1 ({100 * pco_var[0]:.1f}%)", f"PCoA2 ({100 * pco_var[1]:.1f}%)")]):
        ax = fig.add_subplot(gs[0, k])
        for g, v in gen_arr.items():
            pts = P.loc[v].values[:, :2]
            conf_ellipse(ax, pts, col[g])
            ax.scatter(pts[:, 0], pts[:, 1], s=14, color=col[g], label=f"{g} (n={len(v)})", zorder=3)
        if target in cc:
            c2 = np.asarray(cc[target])[:2]
            ax.scatter(*c2, marker="X", s=140, color=col[target], edgecolor="black", zorder=4, label=f"{target} centroid")
        for q in queries:
            ax.scatter(*P.loc[q].values[:2], marker="*", s=260, color="black", zorder=5, label=f"{q} (query)")
            if target in cc:
                c2 = np.asarray(cc[target])[:2]
                ax.plot([P.loc[q].values[0], c2[0]], [P.loc[q].values[1], c2[1]], "k--", lw=1)
                dd = np.linalg.norm(P.loc[q].values[:2] - c2)
                ax.annotate(f"D = {dd:.2f}", P.loc[q].values[:2], xytext=(8, -14), textcoords="offset points", fontsize=8,
                            bbox=dict(boxstyle="round", fc="white", ec="black", lw=0.6))
        ax.axhline(0, color="grey", lw=0.5, ls="--")
        ax.axvline(0, color="grey", lw=0.5, ls="--")
        for t in ax.get_legend_handles_labels()[1]:
            pass
        handles, labs = ax.get_legend_handles_labels()
        ax.legend(handles, labs, fontsize=6.5, loc="best", frameon=True,
                  prop={"style": "italic", "size": 6.5})
        ax.set_title(title, fontsize=10, fontweight="bold", loc="left")
        ax.set_xlabel(xl, fontsize=8)
        ax.set_ylabel(yl, fontsize=8)
        ax.tick_params(labelsize=7)
    # (C) distances aux centroïdes
    ax = fig.add_subplot(gs[0, 2])
    if q0:
        R = res["queries"][q0]
        gs_ = R["nearest"][::-1]
        ax.barh(range(len(gs_)), [R["dist"][g] for g in gs_], color=[col[g] for g in gs_], edgecolor="black")
        for k, g in enumerate(gs_):
            ax.text(R["dist"][g] + 0.1, k + 0.25, f"{R['dist'][g]:.2f}", fontsize=8, fontweight="bold")
            m, s_ = R["within"][g]
            ax.errorbar(m, k, xerr=s_, fmt="s", color="grey", ms=5, capsize=3, label="Within-group mean ± SD" if k == 0 else None)
        bar0 = ax.patches[len(gs_) - 1]
        bar0.set_edgecolor("#f2c200")
        bar0.set_linewidth(3)
        ax.set_yticks(range(len(gs_)))
        ax.set_yticklabels(gs_, fontstyle="italic", fontsize=9)
        ax.legend(fontsize=7, loc="lower right")
    ax.set_xlabel(f"Euclidean distance (K={K}, {100 * res['cumK']:.0f}% var)", fontsize=8)
    ax.set_title("(C) Distance to genus centroids", fontsize=10, fontweight="bold", loc="left")
    ax.tick_params(labelsize=7)
    # (D) stabilité selon K
    ax = fig.add_subplot(gs[0, 3])
    if q0:
        ks = list(range(2, Kmax + 1))
        for g in gen_arr:
            ax.plot(ks, res["queries"][q0]["dk"][g], marker="o", ms=3, color=col[g], label=g)
        ax.axvline(K, color="black", ls="--", lw=1, label=f"K={K} ({100 * res['cumK']:.0f}% var)")
        ax.legend(fontsize=6.5, prop={"style": "italic", "size": 6.5})
    ax.set_xlabel("Number of principal components (K)", fontsize=8)
    ax.set_ylabel("Euclidean distance to centroid", fontsize=8)
    ax.set_title("(D) Distance stability across K", fontsize=10, fontweight="bold", loc="left")
    ax.tick_params(labelsize=7)
    # (E) Ward
    ax = fig.add_subplot(gs[1, :])
    labs = list(Pall.index)
    dn = dendrogram(Zw, labels=labs, ax=ax, color_threshold=0, above_threshold_color="black", leaf_font_size=6.5,
                    leaf_rotation=90)
    for t in ax.get_xticklabels():
        nm = t.get_text()
        t.set_color("black" if nm in queries else col.get(genus_of.get(nm, ""), "black"))
        t.set_fontstyle("italic")
        if nm in queries:
            t.set_fontweight("bold")
    ax.set_ylabel("Ward distance", fontsize=9)
    ax.set_title(f"(E) Hierarchical clustering (Ward's method, K={K} PCs)", fontsize=10, fontweight="bold", loc="left")
    for sp_ in ("top", "right"):
        ax.spines[sp_].set_visible(False)
    out = ctx.d["chemo"] / "Fig_chemotaxonomy.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
    # dot plot des marqueurs (Fig. S1)
    gl = list(gen_arr)
    cols_ = queries[:1] + gl
    fig, ax = plt.subplots(figsize=(1.0 + 0.75 * len(cols_), 0.36 * len(tS1) + 2.2))
    cmap = plt.cm.Blues
    for i, r in tS1.reset_index(drop=True).iterrows():
        y = len(tS1) - 1 - i
        for j, c in enumerate(cols_):
            if c in queries:
                ax.scatter(j, y, s=80, facecolor="#08306b" if r[c] == "+" else "white", edgecolor="#08306b", lw=1.2)
            else:
                a, b = map(int, r[c].split("/"))
                pct = 100 * a / b if b else 0
                ax.scatter(j, y, s=25 + 1.3 * pct, color=cmap(0.25 + 0.75 * pct / 100), edgecolor="#08306b", lw=0.4)
                ax.text(j + 0.22, y, f"{pct:.0f}", va="center", fontsize=5.5)
    ax.set_yticks(range(len(tS1)))
    ax.set_yticklabels([f"{g} ({e})" for g, e in zip(tS1["Gene"][::-1], tS1["EC"][::-1])], fontsize=7, fontstyle="italic")
    ax.set_xticks(range(len(cols_)))
    ax.set_xticklabels([c if c in queries else f"{c} (n = {len(gen_arr[c])})" for c in cols_], rotation=45, ha="left",
                       fontsize=7, fontstyle="italic")
    ax.xaxis.tick_top()
    ax.set_xlim(-0.6, len(cols_) - 0.2)
    ax.set_ylim(-0.8, len(tS1) - 0.2)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.axvline(0.5, color="grey", lw=0.6)
    for b_ in [i for i in range(1, len(tS1)) if tS1["Pathway"].iloc[i] != tS1["Pathway"].iloc[i - 1]]:
        ax.axhline(len(tS1) - b_ - 0.5, color="grey", lw=0.4)
    ax.text(0, -1.6, f"{q0 or 'query strain'}: ● present  ○ absent;  genera: % of type strains (dot size and colour)", fontsize=6.5)
    out = ctx.d["chemo"] / "FigS_chemotax_dotplot.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)


def chemo_texts(ctx, res, tS1, queries, rb):
    """Paragraphes (anglais) Méthodes / Résultats / Légendes de la chimiotaxonomie, références via rb."""
    gtxt = ", ".join(f"*{g}*: {n}" for g, n in res["genera"].items())
    q0 = queries[0] if queries else None
    ql = (q0.split()[-1] if " sp. " in q0 else md_species(q0)) if q0 else tbc("strain")
    vers = tool_versions(ctx)
    pv = 100 * float(ctx.cfg.get("chemotax_variance", 0.80))
    M = [f"Chemotaxonomic gene profiles were constructed for {('strain ' + ql) if q0 else 'the type strains studied'} and for a "
         f"reference set of {res['n_ref']} type strains of {len(res['genera'])} genera ({gtxt}; Dataset S1). "
         + (f"Strain {ql} was annotated with the BV-BRC Comprehensive Genome Analysis service {rb.cite('bvbrc')}; the reference "
            f"strains were taken from their BV-BRC annotations. " if q0 else
            f"Reference strains were taken from their BV-BRC annotations {rb.cite('bvbrc')}. ")
         + f"Profiles were based on the enzyme (EC number) counts of the KEGG pathways for cellular fatty acids (KEGG maps 00061, "
         f"01040, 00071, 00062 and 00592), polar lipids (00564 and 00565), peptidoglycan (00550) and respiratory quinones (00130) "
         f"{rb.cite('kegg')}, and were organised into a strain × gene matrix of {res['n_genes']} chemotaxonomic genes. Analyses were "
         f"run in Python {vers.get('Python', '?')} with NumPy {rb.cite('numpy')} and SciPy v{vers.get('SciPy', '?')} {rb.cite('scipy')}.",
         f"Gene counts were z-score standardised with reference-strain statistics only, and "
         f"{('strain ' + ql + ' was') if q0 else 'the query strains were'} projected into the reference space. Principal "
         f"component analysis (PCA) {rb.cite('pca')} was run on the standardised reference matrix, and the number of components (K) "
         f"retained was the minimum explaining at least {pv:.0f}% of the cumulative variance. Euclidean distances to the genus "
         f"centroids were calculated in K-dimensional PCA space and for K = 2 to K + 5 components. Hierarchical clustering used "
         f"Ward's minimum variance method {rb.cite('ward1963', 'murtagh2014')} on the first K components.",
         f"As an independent ordination, Bray–Curtis dissimilarities {rb.cite('braycurtis')} were computed from the raw gene counts "
         f"of all strains, and principal coordinates analysis (PCoA) {rb.cite('gower1966')} was run on the dissimilarity matrix. "
         f"Negative eigenvalues were discarded, and the variance explained by each axis was expressed relative to the sum of the "
         f"positive eigenvalues.",
         f"For each of {len(tS1)} diagnostic marker enzymes, the presence of the gene in {('strain ' + ql) if q0 else 'each strain'} "
         f"and the proportion of reference type strains carrying it in each genus were recorded (Table S1)."]
    Rp = []
    if q0 and q0 in res["queries"]:
        R = res["queries"][q0]
        nn = R["nearest"]
        dtxt = (", followed by " + ", ".join(f"*{g}* (D = {R['dist'][g]:.2f})" for g in nn[1:])) if len(nn) > 1 else ""
        m, s_ = R["within"][nn[0]]
        Rp.append(f"Principal component analysis of the chemotaxonomic gene profiles required K = {res['K']} components to capture "
                  f"at least {pv:.0f}% of the cumulative variance ({100 * res['cumK']:.1f}%), and the first two components explained "
                  f"{100 * res['pc1']:.1f}% and {100 * res['pc2']:.1f}% of it. In the PCA ordination, strain {ql} (PC1 = "
                  f"{R['pc'][0]:.2f}, PC2 = {R['pc'][1]:.2f}) lay closest to the *{nn[0]}* type strains (Fig. X A). In the "
                  f"Bray–Curtis PCoA, in which the first two axes explained {100 * res['pco1']:.1f}% and {100 * res['pco2']:.1f}% of the "
                  f"variance, strain {ql} was {R['pco_d'][nn[0]]:.2f} units from the *{nn[0]}* centroid (Fig. X B). "
                  f"{tbc('describe the position of the genus clusters')}")
        Rp.append(f"In K-dimensional PCA space, strain {ql} was nearest to the *{nn[0]}* centroid (D = {R['dist'][nn[0]]:.2f}){dtxt} "
                  f"(Fig. X C). The distance to the *{nn[0]}* centroid was {'below' if R['dist'][nn[0]] < m else 'above'} the "
                  f"within-genus mean of *{nn[0]}* ({m:.2f} ± {s_:.2f}). *{nn[0]}* was "
                  + ("the closest genus for every number of components tested" if R["always_nearest"] else
                     "not the closest genus for every number of components tested")
                  + f" (K = 2 to {res['K'] + 5}; Fig. X D). {tbc('position of the strain in the Ward dendrogram (Fig. X E)')}")
        if q0 in tS1.columns:
            pres = [g for g, q in zip(tS1["Gene"], tS1[q0]) if q == "+"]
            absn = [g for g, q in zip(tS1["Gene"], tS1[q0]) if q != "+"]
            Rp.append(f"Strain {ql} carried {len(pres)} of the {len(tS1)} diagnostic marker genes "
                      f"({', '.join('*' + x + '*' for x in pres)}) and lacked {', '.join('*' + x + '*' for x in absn) or 'none'} "
                      f"(Fig. S1, Table S1). {tbc('markers that separate the closest genera (see TableS2_discriminating_enzymes.xlsx)')}")
    else:
        Rp.append(tbc("no annotation of the query strain was provided: add its BV-BRC annotation export"))
    L = [f"Genome-derived chemotaxonomic placement of {('strain ' + ql) if q0 else 'the strains studied'} among {res['n_ref']} "
         f"type strains of {len(res['genera'])} genera. (A) PCA ordination of standardised chemotaxonomic gene counts; ellipses, "
         f"95% confidence ellipses per genus; PC1 and PC2 explain {100 * res['pc1']:.1f}% and {100 * res['pc2']:.1f}% of the "
         f"variance. (B) PCoA ordination of Bray–Curtis dissimilarities computed from raw gene counts; PCoA1 and PCoA2 explain "
         f"{100 * res['pco1']:.1f}% and {100 * res['pco2']:.1f}% of the variance. (C) Euclidean distance to the genus centroids in "
         f"K-dimensional PCA space (K = {res['K']}, {100 * res['cumK']:.1f}% of the variance); grey squares, mean within-genus "
         f"distances (± SD). (D) Euclidean distance across numbers of principal components; dashed line, K = {res['K']}. (E) Ward "
         f"hierarchical clustering on the first {res['K']} principal components; strain labels are coloured by genus.",
         f"Diagnostic chemotaxonomic marker enzymes in {('strain ' + ql) if q0 else 'the query strain'} and the reference genera. "
         f"Filled and open circles, gene present or absent; dot size and colour, percentage of type strains of each genus carrying "
         f"the gene."]
    return {"methods": M, "results": Rp, "legends": L}


def chemo_load(ctx):
    f = ctx.d["chemo"] / "chemotaxonomy_results.json"
    t = ctx.d["chemo"] / "TableS1_chemotax_markers.xlsx"
    if not (f.exists() and t.exists()):
        return None
    res = json.loads(f.read_text())
    return res, pd.read_excel(t, dtype=str).fillna(""), list(res.get("queries", {}).keys())


def chemo_sections(ctx, res, tS1, gen_arr, queries, target):
    """Document Word « sections chimiotaxonomie » au format de celui de la collègue."""
    from docx import Document
    tmpl = Path(__file__).with_name("ijsem_template.docx")
    doc = Document(str(tmpl)) if tmpl.exists() else Document()
    doc.core_properties.author = ""
    rb = RefBook(None)
    T = chemo_texts(ctx, res, tS1, queries, rb)
    st = {x.name for x in doc.styles}
    H = lambda t: doc.add_paragraph(t, style="Heading 2" if "Heading 2" in st else None)
    P = lambda t: add_rich(doc.add_paragraph(), t)
    doc.add_paragraph(f"In silico chemotaxonomy — {ctx.name}", style="Heading 1" if "Heading 1" in st else None)
    P("Draft for insertion into the manuscript (also inserted automatically in Manuscript_IJSEM). Reference numbers are local "
      "to this document. Yellow = to check or complete.")
    H("Methods — In silico chemotaxonomic analysis")
    for t in T["methods"]:
        P(t)
    H("Results — In silico chemotaxonomic analysis")
    for t in T["results"]:
        P(t)
    H("Figure and supplementary legends")
    P("Fig. X. " + T["legends"][0])
    P("Fig. S1. " + T["legends"][1])
    P(f"Table S1. Diagnostic chemotaxonomic marker enzymes: presence in the query strain and number of type strains per genus "
      f"carrying each gene.")
    P(f"Table S2. Enzymes that best separate the genus studied from each compared genus (difference in the percentage of type "
      f"strains carrying the gene).")
    P(f"Dataset S1. Chemotaxonomic gene matrix (EC number counts) of the query strain(s) and the {res['n_ref']} reference type strains.")
    H("References")
    for k_, key in enumerate(rb.order, 1):
        doi = METHOD_REFS[key][1]
        doc.add_paragraph(f"{k_}.\t{rb.text(key)}" + (f" DOI: {doi}." if doi and not doi.startswith("http") else ""))
    doc.save(ctx.d["chemo"] / "Chemotaxonomy_sections.docx")


def step_figures(ctx):
    """Redessine toutes les figures (PNG + PDF + SVG) à partir des résultats déjà calculés.
    Rapide (aucun calcul refait) : exécutée à chaque lancement, pour que les figures suivent toujours
    la dernière version du script (style, accessions, SVG pour Inkscape)."""
    if not ctx.p("infos", "jeu_analyse.tsv").exists():
        return
    gt = ctx.analysis_set()
    ids = list(gt["id"])
    g_ = gt.set_index("id")
    focal = list(gt.loc[gt.get("focal", pd.Series([""] * len(gt), index=gt.index)) == "oui", "id"])
    ogs = list(gt.loc[gt.role == "outgroup", "id"])
    done = []
    try:
        ani, aai, _ = load_ogri(ctx)
        ani_s = ani.copy()
        for a_ in ani.index:
            for b_ in ani.columns:
                ani_s.loc[a_, b_] = ani_pair(ani, a_, b_) if a_ != b_ else 100.0
        keep = [i for i in ids if i in ani_s.index]
        labels = {i: italic_label(g_.loc[i, "species"], strain_T(g_.loc[i, "strain"]), f"({accession_genome(g_.loc[i])})")
                  for i in keep}
        split_heatmap(ani_s.loc[keep, keep], aai.reindex(index=keep, columns=keep), labels,
                      ctx.p("fig", "Fig2_Heatmap_ANI_AAI.png"), focal=set(focal),
                      decimals=int(ctx.cfg.get("heatmap_decimals", 0) or 0))
        done.append("Fig2")
    except Exception as e:
        log.warning(f"[Figures] heatmap non redessinée : {e}")
    wd = ctx.p("rrna", "phylogenie_16S")
    og16 = ogs[0] if ogs else None
    lab16 = tree_labels(gt, with_16S=True)
    minsup = float(ctx.cfg.get("show_support_min", 70))
    for name, tf, kind in [("Fig3_16S_ML", wd / "ML_iqtree.treefile", "iqtree"),
                           ("FigS1_16S_NJ", wd / "NJ_rapidnj.nwk", "bootstrap"),
                           ("FigS2_16S_MP", wd / "MP_mpboot.treefile", "bootstrap")]:
        if tf.exists():
            try:
                draw_tree(tf, lab16, ctx.p("fig", f"{name}.png"), outgroup=og16, support_kind=kind,
                          min_support=minsup, title=None, highlight=focal)
                export_itol(tf, gt, ctx.p("fig", f"{name}_pour_iTOL.nwk"), with_16S=True)
                done.append(name.split("_")[0])
            except Exception as e:
                log.warning(f"[Figures] {name} non redessinée : {e}")
    labg = tree_labels(gt, genome_acc=True)
    for name, kind, ms, og_ in [("Fig4_core_genome_bac120", core_support_kind(core_saved(ctx)), 50, og16), ("Fig1_GBDP_TYGS", "bootstrap", 50, None)]:
        nwk = ctx.p("fig", f"{name}.nwk")
        if nwk.exists():
            try:
                draw_tree(nwk, labg, ctx.p("fig", f"{name}.png"), outgroup=og_, support_kind=kind, min_support=ms, highlight=focal)
                if name.startswith("Fig4"):
                    export_itol(nwk, gt, ctx.p("fig", f"{name}_pour_iTOL.nwk"), genome_acc=True)
                done.append(name.split("_")[0])
            except Exception as e:
                log.warning(f"[Figures] {name} non redessinée : {e}")
    log.info(f"[Figures] {', '.join(done) or 'aucune'} redessinée(s) en PNG, PDF et SVG -> 06_Figures/")
    try:
        alignment_pdf_for(ctx)
    except Exception as e:
        log.warning(f"[Figures] PDF de l'alignement non créé : {e}")


STEP_FUNCS = {"lpsn": step_lpsn, "genomes": step_genomes, "rrna16s": step_rrna16s, "articles": step_articles,
              "ani": step_ani, "trees16s": step_trees16s, "coretree": step_coretree, "chemotax": step_chemotax, "tygs": step_tygs,
              "figures": step_figures, "tables": step_tables, "article": step_article}
ALWAYS_RERUN = {"tygs", "figures", "tables", "article"}  # dépendent des résultats TYGS déposés à la main


def check_tools():
    need = {"fastANI": "fastani", "muscle": "muscle", "barrnap": "barrnap", "rapidnj": "rapidnj",
            "perl": "perl", "git": "git"}
    miss = [k for k in need if not which(k)]
    if not which("iqtree2", "iqtree", "iqtree3"):
        miss.append("iqtree")
    if not which("mpboot", "mpboot-avx"):
        miss.append("mpboot")
    if not which("fastaai", "FastAAI"):
        miss.append("FastAAI (pip install FastAAI)")
    return miss


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("url", nargs="?", help="Lien LPSN (genre, famille ou espèce)")
    ap.add_argument("--config", default=str(Path(__file__).with_name("config.yaml")))
    ap.add_argument("--steps", default="all", help="étapes à exécuter, ex. ani,trees16s (défaut : toutes)")
    ap.add_argument("--force", default="", help="étapes à refaire même si déjà terminées (ex. articles,ani ; « all » = tout)")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--email")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config)) if Path(a.config).exists() else {}
    if a.url:
        cfg["lpsn_url"] = a.url
    if a.threads:
        cfg["threads"] = a.threads
    if a.email:
        cfg["email"] = a.email
    if not cfg.get("lpsn_url"):
        sys.exit("Indiquez un lien LPSN (argument ou config.yaml)")
    ctx = Ctx(cfg)
    migrate_genome_names(ctx)
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO, format="%(asctime)s  %(message)s",
                        datefmt="%H:%M:%S",
                        handlers=[logging.StreamHandler(sys.stdout),
                                  logging.FileHandler(ctx.p("infos", "journal.log"), encoding="utf-8")])
    log.info(f"=== TAXOGENOMICS v{VERSION} — {ctx.name} ({ctx.rank}) -> {ctx.base}")
    if "@" not in (ctx.email or "") or "exemple" in ctx.email:
        log.warning("Indiquez votre e-mail dans config.yaml (exigé par NCBI et Unpaywall)")
    miss = check_tools()
    if miss:
        log.warning("Outils manquants : " + ", ".join(miss) + " — activez l'environnement conda « taxogenomics »")
    steps = STEPS if a.steps == "all" else [s.strip() for s in a.steps.split(",")]
    force = {s.strip() for s in a.force.split(",") if s.strip()}
    if "all" in force or "tout" in force:  # --force all : tout refaire
        force = set(STEPS)
    if a.steps != "all" and ({"tables", "article"} & set(steps)) and "figures" not in steps:
        steps = [x for x in STEPS if x in set(steps) | {"figures"}]
    sigf = ctx.p("infos", ".signature_mes_genomes")
    sig = user_signature(ctx)
    if sig != (sigf.read_text() if sigf.exists() else ""):
        if sig:
            log.info(f"[Mes génomes] {len(user_genome_files(ctx))} génome(s) personnel(s) dans {user_genome_dir(ctx)}")
            for f_ in user_outgroup_files(ctx):
                log.info(f"[Mes génomes] Groupe externe reconnu : {f_.name}")
        if ctx.is_done("genomes"):
            log.info("[Mes génomes] Changement détecté : les analyses vont être refaites avec ces génomes")
            for st_ in ("rrna16s", "ani", "trees16s", "coretree"):
                ctx.done_flag(st_).unlink(missing_ok=True)
            if a.steps != "all":
                steps = list(dict.fromkeys(["ani", "rrna16s", "trees16s", "coretree"] + steps))
                steps = [x for x in STEPS if x in steps]
        sigf.write_text(sig)
    sigchf = ctx.p("infos", ".signature_chemotax")
    sigch = json.dumps([str(ctx.cfg.get("chemotax_genera", "")), str(ctx.cfg.get("chemotax_variance", 0.8)),
                        sorted(f"{f.name}:{f.stat().st_size}" for f in user_annotation_files(ctx)), user_signature(ctx)])
    if sigch != (sigchf.read_text() if sigchf.exists() else sigch) and ctx.is_done("chemotax"):
        log.info("[Chimio] Genres voisins ou annotations modifiés : chimiotaxonomie refaite")
        ctx.done_flag("chemotax").unlink(missing_ok=True)
        if a.steps != "all":
            steps = [x for x in STEPS if x in set(steps) | {"chemotax"}]
    sigchf.write_text(sigch)
    sigcf = ctx.p("infos", ".signature_core")
    sigc = json.dumps(core_settings(ctx), sort_keys=True)
    if sigc != (sigcf.read_text() if sigcf.exists() else sigc):
        if ctx.is_done("coretree"):
            log.info("[Core] Réglages de l'arbre du core génome modifiés : arbre refait")
            ctx.done_flag("coretree").unlink(missing_ok=True)
            if a.steps != "all":
                steps = [x for x in STEPS if x in set(steps) | {"coretree"}]
    sigcf.write_text(sigc)
    sig16f = ctx.p("infos", ".signature_16S_Sanger")
    sig16 = sanger_signature(ctx)
    if sig16 != (sig16f.read_text() if sig16f.exists() else ""):
        if ctx.is_done("rrna16s"):
            log.info("[16S Sanger] Changement détecté : 16S et arbres 16S refaits")
            for st_ in ("rrna16s", "trees16s"):
                ctx.done_flag(st_).unlink(missing_ok=True)
            if a.steps != "all":
                steps = [x for x in STEPS if x in set(steps) | {"rrna16s", "trees16s"}]
        sig16f.write_text(sig16)
    for s in steps:
        if s not in STEP_FUNCS:
            sys.exit(f"Étape inconnue : {s} (possibles : {', '.join(STEPS)})")
        if ctx.is_done(s) and s not in force and s not in ALWAYS_RERUN:
            log.info(f"--- {s} : déjà fait (utiliser --force {s} pour refaire)")
            continue
        log.info(f"--- Étape {s}")
        t0 = time.time()
        try:
            status = STEP_FUNCS[s](ctx)
        except Exception as e:
            log.exception(f"Étape {s} en échec : {e}")
            if s in ("articles", "coretree", "chemotax", "tygs", "figures"):
                log.warning(f"On continue sans l'étape {s}.")
                continue
            sys.exit(1)
        if status != "pending":
            ctx.mark_done(s)
        log.info(f"    ({time.time() - t0:.0f} s)")
    log.info(f"=== Terminé. Résultats dans : {ctx.base}")


if __name__ == "__main__":
    main()
