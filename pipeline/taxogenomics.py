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
import hashlib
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
import tempfile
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
    from Bio import SeqIO, Phylo, AlignIO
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

STEPS = ["lpsn", "genomes", "qc", "rrna16s", "articles", "ani", "pocp", "trees16s",
         "coretree", "gtdbtk", "chemotax", "antismash", "osmo", "cazy", "tygs", "coherence", "figures", "tables", "article"]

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
    "qc": "10_Quality_and_Consistency",
    "smash": "11_antiSMASH",
    "osmo": "12_Osmoadaptation",
    "gtdb": "13_GTDB-Tk",
    "cazy": "14_CAZymes",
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
        m = re.match(r"^(?:https?://)?(?:www\.)?lpsn\.dsmz\.de/(genus|family|species|order|class)/([A-Za-z0-9]+(?:-[A-Za-z0-9]+)*)/?(?:[?#].*)?$",
                     self.url)
        if not m:
            sys.exit(f"Lien LPSN non reconnu : « {self.url} ». Il faut un seul lien, sans texte ni espace autour, "
                     f"par exemple https://lpsn.dsmz.de/genus/actinopolyspora")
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
        try:
            return pd.read_csv(f, sep="\t", dtype=str).fillna("") if f.exists() and f.stat().st_size > 1 else pd.DataFrame()
        except pd.errors.EmptyDataError:
            return pd.DataFrame()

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


def _lpsn_slug(u):
    m = re.search(r"lpsn\.dsmz\.de/(genus|family|species|order|class)/([^/?#]+)", str(u or ""), re.I)
    return (m.group(1).lower(), m.group(2).lower()) if m else None


def extra_lpsn_urls(ctx):
    x = ctx.cfg.get("extra_lpsn_urls") or []
    if isinstance(x, str):
        x = re.split(r"[\s,;]+", x)
    out = [u.strip().rstrip("/") for u in x if re.search(r"lpsn\.dsmz\.de/(genus|family|species|order|class)/", u or "")]
    # le lien du groupe externe n'est pas un taxon à étudier : collé aussi dans « liens supplémentaires », il ferait de
    # l'outgroup une espèce focale (et ajouterait tout son genre au groupe interne)
    og = _lpsn_slug(ctx.cfg.get("outgroup"))
    if og:
        kept = [u for u in out if _lpsn_slug(u) != og]
        if len(kept) < len(out):
            log.warning("[LPSN] Le lien du groupe externe figurait aussi dans les liens LPSN supplémentaires : ignoré "
                        "(il sert uniquement d'outgroup)")
        out = kept
    return out


def step_lpsn(ctx):
    focal = list(ctx.cfg.get("focal_species") or [])
    genus_pages = {}
    urls = [ctx.url] + [u for u in extra_lpsn_urls(ctx) if u != ctx.url]
    for url in urls:
        m = re.search(r"lpsn\.dsmz\.de/(genus|family|species|order|class)/([^/?#]+)", url)
        rank, slug = m.group(1), m.group(2)
        log.info(f"[LPSN] Lecture de {url}")
        page = http_get(ctx, url).text
        if rank == "genus":
            genus_pages[slug] = page
        elif rank == "species":
            g = slug.split("-")[0]
            if g not in genus_pages:
                genus_pages[g] = http_get(ctx, f"{LPSN}/genus/{g}").text
            rec = lpsn_species_record(ctx, slug)
            if rec["species"] and rec["species"] not in focal:
                focal.append(rec["species"])
        else:  # famille / ordre / classe : descendre jusqu'aux genres
            todo = [(rank, slug, page)]
            while todo:
                k, s, pg = todo.pop()
                for row in lpsn_child_table(pg):
                    if "correct name" not in row["taxonomic_status"]:
                        continue
                    if row["kind"] == "genus" and row["slug"] not in genus_pages:
                        genus_pages[row["slug"]] = http_get(ctx, f"{LPSN}/genus/{row['slug']}").text
                    elif row["kind"] in ("family", "order"):
                        todo.append((row["kind"], row["slug"], http_get(ctx, f"{LPSN}/{row['kind']}/{row['slug']}").text))
    if len(urls) > 1:
        log.info(f"[LPSN] {len(urls)} liens LPSN combinés : {len(genus_pages)} genre(s), {len(focal)} espèce(s) focale(s)")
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
        focal_l = {f.lower() for f in focal}
        for i, ch in enumerate(children, 1):
            st = ch.get("taxonomic_status", "")
            is_focal = ch["slug"].replace("-", " ").lower() in focal_l
            if is_focal and st and "correct name" not in st:
                log.info(f"[LPSN] {ch['slug']} : {st} selon le LPSN, gardée car espèce focale")
            if not is_focal and not ctx.cfg.get("include_lpsn_synonyms") and st and "correct name" not in st:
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
        "refseq_category": ai.get("refseq_category", ""),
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


def _qual(c):
    """Score de qualité CheckM (complétude − 5 × contamination, Parks et al. 2015) ; None si NCBI ne le donne pas."""
    try:
        cm, ct = float(c.get("checkm_completeness") or "nan"), float(c.get("checkm_contamination") or 0)
        return None if cm != cm else cm - 5 * ct
    except Exception:
        return None


def pick_best(cands):
    """Choix du génome d'une souche type (tous les candidats sont du matériel type, filtre NCBI) :
    1) parmi les assemblages qui respectent les seuils CheckM (≥95 % / ≤5 %) : le niveau d'assemblage (complet >
       chromosome > scaffold > contig), puis le moins de contigs, puis le « reference genome » NCBI, puis le score CheckM (D-92) ;
    2) si aucun ne respecte les seuils : le « reference genome » NCBI, puis le score complétude − 5 × contamination,
       puis le niveau d'assemblage, le N50 et le nombre de contigs."""
    def is_type(c):
        return str(c.get("type_label", "")).startswith("TYPE_MATERIAL") and "SYN" not in str(c.get("type_label", ""))

    def key(c):
        q = _qual(c)
        try:
            cm, ct = float(c.get("checkm_completeness") or 0), float(c.get("checkm_contamination") or 0)
        except Exception:
            cm, ct = 0, 0
        ref = str(c.get("refseq_category", "")).lower() == "reference genome" and is_type(c) and c.get("atypical") != "yes"
        try:
            ncont = -int(c.get("contigs") or 10 ** 6)
        except Exception:
            ncont = -10 ** 6
        ok = cm >= 95 and ct <= 5
        lev = LEVEL_RANK.get(c.get("level"), 0)
        return (c.get("atypical") != "yes", is_type(c), ok, lev if ok else 0, ncont if ok else 0, ref,
                round(q, 1) if q is not None else -1e9, lev, int(c.get("n50") or 0), ncont,
                str(c.get("assembly", "")).startswith("GCA"))
    best = dict(sorted(cands, key=key, reverse=True)[0])
    k = key(best)
    q = _qual(best)
    n_distinct = len({_asm_num(c.get("assembly")) for c in cands})
    why = (f"{best.get('level', '')} assembly meeting the CheckM thresholds" if k[2] else
           "NCBI reference genome (type strain)" if k[5] else "best-quality type-strain assembly")
    if k[2] and k[5]:
        why += ", NCBI reference genome"
    best["selection"] = (why + (f" (CheckM score {q:.1f})" if q is not None else "")
                         + (f"; {n_distinct} distinct type-strain assemblies" if n_distinct > 1 else ""))
    return best


def _norm_strain(x):
    return re.sub(r"[^A-Z0-9]", "", str(x).upper().replace("ᵀ", "").rstrip("T") if str(x).upper().endswith("T") and
                  re.search(r"\dT$", str(x).upper()) else str(x).upper())


def type_strain_ok(c, lpsn_types):
    """Souche type seulement (D-79) : assemblage marqué « type material » par NCBI (y compris celui d'un synonyme
    homotypique, même souche), ou dont la souche porte l'un des numéros de collection de la souche type donnés par le LPSN."""
    if str(c.get("type_label", "")).startswith("TYPE_MATERIAL"):
        return "ncbi"
    des = {_norm_strain(t) for t in re.split(r"[;,=]", str(lpsn_types or "")) if len(_norm_strain(t)) >= 3}
    names = {_norm_strain(t) for t in re.split(r"[;,=/]", str(c.get("strain", ""))) if t.strip()}
    return "lpsn" if des & names else ""


def prefer_source(ctx, b):
    """assembly_source : genbank (GCA, défaut) | refseq (GCF si l'assemblage existe dans RefSeq)."""
    src = str(ctx.cfg.get("assembly_source", "genbank")).lower()
    b = dict(b)
    acc, pair = str(b.get("assembly", "")), str(b.get("paired", ""))
    if src == "refseq" and acc.startswith("GCA") and pair.startswith("GCF"):
        b["assembly"], b["paired"] = pair, acc
    elif src == "genbank" and acc.startswith("GCF") and pair.startswith("GCA"):
        b["assembly"], b["paired"] = pair, acc
    return b


ENDOSYMBIONT_GENERA = {"buchnera", "wigglesworthia", "blochmannia", "baumannia", "sodalis", "carsonella", "tremblaya",
                       "sulcia", "hodgkinia", "portiera", "riesia", "moranella", "zinderia", "nasuia"}


def outgroup_from_lpsn(ctx, ref):
    """Groupe externe indiqué par l'utilisatrice : lien LPSN d'une espèce ou d'un genre (espèce type), ou nom latin."""
    ref = str(ref).strip()
    m = re.search(r"lpsn\.dsmz\.de/(species|genus)/([a-z0-9\-]+)", ref, re.I)
    if m and m.group(1).lower() == "genus":
        gp = http_get(ctx, f"{LPSN}/genus/{m.group(2).lower()}").text
        ts = re.search(r'Type species:</b>\s*<a href="/species/([a-z0-9\-]+)"', gp)
        if not ts:
            log.warning(f"[Outgroup] espèce type introuvable pour {ref}")
            return None
        slug = ts.group(1)
    elif m:
        slug = m.group(2).lower()
    else:
        slug = re.sub(r"\s+", "-", ref.lower())
    rec = lpsn_species_record(ctx, slug)
    reps = [summarise_report(r) for r in ncbi_type_reports(ctx, rec["species"])]
    reps = [r for r in reps if r["species_ncbi"] == rec["species"]]
    if not reps:
        log.warning(f"[Outgroup] {rec.get('species', ref)} : aucun génome de souche type sur NCBI")
        return None
    b = prefer_source(ctx, pick_best(reps))
    log.info(f"[Outgroup] choisi par l'utilisatrice : {rec['species']} {b['strain']} ({b['assembly']})")
    return {"name": rec["species"], "strain": b["strain"], "assembly": b["assembly"],
            "accession_16S": rec["acc_16S"], "authority": rec["authority"]}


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


def choose_outgroup(ctx, sp, ref_sizes=None):
    og = ctx.cfg.get("outgroup", "auto")
    if isinstance(og, dict) and og.get("assembly"):
        return og
    if isinstance(og, str) and og.strip() and og.strip().lower() != "auto":
        got = outgroup_from_lpsn(ctx, og)
        if got:
            return got
        log.warning("[Outgroup] lien fourni inutilisable : choix automatique")
    med = float(np.median(ref_sizes)) if ref_sizes else None
    found = []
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
        # pas d'endosymbiote ni de génome réduit (ex. Buchnera, ~0,6 Mb) : mauvais enracinement
        cands = [c for c in cands if c["slug"].lower() not in ENDOSYMBIONT_GENERA
                 and not c["slug"].lower().startswith("candidatus")]
        for c in cands[:12]:
            if len(found) >= 4:
                break
            gp = http_get(ctx, f"{LPSN}/genus/{c['slug']}").text
            ts = re.search(r'Type species:</b>\s*<a href="/species/([a-z0-9\-]+)"', gp)
            if not ts:
                continue
            rec = lpsn_species_record(ctx, ts.group(1))
            reps = [summarise_report(r) for r in ncbi_type_reports(ctx, rec["species"])]
            reps = [r for r in reps if r["species_ncbi"] == rec["species"]]
            if reps:
                b = prefer_source(ctx, pick_best(reps))
                try:
                    size = float(b["size_bp"] or 0)
                except Exception:
                    size = 0
                if med and size and size < 0.5 * med:
                    log.info(f"[Outgroup] {rec['species']} écarté (génome réduit : {size / 1e6:.2f} Mb)")
                    continue
                found.append((abs(size - med) / med if (med and size) else 1, rec, b))
        if found:
            _, rec, b = sorted(found, key=lambda x: x[0])[0]
            log.info(f"[Outgroup] {rec['species']} {b['strain']} ({b['assembly']}) — taille de génome la plus proche du genre étudié")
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


ACC_GENOME_RE = re.compile(r"^GC[AF]_\d{9}(\.\d+)?$")
ACC_NUC_RE = re.compile(r"^[A-Z]{1,6}_?\d{5,12}(\.\d+)?$")


def _acc_clean(x, kind):
    x = re.sub(r"\s+", "", str(x or "")).upper()
    if not x:
        return ""
    ok = ACC_GENOME_RE.match(x) if kind == "genome" else ACC_NUC_RE.match(x)
    if not ok:
        log.warning(f"[Mes génomes] numéro d'accession {kind} non reconnu, ignoré : {x}")
        return ""
    return x


def user_accessions(ctx):
    """{nom de fichier en minuscules : {"acc_16S", "acc_genome"}} : numéros GenBank indiqués pour vos souches."""
    out = {}
    for fn, v in (ctx.cfg.get("user_accessions") or {}).items():
        if isinstance(v, dict):
            out[re.sub(r"[^A-Za-z0-9._-]+", "_", Path(str(fn)).name).lower()] = {"acc_16S": _acc_clean(v.get("acc_16S"), "16S"),
                                               "acc_genome": _acc_clean(v.get("assembly") or v.get("acc_genome"), "genome")}
    resolved = {}
    try:
        rf = user_genome_dir(ctx) / ".accessions_resolues.json"
        resolved = json.loads(rf.read_text()) if rf.exists() else {}
    except Exception:
        resolved = {}
    for st in ctx.cfg.get("user_accession_strains") or []:
        if isinstance(st, dict) and str(st.get("name", "")).strip():
            fn = re.sub(r"[^A-Za-z0-9._-]+", "_", str(st["name"]).strip()).strip("_") + ".fasta"
            ag = _acc_clean(st.get("assembly") or st.get("acc_genome"), "genome")
            out[fn.lower()] = {"acc_16S": _acc_clean(st.get("acc_16S"), "16S"), "acc_genome": resolved.get(fn.lower(), ag)}
    return out


def assembly_in_source(ctx, acc, src):
    """Numéro d'assemblage dans la base choisie : genbank -> GCA_, refseq -> GCF_ (assemblage apparié NCBI).
    Si l'équivalent n'existe pas (pas de version RefSeq, par ex.), le numéro donné est gardé, avec un avertissement."""
    want = "GCF_" if src == "refseq" else "GCA_"
    if acc.startswith(want):
        return acc
    try:
        hdr = {"api-key": ctx.api_key} if ctx.api_key else {}
        js = http_get(ctx, f"{NCBI_DS}/genome/accession/{acc}/dataset_report", headers=hdr).json()
        reps = js.get("reports") or []
        pair = str((reps[0] if reps else {}).get("paired_accession", "") or "")
    except Exception as e:
        log.warning(f"[Mes génomes] {acc} : NCBI injoignable pour trouver l'équivalent {want} ({e})")
        return acc
    if pair.startswith(want):
        return pair
    log.warning(f"[Mes génomes] {acc} : pas d'équivalent {'RefSeq (GCF_)' if want == 'GCF_' else 'GenBank (GCA_)'} sur NCBI ; "
                f"le numéro donné est utilisé")
    return acc


def fetch_user_accession_strains(ctx):
    """Souches indiquées seulement par leurs numéros d'accession : téléchargement du génome (NCBI) dans mes_genomes/,
    et du 16S déposé (en guise de « 16S Sanger ») quand aucune séquence Sanger n'a été fournie."""
    d = user_genome_dir(ctx)
    meta = user_accessions(ctx)
    for st in ctx.cfg.get("user_accession_strains") or []:
        if not (isinstance(st, dict) and str(st.get("name", "")).strip()):
            continue
        fn = re.sub(r"[^A-Za-z0-9._-]+", "_", str(st["name"]).strip()).strip("_") + ".fasta"
        acc = _acc_clean(st.get("assembly") or st.get("acc_genome"), "genome")
        src = str(st.get("source") or ctx.cfg.get("assembly_source", "genbank")).lower()
        if acc:
            acc2 = assembly_in_source(ctx, acc, src)
            if acc2 != acc:
                log.info(f"[Mes génomes] {st['name']} : {acc} -> {acc2} ({'RefSeq' if src == 'refseq' else 'GenBank'})")
                acc = acc2
                st["_resolved"] = acc2
        out = d / fn
        try:
            prev = json.loads((d / ".accessions_resolues.json").read_text()).get(fn.lower()) if (d / ".accessions_resolues.json").exists() else None
        except Exception:
            prev = None
        if acc and prev and prev != acc and out.exists():
            out.unlink()  # numéro ou base changés : nouveau téléchargement
        if acc and not (out.exists() and out.stat().st_size > 1000):
            log.info(f"[Mes génomes] {st['name']} : téléchargement du génome {acc} (NCBI)")
            if not download_assembly(ctx, acc, out):
                log.warning(f"[Mes génomes] {acc} : génome introuvable sur NCBI — vérifiez le numéro")
        elif not acc:
            log.warning(f"[Mes génomes] {st['name']} : aucun numéro de génome (GCA_/GCF_) valide — souche ignorée")
        if acc:
            rf = d / ".accessions_resolues.json"
            try:
                cur = json.loads(rf.read_text()) if rf.exists() else {}
            except Exception:
                cur = {}
            cur[fn.lower()] = acc
            rf.write_text(json.dumps(cur, indent=1))
    for f in user_genome_files(ctx):
        if is_user_outgroup(f):
            continue
        a16 = meta.get(f.name.lower(), {}).get("acc_16S")
        stem = re.sub(r"\.(fasta|fa|fna|fas)(\.gz)?$", "", f.name, flags=re.I)
        s16 = d / f"{stem}_16S.fasta"
        has_sanger = s16.exists() or any(x.is_file() and is_sanger_file(x) and x.name.lower().startswith(stem.lower() + "_16s")
                                         for x in d.iterdir())
        if a16 and not has_sanger:
            seqs = efetch_fasta(ctx, [a16])
            rec = next(iter(seqs.values()), None) if seqs else None
            sq = str(rec.seq) if rec is not None and hasattr(rec, "seq") else (str(rec) if rec else "")
            if 1000 <= len(sq) <= 3000:
                s16.write_text(f">{a16} 16S rRNA gene (GenBank)\n{sq}\n")
                log.info(f"[Mes génomes] {stem} : 16S déposé {a16} ({len(sq)} pb) utilisé pour les arbres 16S")
            elif sq:
                log.warning(f"[Mes génomes] {a16} : {len(sq)} pb, ce n'est pas une séquence 16S seule — 16S extrait du génome")
            else:
                log.warning(f"[Mes génomes] {a16} : séquence introuvable sur NCBI — vérifiez le numéro")


DEP16_MIN_TREE = 1000   # séquence 16S déposée partielle acceptée dans les arbres (souche type sans mieux)


def user_non_type_strain(g, sp_tab):
    """Génome personnel nommé d'après une espèce décrite (LPSN) mais d'une autre souche que la souche type
    (ex. « Erwinia papayae CFBP 6529 ») : raison à afficher, sinon chaîne vide (D-83)."""
    if g.get("role") != "user" or sp_tab is None or not len(sp_tab):
        return ""
    words = re.sub(r"\(GC[AF]_[\d.]+\)", "", str(g.get("species") or g.get("label") or "")).split()
    if len(words) < 3 or words[1] in ("sp.", "sp", "spp."):
        return ""
    sp_name = " ".join(words[:2])
    row = sp_tab[sp_tab["species"] == sp_name]
    if not len(row):
        return ""
    strain = " ".join(words[2:])
    if type_strain_ok({"strain": strain.rstrip("Tᵀ ").strip(), "type_label": ""}, row.iloc[0].get("type_strains", "")):
        return ""
    return f"not the type strain of {sp_name} (type strain: {str(row.iloc[0].get('type_strains', '')).split(';')[0].strip()}); excluded from the 16S rRNA gene trees"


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
        name_raw = user_name_from_file(f)
        gid = "USER_" + safe_id(name_raw)   # identifiant inchangé (résultats déjà calculés)
        # numéro GCA/GCF du nom de fichier retiré du nom de la souche : il va dans acc_genome (D-93)
        m_acc = re.search(r"\(?\s*(GC[AF])[ _](\d+(?:\.\d+)?)\s*\)?", name_raw)
        name = re.sub(r"\s+", " ", name_raw.replace(m_acc.group(0), " ")).strip() if m_acc else name_raw
        out = genome_file(ctx, gid)
        if f.name.lower().endswith(".gz"):
            out.write_bytes(gzip.open(f).read())
        else:
            shutil.copy(f, out)
        st = fasta_stats(out)
        ua = user_accessions(ctx).get(f.name.lower(), {})
        rows.append({"assembly": f"(local genome: {f.name})", "species": name, "strain": "", "role": "user", "local": "oui",
                     "year": "9999", "authority": "", "acc_16S": ua.get("acc_16S", ""),
                     "acc_genome": ua.get("acc_genome", "") or (f"{m_acc.group(1)}_{m_acc.group(2)}" if m_acc else ""),
                     "id": gid, "label": name,
                     "level": "", **{k: str(v) for k, v in st.items()}})
        log.info(f"[Mes génomes] {name} ({st['contigs']} contigs, {st['size_bp'] / 1e6:.2f} Mb, G+C {st['gc']} %)")
    if rows:
        df = pd.concat([df, pd.DataFrame(rows)], ignore_index=True).fillna("")
    df.to_csv(f_tab, sep="\t", index=False)


# =====================================================================
#  Génomes écartés (D-40, D-41) : à la demande de l'utilisateur ou parce que
#  le 16S extrait du génome ne correspond pas au 16S déposé de la souche type
# =====================================================================

def excluded_file(ctx):
    return ctx.p("infos", "genomes_ecartes.tsv")


def excluded_load(ctx):
    f = excluded_file(ctx)
    return pd.read_csv(f, sep="\t", dtype=str).fillna("") if f.exists() else pd.DataFrame(
        columns=["id", "species", "strain", "assembly", "acc_16S", "reason", "detail"])


def excluded_save(ctx, df):
    df.drop_duplicates("id", keep="last").to_csv(excluded_file(ctx), sep="\t", index=False)


def user_exclusion_list(ctx):
    v = ctx.cfg.get("exclude_genomes", []) or []
    if isinstance(v, str):
        v = re.split(r"[\n;,]+", v)
    return [x.strip() for x in v if str(x).strip()]


def matches_exclusion(row, items):
    sp = str(row.get("species", "")).lower().strip()
    acc = str(row.get("assembly", "")).upper().split(".")[0]
    strain = str(row.get("strain", "")).lower()
    for it in items:
        x = it.strip()
        xl = x.lower()
        if re.match(r"^GC[AF]_\d+", x.upper()):
            if acc and x.upper().split(".")[0] == acc:
                return it
            continue
        if xl == sp or (xl.replace(".", "") and short_name(row.get("species", "")).lower() == xl):
            return it
        if strain and xl and xl in strain and len(xl) >= 4:
            return it
    return None


def exclude_16S_settings(ctx):
    on = ctx.cfg.get("exclude_16S_mismatch", True)
    on = str(on).strip().lower() not in ("false", "0", "no", "non", "")
    thr = float(ctx.cfg.get("exclude_16S_identity_min", 98.65))
    return on, thr


def ncbi_other_genomes(ctx, species):
    """Nombre d'assemblages NCBI (tous, pas seulement souche type) pour une espèce (D-43)."""
    cache = ctx.p("infos", "ncbi_comptes_especes.json")
    c = json.load(open(cache)) if cache.exists() else {}
    if species in c:
        return c[species]
    n = None
    try:
        hdr = {"api-key": ctx.api_key} if ctx.api_key else {}
        js = http_get(ctx, f"{NCBI_DS}/genome/taxon/{requests.utils.quote(species)}/dataset_report",
                      params={"page_size": 1000, "filters.assembly_version": "current"}, headers=hdr, tries=2).json()
        seen = set()
        for r_ in js.get("reports", []) or []:
            a = r_.get("accession", "")
            b = (r_.get("paired_accession") or "")
            seen.add(min(x.split("_")[-1].split(".")[0] for x in (a, b) if x) if (a or b) else a)
        n = len(seen)
    except Exception as e:
        log.warning(f"[NCBI] comptage des génomes de {species} impossible ({e})")
    c[species] = n
    json.dump(c, open(cache, "w"), indent=1)
    return n


def not_included_table(ctx):
    """Espèces du genre absentes des analyses génomiques : pas de génome de souche type, ou génome écarté (D-41)."""
    rows = []
    sp = ctx.species_table()
    f = ctx.p("infos", "especes_sans_genome.tsv")
    if f.exists():
        miss = pd.read_csv(f, sep="\t", dtype=str).fillna("")
        col = miss.columns[0] if len(miss.columns) else None
        ts = dict(zip(sp["species"], sp.get("type_strains", pd.Series([""] * len(sp))))) if len(sp) else {}
        why = dict(zip(miss[col], miss["raison"])) if col and "raison" in miss.columns else {}
        for s_ in (miss[col] if col else []):
            if s_:
                w_ = why.get(s_, "")
                rows.append({"Species": s_, "Type strain": str(ts.get(s_, "")).split(";")[0].strip(), "Assembly": "—",
                             "Reason": "No genome assembly of the type strain available in NCBI",
                             "Detail": (w_ + "; " if "none from the type strain" in w_ else "")
                                       + "only the 16S rRNA gene sequence was used (16S trees and similarity)"})
    ex = excluded_load(ctx)
    for _, r in ex.iterrows():
        rows.append({"Species": r["species"], "Type strain": strain_T(r.get("strain", "")), "Assembly": r.get("assembly", ""),
                     "Reason": r.get("reason", ""), "Detail": r.get("detail", "")})
    return pd.DataFrame(rows, columns=["Species", "Type strain", "Assembly", "Reason", "Detail"])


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


GENOME_STEPS = {"qc", "rrna16s", "ani", "pocp", "coretree", "gtdbtk", "chemotax", "antismash", "osmo", "cazy"}


def ensure_genomes(ctx):
    """Relance partielle depuis une analyse sauvegardée : les génomes ne sont pas gardés dans la sauvegarde ;
    ceux qui manquent sont retéléchargés (mêmes numéros d'assemblage), sans refaire le choix des génomes."""
    gt = ctx.genome_table()
    if gt.empty:
        return
    ex = excluded_load(ctx)
    rows = pd.concat([gt, ex[~ex["id"].isin(gt["id"])]], ignore_index=True).fillna("") if len(ex) else gt
    try:
        add_user_genomes(ctx)
    except Exception as e:
        log.warning(f"[Génomes] vos génomes : {e}")
    n = 0
    for _, r in rows.iterrows():
        if r.get("role") == "user" or not re.match(r"^GC[AF]_", str(r.get("assembly", ""))):
            continue
        f = genome_file(ctx, r["id"])
        if not f.exists():
            if download_assembly(ctx, r["assembly"], f):
                n += 1
    if n:
        log.info(f"[Génomes] {n} génome(s) retéléchargé(s) pour la relance partielle")


def step_genomes(ctx):
    sp = ctx.species_table()
    if sp.empty:
        sys.exit(f"Aucune espèce trouvée sur la page LPSN {ctx.url} : vérifiez le lien (un seul lien, sans texte collé "
                 f"avant ou après), par exemple https://lpsn.dsmz.de/genus/actinopolyspora")
    reports = []
    for g in sorted(set(sp["genus"])):
        log.info(f"[NCBI] Assemblages « type material » de {g}")
        reports += [summarise_report(r) for r in ncbi_type_reports(ctx, g)]
    allrep = pd.DataFrame(reports)
    allrep.to_csv(ctx.p("infos", "NCBI_tous_assemblages_type.tsv"), sep="\t", index=False)
    rows, missing, miss_why = [], [], []
    alts_ = {}
    for _, s in sp.iterrows():
        allc = [r for r in reports if r["species_ncbi"] == s["species"]]
        cands = [r for r in allc if type_strain_ok(r, s.get("type_strains", ""))]
        if not cands:
            # nom absent de la recherche par genre (génome classé par NCBI sous un synonyme, ex. Entomohabitans teleogrylli
            # pour Erwinia teleogrylli) : recherche par le nom de l'espèce, que NCBI résout vers le bon taxon
            try:
                extra = [summarise_report(r) for r in ncbi_type_reports(ctx, s["species"])]
            except Exception:
                extra = []
            extra = [r for r in extra if r["assembly"] not in {x["assembly"] for x in allc}]
            if extra:
                allc += extra
                cands = [r for r in extra if type_strain_ok(r, s.get("type_strains", ""))]
                if cands:
                    log.info(f"  {s['species']} : génome trouvé sous le nom NCBI « {cands[0]['organism_ncbi']} »")
        if not cands:
            missing.append(s["species"])
            miss_why.append(f"{len(allc)} genome(s) in NCBI, none from the type strain" if allc else "no genome in NCBI")
            if allc:
                log.warning(f"  {s['species']} : {len(allc)} génome(s) chez NCBI mais aucun de la souche type "
                            f"({s.get('type_strains', '')}) : espèce sans génome de souche type")
            continue
        b = prefer_source(ctx, pick_best(cands))
        alts_[safe_id(s["species"])] = ranked_alternatives(ctx, cands, b)
        if type_strain_ok(b, s.get("type_strains", "")) == "lpsn":
            b["selection"] = str(b.get("selection", "")) + "; type strain identified by its culture-collection number (LPSN), not flagged by NCBI"
        if len(cands) > 1:
            log.info(f"  {s['species']} : {b['assembly']} retenu parmi {len(cands)} assemblages ({b.get('selection', '')})")
        b.update({"species": s["species"], "authority": s["authority"], "year": s["year"],
                  "acc_16S": s["acc_16S"], "lpsn_type_strains": s["type_strains"], "role": "ingroup"})
        rows.append(b)
    og = None
    if user_outgroup_files(ctx):
        log.info("[Outgroup] Groupe externe fourni dans mes_genomes : pas de recherche automatique")
    else:
        sizes = []
        for r_ in rows:
            try:
                sizes.append(float(r_.get("size_bp") or 0))
            except Exception:
                pass
        og = choose_outgroup(ctx, sp, [s_ for s_ in sizes if s_ > 0])
    if og and any(r_.get("species") == og["name"] for r_ in rows):
        log.warning(f"[Outgroup] {og['name']} fait aussi partie du groupe étudié : retiré du groupe interne, gardé comme outgroup")
        rows = [r_ for r_ in rows if r_.get("species") != og["name"]]
    if og:
        try:   # autres génomes de la souche type de l'outgroup (matériel type NCBI)
            oc = [summarise_report(r) for r in ncbi_type_reports(ctx, og["name"])]
            oc = [c for c in oc if c.get("species_ncbi") == og["name"] and str(c.get("type_label", "")).startswith("TYPE_MATERIAL")]
            alts_[safe_id(og["name"])] = ranked_alternatives(ctx, oc, {"assembly": og["assembly"]})
        except Exception as e:
            log.debug(f"[Outgroup] autres génomes : {e}")
        rows.append({"assembly": og["assembly"], "species": og["name"], "strain": og.get("strain", ""),
                     "authority": og.get("authority", ""), "acc_16S": og.get("accession_16S", ""),
                     "role": "outgroup", "year": "9999"})
    df = pd.DataFrame(rows)
    df["id"] = df["species"].map(safe_id)
    df["label"] = df.apply(lambda r: f"{r['species']} {strain_T(r['strain'])}".strip(), axis=1)
    # génomes écartés par l'utilisateur (D-40) ; les exclusions 16S sont recalculées à l'étape rrna16s
    items = user_exclusion_list(ctx)
    ex_rows = []
    if items:
        keep = []
        for i, r in df.iterrows():
            hit = matches_exclusion(r, items) if r["role"] == "ingroup" else None
            if hit:
                ex_rows.append({**{k: v for k, v in r.items()},
                                "reason": "Assembly excluded after manual inspection",
                                "detail": f"listed in the genomes to exclude ({hit})"})
                log.warning(f"[Génomes écartés] {r['label']} ({r['assembly']}) : écarté à votre demande ({hit})")
            else:
                keep.append(i)
        df = df.loc[keep]
        unused = [it for it in items if not any(e["detail"].endswith(f"({it})") for e in ex_rows)]
        for it in unused:
            log.warning(f"[Génomes écartés] « {it} » ne correspond à aucun génome téléchargé (nom ou numéro GCA à vérifier)")
    excluded_save(ctx, pd.DataFrame(ex_rows) if ex_rows else
                  pd.DataFrame(columns=["id", "species", "strain", "assembly", "acc_16S", "reason", "detail"]))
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
    pd.DataFrame({"espece_sans_genome_type": missing, "raison": miss_why}).to_csv(
        ctx.p("infos", "especes_sans_genome.tsv"), sep="\t", index=False)
    ok = []
    for i, r in df.iterrows():
        f = genome_target(ctx, r["id"], r["assembly"])
        log.info(f"  [{i + 1}/{len(df)}] {r['label']} ({r['assembly']})")
        if download_assembly(ctx, r["assembly"], f):
            ok.append(i)
        time.sleep(0.35 if not ctx.api_key else 0.1)
    df = df.loc[ok]
    df.to_csv(ctx.p("infos", "genomes_selectionnes.tsv"), sep="\t", index=False)
    json.dump(alts_, open(ctx.p("infos", "genomes_alternatifs.json"), "w"), indent=1, default=str)
    ctx.p("infos", "genomes_remplaces.tsv").unlink(missing_ok=True)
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



def search_16S_deposit(ctx, species, strains):
    """Cherche dans NCBI Nucleotide la 16S obtenue par PCR et déposée pour une souche (par ses codes de souche)."""
    codes = [s.strip() for s in re.split(r"[;,=]", " ; ".join(x for x in strains if x)) if len(s.strip()) >= 3]
    norm = lambda s: re.sub(r"[^A-Za-z0-9]", "", s).upper()
    codes_n = {norm(c) for c in codes if norm(c)}
    if not codes_n:
        return None
    params = {"db": "nuccore", "term": f'"{species}"[Organism] AND 16S[Title] AND 1000:2000[SLEN]',
              "retmax": 40, "retmode": "json", "email": ctx.email, "tool": "taxogenomics"}
    if ctx.api_key:
        params["api_key"] = ctx.api_key
    try:
        ids = http_get(ctx, f"{EUTILS}/esearch.fcgi", params=params).json()["esearchresult"]["idlist"]
        if not ids:
            return None
        time.sleep(0.4)
        sm = http_get(ctx, f"{EUTILS}/esummary.fcgi", params={"db": "nuccore", "id": ",".join(ids), "retmode": "json",
                                                                 "email": ctx.email, "tool": "taxogenomics",
                                                                 **({"api_key": ctx.api_key} if ctx.api_key else {})}).json()
        res = sm.get("result", {})
        hits = []
        for i in res.get("uids", []):
            d = res[i]
            title = d.get("title", "")
            tn = norm(title)
            if any(c in tn for c in codes_n) and "genome" not in title.lower() and "complete sequence" not in title.lower():
                hits.append((int(d.get("slen", 0)), d.get("accessionversion", "").split(".")[0], title))
        if hits:  # dépôt GenBank d'origine de préférence à sa copie RefSeq (NR_)
            hits.sort(key=lambda h: (not h[1].startswith("NR_"), h[0]), reverse=True)
            return hits[0][1], hits[0][2]
    except Exception as e:
        log.debug(f"[16S] recherche NCBI {species} : {e}")
    return None


def complete_16S_accessions(ctx):
    """Pour les souches types (et groupes externes) sans numéro 16S dans LPSN : recherche NCBI Nucleotide par code de souche."""
    gf = ctx.p("infos", "genomes_selectionnes.tsv")
    if not gf.exists():
        return
    gt = pd.read_csv(gf, sep="\t", dtype=str).fillna("")
    sp = ctx.species_table()
    ts = dict(zip(sp["species"], sp["type_strains"])) if "type_strains" in sp.columns else {}
    found = []
    for i, r in gt.iterrows():
        if r.get("role") == "user" or str(r.get("acc_16S", "")).strip():
            continue
        hit = search_16S_deposit(ctx, r["species"], [r.get("strain", ""), r.get("lpsn_type_strains", ""), ts.get(r["species"], "")])
        if hit:
            gt.at[i, "acc_16S"] = hit[0]
            found.append((r["species"], hit[0], hit[1]))
            log.info(f"[16S] {r['species']} : dépôt 16S trouvé par le code de souche -> {hit[0]} ({hit[1][:80]})")
        time.sleep(0.4)
    if found:
        gt.to_csv(gf, sep="\t", index=False)
        js = ctx.p("infos", "jeu_analyse.tsv")
        if js.exists():
            ja = pd.read_csv(js, sep="\t", dtype=str).fillna("")
            m = {s: a for s, a, _ in found}
            ja["acc_16S"] = [m.get(s, a) if not a else a for s, a in zip(ja["species"], ja["acc_16S"])]
            ja.to_csv(js, sep="\t", index=False)
        pd.DataFrame(found, columns=["species", "accession", "title"]).to_csv(
            ctx.p("rrna", "16S_deposits_found_by_strain_code.tsv"), sep="\t", index=False)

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



def muscle_pair_identity(ctx, a, b, wd):
    """Identité entre deux séquences alignées avec MUSCLE v5, sur la zone commune (« mutual core span »)."""
    if not which("muscle"):
        return pair_identity(a, b)
    wd.mkdir(exist_ok=True)
    h = hashlib.md5((str(a) + "|" + str(b)).encode()).hexdigest()[:16]
    fi, fo = wd / f"{h}.fa", wd / f"{h}.afa"
    if not fo.exists():
        fi.write_text(f">a\n{a}\n>b\n{b}\n")
        run(["muscle", "-align", fi, "-output", fo], log_file=wd / "muscle.log", check=False)
    try:
        al = {r.id: str(r.seq).upper() for r in SeqIO.parse(fo, "fasta")}
        s1, s2 = al["a"], al["b"]
    except Exception:
        return pair_identity(a, b)
    both = [i for i, (x, y) in enumerate(zip(s1, s2)) if x != "-" and y != "-"]
    if not both:
        return float("nan"), 0, 0
    cols = list(zip(s1[both[0]:both[-1] + 1], s2[both[0]:both[-1] + 1]))
    # zone commune : les blocs de gaps longs (≥3 colonnes : segment non séquencé ou absent) sont exclus,
    # les indels courts (1–2 pb) comptent comme différences ; une base ambiguë compatible (IUPAC) n'est pas une différence
    gap = [("-" in c) for c in cols]
    keep = [True] * len(cols)
    k = 0
    while k < len(cols):
        if gap[k]:
            e = k
            while e < len(cols) and gap[e]:
                e += 1
            if e - k >= 3:
                for j in range(k, e):
                    keep[j] = False
            k = e
        else:
            k += 1
    IU = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
          "N": "ACGT"}
    kept = [c for c, kp in zip(cols, keep) if kp]
    diff = sum(1 for x, y in kept if x != y and ("-" in (x, y) or not (set(IU.get(x, x)) & set(IU.get(y, y)))))
    return 100.0 * (len(kept) - diff) / len(kept), len(kept), diff


def reconstruct_16S(ctx, ref_seq, fragments, tag):
    """Copies 16S fragmentées (assemblage coupé dans l'opéron ARNr, ex. ~500 pb chacune) : chaque fragment est placé
    par BLASTn sur la séquence de référence (16S Sanger / déposée de la même souche) et les fragments sont assemblés
    selon ces coordonnées en une séquence d'environ 1 500 pb. Les bases viennent toujours du génome ; la référence ne
    sert qu'à les positionner. Les zones non couvertes restent en N et ne comptent pas dans l'identité.
    Renvoie (séquence, couverture en pb, identité %, différences, nombre de fragments utilisés) ou None."""
    frs = [f for f in fragments if len(f) >= 80]
    if len(frs) < 1 or not which("blastn"):
        return None
    wd = Path(tempfile.mkdtemp(prefix="r16_", dir=str(ctx.p("rrna"))))
    try:
        (wd / "ref.fa").write_text(f">ref\n{str(ref_seq)}\n")
        with open(wd / "frag.fa", "w") as fo:
            for k, f in enumerate(frs):
                fo.write(f">f{k}\n{str(f)}\n")
        r = subprocess.run(["blastn", "-query", str(wd / "frag.fa"), "-subject", str(wd / "ref.fa"), "-outfmt",
                            "6 qseqid qstart qend sstart send sstrand qseq sseq length", "-evalue", "1e-10", "-dust", "no"],
                           capture_output=True, text=True)
        hsps = {}
        for line in r.stdout.splitlines():
            q, qs, qe, ss, se, strand, qseq, sseq, ln = line.split("\t")
            if q not in hsps or int(ln) > hsps[q][-1]:
                hsps[q] = (int(ss), int(se), strand, qseq, sseq, int(ln))
        if not hsps:
            return None
        L = len(ref_seq)
        base = [None] * (L + 2)      # base du génome à chaque position de la référence
        ins = defaultdict(str)       # insertions du génome après une position
        used = 0
        for q, (ss, se, strand, qseq, sseq, ln) in sorted(hsps.items(), key=lambda kv: -kv[1][-1]):
            if strand == "minus":  # remettre dans le sens de la référence
                comp = str.maketrans("ACGTNacgtn-", "TGCANtgcan-")
                qseq, sseq = qseq.translate(comp)[::-1], sseq.translate(comp)[::-1]
                ss, se = se, ss
            pos, wrote = ss - 1, False
            for a, b in zip(qseq, sseq):
                if b == "-":
                    if pos > 0 and base[pos - 1] is not None and not ins.get(pos - 1):
                        ins[pos - 1] += a
                    continue
                if base[pos] is None:
                    base[pos] = a
                    wrote = True
                pos += 1
            used += 1 if wrote else 0
        cov = [i for i in range(L) if base[i] is not None]
        if not cov:
            return None
        lo, hi = cov[0], cov[-1]
        seq, comp_, same = [], 0, 0
        for i in range(lo, hi + 1):
            b = base[i]
            if b is None:
                seq.append("N")
                continue
            if b != "-":
                seq.append(b)
            comp_ += 1
            same += 1 if b.upper() == str(ref_seq[i]).upper() else 0
            if ins.get(i):
                seq.append(ins[i])
                comp_ += len(ins[i])
        diff = comp_ - same
        idt = 100.0 * same / comp_ if comp_ else 0.0
        rec = "".join(seq).replace("-", "")
        out = ctx.p("rrna", "extraites_des_genomes", f"{tag}_16S_reconstructed.fasta")
        out.write_text(f">{tag}_reconstructed fragments={used} coverage={len(cov)}\n{rec}\n")
        return rec, len(cov), idt, diff, used
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def table_s1_16S(ctx, gt=None, excluded_ids=()):
    """Table S1 : 16S déposée (PCR, NCBI) contre chaque copie 16S extraite du génome (barrnap), alignement MUSCLE v5."""
    out = ctx.p("rrna", "Table_S1_16S_deposit_vs_genome.tsv")
    if gt is None:
        gt = ctx.analysis_set()
        ex = excluded_load(ctx)
        if len(ex):
            gt = pd.concat([gt, ex[~ex["id"].isin(gt["id"])]], ignore_index=True).fillna("")
        excluded_ids = set(ex["id"]) if len(ex) else set()
    dep_dir, ext_dir = ctx.p("rrna", "deposees_NCBI"), ctx.p("rrna", "extraites_des_genomes")
    wd = ctx.p("rrna", "muscle_pairs")
    rows = []
    for _, g in gt.iterrows():
        if g.get("role") == "user":
            continue
        df_ = dep_dir / f"{g['id']}.fasta"
        cf = ext_dir / f"{g['id']}_16S.fasta"
        if not df_.exists() or not cf.exists():
            continue
        dep = next(SeqIO.parse(df_, "fasta")).seq
        allc = [c.seq for c in SeqIO.parse(cf, "fasta")]
        copies = [c for c in allc if len(c) >= 300]   # fragments < 300 pb (bout de contig) jamais comparés seuls
        lens_all = [len(c) for c in allc]
        rec = None
        # assemblage fragmenté : aucune copie quasi complète -> reconstruction à partir des fragments (D-64)
        if allc and max(lens_all) < 1200 and str(ctx.cfg.get("reconstruct_16S", True)).lower() not in ("false", "0", "no"):
            rec = reconstruct_16S(ctx, dep, allc, g["id"])
            if rec and (rec[1] < 0.6 * len(dep) or rec[4] < 2):   # un seul fragment : comparaison directe, pas de reconstruction
                rec = None
        if not copies and not rec:
            if allc:   # seulement des bouts de 16S (< 300 pb) dans l'assemblage : signalé, jamais comparé
                rows.append({"Species": short_name(g["species"]), "Strain": strain_T(g.get("strain", "")),
                             "Deposit accession": g.get("acc_16S", ""), "16S copies": len(allc),
                             "Copy length (bp)": "; ".join(map(str, lens_all)), "Reconstructed 16S (bp)": "",
                             "Best identity (%)": "", "Best differences (n)": "", "Worst identity (%)": "",
                             "Worst differences (n)": "", "Aligned length (bp)": "",
                             "Note": "only short 16S rRNA gene fragments in the assembly; not comparable",
                             "role": g.get("role", ""), "Status": "excluded" if g["id"] in set(excluded_ids) else "kept",
                             "id": g["id"]})
            continue
        res = [muscle_pair_identity(ctx, dep, c, wd) for c in copies]
        lens = [len(c) for c in copies]
        if rec:
            res_rec = (rec[2], rec[1], rec[3])
            best, worst = res_rec, (min(res, key=lambda t: (t[0], -t[2])) if res else res_rec)
            worst = worst if worst[0] < best[0] else best
            note = f"reconstructed from {rec[4]} fragment{'s' if rec[4] > 1 else ''} ({rec[1]} bp covered)"
        else:
            bi = max(range(len(res)), key=lambda k: (res[k][0], -res[k][2]))
            wi = min(range(len(res)), key=lambda k: (res[k][0], -res[k][2]))
            best, worst, note = res[bi], res[wi], ""
        rows.append({"Species": short_name(g["species"]), "Strain": strain_T(g.get("strain", "")),
                     "Deposit accession": g.get("acc_16S", ""), "16S copies": len(allc),
                     "Copy length (bp)": (f"{len(lens_all)} × ({lens_all[0]})" if len(set(lens_all)) == 1 and len(lens_all) > 1
                                          else "; ".join(map(str, lens_all))),
                     "Reconstructed 16S (bp)": f"{len(rec[0].replace('N', ''))}" if rec else "",
                     "Best identity (%)": f"{best[0]:.2f}", "Best differences (n)": best[2],
                     "Worst identity (%)": f"{worst[0]:.2f}", "Worst differences (n)": worst[2],
                     "Aligned length (bp)": best[1], "Note": note, "role": g.get("role", ""),
                     "Status": "excluded" if g["id"] in set(excluded_ids) else "kept", "id": g["id"]})
    df = pd.DataFrame(rows)
    df.to_csv(out, sep="\t", index=False)
    return df


def _asm_num(a):
    m = re.search(r"GC[AF]_(\d+)", str(a or ""))
    return m.group(1) if m else str(a)


def ranked_alternatives(ctx, cands, chosen):
    """Autres assemblages de la souche type, du meilleur au moins bon (même ordre que pick_best), sans la paire
    GenBank/RefSeq du génome retenu ni les doublons GCA/GCF d'un même assemblage."""
    seen = {_asm_num(chosen.get("assembly"))}
    rest, out = [dict(c) for c in cands], []
    while rest:
        b = pick_best(rest)
        n0 = len(rest)
        rest = [c for c in rest if c.get("assembly") != b.get("assembly")]
        if len(rest) == n0:   # sécurité : pick_best a renvoyé une copie modifiée
            rest = rest[1:]
        if _asm_num(b.get("assembly")) in seen:
            continue
        seen.add(_asm_num(b.get("assembly")))
        try:
            b = prefer_source(ctx, b)
        except Exception:
            pass
        out.append(b)
    return out


def extract_16S_genome(ctx, gid):
    """Copies 16S d'un génome (barrnap) -> 02_Sequences_16S_rRNA/extraites_des_genomes/<id>_16S.fasta."""
    ext_dir = ctx.p("rrna", "extraites_des_genomes")
    ext_dir.mkdir(exist_ok=True)
    gf, outf, gff = genome_file(ctx, gid), ext_dir / f"{gid}_16S.fasta", ext_dir / f"{gid}.gff"
    for f in (outf, gff, ext_dir / f"{gid}_16S_reconstructed.fasta"):
        f.unlink(missing_ok=True)
    if not which("barrnap"):
        return []
    run(f"barrnap --kingdom bac --threads {ctx.threads} --quiet '{gf}' > '{gff}'", shell=True, check=False)
    contigs = SeqIO.to_dict(SeqIO.parse(gf, "fasta"))
    copies = []
    for line in open(gff):
        f_ = line.rstrip("\n").split("\t")
        if len(f_) < 9 or "16S" not in f_[8]:
            continue
        sq = contigs[f_[0]].seq[int(f_[3]) - 1:int(f_[4])]
        if f_[6] == "-":
            sq = sq.reverse_complement()
        copies.append(SeqRecord(sq, id=f"{gid}_copie{len(copies) + 1}", description=f"{f_[0]}:{f_[3]}-{f_[4]}({f_[6]})"))
    SeqIO.write(copies, outf, "fasta")
    return copies


def s16_verified(r, thr):
    b = pd.to_numeric(r.get("Best identity (%)", ""), errors="coerce")
    return pd.notna(b) and b >= thr


def replace_unverified_genomes(ctx, S1, cand, thr):
    """Étape discriminante (D-90) : un génome de souche type n'est gardé que si ses copies 16S correspondent au 16S
    déposé (Sanger) de la souche type. Sinon (copies trop courtes pour être comparées, ou identité sous le seuil),
    les autres génomes de la souche type disponibles chez NCBI sont essayés un à un ; le premier qui passe le contrôle
    remplace le génome. S'il n'y en a aucun, le génome sera écarté des analyses génomiques (apply_16S_exclusion)."""
    fa = ctx.p("infos", "genomes_alternatifs.json")
    alts = json.load(open(fa)) if fa.exists() else {}
    nmax = int(ctx.cfg.get("genome_16S_alternatives_max", 5) or 5)
    rep_f = ctx.p("infos", "genomes_remplaces.tsv")
    done = pd.read_csv(rep_f, sep="\t", dtype=str).fillna("").to_dict("records") if rep_f.exists() else []
    gt = ctx.genome_table()
    changed = False
    for k, r in S1.iterrows():
        if r.get("role") not in ("ingroup", "outgroup") or not str(r.get("Deposit accession", "")).strip() or s16_verified(r, thr):
            continue
        gid = r["id"]
        row0 = cand[cand["id"] == gid]
        if row0.empty:
            continue
        row0 = row0.iloc[0].to_dict()
        why0 = ("only short 16S rRNA gene fragments" if pd.isna(pd.to_numeric(r.get("Best identity (%)", ""), errors="coerce"))
                else f"best identity {r['Best identity (%)']}% with the deposited sequence")
        if gid not in alts:   # analyse antérieure à la v1.22.1 : liste établie maintenant (D-90)
            try:
                sp_t = ctx.species_table()
                ts = sp_t.loc[sp_t["species"] == row0["species"], "type_strains"]
                ts = ts.iloc[0] if len(ts) else ""
                cs = [summarise_report(x) for x in ncbi_type_reports(ctx, row0["species"])]
                cs = [c for c in cs if c.get("species_ncbi") == row0["species"]
                      and (type_strain_ok(c, ts) if ts else str(c.get("type_label", "")).startswith("TYPE_MATERIAL"))]
                alts[gid] = ranked_alternatives(ctx, cs, row0)
                json.dump(alts, open(fa, "w"), indent=1, default=str)
            except Exception as e:
                log.warning(f"[16S contrôle] autres génomes de {row0['species']} : {e}")
                alts[gid] = []
        tried = [a for a in alts.get(gid, []) if _asm_num(a.get("assembly")) != _asm_num(row0.get("assembly"))][:nmax]
        if not tried:
            log.warning(f"[16S contrôle] {row0.get('label', gid)} ({row0.get('assembly', '')}) : {why0} ; "
                        f"aucun autre génome de la souche type chez NCBI")
            continue
        log.info(f"[16S contrôle] {row0.get('label', gid)} ({row0.get('assembly', '')}) : {why0} -> essai de "
                 f"{len(tried)} autre(s) génome(s) de la souche type")
        old_f = genome_file(ctx, gid)
        for a in tried:
            acc = a["assembly"]
            tgt = genome_target(ctx, gid, acc)
            if tgt == old_f or not download_assembly(ctx, acc, tgt):
                continue
            hold = old_f.with_suffix(".fasta.hold")
            old_f.rename(hold)   # genome_file() doit trouver le candidat
            new = dict(row0)
            for kk, vv in a.items():
                if kk not in ("species", "role", "id", "acc_16S", "authority", "year", "lpsn_type_strains"):
                    new[kk] = vv
            new["label"] = f"{new['species']} {strain_T(new.get('strain', ''))}".strip()
            extract_16S_genome(ctx, gid)
            t1 = table_s1_16S(ctx, pd.DataFrame([new]))
            r1 = t1.iloc[0].to_dict() if len(t1) else {}
            if r1 and s16_verified(r1, thr):
                d_ = ctx.d["genomes"] / "_ecartes_controle_16S"
                d_.mkdir(exist_ok=True)
                hold.rename(d_ / old_f.name)
                log.info(f"[16S contrôle] {new['label']} : {acc} retenu ({r1['Best identity (%)']}% avec {r['Deposit accession']}) "
                         f"à la place de {row0.get('assembly', '')}")
                done.append({"id": gid, "species": row0["species"], "old_assembly": row0.get("assembly", ""), "old_problem": why0,
                             "new_assembly": acc, "new_strain": new.get("strain", ""), "new_identity": r1["Best identity (%)"],
                             "deposit": r["Deposit accession"]})
                if (gt["id"] == gid).any():
                    for kk, vv in new.items():
                        if kk in gt.columns:
                            gt.loc[gt["id"] == gid, kk] = str(vv) if vv is not None else ""
                else:   # génome écarté à une exécution précédente : remis avec le nouvel assemblage
                    gt = pd.concat([gt, pd.DataFrame([{kk: vv for kk, vv in new.items() if kk not in ("reason", "detail")}])],
                                   ignore_index=True).fillna("")
                for c_ in S1.columns:
                    if c_ in r1:
                        S1.at[k, c_] = r1[c_]
                changed = True
                break
            tgt.unlink(missing_ok=True)
            hold.rename(old_f)
            extract_16S_genome(ctx, gid)
            log.info(f"[16S contrôle] {acc} : " + (f"{r1.get('Best identity (%)') or 'copies trop courtes'}"
                                                   if r1 else "pas de copie 16S") + " -> non retenu")
    if changed:
        gt.to_csv(ctx.p("infos", "genomes_selectionnes.tsv"), sep="\t", index=False)
        pd.DataFrame(done).to_csv(rep_f, sep="\t", index=False)
        try:   # contrôle qualité des génomes remplacés
            ctx.p("qc", "proteins").mkdir(exist_ok=True)
            for d in done:
                for f in ctx.p("qc", "proteins").glob(f"{d['id']}.*"):
                    f.unlink()
                for f in ctx.p("qc", "markers").glob(f"{d['id']}.*") if ctx.p("qc", "markers").exists() else []:
                    f.unlink()
            step_qc(ctx)
        except Exception as e:
            log.warning(f"[QC] génomes remplacés : {e}")
    return S1


def apply_16S_exclusion(ctx):
    """Compare le 16S déposé de chaque souche type à ses copies extraites du génome (MUSCLE) ; au-dessous du seuil,
    le génome est écarté des analyses génomiques (ANI, AAI, POCP, core génome, chimiotaxonomie). Les génomes écartés
    à une exécution précédente sont réévalués (un seuil changé peut les remettre)."""
    on, thr = exclude_16S_settings(ctx)
    gt = ctx.genome_table()
    ex = excluded_load(ctx)
    prev16 = ex[ex["reason"].str.startswith("16S")] if len(ex) else ex
    manual = ex[~ex["id"].isin(prev16["id"])] if len(ex) else ex
    cand = pd.concat([gt, prev16[~prev16["id"].isin(gt["id"])]], ignore_index=True).fillna("") if len(prev16) else gt
    S1 = table_s1_16S(ctx, cand[cand["role"].isin(["ingroup", "outgroup"])])
    new_ex = []
    if on and len(S1):
        S1 = replace_unverified_genomes(ctx, S1, cand, thr)
        gt = ctx.genome_table()
        cand = pd.concat([gt, prev16[~prev16["id"].isin(gt["id"])]], ignore_index=True).fillna("") if len(prev16) else gt
        for _, r in S1.iterrows():
            if r["role"] != "ingroup" or not str(r.get("Deposit accession", "")).strip():
                continue
            b = pd.to_numeric(r["Best identity (%)"], errors="coerce")
            if pd.isna(b):   # copies 16S trop courtes : le génome ne peut pas être rattaché à la souche type (D-90)
                row = cand[cand["id"] == r["id"]].iloc[0].to_dict()
                row.pop("reason", None); row.pop("detail", None)
                row.update({"reason": "16S rRNA gene of the assembly could not be verified against the deposited sequence of the type strain",
                            "detail": f"only short 16S rRNA gene fragments ({r.get('Copy length (bp)', '')} bp) in the assembly, "
                                      f"no comparison possible with {r['Deposit accession']}; no other type-strain assembly passed the check"})
                new_ex.append(row)
                log.warning(f"[Génomes écartés] {row.get('label', row['species'])} ({row.get('assembly', '')}) : 16S du génome "
                            f"non vérifiable (fragments courts) -> écarté des analyses génomiques")
            elif b < thr:
                row = cand[cand["id"] == r["id"]].iloc[0].to_dict()
                row.pop("reason", None); row.pop("detail", None)
                row.update({"reason": "16S rRNA gene of the assembly does not match the deposited sequence of the type strain",
                            "detail": f"best identity {b:.2f}% between {r['Deposit accession']} and "
                                      + ("the single 16S rRNA gene copy" if str(r['16S copies']) == "1" else
                                         f"the {r['16S copies']} 16S rRNA gene copies") + f" of the assembly (threshold {thr:g}%)"})
                new_ex.append(row)
                log.warning(f"[Génomes écartés] {row.get('label', row['species'])} ({row.get('assembly', '')}) : 16S du génome à "
                            f"{b:.2f}% du 16S déposé {r['Deposit accession']} (< {thr:g}%) -> écarté des analyses génomiques")
    new_ids = {r["id"] for r in new_ex}
    # génomes remis (seuil changé ou option désactivée)
    back = prev16[~prev16["id"].isin(new_ids)] if len(prev16) else prev16
    if len(back):
        add = back.drop(columns=[c for c in ("reason", "detail") if c in back.columns])
        gt = pd.concat([gt, add[~add["id"].isin(gt["id"])]], ignore_index=True).fillna("")
        for _, r in back.iterrows():
            log.info(f"[Génomes écartés] {r.get('label', r['species'])} : remis dans les analyses")
    gt = gt[~gt["id"].isin(new_ids)]
    gt.to_csv(ctx.p("infos", "genomes_selectionnes.tsv"), sep="\t", index=False)
    allex = pd.concat([manual, pd.DataFrame(new_ex)], ignore_index=True).fillna("") if new_ex else manual
    excluded_save(ctx, allex if len(allex) else pd.DataFrame(columns=["id", "species", "strain", "assembly", "acc_16S", "reason", "detail"]))
    if len(S1):
        S1["Status"] = S1["id"].map(lambda x: "excluded" if x in new_ids else "kept")
        S1.to_csv(ctx.p("rrna", "Table_S1_16S_deposit_vs_genome.tsv"), sep="\t", index=False)
    if new_ex:
        log.warning(f"[Génomes écartés] {len(new_ex)} génome(s) écarté(s) pour 16S discordant ; option "
                    f"exclude_16S_mismatch: false pour les garder, ou exclude_16S_identity_min pour changer le seuil")
    return new_ex


def table_s1_note(ctx, df, G):
    if df.empty:
        return ""
    best = pd.to_numeric(df["Best identity (%)"], errors="coerce").dropna()
    v = tool_versions(ctx)
    return (f"Identity between the NCBI-deposited 16S rRNA gene sequence and every 16S rRNA gene copy recovered in silico from the "
            f"corresponding whole-genome assembly (barrnap v{v.get('barrnap', '?')}), each copy aligned against the deposit with "
            f"MUSCLE v{v.get('MUSCLE', '5')}. Best and worst identity are taken across all recovered copies, so a divergent or "
            f"contaminant copy cannot be masked by a clean best hit; differences (n) is the nucleotide mismatch count underlying the "
            f"adjacent identity value. Copy length is given as (copies × length) where every recovered copy shared the same length; "
            f"lengths are listed individually where they differed. Best-copy identity for the {len(best)} taxa ranged "
            f"{best.min():.2f}–{best.max():.2f}% (median {best.median():.2f}%).")

def long_deposit_to_16S(ctx, acc, rec):
    """Un « numéro 16S » qui renvoie à un contig WGS (cas réel : D. kurensis -> BLBE01000002, 488 kb) :
    la copie 16S complète est extraite du contig avec barrnap ; sinon le dépôt est écarté."""
    if len(rec.seq) <= 2500:
        return rec
    if not which("barrnap"):
        log.warning(f"[16S] {acc} : {len(rec.seq)} pb (pas une séquence 16S) et barrnap absent : écarté")
        return None
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "c.fa"
        SeqIO.write(SeqRecord(rec.seq, id="c", description=""), fa, "fasta")
        r = subprocess.run(["barrnap", "--kingdom", "bac", "--quiet", str(fa)], capture_output=True, text=True)
        best = None
        for line in (r.stdout or "").splitlines():
            f = line.split("\t")
            if len(f) > 8 and "16S" in f[8]:
                s, e = int(f[3]) - 1, int(f[4])
                if best is None or e - s > best[1] - best[0]:
                    best = (s, e, f[6])
    if not best or best[1] - best[0] < 1200:
        log.warning(f"[16S] {acc} : {len(rec.seq)} pb, aucune copie 16S complète dedans : dépôt écarté")
        return None
    seq = rec.seq[best[0]:best[1]]
    if best[2] == "-":
        seq = seq.reverse_complement()
    log.info(f"[16S] {acc} est un contig de {len(rec.seq)} pb : copie 16S de {len(seq)} pb extraite (barrnap)")
    return SeqRecord(seq, id=rec.id, description=rec.description + " [16S extracted from contig]")


def step_rrna16s(ctx):
    add_user_genomes(ctx)
    gt = ctx.genome_table()
    sp = ctx.species_table()
    dep_dir, ext_dir = ctx.p("rrna", "deposees_NCBI"), ctx.p("rrna", "extraites_des_genomes")
    dep_dir.mkdir(exist_ok=True)
    ext_dir.mkdir(exist_ok=True)
    complete_16S_accessions(ctx)
    gt = ctx.genome_table()
    # 1) séquences déposées (toutes les espèces LPSN + outgroup + numéros trouvés par code de souche)
    accs = list(sp["acc_16S"]) + list(gt.loc[gt.role != "user", "acc_16S"])
    log.info(f"[16S] Téléchargement de {len([a for a in accs if a])} séquences 16S déposées (NCBI)")
    seqs = efetch_fasta(ctx, accs)
    for acc_ in list(seqs):
        r_ = long_deposit_to_16S(ctx, acc_, seqs[acc_])
        if r_ is None:
            seqs.pop(acc_)
        else:
            seqs[acc_] = r_
    allsp = pd.concat([gt.loc[gt.role != "user", ["species", "acc_16S"]], sp[["species", "acc_16S", "type_strains"]]],
                      ignore_index=True)
    allsp = allsp[allsp["acc_16S"] != ""].drop_duplicates("species")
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
    # 2b) génomes dont le 16S extrait ne correspond pas au 16S déposé : écartés des analyses génomiques (D-40)
    excluded_16S = apply_16S_exclusion(ctx)
    # 3) fichier pour les arbres : dépôt NCBI de préférence, sinon copie génomique la plus longue
    # priorité : Sanger (vos souches) > séquence déposée NCBI (souches types) > copie extraite du génome
    aset = ctx.genome_table()
    report = []
    sp_tab = ctx.species_table()
    with open(ctx.p("rrna", "16S_jeu_arbres.fasta"), "w") as fo:
        for _, g in aset.iterrows():
            dep = seqs.get(g["acc_16S"])
            nt = user_non_type_strain(g, sp_tab)
            if nt:   # souche non type d'une espèce décrite : hors des arbres 16S (souches types seulement, D-83)
                report.append({"Strain": g["label"], "Role": g["role"], "16S source used for trees": "none (excluded from 16S trees)",
                               "Accession / origin": "", "Length (bp)": "", "Note": nt})
                log.warning(f"[16S] {g['label']} : {nt}")
                continue
            cps = list(SeqIO.parse(ext_dir / f"{g['id']}_16S.fasta", "fasta")) if (ext_dir / f"{g['id']}_16S.fasta").exists() else []
            frec = ext_dir / f"{g['id']}_16S_reconstructed.fasta"
            if frec.exists():
                cps += list(SeqIO.parse(frec, "fasta"))
            best_gen = max((len(c.seq) for c in cps), default=0)
            if g["id"] in sanger:
                s, src, kind = sanger[g["id"]].seq, "Sanger sequence (this study)", "Sanger"
            elif dep is not None and (len(dep.seq) >= 1200 or (len(dep.seq) >= DEP16_MIN_TREE and len(dep.seq) >= best_gen)):
                # séquence déposée de la souche type, même partielle, dès qu'elle est plus longue que ce que donne le génome (D-82)
                s, src, kind = dep.seq, g["acc_16S"], "GenBank deposited sequence"
            else:
                if not cps:
                    log.warning(f"  pas de 16S pour {g['species']}")
                    report.append({"Strain": g["label"], "Role": g["role"], "16S source used for trees": "none (excluded from 16S trees)",
                                   "Accession / origin": "", "Length (bp)": "", "Note": "no 16S rRNA gene sequence available"})
                    continue
                c = max(cps, key=lambda x: len(x.seq))
                s, src, kind = c.seq, f"{g['assembly']} (genome)", "Extracted from the genome assembly (barrnap)"
            note = ""
            if kind == "GenBank deposited sequence" and len(s) < 1200:
                note = f"partial deposited sequence ({len(s)} bp), longer than the 16S copies of the genome ({best_gen} bp)"
            if kind.startswith("Extracted"):
                note = ("no Sanger sequence supplied: 16S extracted from the genome" if g["role"] == "user" else
                        (f"deposited sequence {g['acc_16S']} ({len(dep.seq)} bp) shorter than the genome copy" if dep is not None
                         else f"deposited sequence {g['acc_16S']} not retrieved from GenBank" if g["acc_16S"] else "no deposited 16S sequence"))
                log.warning(f"[16S] {g['label']} : 16S extrait du génome ({note})")
            report.append({"Strain": g["label"], "Role": g["role"], "16S source used for trees": kind,
                           "Accession / origin": src, "Length (bp)": len(s), "Note": note})
            SeqIO.write(SeqRecord(s, id=g["id"], description=src), fo, "fasta")
        # espèces sans génome de souche type : dans les arbres 16S avec leur séquence déposée
        for _, g in species16_only(ctx).iterrows():
            dep = seqs.get(g.get("acc_16S", ""))
            if dep is None or len(dep.seq) < DEP16_MIN_TREE or g["id"] in set(aset["id"]):
                continue
            report.append({"Strain": g["label"], "Role": "ingroup (no genome)", "16S source used for trees": "GenBank deposited sequence",
                           "Accession / origin": g["acc_16S"], "Length (bp)": len(dep.seq), "Note": "no type-strain genome in NCBI"})
            SeqIO.write(SeqRecord(dep.seq, id=g["id"], description=g["acc_16S"]), fo, "fasta")
        # espèces dont le génome a été écarté : elles restent dans les arbres 16S avec la séquence déposée
        for _, g in excluded_load(ctx).iterrows():
            dep = seqs.get(g.get("acc_16S", ""))
            if dep is None or len(dep.seq) < DEP16_MIN_TREE or g["id"] in set(aset["id"]):
                continue
            report.append({"Strain": g.get("label", g["species"]), "Role": "ingroup (genome excluded)",
                           "16S source used for trees": "GenBank deposited sequence", "Accession / origin": g["acc_16S"],
                           "Length (bp)": len(dep.seq), "Note": "genome excluded from genome-based analyses: " + g.get("reason", "")})
            SeqIO.write(SeqRecord(dep.seq, id=g["id"], description=g["acc_16S"]), fo, "fasta")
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



PHYS_VERBS = [
    (r"(?:utili[sz]es?|uses|assimilates?|can use|is able to use|are utili[sz]ed|is utili[sz]ed|are assimilated|is assimilated)", "Utilization of {}"),
    (r"(?:acid is produced from|produces acid from|acid production from|acid formation from|acid is formed from)", "Acid from {}"),
    (r"(?:hydroly[sz]es?|degrades?|decomposes?)", "Hydrolysis of {}"),
]
_LIST_STOP = re.compile(r"\b(?:as (?:the |a )?(?:sole|only) |as (?:sole |a )?(?:carbon|nitrogen|energy)|as sole|for growth|is observed|are observed|"
                        r"\(|according to|in API|in the API|using API|by API|tests?\b)", re.I)


def _split_items(s):
    s = _LIST_STOP.split(s)[0]
    s = re.sub(r"\s+", " ", s).strip(" ,.;:")
    parts = re.split(r",\s*|\s+and\s+|\s+or\s+|;\s*", s)
    out = []
    for p_ in parts:
        p_ = re.sub(r"^(?:the|of|from|for|to|weakly|also|only|such as|including|e\.g\.|activities of|activity of)\s+", "",
                    p_.strip(), flags=re.I).strip(" .")
        p_ = re.sub(r"^(?:the|of|from)\s+", "", p_, flags=re.I)
        if re.search(r"\b(number|table|source|compounds?|substrates?|produced|weakly|several|various|following|most|some|all|none)\b", p_, re.I):
            continue
        if 2 < len(p_) <= 60 and not re.search(r"\b(cells?|colon|strain|growth|grow|temperature|pH|NaCl|%|°C)\b", p_, re.I):
            out.append(p_)
    return out


def extract_physiology(text):
    """Extraction (à vérifier) de TOUS les tests physiologiques et biochimiques cités dans une description d'espèce :
    activités enzymatiques (positive/négative), utilisation de sources de carbone, production d'acide, hydrolyses,
    réduction des nitrates, etc. Renvoie {caractère: '+', '−' ou 'w'}."""
    t = re.sub(r"\s+", " ", text.replace("\u00ad", "").replace("‐", "-").replace("‑", "-"))
    t = re.sub(r"-\s+(?=[a-z])", "-", t)
    _keep = {"meso", "iso", "anteiso", "beta", "alpha", "myo", "keto", "oxo", "hydroxy", "methyl", "ethyl", "amino", "acetyl",
             "glycyl", "leucyl", "seryl", "valyl", "cystyl", "phenyl", "naphthol", "phospho", "trans", "cis"}
    t = re.sub(r"\b([a-z]{3,})-([a-z]{3,})\b", lambda m: m.group(0) if m.group(1).lower() in _keep or m.group(2).lower() in
               ("galactosidase", "glucosidase", "mannosidase", "fucosidase", "glucuronidase", "arylamidase") else m.group(1) + m.group(2), t)
    t = t.replace("ﬃ", "ffi").replace("ﬁ", "fi").replace("ﬂ", "fl")
    res = {}

    def put(items, val, fmt="{}"):
        for it in items:
            if fmt == "{}" and re.match(r"^[a-z]{2}", it):
                it = it[0].upper() + it[1:]
            elif fmt != "{}" and re.match(r"^[A-Z][a-z]", it):
                it = it[0].lower() + it[1:]
            k = fmt.format(it)
            if k not in res or res[k] == "w":
                res[k] = val
    for sent in re.split(r"(?<=[.;])\s+(?=[A-Z])", t):
        s = sent.strip()
        # « Positive for A, B and C » / « negative for D »
        for m in re.finditer(r"\b(positive|negative|weakly positive)\s+(?:reactions?\s+)?(?:for|with)\s+([^.;]+?)(?=(?:\.|;|,?\s*(?:but|while|whereas)\b|\s+(?:and\s+)?(?:negative|positive)\s+(?:for|with)|$))", s, re.I):
            v = {"positive": "+", "negative": "−", "weakly positive": "w"}[m.group(1).lower()]
            put(_split_items(m.group(2)), v)
        # « A and B (activities/reactions) are positive / negative / variable / weak »
        m = re.search(r"^(.{3,260}?)\s+(?:activities\s+|activity\s+|reactions?\s+|tests?\s+)?(?:are|is)\s+(?:also\s+)?(positive|negative|variable|weak(?:ly positive)?)\b", s, re.I)
        if m and not re.search(r"Gram|stain|cells?\b|colon", m.group(1), re.I):
            v = {"positive": "+", "negative": "−", "variable": "v"}.get(m.group(2).lower(), "w")
            put(_split_items(re.sub(r"^.*?:\s*|^(?:The\s+)?(?:results? of\s+)?", "", m.group(1))), v)
        for verb, fmt in PHYS_VERBS:
            for m in re.finditer(rf"(does not|do not|cannot|is not able to|are not|is not|not)?\s*\b{verb}\s+([^.;]+)", s, re.I):
                neg = bool(m.group(1))
                body = m.group(2)
                pieces = re.split(r"\bbut not\b|\bbut does not (?:\w+ )?|\bwhereas\b|\bwhile\b", body, maxsplit=1, flags=re.I)
                put(_split_items(pieces[0]), "−" if neg else "+", fmt)
                if len(pieces) > 1:
                    put(_split_items(pieces[1]), "−", fmt)
        # « Gelatin and casein are hydrolysed, but starch is not »
        m = re.search(r"^(.{3,200}?)\s+(?:are|is)\s+(not\s+)?(?:hydroly[sz]ed|degraded)(?:,?\s*but\s+(.{3,150}?)\s+(?:are|is)\s+not)?", s, re.I)
        if m:
            put(_split_items(m.group(1)), "−" if m.group(2) else "+", "Hydrolysis of {}")
            if m.group(3):
                put(_split_items(m.group(3)), "−", "Hydrolysis of {}")
        if re.search(r"nitrates? (?:is|are) (?:not )?reduced|reduces? nitrates?|nitrate reduction", s, re.I):
            res["Nitrate reduction"] = "−" if re.search(r"nitrates? (?:is|are) not reduced|does not reduce nitrate|nitrate reduction is negative|negative for nitrate", s, re.I) else "+"
        for k, pat in (("H2S production", r"H\s?2\s?S"), ("Indole production", r"\bindole\b"), ("Urease", r"\burease\b")):
            if re.search(pat, s) and k not in res:
                if re.search(r"\b(?:not|negative|no)\b[^.]{0,40}" + pat + "|" + pat + r"[^.]{0,30}\b(?:not|negative)\b", s, re.I):
                    res[k] = "−"
                elif re.search(r"\bpositive\b|\bproduc", s, re.I):
                    res[k] = "+"
    return {k: v for k, v in res.items() if not re.search(r"°C|%|optimum|range|\bpH\b", k, re.I)}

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
    trows, drows, prows = [], [], []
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
        phys = extract_physiology(" ".join(x for x, s_ in zip(texts, src) if s_.startswith("PDF")) or " ".join(texts))
        for k_, v_ in phys.items():
            prows.append({"Species": s["species"], "Characteristic": k_, "Value": v_, "Reference": r0["reference"],
                          "Reference key": ks[0]})
        trows.append({"Species": s["species"], "Type strain": strain_T(str(s.get("type_strains", "")).split(";")[0].strip()) if s.get("type_strains") else "",
                      "Reference key": ks[0], "Reference": r0["reference"], "Text used": " + ".join(dict.fromkeys(src)), **tr})
        drows.append({"species": s["species"], "key": ks[0], "reference": r0["reference"], "source": " + ".join(dict.fromkeys(src))})
    pd.DataFrame(drows).to_csv(ctx.p("articles", "species_descriptions.tsv"), sep="\t", index=False)
    pd.DataFrame(genus_refs).to_csv(ctx.p("articles", "genus_publications.tsv"), sep="\t", index=False)
    lt = pd.DataFrame(trows)
    with pd.ExcelWriter(ctx.p("articles", "Literature_traits.xlsx")) as xw:
        lt.to_excel(xw, sheet_name="Traits", index=False)
        pdf_ = pd.DataFrame(prows, columns=["Species", "Characteristic", "Value", "Reference", "Reference key"])
        pdf_.to_excel(xw, sheet_name="Physiology (all tests)", index=False)
        pdf_.to_csv(ctx.p("articles", "Literature_physiology.tsv"), sep="\t", index=False)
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
    ids = list(dict.fromkeys(ids))  # un même génome ne peut figurer qu'une fois
    for i in ids:
        src = genome_file(ctx, i)
        if (gdir / f"{i}.fasta").exists():
            continue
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
        w_ = sp_.split()
        if len(w_) > 2 and not strain:   # « Genre espèce SOUCHE » : seul le binôme en italique (D-93)
            parts, strain = [(" ".join(w_[:2]), "it")], " ".join(w_[2:])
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
    ag = str(r.get("acc_genome", "") or "")
    if re.match(r"^GC[AF]_\d+", ag):
        return ag
    a = str(r.get("assembly", ""))
    if re.match(r"^GC[AF]_\d+", a):
        return a
    m = re.search(r"GC[AF][ _]\d+\.\d+", " ".join(str(r.get(k, "") or "") for k in ("assembly", "label", "species")))
    if m:   # numéro déjà attribué, donné dans le nom du fichier (D-93)
        return m.group(0).replace(" ", "_")
    return "local genome" if r.get("role", "") == "outgroup" else "pending"


# Police des arbres (D-89) : Times New Roman (Liberation Serif, de mêmes métriques, quand elle n'est pas installée)
TREE_FONT = ["Times New Roman", "Liberation Serif", "DejaVu Serif"]
TREE_FS_LEAF, TREE_FS_SUPPORT = 12, 9


def save_svg(fig, out):
    """SVG entièrement vectoriel : texte éditable (svg.fonttype none) et aucune image intégrée
    (matplotlib pixellise sinon les dégradés des barres de couleur et les grands maillages)."""
    for a in fig.findobj():
        try:
            if a.get_rasterized():
                a.set_rasterized(False)
        except Exception:
            pass
    fig.savefig(out, bbox_inches="tight")
    try:
        merge_svg_labels(out)
    except Exception as e:
        log.debug(f"[SVG] regroupement des étiquettes : {e}")


def merge_svg_labels(out):
    """Fusionne les morceaux d'une même étiquette (nom en italique, souche, T en exposant, accession), écrits par
    matplotlib en éléments <text> séparés, en un seul <text> à <tspan> : un bloc modifiable d'un coup dans Inkscape."""
    svg = Path(out).read_text()
    pat = re.compile(r'<g id="(leaf\d+)-(\d+)-([01])-(\w+)">\s*<text style="([^"]*)" x="([^"]*)" y="([^"]*)"[^>]*>(.*?)</text>\s*</g>',
                     re.S)
    parts = defaultdict(list)
    for m in pat.finditer(svg):
        parts[m.group(1)].append(m)
    if not parts:
        return
    for lab, ms in parts.items():
        ms.sort(key=lambda m: int(m.group(2)))
        base = next((m for m in ms if m.group(4) != "sup"), ms[0])
        bstyle = re.sub(r"font-style:\s*\w+;?\s*", "", base.group(5))
        spans = []
        for j, m in enumerate(ms):
            st_, style, txt = m.group(4), m.group(5), m.group(8)
            lead = " " if (j and m.group(3) == "1") else ""
            if st_ == "sup":
                fs = re.search(r"font-size:\s*([\d.]+)px", style)
                spans.append(f'<tspan style="font-size: {fs.group(1) if fs else 8}px" baseline-shift="super">{lead}{txt}</tspan>')
            elif st_ == "it":
                spans.append(f'<tspan style="font-style: italic">{lead}{txt}</tspan>')
            else:
                spans.append(f'<tspan>{lead}{txt}</tspan>')
        x0, y0 = ms[0].group(6), base.group(7)
        new = f'<g id="{lab}"><text xml:space="preserve" style="{bstyle}" x="{x0}" y="{y0}">{"".join(spans)}</text></g>'
        svg = svg.replace(ms[0].group(0), new, 1)
        for m in ms[1:]:
            svg = svg.replace(m.group(0), "", 1)
    Path(out).write_text(svg)


def draw_parts(ax, x, y, parts, fontsize=7, direction="right", weight="normal", color="black", family=None, gid=None):
    """Écrit une étiquette en plusieurs morceaux collés (italique / normal / exposant).
    direction : right (commence en x,y), left (finit en x,y), down (verticale, finit en x,y)."""
    if isinstance(parts, str):
        parts = [(parts, "n")]
    rot = 90 if direction == "down" else 0

    def props(st):
        return dict(fontsize=fontsize * (0.7 if st == "sup" else 1), fontstyle="italic" if st == "it" else "normal",
                    fontweight=weight, color=color, rotation=rot, clip_on=False, annotation_clip=False,
                    **({"fontfamily": family} if family else {}))

    # les espaces en début de morceau sont remplacés par un décalage fixe (le SVG les supprime)
    items = [(t.lstrip(), st, fontsize * 0.32 * (len(t) - len(t.lstrip()))) for t, st in parts if t.strip()]
    seq = items if direction == "right" else list(reversed(items))
    base, prev, prev_gap = None, None, 0.0
    for k_, (text, st, gap) in enumerate(seq):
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
        if gid and direction == "right":   # regroupés en un seul bloc de texte dans le SVG (save_svg, D-90)
            t.set_gid(f"{gid}-{k_}-{1 if gap > 0 else 0}-{st}")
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


def split_heatmap(ani, aai, labels, out_png, focal=None, title_note="", decimals=0, names=("ANI", "AAI"), outgroup=None):
    """Heatmap indice 1 (triangle supérieur, ANI par défaut) / indice 2 (triangle inférieur, AAI par défaut),
    diagonale = 100, ordre par classification hiérarchique (UPGMA, distance euclidienne) avec dendrogramme.
    names : la paire choisie parmi ANI, AAI, cAAI et POCP (D-46)."""
    nm = lambda x: "POCPu" if x == "POCP" else x
    from scipy.cluster.hierarchy import linkage, dendrogram
    focal = set(focal or [])
    ids = list(ani.index)
    og_in = outgroup in ids and len(ids) > 3
    if og_in:   # l'outgroup en dernier : le dendrogramme est enraciné sur lui (D-93)
        ids = [i for i in ids if i != outgroup] + [outgroup]
    n = len(ids)
    X = ani.loc[ids, ids].copy()
    X = X.where(~X.isna(), np.nan).fillna(min(70.0, np.nanmin(X.values) if np.isfinite(np.nanmin(X.values)) else 70.0))
    for k in ids:
        X.loc[k, k] = 100.0
    if og_in:
        # UPGMA du groupe interne, puis l'outgroup rattaché à la racine : première divergence du dendrogramme
        Zi = linkage(X.values[:-1], method="average", metric="euclidean")
        d_og = float(np.mean(np.sqrt(((X.values[:-1] - X.values[-1]) ** 2).sum(axis=1))))
        Zi[:, :2] = np.where(Zi[:, :2] >= n - 1, Zi[:, :2] + 1, Zi[:, :2])
        root_in = 2 * n - 3
        Z = np.vstack([Zi, [n - 1, root_in, max(d_og, Zi[:, 2].max() * 1.15), n]])
    elif n > 2:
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
    vmin = 60.0
    if "POCP" in names or np.nanmin(M) < 60:
        vmin = max(0.0, math.floor(min(60.0, np.nanmin(M)) / 10.0) * 10.0)
    cmap = heat_cmap() if vmin == 60 else LinearSegmentedColormap.from_list(
        "ogri_ref2", [((vmin + (v - 60) * (100 - vmin) / 40 - vmin) / (100 - vmin), c) for v, c in HEAT_NODES])
    cmap.set_bad("#e6e6e6")
    axh.pcolormesh(np.arange(n + 1), np.arange(n + 1), np.ma.masked_invalid(M), cmap=cmap, vmin=vmin, vmax=100,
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
            strong = v >= 94 or v <= vmin + 5
            axh.text(b + .5, a + .5, f"{v:.{int(decimals)}f}" if a != b else "100", ha="center", va="center", fontsize=fs_val,
                     color="white" if strong else "black", fontweight="bold" if strong else "normal")
    axh.set_xticks([])
    axh.set_yticks([])
    for sp_ in axh.spines.values():
        sp_.set_linewidth(1.0)
    for k, i in enumerate(ids):  # étiquettes à droite, avec petit trait
        axh.plot([n, n + 0.06], [k + .5, k + .5], color="black", lw=0.8, clip_on=False)
        draw_parts(axh, n + 0.1, k + .5, labels.get(i, i), fontsize=fs_lab, direction="right", weight="normal")
    # barre de couleurs horizontale en bas
    cw = min(w_h * 0.6, 6.0)
    cax = fig.add_axes([(left + w_d / fig_w) + (w_h - cw) / 2 / fig_w, 0.45 / fig_h, cw / fig_w, 0.22 / fig_h])
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=matplotlib.colors.Normalize(vmin, 100))
    ticks = sorted(set([t for t in range(int(vmin), 101, 10)] + ([95] if any(x in ("ANI", "AAI", "cAAI") for x in names) else [])))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", ticks=ticks)
    if any(x in ("ANI", "AAI", "cAAI") for x in names):
        cb.ax.axvline(95, color="black", ls="--", lw=1.2)
    if "POCP" in names and vmin < 50:
        cb.ax.axvline(50, color="black", ls=":", lw=1.2)
    cb.ax.tick_params(labelsize=9)
    cb.set_label(f"{nm(names[0])} (upper triangle) / {nm(names[1])} (lower triangle) (%)", fontsize=10)
    # légende des triangles au-dessus de la heatmap
    axh.text(n, -0.25, f"{nm(names[0])} (%) — upper triangle", ha="right", va="bottom", fontsize=fs_lab, fontweight="bold")
    axh.text(0, n + 0.25, f"{nm(names[1])} (%) — lower triangle", ha="left", va="top", fontsize=fs_lab, fontweight="bold")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    save_tiff(fig, Path(out_png))
    fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight")
    save_svg(fig, out_png.with_suffix(".svg"))  # modifiable dans Inkscape (texte éditable)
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



# =====================================================================
#  ANIb (Goris et al. 2007) pour les paires trop éloignées pour FastANI / skani (< ~75–82 %)
# =====================================================================

def anib_direction(ctx, q, r, wd):
    """ANIb q -> r : fragments de 1 020 nt de q, BLASTN contre r ; meilleur hit retenu si identité ≥ 30 %
    et alignement ≥ 70 % du fragment ; ANIb = moyenne des identités (paramètres de pyani)."""
    qid, rid = genome_id_from_path(q), genome_id_from_path(r)
    frag = wd / f"{qid}.frag.fna"
    if not frag.exists():
        with open(frag, "w") as fo:
            k = 0
            for rec in SeqIO.parse(q, "fasta"):
                s = str(rec.seq)
                for i in range(0, len(s) - 99, 1020):
                    piece = s[i:i + 1020]
                    if len(piece) >= 100:
                        k += 1
                        fo.write(f">f{k}\n{piece}\n")
    db = wd / f"{rid}.db"
    if not Path(str(db) + ".nsq").exists() and not Path(str(db) + ".00.nsq").exists():
        run(["makeblastdb", "-in", r, "-dbtype", "nucl", "-out", db], log_file=wd / "makeblastdb.log")
    out = wd / f"{qid}__{rid}.tsv"
    if not out.exists():
        run(["blastn", "-task", "blastn", "-query", frag, "-db", db, "-out", out, "-xdrop_gap_final", "150",
             "-penalty", "-1", "-reward", "1", "-dust", "no", "-max_target_seqs", "1", "-max_hsps", "1",
             "-num_threads", str(ctx.threads), "-outfmt", "6 qseqid sseqid length mismatch pident nident qlen gaps bitscore"])
    best = {}
    with open(out) as fh:
        for line in fh:
            f = line.rstrip().split("\t")
            if len(f) < 9:
                continue
            b = float(f[8])
            if f[0] not in best or b > best[f[0]][0]:
                best[f[0]] = (b, float(f[4]), int(f[2]), int(f[7]), int(f[6]))
    ids_ = [v[1] for v in best.values() if v[1] >= 30 and (v[2] - v[3]) / max(v[4], 1) >= 0.7]
    return round(sum(ids_) / len(ids_), 4) if ids_ else None


def fill_ani_anib(ctx, ani_pairs, ids, files):
    """Complète les paires sans valeur FastANI/skani par l'ANIb (BLAST+)."""
    if str(ctx.cfg.get("ani_fill_missing", "anib")).lower() in ("no", "non", "false", "0", "none") or not which("blastn"):
        if not which("blastn"):
            log.warning("[ANI] BLAST+ introuvable : les paires < seuil de FastANI restent sans valeur")
        return set()
    miss = [(a_, b_) for i_, a_ in enumerate(ids) for b_ in ids[i_ + 1:]
            if (a_, b_) not in ani_pairs and (b_, a_) not in ani_pairs]
    cap = int(ctx.cfg.get("anib_max_pairs", 150))
    if not miss:
        return set()
    if len(miss) > cap:
        log.warning(f"[ANI] {len(miss)} paires sans valeur : ANIb limité aux {cap} premières (option anib_max_pairs)")
        miss = miss[:cap]
    log.info(f"[ANI] {len(miss)} paire(s) sous le seuil de détection : calcul ANIb (BLASTN, Goris et al. 2007)")
    wd = ctx.p("ogri", "anib")
    wd.mkdir(exist_ok=True)
    done = set()
    for k, (a_, b_) in enumerate(miss, 1):
        v1 = anib_direction(ctx, files[a_], files[b_], wd)
        v2 = anib_direction(ctx, files[b_], files[a_], wd)
        if v1 is not None:
            ani_pairs[(a_, b_)] = v1
        if v2 is not None:
            ani_pairs[(b_, a_)] = v2
        if v1 is not None or v2 is not None:
            done.add(tuple(sorted((a_, b_))))
        if k % 10 == 0:
            log.info(f"  ANIb {k}/{len(miss)}")
    pd.DataFrame(sorted(done), columns=["genome_a", "genome_b"]).to_csv(ctx.p("ogri", "ANIb_pairs.tsv"), sep="\t", index=False)
    return done


def anib_pairs(ctx):
    f = ctx.p("ogri", "ANIb_pairs.tsv")
    if not f.exists():
        return set()
    return {tuple(sorted(x)) for x in pd.read_csv(f, sep="\t", dtype=str).itertuples(index=False)}

def step_ani(ctx):
    add_user_genomes(ctx)
    gt = ctx.genome_table()
    ids = list(gt["id"])
    user_ids = list(gt.loc[gt.role == "user", "id"])
    files = {i: genome_file(ctx, i) for i in ids}
    focal = [l.strip() for l in ctx.p("infos", "especes_focales.txt").read_text().splitlines() if l.strip()] \
        if ctx.p("infos", "especes_focales.txt").exists() else []
    og_ids = list(gt.loc[gt.role == "outgroup", "id"])
    if any(safe_id(f) in og_ids for f in focal):
        log.warning("[ANI] Une espèce focale est aussi le groupe externe : elle est traitée seulement comme outgroup")
    focal_ids = [safe_id(f) for f in focal if safe_id(f) in ids and safe_id(f) not in og_ids]
    if user_ids and str(ctx.cfg.get("user_genomes_only", False)).lower() in ("true", "1", "yes", "oui"):
        # D-52 : seulement vos génomes (et le groupe externe), sans les souches types du genre
        log.info(f"[ANI] Analyse limitée à vos génomes ({len(user_ids)}) et au groupe externe")
        gt = gt[gt["id"].isin(user_ids + og_ids)].copy()
        gt["focal"] = gt["id"].isin(user_ids).map({True: "oui", False: ""})
        ids = list(gt["id"])
        focal_ids = []
        gt.to_csv(ctx.p("infos", "jeu_analyse.tsv"), sep="\t", index=False)
    elif focal_ids or (user_ids and ctx.cfg.get("user_genomes_closest_only", False)):
        focal_ids += [u for u in user_ids if u not in focal_ids]
    # --- sélection focale : focal vs tous, puis N plus proches
    if focal_ids:
        n = int(ctx.cfg.get("n_closest", 20))
        log.info(f"[ANI] Mode focal : {focal} ; recherche des {n} espèces les plus proches")
        pre = run_ani(ctx, [files[i] for i in focal_ids], [files[i] for i in ids if i not in og_ids],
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
    tool = ani_tool(ctx)
    ctx.p("infos", "ani_tool.txt").write_text(tool)
    log.info(f"[ANI] {'skani' if tool == 'skani' else 'FastANI'} tous-contre-tous sur {len(ids)} génomes")
    ani_pairs = run_ani(ctx, [files[i] for i in ids], [files[i] for i in ids],
                        ctx.p("ogri", f"{tool}_brut.tsv"))
    ctx.p("ogri", "ANIb_pairs.tsv").unlink(missing_ok=True)
    fill_ani_anib(ctx, ani_pairs, ids, files)
    aai_tool = str(ctx.cfg.get("aai_tool", "fastaai") or "fastaai").lower()
    ctx.p("infos", "aai_tool.txt").write_text(aai_tool)
    if aai_tool == "exact":  # AAI classique (meilleurs hits réciproques DIAMOND) pour toutes les paires
        log.info(f"[AAI] AAI exacte (meilleurs hits réciproques, DIAMOND) pour les {len(ids) * (len(ids) - 1) // 2} paires")
        aai_pairs = {}
        for x in range(len(ids)):
            for y in range(x + 1, len(ids)):
                v_ = exact_aai(ctx, ids[x], ids[y])
                aai_pairs[(ids[x], ids[y])] = aai_pairs[(ids[y], ids[x])] = v_
    else:
        log.info("[AAI] FastAAI tous-contre-tous")
        aai_pairs = run_fastaai(ctx, ids)
    high = {tuple(sorted(k)) for k, v in aai_pairs.items() if v == "HIGH"} if aai_tool != "exact" else set()
    # FastAAI incohérent avec l'ANI (ANI ≥ 90 % mais AAI estimée < 90 %) : recalcul exact aussi
    incoh = set()
    for (a_, b_), v in (ani_pairs.items() if aai_tool != "exact" else []):
        w = aai_pairs.get((a_, b_), aai_pairs.get((b_, a_)))
        if isinstance(v, (int, float)) and v >= 90 and isinstance(w, (int, float)) and w < 90:
            incoh.add(tuple(sorted((a_, b_))))
    if incoh - high:
        log.info(f"[AAI] {len(incoh - high)} paire(s) où l'AAI estimée par FastAAI contredit l'ANI (≥ 90 %) : calcul exact")
    high |= incoh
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
    og_ids = list(gt.loc[gt["role"] == "outgroup", "id"])
    split_heatmap(ani_s, aai_s, hm_labels, ctx.p("fig", "Fig2_Heatmap_ANI_AAI.png"), focal=focal_hm,
                  decimals=int(ctx.cfg.get("heatmap_decimals", 0) or 0), outgroup=og_ids[0] if og_ids else None)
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
    try:  # antiSMASH : soumission dès que le jeu d'analyse est connu, les calculs tournent pendant les étapes suivantes
        antismash_submit(ctx)
    except Exception as e:
        log.warning(f"[antiSMASH] soumission : {e}")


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


def save_tiff(fig, png):
    """Copie TIFF 300 dpi (compression LZW), format demandé par IJSEM et la plupart des revues."""
    try:
        fig.savefig(Path(png).with_suffix(".tif"), dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    except Exception as e:
        log.debug(f"TIFF non écrit : {e}")


BOX_COLORS = ["#fff2cc", "#dbeafe", "#dcfce7", "#fde2e4", "#ede9fe", "#ffedd5"]


def reclass_groups(ctx):
    """Groupes à encadrer dans les arbres (D-42) : grappes contenant une paire d'espèces à reclasser
    (synonyme / sous-espèce), avec les souches de l'utilisateur de la même grappe."""
    try:
        cf = ctx.p("ogri", "clusters_candidats.json")
        if not cf.exists():
            return []
        gt = ctx.analysis_set()
        out = []
        for grp in [c for c in json.load(open(cf)) if len(c) > 1]:
            res = classify_cluster(ctx, grp, gt)
            if any(r["kind"] in ("synonym", "synonym?", "subspecies") for r in res):
                out.append(list(grp))
        return out
    except Exception as e:
        log.warning(f"[Arbres] grappes à reclasser non déterminées : {e}")
        return []


def _draw_boxes(fig, ax, leaf_texts, ypos_leaf, boxes):
    """Fond coloré derrière les étiquettes des souches d'une même grappe (comme la figure exemple)."""
    from matplotlib.patches import FancyBboxPatch
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    for k, grp in enumerate(boxes):
        col = BOX_COLORS[k % len(BOX_COLORS)]
        leaves = sorted([l for l in grp if l in leaf_texts], key=lambda l: ypos_leaf[l])
        if not leaves:
            continue
        runs, cur = [], [leaves[0]]
        for l in leaves[1:]:
            if ypos_leaf[l] - ypos_leaf[cur[-1]] == 1:
                cur.append(l)
            else:
                runs.append(cur)
                cur = [l]
        runs.append(cur)
        for run_ in runs:
            ext = [t.get_window_extent(rend) for l in run_ for t in leaf_texts[l]]
            x0 = min(e.x0 for e in ext); x1 = max(e.x1 for e in ext)
            (dx0, _), (dx1, _) = inv.transform((x0, 0)), inv.transform((x1, 0))
            padx = (dx1 - dx0) * 0.015
            y0, y1 = ypos_leaf[run_[0]] - 0.45, ypos_leaf[run_[-1]] + 0.45
            ax.add_patch(FancyBboxPatch((dx0 - padx, y0), (dx1 - dx0) + 2 * padx, y1 - y0,
                                        boxstyle="square,pad=0", facecolor=col, edgecolor="none", zorder=0, clip_on=False))


def draw_tree(tree, labels, out_png, outgroup=None, support_kind="bootstrap", min_support=70,
              scale_label="substitutions per site", title=None, highlight=None, cladogram=False, boxes=None):
    """Arbre au style des figures de référence. cladogram=True : topologie seule (arbre de parcimonie), feuilles alignées,
    sans barre d'échelle, comme sur le modèle de la laboratoire."""
    tree = Phylo.read(tree, "newick") if isinstance(tree, (str, Path)) else tree
    for c in tree.find_clades():  # RapidNJ peut produire des longueurs négatives : elles faisaient partir des branches vers la gauche
        if c.branch_length is not None and c.branch_length < 0:
            c.branch_length = 0.0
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
    if cladogram or not max(depths.values() or [0]):
        depths = tree.depths(unit_branch_lengths=True)
        if cladogram:  # feuilles alignées à droite
            mx = max(depths[t] for t in terms)
            for t_ in terms:
                depths[t_] = mx
    ypos = {t: i for i, t in enumerate(terms)}

    def calc_y(c):
        if c.is_terminal():
            return ypos[c]
        ys = [calc_y(ch) for ch in c.clades]
        ypos[c] = (min(ys) + max(ys)) / 2
        return ypos[c]

    calc_y(tree.root)
    maxd = max(depths.values())
    fig_h = max(4, 0.34 * n + 1.2)  # interligne adapté aux noms en 12 pt
    fig, ax = plt.subplots(figsize=(10, fig_h))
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
                    ax.text(x - maxd * 0.005, y - 0.12, show, fontsize=TREE_FS_SUPPORT, fontfamily=TREE_FONT, ha="right",
                            va="bottom", color="#333333")
    leaf_texts = {}
    for t in terms:
        lab = labels.get(t.name, t.name)
        n0 = len(ax.texts)
        draw_parts(ax, depths[t] + maxd * 0.012, ypos[t], lab, fontsize=TREE_FS_LEAF, direction="right", weight="normal",
                   family=TREE_FONT, gid=f"leaf{len(leaf_texts)}")
        leaf_texts[t.name] = list(ax.texts[n0:])
    # barre d'échelle (pas pour un cladogramme)
    if not cladogram:
        sb = 10 ** math.floor(math.log10(maxd / 5)) if maxd > 0 else 0.01
        for mult in (5, 2, 1):
            if sb * mult <= maxd / 4:
                sb *= mult
                break
        y0 = n + 0.5
        ax.plot([0, sb], [y0, y0], color="black", lw=1)
        ax.text(sb / 2, y0 + 0.35, f"{sb:g}", ha="center", va="top", fontsize=TREE_FS_SUPPORT, fontfamily=TREE_FONT)
        Path(out_png).with_suffix(".scale.txt").write_text(f"{sb:g}")  # pour la légende (Bar, x substitutions…)
    else:
        Path(out_png).with_suffix(".scale.txt").write_text("cladogram")
    ax.set_xlim(-maxd * 0.02, maxd * 1.75)
    ax.set_ylim(n + 1.5, -1)
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    if boxes:
        try:
            _draw_boxes(fig, ax, leaf_texts, {t.name: ypos[t] for t in terms}, boxes)
        except Exception as e:
            log.warning(f"[Arbres] encadrés non dessinés : {e}")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    save_tiff(fig, Path(out_png))
    fig.savefig(Path(out_png).with_suffix(".pdf"), bbox_inches="tight")
    save_svg(fig, Path(out_png).with_suffix(".svg"))  # modifiable dans Inkscape (texte éditable)
    plt.close(fig)


def tree_labels(gt, with_16S=False, genome_acc=False):
    labs = {}
    for _, r in gt.iterrows():
        if with_16S:
            if r.get("acc_16S"):
                extra = f"({r['acc_16S']})"
            elif r.get("role") == "user":
                extra = "(pending)"
            else:  # pas de dépôt 16S : séquence extraite du génome, on cite l'assemblage
                a_ = str(r.get("assembly", ""))
                extra = f"({a_})" if re.match(r"^GC[AF]_", a_) else ""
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

# =====================================================================
#  v1.11 : choix des méthodes et des modèles pour les arbres 16S (D-47), comme EasyCGTree
# =====================================================================

TREE16_ML_APPS = {"iqtree": "IQ-TREE", "raxml": "RAxML-NG", "fasttree": "FastTree"}
RAXML_OK = re.compile(r"^(GTR|TN93|TN93ef|HKY|K80|F81|JC|SYM|TIM\d?|TVM|K81)(\+F[OCUE]?)?(\+I)?(\+G\d*|\+R\d+)?$")


def tree16_settings(ctx):
    c = ctx.cfg
    app = str(c.get("tree16_ml_app", "iqtree") or "iqtree").lower()
    app = app if app in TREE16_ML_APPS else "iqtree"
    model = str(c.get("tree16_ml_model", "auto") or "auto").strip()
    support = str(c.get("tree16_support", "ufboot") or "ufboot").lower()
    if app == "fasttree":
        support = "shlike"
    elif app == "raxml":
        support = "bootstrap"
    nj = str(c.get("tree16_nj_model", "kimura") or "kimura").lower()
    nj = {"jc": "jc", "jukes": "jc", "jukes-cantor": "jc", "jc69": "jc", "k2p": "kimura", "kimura": "kimura", "tn93": "tn93",
          "tamura-nei": "tn93", "f84": "f84", "logdet": "logdet", "p": "p", "p-distance": "p"}.get(nj, "kimura")
    nj_app = str(c.get("tree16_nj_app", "rapidnj") or "rapidnj").lower()
    nj_app = "fastme" if nj_app == "fastme" or nj not in ("kimura", "jc") else "rapidnj"
    nj_method = "bionj" if str(c.get("tree16_nj_method", "nj")).lower() == "bionj" else "nj"
    if nj_method == "bionj":
        nj_app = "fastme"
    mp_app = "phylip" if str(c.get("tree16_mp_app", "mpboot")).lower() in ("phylip", "dnapars") else "mpboot"
    meth = c.get("tree16_methods") or ["ML", "NJ", "MP"]
    if isinstance(meth, str):
        meth = re.split(r"[,;/ ]+", meth)
    meth = [m.upper() for m in meth if m.upper() in ("ML", "NJ", "MP")] or ["ML", "NJ", "MP"]
    return {"app": app, "model": model, "support": support, "nj": nj, "nj_app": nj_app, "nj_method": nj_method,
            "mp_app": mp_app, "methods": meth, "bs": int(c.get("bootstrap", 1000) or 1000)}


def tree16_saved(ctx):
    f = ctx.p("rrna", "phylogenie_16S", "methods16.json")
    if f.exists():
        try:
            return {**tree16_settings(ctx), **json.load(open(f))}
        except Exception:
            pass
    m = ctx.p("rrna", "phylogenie_16S", "modele_ML.txt")
    return {**tree16_settings(ctx), "app": "iqtree", "support": "ufboot", "nj": "kimura", "methods": ["ML", "NJ", "MP"],
            "model_used": m.read_text().strip() if m.exists() else ""}


def ml16_texts(M, rb, v, bs_txt=None):
    """(méthodes, légende courte des supports, citation) pour l'arbre ML 16S selon le programme et le modèle choisis."""
    bs = M["bs"]
    mu = M.get("model_used") or ""
    auto = M["model"].lower() in ("auto", "mfp", "")
    if M["app"] == "raxml":
        mt = (f"RAxML-NG v{v.get('RAxML-NG', '?')} {rb.cite(*raxml_keys(v.get('RAxML-NG')))} under the {mu or M['model']} model"
              + (f" (selected by ModelFinder {rb.cite('modelfinder')})" if auto else "")
              + f", with {bs} non-parametric bootstrap replicates {rb.cite('felsenstein1985')}")
        sup = f"bootstrap percentages ({bs} replicates)"
        cite = rb.cite(*raxml_keys(v.get('RAxML-NG')), 'felsenstein1981')
    elif M["app"] == "fasttree":
        mt = (f"FastTree v{v.get('FastTree', '?')} {rb.cite('fasttree2')} under the {'GTR' if 'JC' not in M['model'].upper() else 'Jukes–Cantor'}"
              f"+CAT model with a gamma correction (approximately maximum likelihood), with SH-like local supports")
        sup = "SH-like local support values"
        cite = rb.cite('fasttree2', 'felsenstein1981')
    else:
        mt = (f"IQ-TREE v{v.get('IQ-TREE', '?')} {rb.cite(iq_key(v.get('IQ-TREE')))} under "
              + (f"the best-fit model selected by ModelFinder {rb.cite('modelfinder')}{(' (' + mu + ')') if mu else ''}" if auto
                 else f"the {M['model']} model"))
        if M["support"] == "bootstrap":
            mt += f", with branch supports from {bs} standard non-parametric bootstrap replicates {rb.cite('felsenstein1985')}"
            sup = f"bootstrap percentages ({bs} replicates)"
        else:
            mt += (f", with branch supports estimated from {bs} ultrafast bootstrap replicates {rb.cite('ufboot2')} and {bs} "
                   f"SH-aLRT replicates {rb.cite('shalrt')}")
            sup = f"SH-aLRT and ultrafast bootstrap supports (%, {bs} replicates)"
        cite = rb.cite(iq_key(v.get('IQ-TREE')), 'felsenstein1981')
    return mt, sup, cite


NJ_MODEL_TXT = {"kimura": ("Kimura 2-parameter", "kimura1980"), "jc": ("Jukes–Cantor", "jukes1969"),
                "tn93": ("Tamura–Nei", "tamura1993"), "f84": ("F84", "felsenstein1984"), "logdet": ("LogDet", "lockhart1994"),
                "p": ("uncorrected p-distance", "")}
FASTME_MODEL = {"kimura": "K2P", "jc": "JC69", "tn93": "TN93", "f84": "F84", "logdet": "LogDet", "p": "p-distance"}


def nj16_text(M, rb):
    nm, ref = NJ_MODEL_TXT.get(M["nj"], NJ_MODEL_TXT["kimura"])
    return f"{nm} distances" + (f" {rb.cite(ref)}" if ref else "")


def nj16_program_text(M, rb, v):
    if M.get("nj_app") == "fastme":
        return (f"FastME v{v.get('FastME', '?')} {rb.cite('fastme')} "
                + ("(BIONJ algorithm " + rb.cite('gascuel1997') + ")" if M.get("nj_method") == "bionj" else "(neighbour-joining)"))
    return f"RapidNJ {rb.cite('rapidnj')}"


def mp16_program_text(M, rb, v, bs):
    if M.get("mp_app") == "phylip":
        return (f"DNAPARS of PHYLIP v{v.get('PHYLIP', '3.697')} {rb.cite('phylip')}; {bs} bootstrap data sets generated with SEQBOOT "
                f"were analysed and summarised as a majority-rule consensus tree with CONSENSE")
    return f"MPBoot v{v.get('MPBoot', '?')} {rb.cite('mpboot')}"


def iqtree_best_model(ctx, aln, wd, lg):
    iq = which("iqtree3", "iqtree", "iqtree2")
    pre = wd / "ModelFinder_only"
    run([iq, "-s", aln, "-m", "MF", "-T", "AUTO", "--threads-max", str(ctx.threads), "-pre", pre, "-redo"], log_file=lg, check=False)
    f = Path(str(pre) + ".iqtree")
    if f.exists():
        m = re.search(r"Best-fit model according to BIC:\s*(\S+)", f.read_text())
        if m:
            return m.group(1)
    return ""


def species16_only(ctx):
    """Espèces du genre sans génome de souche type dans NCBI, avec un 16S déposé (lignes au format du tableau des génomes)."""
    f = ctx.p("infos", "especes_sans_genome.tsv")
    sp = ctx.species_table()
    if not f.exists() or not len(sp):
        return pd.DataFrame(columns=["id", "species", "strain", "acc_16S", "role", "label"])
    miss = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    names = set(miss.iloc[:, 0]) if len(miss.columns) else set()
    rows = []
    for _, r in sp[sp["species"].isin(names)].iterrows():
        if not r.get("acc_16S"):
            continue
        st = str(r.get("type_strains", "")).split(";")[0].strip()
        rows.append({"id": safe_id(r["species"]), "species": r["species"], "strain": st, "acc_16S": r["acc_16S"],
                     "role": "ingroup", "assembly": "", "label": f"{r['species']} {strain_T(st)}".strip(), "genome": "none"})
    return pd.DataFrame(rows)


def phylip_mp_tree(ctx, aln, out_tree, reps, lg):
    """Parcimonie PHYLIP : SEQBOOT (rééchantillonnage) -> DNAPARS (un arbre par jeu) -> CONSENSE (consensus majoritaire,
    supports = % des arbres bootstrap). Noms courts S0001… (limite de 10 caractères de PHYLIP), remis ensuite."""
    wd = Path(tempfile.mkdtemp(prefix="phylip_", dir=str(Path(out_tree).parent)))
    al = AlignIO.read(aln, "fasta")
    names = {}
    for k, r in enumerate(al):
        names[f"S{k:04d}"] = r.id
        r.id, r.name, r.description = f"S{k:04d}", f"S{k:04d}", ""
    AlignIO.write(al, wd / "infile", "phylip")
    def ph(prog, answers):
        r = subprocess.run([which(prog)], input=answers, text=True, cwd=wd, capture_output=True, timeout=6 * 3600)
        with open(lg, "a") as fh:
            fh.write(r.stdout[-2000:] + r.stderr[-2000:])
    ph("seqboot", f"R\n{reps}\nY\n{(int(time.time()) // 2) * 2 + 1}\n")
    (wd / "outfile").replace(wd / "infile")
    ph("dnapars", f"M\nD\n{reps}\n{4321}\n1\nY\n")
    (wd / "outtree").replace(wd / "intree")
    (wd / "outfile").unlink(missing_ok=True)
    ph("consense", "Y\n")
    t = Phylo.read(wd / "outtree", "newick")
    for c in t.find_clades():
        if c.is_terminal():
            c.name = names.get(c.name, c.name)
            c.branch_length = None
        else:
            if c.branch_length is not None:  # CONSENSE : nombre d'arbres (sur `reps` jeux) -> %
                c.confidence = round(100 * float(c.branch_length) / reps)
            c.branch_length = None
    Phylo.write(t, out_tree, "newick")
    shutil.rmtree(wd, ignore_errors=True)


def gt_with_excluded16(ctx, gt):
    """Ajoute au jeu des arbres 16S les espèces sans génome et celles dont le génome a été écarté (16S déposée),
    sauf en mode « espèces les plus proches » où l'arbre ne montre que le voisinage."""
    focal_mode = ctx.p("infos", "especes_focales.txt").exists() and ctx.p("infos", "especes_focales.txt").read_text().strip()
    if focal_mode or str(ctx.cfg.get("tree16_all_species", True)).lower() in ("false", "0", "no") or \
            str(ctx.cfg.get("user_genomes_only", False)).lower() in ("true", "1", "yes", "oui"):
        return gt
    add = []
    ex = excluded_load(ctx)
    if len(ex):
        add.append(ex[~ex["id"].isin(gt["id"])].drop(columns=[c for c in ("reason", "detail") if c in ex.columns]))
    so = species16_only(ctx)
    if len(so):
        add.append(so[~so["id"].isin(gt["id"])])
    if not add:
        return gt
    return pd.concat([gt] + add, ignore_index=True).fillna("")


def step_trees16s(ctx):
    gt = gt_with_excluded16(ctx, ctx.analysis_set())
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
    M = tree16_settings(ctx)
    bs = str(M["bs"])
    model = ""
    outs = []
    # ---- ML : IQ-TREE, RAxML-NG ou FastTree (choix comme dans EasyCGTree)
    ml, ml_kind = None, "iqtree"
    if "ML" in M["methods"]:
        auto = M["model"].lower() in ("auto", "mfp", "")
        if M["app"] == "raxml" and which("raxml-ng"):
            model = M["model"] if not auto else iqtree_best_model(ctx, aln, wd, lg)
            model = re.sub(r"^K2P", "K80", model or "")
            model = re.sub(r"^TNe(?=\+|$)", "TN93ef", model)
            model = re.sub(r"^TN(?=\+|$)", "TN93", model)
            model = re.sub(r"^(TIM\d?|TVM|K81|K3P)e(?=\+|$)", r"\1+FE", model)
            model = model.replace("K3P", "K81")
            if not RAXML_OK.match(model or ""):
                if model:
                    log.warning(f"[16S] Modèle {model} non reconnu par RAxML-NG : GTR+G4 utilisé")
                model = "GTR+G4"
            log.info(f"[16S] Arbre ML (RAxML-NG, {model}, {bs} bootstraps)")
            pre = wd / "ML_raxml"
            run(["raxml-ng", "--all", "--msa", aln, "--model", model, "--bs-trees", bs, "--threads", str(ctx.threads),
                 "--prefix", pre, "--redo", "--seed", "12345"] + (["--outgroup", og] if og else []), log_file=lg)
            ml, ml_kind = Path(str(pre) + ".raxml.support"), "bootstrap"
        elif M["app"] == "fasttree" and which("FastTree", "fasttree"):
            ft = which("FastTree", "fasttree")
            jc = "JC" in M["model"].upper()
            model = ("JC" if jc else "GTR") + "+CAT+G"
            log.info(f"[16S] Arbre ML approché (FastTree, {model}, supports SH-like)")
            ml = wd / "ML_fasttree.nwk"
            with open(ml, "w") as fo:
                subprocess.run([ft, "-nt", "-gamma"] + ([] if jc else ["-gtr"]) + [str(aln)], stdout=fo,
                               stderr=open(lg, "a"), check=False)
            ml_kind = "sh"
        else:
            if M["app"] != "iqtree":
                log.warning(f"[16S] {TREE16_ML_APPS[M['app']]} introuvable : IQ-TREE utilisé")
                M["app"] = "iqtree"
            iq = which("iqtree3", "iqtree", "iqtree2")
            m_ = "MFP" if auto else M["model"]
            sup_args = (["-B", bs, "-alrt", bs] if M["support"] != "bootstrap" else ["-b", str(min(int(bs), 1000))])
            log.info(f"[16S] Arbre ML (IQ-TREE, {'ModelFinder' if auto else m_}, "
                     f"{'UFBoot2 + SH-aLRT' if M['support'] != 'bootstrap' else 'bootstrap standard'})")
            pre = wd / "ML_iqtree"
            run([iq, "-s", aln, "-m", m_, "-T", "AUTO", "--threads-max", str(ctx.threads), "-pre", pre, "-redo"]
                + sup_args + (["-o", og] if og else []), log_file=lg)
            ml = Path(str(pre) + ".treefile")
            ml_kind = "iqtree" if M["support"] != "bootstrap" else "bootstrap"
            if Path(str(pre) + ".iqtree").exists():
                mm = re.search(r"Best-fit model according to BIC:\s*(\S+)", Path(str(pre) + ".iqtree").read_text())
                model = mm.group(1) if mm else (m_ if not auto else "")
        if ml is not None and Path(ml).exists():
            shutil.copy(ml, wd / "ML_16S.nwk")
    # ---- NJ : RapidNJ (Kimura 2-paramètres ou Jukes–Cantor)
    nj = wd / "NJ_rapidnj.nwk"
    if "NJ" in M["methods"] and M["nj_app"] == "fastme" and which("fastme"):
        log.info(f"[16S] Arbre {'BIONJ' if M['nj_method'] == 'bionj' else 'NJ'} (FastME, {FASTME_MODEL[M['nj']]}, bootstrap)")
        phy = wd / "16S_alignement.phy"
        alx = AlignIO.read(aln, "fasta")
        AlignIO.write(alx, phy, "phylip-relaxed")
        run(["fastme", "-i", phy, "-d", FASTME_MODEL[M["nj"]], "-m", "I" if M["nj_method"] == "bionj" else "N",
             "-b", bs, "-o", nj, "-T", str(ctx.threads)], log_file=lg)
        njt = Phylo.read(nj, "newick")  # FastME : nombre de réplicats -> %
        for c in njt.find_clades():
            if c.confidence is not None:
                c.confidence = round(100 * float(c.confidence) / float(bs))
        Phylo.write(njt, nj, "newick")
    elif "NJ" in M["methods"]:
        if M["nj_app"] == "fastme":
            log.warning("[16S] FastME introuvable : RapidNJ (K2P) utilisé")
            M.update({"nj_app": "rapidnj", "nj": "kimura", "nj_method": "nj"})
        log.info(f"[16S] Arbre NJ (RapidNJ, {'Jukes–Cantor' if M['nj'] == 'jc' else 'K2P'}, bootstrap)")
        run(["rapidnj", wd / "16S_alignement_1ligne.fasta", "-i", "fa", "-a", "jc" if M["nj"] == "jc" else "kim", "-b", bs,
             "-c", str(ctx.threads), "-x", nj], log_file=lg)
        njt = Phylo.read(nj, "newick")  # RapidNJ : supports bruts -> %
        nb = float(bs)
        for c in njt.find_clades():
            if c.confidence is not None and c.confidence > 100:
                c.confidence = round(100 * c.confidence / nb)
            for t in njt.get_terminals():
                t.name = t.name.strip("'")
        Phylo.write(njt, nj, "newick")
    elif nj.exists():
        nj.unlink()
    # ---- MP : MPBoot
    mp_pre = wd / "MP_mpboot"
    mp = Path(str(mp_pre) + ".treefile")
    if "MP" in M["methods"] and M["mp_app"] == "phylip" and which("dnapars") and which("seqboot") and which("consense"):
        log.info(f"[16S] Arbre MP (PHYLIP DNAPARS, {bs} bootstraps SEQBOOT, consensus CONSENSE)")
        phylip_mp_tree(ctx, aln, mp, int(bs), lg)
    elif "MP" in M["methods"]:
        if M["mp_app"] == "phylip":
            log.warning("[16S] PHYLIP introuvable : MPBoot utilisé")
            M["mp_app"] = "mpboot"
        log.info("[16S] Arbre MP (MPBoot, bootstrap)")
        mpb = which("mpboot", "mpboot-avx")
        run([mpb, "-s", aln, "-bb", bs, "-pre", mp_pre] + (["-o", og] if og else []), log_file=lg, check=False)
    elif mp.exists():
        mp.unlink()
    # ---- figures
    (wd / "modele_ML.txt").write_text(model)
    M["model_used"] = model
    M["ml_kind"] = ml_kind
    json.dump(M, open(wd / "methods16.json", "w"), indent=1)
    outs = [("Fig3_16S_ML", wd / "ML_16S.nwk", ml_kind, f"ML ({TREE16_ML_APPS[M['app']]}, {model})"),
            ("FigS1_16S_NJ", nj, "bootstrap", "NJ (RapidNJ) — bootstrap"),
            ("FigS2_16S_MP", mp, "bootstrap", "MP (MPBoot) — bootstrap")]
    for name, tf, kind, ttl in outs:
        if not Path(tf).exists():
            log.warning(f"  arbre manquant : {tf}")
            continue
        draw_tree(tf, labels, ctx.p("fig", f"{name}.png"), outgroup=og, support_kind=kind,
                  min_support=minsup, title=None, highlight=focal, cladogram="_MP" in name)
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
        return easycgtree_latest_tools(ctx, d)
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
    return easycgtree_latest_tools(ctx, d)


def easycgtree_latest_tools(ctx, d):
    """EasyCGTree appelle les programmes de son dossier bin (IQ-TREE 2.2.0, HMMER 3.0, MUSCLE 5.1, trimAl 1.4…) ; on les
    remplace par les dernières versions de l'environnement, citées avec leur référence (D-86). Option
    easycgtree_bundled_tools: true pour garder ceux d'origine."""
    # IQ-TREE écrit son journal à côté de l'alignement (dossier _TEM) : EasyCGTree le cherche ailleurs à l'étape 8
    pl = d / "EasyCGTree.pl"
    if pl.exists():
        src = pl.read_text(errors="replace")
        old = 'open (INFO, "<$inputDir.$hmm.$num10.concatenation.fas.log") or die'
        if old in src:
            pl.write_text(src.replace(old, 'open (INFO, "<$TEMdir/$inputDir.$hmm.$num10.concatenation.fas.log") or '
                                           + old))
    if str(ctx.cfg.get("easycgtree_bundled_tools", False)).lower() in ("true", "1", "yes", "oui"):
        return d
    for tool, cands in {"iqtree2": ["iqtree3", "iqtree"], "hmmsearch": ["hmmsearch"], "hmmbuild": ["hmmbuild"],
                        "muscle5": ["muscle"], "trimal": ["trimal"], "FastTreeMP": ["FastTreeMP", "FastTree"],
                        "prodigal": ["prodigal"]}.items():
        exe = d / "bin" / tool
        sys_exe = which(*cands)
        if not sys_exe or (exe.is_symlink() and os.path.realpath(exe) == os.path.realpath(sys_exe)):
            continue
        if exe.exists() and not exe.is_symlink():
            bk = d / "bin" / f"{tool}.bundled"
            if not bk.exists():
                exe.rename(bk)
        exe.unlink(missing_ok=True)
        exe.symlink_to(sys_exe)
    return d


CORE_APPROACH = {"sm": "supermatrix (concatenation)", "st": "supertree (ASTRAL)", "cs": "majority-rule consensus"}
CORE_APP = {"fasttree": "FastTree2", "iqtree": "IQ-TREE"}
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
        for f_ in list(ctx.d["fig"].glob("Fig4_core_genome_bac120*")) + [ctx.p("fig", "core_genome_supermatrice.fasta"),
                                                                        ctx.p("ogri", "cAAI_matrice.tsv")]:
            f_.unlink(missing_ok=True)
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
    try:
        core_aai_matrix(ctx)
    except Exception as e:
        log.warning(f"[cAAI] non calculée : {e}")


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
            ogt = [x for x in gt.loc[gt["role"] == "outgroup", "id"] if x in {c.name for c in t.get_terminals()}]
            draw_tree(ctx.p("fig", "Fig1_GBDP_TYGS.nwk"), tree_labels(gt, genome_acc=True), ctx.p("fig", "Fig1_GBDP_TYGS.png"),
                      outgroup=ogt[0] if ogt else None, support_kind="bootstrap", min_support=50, highlight=focal)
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


def pair_values(ctx, i, j):
    """ANI/AAI/dDDH/16S entre deux génomes donnés (même forme que closest_to)."""
    ani, aai, ddh = load_ogri(ctx)
    d_ = ddh_get(ddh, i, j)
    return {"ref": j, "ANI": ani_pair(ani, i, j), "AAI": aai_pair(aai, i, j),
            "dDDH": (float(d_["dDDH_d4"]) if d_ else None), "dDDH_txt": ddh_txt(ddh, i, j), "r16": rrna_identity(ctx, i, j)}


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
    "ezbiocloud": ("Yoon SH, Ha SM, Kwon S, Lim J, Kim Y, Seo H, Chun J. Introducing EzBioCloud: a taxonomically united database of 16S rRNA gene sequences and whole-genome assemblies. Int J Syst Evol Microbiol 2017;67:1613–1617.", "10.1099/ijsem.0.001755"),
    "myers1988": ("Myers EW, Miller W. Optimal alignments in linear space. Comput Appl Biosci 1988;4:11–17.", "10.1093/bioinformatics/4.1.11"),
    "biopython": ("Cock PJA, Antao T, Chang JT, Chapman BA, Cox CJ, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics 2009;25:1422–1423.", "10.1093/bioinformatics/btp163"),
    "muscle5": ("Edgar RC. Muscle5: high-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. Nat Commun 2022;13:6968.", "10.1038/s41467-022-34630-w"),
    "iqtree2": ("Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, et al. IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. Mol Biol Evol 2020;37:1530–1534.", "10.1093/molbev/msaa015"),
    "modelfinder": ("Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. ModelFinder: fast model selection for accurate phylogenetic estimates. Nat Methods 2017;14:587–589.", "10.1038/nmeth.4285"),
    "ufboot2": ("Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS. UFBoot2: improving the ultrafast bootstrap approximation. Mol Biol Evol 2018;35:518–522.", "10.1093/molbev/msx281"),
    "shalrt": ("Anisimova M, Gil M, Dufayard J-F, Dessimoz C, Gascuel O. Survey of branch support methods demonstrates accuracy, power, and robustness of fast likelihood-based approximation schemes. Syst Biol 2011;60:685–699.", "10.1093/sysbio/syr041"),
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
    "kuzmanovic2022": ("Kuzmanović N, Fagorzi C, Mengoni A, Lassalle F, diCenzo GC. Taxonomy of Rhizobiaceae revisited: proposal of a new framework for genus delimitation. Int J Syst Evol Microbiol 2022;72:005243.", "10.1099/ijsem.0.005243"),
    "du2022": ("Du Y, Liu X, Zhu M, et al. Genome-based analyses of the genus Acidovorax: proposal of the two novel genera Paracidovorax gen. nov., Paenacidovorax gen. nov. and the reclassification of Acidovorax antarcticus as Comamonas antarctica comb. nov. and emended description of the genus Acidovorax. Arch Microbiol 2023;205:42.", "10.1007/s00203-022-03379-7"),
    "iqtree3": ("Wong TKF, Ly-Trong N, Ren H, Baños H, Roger AJ, Susko E, Bielow C, De Maio N, Goldman N, Hahn MW, Huttley G, Lanfear R, Minh BQ. IQ-TREE 3: phylogenomic inference software using complex evolutionary models. Mol Biol Evol 2026;msag117.", "10.1093/molbev/msag117"),
    "raxmlng2": ("Kozlov OM, Togkousidis A, Stelz C, Höhler D, Wiegert J, Stamatakis A. RAxML-NG 2: automatic model selection, novel tree search heuristics, and fast branch support metrics. bioRxiv 2026; doi:10.64898/2026.09.09.750097.", "10.64898/2026.09.09.750097"),
    "raxmlng": ("Kozlov AM, Darriba D, Flouri T, Morel B, Stamatakis A. RAxML-NG: a fast, scalable and user-friendly tool for maximum likelihood phylogenetic inference. Bioinformatics 2019;35:4453–4455.", "10.1093/bioinformatics/btz305"),
    "jukes1969": ("Jukes TH, Cantor CR. Evolution of protein molecules. In: Munro HN (editor). Mammalian Protein Metabolism. New York: Academic Press; 1969. pp. 21–132.", "10.1016/B978-1-4832-3211-9.50009-7"),
    "antismash8": ("Blin K, Shaw S, Vader L, Szenei J, Reitz ZL, et al. antiSMASH 8.0: extended gene cluster detection capabilities and analyses of chemistry, enzymology, and regulation. Nucleic Acids Res 2025;53:W32–W38.", "10.1093/nar/gkaf334"),
    "mibig4": ("Zdouc MM, Blin K, Louwen NLL, Navarro J, Loureiro C, et al. MIBiG 4.0: advancing biosynthetic gene cluster curation through global collaboration. Nucleic Acids Res 2025;53:D678–D690.", "10.1093/nar/gkae1115"),
    "empadinhas2008": ("Empadinhas N, da Costa MS. Osmoadaptation mechanisms in prokaryotes: distribution of compatible solutes. Int Microbiol 2008;11:151–161.", "10.2436/20.1501.01.55"),
    "ncbifam": ("Li W, O'Neill KR, Haft DH, DiCuccio M, Chetvernin V, et al. RefSeq: expanding the Prokaryotic Genome Annotation Pipeline reach with protein family model curation. Nucleic Acids Res 2021;49:D1020–D1028.", "10.1093/nar/gkaa1105"),
    "interpro2025": ("Blum M, Andreeva A, Florentino LC, Chuguransky SR, Grego T, et al. InterPro: the protein sequence classification resource in 2025. Nucleic Acids Res 2025;53:D444–D456.", "10.1093/nar/gkae1082"),
    "prokka": ("Seemann T. Prokka: rapid prokaryotic genome annotation. Bioinformatics 2014;30:2068–2069.", "10.1093/bioinformatics/btu153"),
    "gascuel1997": ("Gascuel O. BIONJ: an improved version of the NJ algorithm based on a simple model of sequence data. Mol Biol Evol 1997;14:685–695.", "10.1093/oxfordjournals.molbev.a025808"),
    "tamura1993": ("Tamura K, Nei M. Estimation of the number of nucleotide substitutions in the control region of mitochondrial DNA in humans and chimpanzees. Mol Biol Evol 1993;10:512–526.", "10.1093/oxfordjournals.molbev.a040023"),
    "felsenstein1984": ("Felsenstein J, Churchill GA. A hidden Markov model approach to variation among sites in rate of evolution. Mol Biol Evol 1996;13:93–104.", "10.1093/oxfordjournals.molbev.a025575"),
    "lockhart1994": ("Lockhart PJ, Steel MA, Hendy MD, Penny D. Recovering evolutionary trees under a more realistic model of sequence evolution. Mol Biol Evol 1994;11:605–612.", "10.1093/oxfordjournals.molbev.a040136"),
    "gtdbtk2": ("Chaumeil PA, Mussig AJ, Hugenholtz P, Parks DH. GTDB-Tk v2: memory friendly classification with the genome taxonomy database. Bioinformatics 2022;38:5315–5316.", "10.1093/bioinformatics/btac672"),
    "gtdb2022": ("Parks DH, Chuvochina M, Rinke C, Mussig AJ, Chaumeil PA, et al. GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. Nucleic Acids Res 2022;50:D785–D794.", "10.1093/nar/gkab776"),
    "dbcan3": ("Zheng J, Ge Q, Yan Y, Zhang X, Huang L, Yin Y. dbCAN3: automated carbohydrate-active enzyme and substrate annotation. Nucleic Acids Res 2023;51:W115–W121.", "10.1093/nar/gkad328"),
    "dbcan2": ("Zhang H, Yohe T, Huang L, Entwistle S, Wu P, Yang Z, Busk PK, Xu Y, Yin Y. dbCAN2: a meta server for automated carbohydrate-active enzyme annotation. Nucleic Acids Res 2018;46:W95–W101.", "10.1093/nar/gky418"),
    "pyrodigal": ("Larralde M. Pyrodigal: Python bindings and interface to Prodigal, an efficient method for gene prediction in prokaryotes. J Open Source Softw 2022;7:4296.", "10.21105/joss.04296"),
    "pyhmmer": ("Larralde M, Zeller G. PyHMMER: a Python library binding to HMMER for efficient sequence analysis. Bioinformatics 2023;39:btad214.", "10.1093/bioinformatics/btad214"),
    "cazy2022": ("Drula E, Garron ML, Dogan S, Lombard V, Henrissat B, Terrapon N. The carbohydrate-active enzyme database: functions and literature. Nucleic Acids Res 2022;50:D571–D577.", "10.1093/nar/gkab1045"),
    "fastme": ("Lefort V, Desper R, Gascuel O. FastME 2.0: a comprehensive, accurate, and fast distance-based phylogeny inference program. Mol Biol Evol 2015;32:2798–2800.", "10.1093/molbev/msv150"),
    "farris1972": ("Farris JS. Estimating phylogenetic trees from distance matrices. Am Nat 1972;106:645–668.", "10.1086/282802"),
    "phyd3": ("Kreft Ł, Botzki A, Coppens F, Vandepoele K, Van Bel M. PhyD3: a phylogenetic tree viewer with extended phyloXML support for functional genomics data visualization. Bioinformatics 2017;33:2946–2947.", "10.1093/bioinformatics/btx324"),
    "fastani": ("Jain C, Rodriguez-R LM, Phillippy AM, Konstantinidis KT, Aluru S. High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. Nat Commun 2018;9:5114.", "10.1038/s41467-018-07641-9"),
    "goris2007": ("Goris J, Konstantinidis KT, Klappenbach JA, Coenye T, Vandamme P, Tiedje JM. DNA–DNA hybridization values and their relationship to whole-genome sequence similarities. Int J Syst Evol Microbiol 2007;57:81–91.", "10.1099/ijs.0.64483-0"),
    "blast": ("Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. BLAST+: architecture and applications. BMC Bioinformatics 2009;10:421.", "10.1186/1471-2105-10-421"),
    "fastaai": ("Gerhardt K, Ruiz-Perez CA, Rodriguez-R LM, Jain C, Tiedje JM, et al. FastAAI: efficient estimation of genome average amino acid identity and phylum-level relationships using tetramers of universal proteins. Nucleic Acids Res 2025;53:gkaf348.", "10.1093/nar/gkaf348"),
    "diamond": ("Buchfink B, Reuter K, Drost H-G. Sensitive protein alignments at tree-of-life scale using DIAMOND. Nat Methods 2021;18:366–368.", "10.1038/s41592-021-01101-x"),
    "konstantinidis2005": ("Konstantinidis KT, Tiedje JM. Towards a genome-based taxonomy for prokaryotes. J Bacteriol 2005;187:6258–6264.", "10.1128/JB.187.18.6258-6264.2005"),
    "scipy": ("Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat Methods 2020;17:261–272.", "10.1038/s41592-019-0686-2"),
    "matplotlib": ("Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng 2007;9:90–95.", "10.1109/MCSE.2007.55"),
    "easycgtree": ("Zhang D-F, He W, Shao Z, Ahmed I, Zhang Y, et al. EasyCGTree: a pipeline for prokaryotic phylogenomic analysis based on core gene sets. BMC Bioinformatics 2023;24:390.", "10.1186/s12859-023-05527-2"),
    "gtdb_bac120": ("Parks DH, Chuvochina M, Waite DW, Rinke C, Skarshewski A, et al. A standardized bacterial taxonomy based on genome phylogeny substantially revises the tree of life. Nat Biotechnol 2018;36:996–1004.", "10.1038/nbt.4229"),
    "astral_w": ("Zhang C, Mirarab S. Weighting by gene tree uncertainty improves accuracy of quartet-based species trees. Mol Biol Evol 2022;39:msac215.", "10.1093/molbev/msac215"),
    "phylip": ("Felsenstein J. PHYLIP – Phylogeny Inference Package (version 3.2). Cladistics 1989;5:164–166.", "10.1111/j.1096-0031.1989.tb00562.x"),
    "ubcg": ("Na S-I, Kim YO, Yoon S-H, Ha S-M, Baek I, et al. UBCG: up-to-date bacterial core gene set and pipeline for phylogenomic tree reconstruction. J Microbiol 2018;56:280–285.", "10.1007/s12275-018-8014-6"),
    "prodigal": ("Hyatt D, Chen G-L, LoCascio PF, Land ML, Larimer FW, et al. Prodigal: prokaryotic gene recognition and translation initiation site identification. BMC Bioinformatics 2010;11:119.", "10.1186/1471-2105-11-119"),
    "hmmer": ("Eddy SR. Accelerated profile HMM searches. PLoS Comput Biol 2011;7:e1002195.", "10.1371/journal.pcbi.1002195"),
    "trimal": ("Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T. trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics 2009;25:1972–1973.", "10.1093/bioinformatics/btp348"),
    "fasttree2": ("Price MN, Dehal PS, Arkin AP. FastTree 2 – approximately maximum-likelihood trees for large alignments. PLoS ONE 2010;5:e9490.", "10.1371/journal.pone.0009490"),
    "itol": ("Letunic I, Bork P. Interactive Tree of Life (iTOL) v6: recent updates to the phylogenetic tree display and annotation tool. Nucleic Acids Res 2024;52:W78–W82.", "10.1093/nar/gkae268"),
    "checkm": ("Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW. CheckM: assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. Genome Res 2015;25:1043–1055.", "10.1101/gr.186072.114"),
    "chun2018": ("Chun J, Oren A, Ventosa A, Christensen H, Arahal DR, et al. Proposed minimal standards for the use of genome data for the taxonomy of prokaryotes. Int J Syst Evol Microbiol 2018;68:461–466.", "10.1099/ijsem.0.002516"),
    "riesco2024": ("Riesco R, Trujillo ME. Update on the proposed minimal standards for the use of genome data for the taxonomy of prokaryotes. Int J Syst Evol Microbiol 2024;74:006300.", "10.1099/ijsem.0.006300"),
    "skani": ("Shaw J, Yu YW. Fast and robust metagenomic sequence comparison through sparse chaining with skani. Nat Methods 2023;20:1661–1665.", "10.1038/s41592-023-02018-3"),
    "pocp": ("Qin Q-L, Xie B-B, Zhang X-Y, Chen X-L, Zhou B-C, et al. A proposed genus boundary for the prokaryotes based on genomic insights. J Bacteriol 2014;196:2210–2215.", "10.1128/JB.01688-14"),
    "pocpu": ("Pauvert C, Hitch TCA, Clavel T. Fast and robust estimate of bacterial genus novelty using the percentage of conserved proteins with unique matches (POCPu). PeerJ 2025;13:e20259.", "10.7717/peerj.20259"),
    "mimag": ("Bowers RM, Kyrpides NC, Stepanauskas R, Harmon-Smith M, Doud D, et al. Minimum information about a single amplified genome (MISAG) and a metagenome-assembled genome (MIMAG) of bacteria and archaea. Nat Biotechnol 2017;35:725–731.", "10.1038/nbt.3893"),
    "checkm2": ("Chklovski A, Parks DH, Woodcroft BJ, Tyson GW. CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning. Nat Methods 2023;20:1203–1212.", "10.1038/s41592-023-01940-w"),
    "gtdb_bac120": ("Parks DH, Chuvochina M, Waite DW, Rinke C, Skarshewski A, et al. A standardized bacterial taxonomy based on genome phylogeny substantially revises the tree of life. Nat Biotechnol 2018;36:996–1004.", "10.1038/nbt.4229"),
    "kim2014": ("Kim M, Oh H-S, Park S-C, Chun J. Towards a taxonomic coherence between average nucleotide identity and 16S rRNA gene sequence similarity for species demarcation of prokaryotes. Int J Syst Evol Microbiol 2014;64:346–351.", "10.1099/ijs.0.059774-0"),
    "icnp2023": ("Oren A, Arahal DR, Christensen H, Göker M, Manaia CM, et al. International Code of Nomenclature of Prokaryotes. Prokaryotic Code (2025 Revision). Int J Syst Evol Microbiol 2026;76:006979.", "10.1099/ijsem.0.006979"),
    # méthodes de laboratoire du modèle (sections à compléter)
    "sasser1990": ("Sasser M. Identification of bacteria by gas chromatography of cellular fatty acids. MIDI Technical Note 101. Newark, DE: MIDI Inc; 1990.", ""),
    "schleifer1972": ("Schleifer KH, Kandler O. Peptidoglycan types of bacterial cell walls and their taxonomic implications. Bacteriol Rev 1972;36:407–477.", "10.1128/br.36.4.407-477.1972"),
    "minnikin1984": ("Minnikin DE, O'Donnell AG, Goodfellow M, Alderson G, Athalye M, et al. An integrated procedure for the extraction of bacterial isoprenoid quinones and polar lipids. J Microbiol Methods 1984;2:233–241.", "10.1016/0167-7012(84)90018-6"),
    "tindall2007": ("Tindall BJ, Sikorski J, Smibert RA, Krieg NR. Phenotypic characterization and the principles of comparative systematics. In: Reddy CA, Beveridge TJ, Breznak JA, Marzluf GA, Schmidt TM, et al. (editors). Methods for General and Molecular Microbiology. Washington, DC: ASM Press; 2007. pp. 330–393.", "10.1128/9781555817497.ch15"),
}

TBC = "[TO BE COMPLETED]"


def tbc(what=""):
    return f"[TO BE COMPLETED: {what}]" if what else TBC


JOURNALS = {
    # cite : numbered ([1], ordre de citation) | authoryear ((Nom et al. 2020), liste alphabétique)
    "IJSEM": dict(name="International Journal of Systematic and Evolutionary Microbiology", short="IJSEM", cite="numbered",
                  reflist="ijsem", abstract_max=250, keywords_max=6,
                  url="https://www.microbiologyresearch.org/journal/ijsem/prepare-your-article",
                  notes=["Abstract ≤250 words, single paragraph, no references.",
                         "References numbered in order of citation, in square brackets.",
                         "Protologue (description) with etymology, type strain deposited in two culture collections in "
                         "different countries, GenBank accessions of 16S rRNA gene and genome.",
                         "Figures: TIFF/EPS ≥300 dpi; supplementary material in a single file."]),
    "CURRMICROBIOL": dict(name="Current Microbiology", short="CurrMicrobiol", cite="numbered", reflist="springer",
                          abstract_max=250, keywords_max=6, url="https://link.springer.com/journal/284/submission-guidelines",
                          notes=["References cited by sequential numbers in square brackets; list in order of appearance.",
                                 "16S rRNA gene comparison (>1000 nt) with type strains of validly named species is mandatory.",
                                 "Fill in and upload the journal's author checklist with the submission.",
                                 "Statements and declarations (funding, competing interests, author contributions) required."]),
    "ARCHMICROBIOL": dict(name="Archives of Microbiology", short="ArchMicrobiol", cite="authoryear", reflist="springer",
                          abstract_max=250, keywords_max=6, url="https://link.springer.com/journal/203/submission-guidelines",
                          notes=["References cited by name and year in parentheses; list alphabetical.",
                                 "Figures preferably as TIFF files.",
                                 "Full genome sequence data encouraged for descriptions of new taxa."]),
    "ANTONIE": dict(name="Antonie van Leeuwenhoek", short="Antonie", cite="authoryear", reflist="springer",
                    abstract_max=250, keywords_max=6, url="https://link.springer.com/journal/10482/submission-guidelines",
                    notes=["Springer basic reference style (name and year in the text; alphabetical list) — check the "
                           "current instructions to authors.",
                           "Statements and declarations required."]),
    "BIOLOGIA": dict(name="Biologia", short="Biologia", cite="authoryear", reflist="springer",
                     abstract_max=250, keywords_max=6, url="https://link.springer.com/journal/11756/submission-guidelines",
                     notes=["Reference list alphabetized by the last name of the first author, then chronologically.",
                            "Include DOIs as full links in the reference list where available."]),
}



def _range_nums(s):
    """« 4–37 (optimum 22–30) » -> (4.0, 37.0)"""
    m = re.match(r"\s*(-?\d+(?:[.,]\d+)?)\s*[–-]\s*(-?\d+(?:[.,]\d+)?)", str(s))
    return (float(m.group(1).replace(",", ".")), float(m.group(2).replace(",", "."))) if m else None


def emended_amendments(D, sen, jun):
    """Amendements (règles ICNP / pratique IJSEM) : caractères dont l'état diffère entre les souches types de deux noms
    fusionnés -> « variable (positive for strain A, negative for strain B) » ; gammes de croissance élargies."""
    g = D["g"]
    sA, sB = g.loc[sen, "species"], g.loc[jun, "species"]
    tA, tB = Tm(g.loc[sen, "strain2"]), Tm(g.loc[jun, "strain2"])
    out = []
    lit = D["lit"]
    LA = lit.loc[sA] if (len(lit) and sA in lit.index) else {}
    LB = lit.loc[sB] if (len(lit) and sB in lit.index) else {}
    for key, unit, lab in (("Temperature range (°C)", " °C", "temperature range for growth"), ("pH range", "", "pH range for growth"),
                           ("NaCl range (%, w/v)", "% (w/v)", "NaCl range for growth")):
        a_, b_ = (LA.get(key, "") if len(LA) else ""), (LB.get(key, "") if len(LB) else "")
        ra, rb_ = _range_nums(a_), _range_nums(b_)
        if ra and rb_ and ra != rb_:
            lo, hi = min(ra[0], rb_[0]), max(ra[1], rb_[1])
            out.append(f"The {lab} is {lo:g}–{hi:g}{unit}.")
    var = []
    for key in ("Motility", "Oxygen requirement", "Colony colour", "Catalase", "Oxidase", "Menaquinones", "Polar lipids"):
        a_, b_ = (LA.get(key, "") if len(LA) else ""), (LB.get(key, "") if len(LB) else "")
        if a_ and b_ and a_.strip().lower() != b_.strip().lower():
            var.append((lc(key), a_, b_))
    ph = D.get("phys")
    if ph is not None and len(ph):
        va = {r["Characteristic"]: r["Value"] for _, r in ph[ph["Species"] == sA].iterrows()}
        vb = {r["Characteristic"]: r["Value"] for _, r in ph[ph["Species"] == sB].iterrows()}
        for k in sorted(set(va) & set(vb), key=phys_rank):
            if va[k] != vb[k] and "v" not in (va[k], vb[k]):
                var.append((k, va[k], vb[k]))
    word = {"+": "positive", "−": "negative", "w": "weakly positive"}
    simple = [v for v in var if v[1] in word and v[2] in word]
    other = [v for v in var if v not in simple]
    groups = {}
    for k, a, b in simple:
        groups.setdefault((b, a), []).append(lc(k) if not re.match(r"^[A-Z]{2}", k) else k)
    for (b, a), ks in groups.items():
        names = andjoin(ks)
        out.append(f"{names[0].upper() + names[1:]} {'is' if len(ks) == 1 else 'are'} variable ({word[b]} for strain {tB}, "
                   f"{word[a]} for strain {tA}).")
    for k, a, b in other:
        out.append(f"{k[0].upper() + k[1:]}: {a} (strain {tA}) or {b} (strain {tB}).")
    return out


def journal_cfg(ctx):
    jc = ctx.cfg.get("journal_custom")
    if (str(ctx.cfg.get("journal", "")).upper() in ("OTHER", "AUTRE") or jc) and isinstance(jc, dict) and str(jc.get("name", "")).strip():
        name = str(jc["name"]).strip()
        cite = "authoryear" if str(jc.get("cite", "")).lower().startswith("author") else "numbered"
        try:
            amax = int(jc.get("abstract_max") or 250)
        except Exception:
            amax = 250
        try:
            kmax = int(jc.get("keywords_max") or 6)
        except Exception:
            kmax = 6
        url = str(jc.get("url") or "").strip() or "[instructions to authors: check the journal website]"
        return dict(name=name, short=re.sub(r"[^A-Za-z]", "", name)[:20] or "Journal", cite=cite,
                    reflist="ijsem" if cite == "numbered" else "springer", abstract_max=amax, keywords_max=kmax, url=url,
                    notes=[f"Abstract ≤{amax} words; up to {kmax} keywords (as entered).",
                           "References " + ("numbered in order of citation." if cite == "numbered" else
                                            "cited by name and year; list alphabetical."),
                           "Journal not in the built-in list: check the instructions to authors (section order, reference "
                           "format, figure files, declarations) before submission."])
    k = re.sub(r"[^A-Z]", "", str(ctx.cfg.get("journal", "IJSEM")).upper())
    alias = {"IJSEM": "IJSEM", "CURRENTMICROBIOLOGY": "CURRMICROBIOL", "CURRMICROBIOL": "CURRMICROBIOL",
             "ARCHIVESOFMICROBIOLOGY": "ARCHMICROBIOL", "ARCHMICROBIOL": "ARCHMICROBIOL", "ANTONIEVANLEEUWENHOEK": "ANTONIE",
             "ANTONIE": "ANTONIE", "BIOLOGIA": "BIOLOGIA"}
    return JOURNALS[alias.get(k, "IJSEM")]


def _ref_parts(text):
    """Découpe une référence au format IJSEM « Auteurs. Titre. Revue Année;vol:pages. » -> (auteurs, année, titre, reste)."""
    m = re.match(r"^(.+?(?:et al|[A-Z]{1,3}))\.\s+(.+?)\.\s+(.+?)\s+((?:19|20)\d{2})([;,:].*|\.?)$", text.strip())
    if m:
        return m.group(1), m.group(4), m.group(2), (m.group(3) + " " + m.group(5).lstrip(";,: ")).strip(" .")
    y = re.search(r"\b((?:19|20)\d{2})\b", text)
    a = text.split(".")[0]
    return a, (y.group(1) if y else "n.d."), "", text


def _author_year(text):
    authors, year, _, _ = _ref_parts(text)
    first = re.split(r"[ ,]", authors.strip())[0] if authors.strip() else "Anonymous"
    n = authors.count(",") + 1
    if "et al" in authors or n >= 3:
        return f"{first} et al. {year}"
    if n == 2:
        second = re.split(r"[ ,]", authors.split(",")[1].strip())[0]
        return f"{first} and {second} {year}"
    return f"{first} {year}"


def springer_ref(text):
    authors, year, title, rest = _ref_parts(text)
    if authors.endswith("et al"):
        authors += "."
    rest = re.sub(r"\s*(\d+):(\S+)", r" \1:\2", rest)
    return f"{authors} ({year}) {title}. {rest}".replace(" .", ".").strip() if title else text


class RefBook:
    """Numérote les références dans l'ordre de première citation ([1], [2, 3], [4–7]) ou, style « authoryear »,
    cite (Nom et al. 2020) avec une liste alphabétique (revues Springer : Arch Microbiol, Antonie, Biologia)."""

    def __init__(self, bib, style="numbered", reflist="ijsem"):
        self.order, self.extra = [], {}
        self.bib = bib
        self.style, self.reflist = style, reflist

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
        if self.style == "authoryear":
            labs = sorted(dict.fromkeys(_author_year(self.text(self.order[n - 1])) for n in nums),
                          key=lambda s: (re.search(r"\d{4}", s).group(0) if re.search(r"\d{4}", s) else "9999", s))
            return "(" + "; ".join(labs) + ")"
        nums = sorted(set(nums))
        out, i = [], 0
        while i < len(nums):
            j = i
            while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                j += 1
            out.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else ", ".join(str(x) for x in nums[i:j + 1]))
            i = j + 1
        return "[" + ", ".join(out) + "]"

    def doi(self, k):
        """DOI d'une référence (D-93) : table des méthodes, sinon bibliographie (Europe PMC / Crossref), sinon DOI écrit
        dans le texte de la référence."""
        d = ""
        if k in METHOD_REFS:
            d = METHOD_REFS[k][1] or ""
        elif self.bib is not None and k in self.bib.index and "doi" in self.bib.columns:
            d = str(self.bib.loc[k, "doi"] or "")
        if not d or d == "nan":
            m = re.search(r"\b(10\.\d{4,9}/[^\s]+)", str(self.text(k) or ""))
            d = m.group(1).rstrip(".") if m else ""
        d = re.sub(r"^https?://(dx\.)?doi\.org/", "", d.strip())
        return d if d.startswith("10.") else ""

    def with_doi(self, k, txt):
        d = self.doi(k)
        if not d or d.lower() in txt.lower():
            return txt
        return txt.rstrip() + ("" if txt.rstrip().endswith(".") else ".") + f" doi:{d}"

    def listing(self):
        fmt = springer_ref if self.reflist == "springer" else (lambda s: s)
        if self.style == "authoryear":
            return sorted((self.with_doi(k, fmt(self.text(k))) for k in self.order), key=lambda s: s.lower())
        return [f"{n}.\t{self.with_doi(k, fmt(self.text(k)))}" for n, k in enumerate(self.order, 1)]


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
    want = str(ctx.cfg.get("study_type", "auto") or "auto").strip().lower()
    want = {"novel": "novel", "new": "novel", "description": "novel", "new_taxa": "novel", "reclassification": "reclass",
            "reclass": "reclass", "comparative": "survey", "survey": "survey", "auto": ""}.get(want, "")
    if want and want != mode:
        if want == "novel" and not novel:
            log.warning("[Type d'étude] « description de nouveau taxon » demandée, mais aucune de vos souches n'apparaît "
                        "comme une espèce nouvelle (ANI/dDDH) : mode automatique conservé (" + mode + ")")
        elif want == "reclass" and not reclass:
            log.warning("[Type d'étude] « reclassification » demandée, mais aucune paire de souches types ne dépasse les "
                        "seuils d'espèce : manuscrit rédigé en étude comparative")
            mode = "survey"
        else:
            mode = want
    ing = [i for i in gt.loc[gt.role == "ingroup", "id"]]
    og = list(gt.loc[gt.role == "outgroup", "id"])
    bibf = ctx.p("articles", "bibliography.tsv")
    bib = pd.read_csv(bibf, sep="\t", dtype=str).fillna("").drop_duplicates("key").set_index("key") if bibf.exists() else None
    descf = ctx.p("articles", "species_descriptions.tsv")
    desc = (pd.read_csv(descf, sep="\t", dtype=str).fillna("").set_index("species")["key"].to_dict()
            if descf.exists() else {})
    ltf = ctx.p("articles", "Literature_traits.xlsx")
    lit = pd.read_excel(ltf, dtype=str).fillna("").set_index("Species") if ltf.exists() else pd.DataFrame()
    phf0 = ctx.p("articles", "Literature_physiology.tsv")
    phys0 = pd.read_csv(phf0, sep="\t", dtype=str).fillna("") if phf0.exists() and phf0.stat().st_size > 1 else pd.DataFrame()
    try:
        lit, phys0 = fill_traits_from_models(ctx, lit, phys0, list(gt.loc[gt.role == "ingroup", "species"]))
    except Exception as e:
        log.warning(f"[Articles modèles] caractères non complétés : {e}")
    gpf = ctx.p("articles", "genus_publications.tsv")
    gpubs = pd.read_csv(gpf, sep="\t", dtype=str).fillna("") if gpf.exists() and gpf.stat().st_size > 1 else pd.DataFrame()
    gif = ctx.p("infos", "genres_LPSN.tsv")
    ginfo = pd.read_csv(gif, sep="\t", dtype=str).fillna("") if gif.exists() else pd.DataFrame()
    phys = phys0
    t16 = ctx.p("rrna", "comparaison_16S_depot_vs_genome.tsv")
    r16 = pd.read_csv(t16, sep="\t", dtype=str).fillna("").set_index("id") if t16.exists() else pd.DataFrame()
    try:
        caai = core_aai_matrix(ctx)
    except Exception as e:
        log.warning(f"[cAAI] {e}")
        caai = None
    return dict(gt=gt, g=g, ani=ani, aai=aai, ddh=ddh, anib=anib_pairs(ctx), caai=caai, clusters=clusters, groups=groups, interps=interps,
                singles=singles, novel=novel, member=member, reclass=reclass, mode=mode, ing=ing, og=og,
                bib=bib, desc=desc, lit=lit, phys=phys, gpubs=gpubs, ginfo=ginfo, r16=r16)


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


def md_strain_text(t):
    """« Genre espèce SOUCHET (ACC) » -> binôme en italique (markdown), T en exposant (^{T})."""
    w = str(t).split()
    if len(w) < 2:
        return str(t)
    rest = re.sub(r"(\d|\w)T(?=\s|$)", lambda m: m.group(1) + "^{T}", " ".join(w[2:]), count=1)
    return f"*{w[0]} {w[1]}* {rest}".strip()


def pw16_focal(D):
    """Souches comparées deux à deux sur le 16S (D-93) : souches à reclasser, ou souche(s) de la nouvelle espèce,
    plus les souches de l'étude."""
    mode = D["mode"]
    if mode == "novel":
        f = list(D["novel"][:1])
    elif mode == "reclass":
        f = list(dict.fromkeys(x for r in D["reclass"] for x in (r["senior"], r["junior"])))
    elif mode == "member":
        f = [D["member"][0][0]]
    else:
        f = []
    users = [u for u in D["gt"].loc[D["gt"].role == "user", "id"] if u not in f]
    return f + users


def pw16_table(ctx, D):
    """Similarité 16S deux à deux, méthode de l'outil EzBioCloud « Pairwise Nucleotide Sequence Alignment for Taxonomy »
    (alignement global, identité sur la zone commune) entre les souches focales et les souches types de toutes les espèces
    du genre (avec ou sans génome) et l'outgroup. Écrit 02_Sequences_16S_rRNA/Table_16S_pairwise_similarity.xlsx et
    un FASTA pour vérifier chaque paire sur https://www.ezbiocloud.net/tools/pairAlign."""
    focal = [f for f in pw16_focal(D) if rrna_seq(ctx, f) is not None]
    if not focal:
        return None
    lab = {i: plain(label_md(D, i)) for i in D["g"].index}
    refs = [i for i in list(D["ing"]) + list(D["og"]) if i not in focal]
    src = ctx.p("rrna", "16S_sequence_sources.tsv")
    if src.exists():   # espèces sans génome : séquence déposée de la souche type
        S = pd.read_csv(src, sep="\t", dtype=str).fillna("")
        for _, r in S[S["Role"].str.contains("no genome", na=False)].iterrows():
            sp = " ".join(str(r["Strain"]).split()[:2])
            gid = safe_id(sp)
            if gid not in refs and ctx.p("rrna", "deposees_NCBI", f"{gid}.fasta").exists():
                refs.append(gid)
                lab[gid] = f"{r['Strain']} ({r.get('Accession / origin', '')})".replace(" ()", "")
    rows, recs = [], {}
    for j in focal + refs:
        sq = rrna_seq(ctx, j)
        if sq is not None:
            recs[j] = sq
    for j in refs + [f for f in focal]:
        if j not in recs:
            continue
        row = {"Strain": lab.get(j, j), "_id": j}
        for f in focal:
            if f == j:
                row[lab.get(f, f)] = "–"
                continue
            sim, L, dif = pair_identity(recs[f], recs[j])
            row[lab.get(f, f)] = f"{sim:.2f}" if sim == sim else "n.d."
            row[f"{lab.get(f, f)} (differences/positions)"] = f"{dif}/{L}" if sim == sim else ""
        rows.append(row)
    T = pd.DataFrame(rows)
    key = lab.get(focal[0], focal[0])
    T["_k"] = pd.to_numeric(T[key], errors="coerce").fillna(101)
    T = T.sort_values("_k", ascending=False).drop(columns=["_k"])
    T.drop(columns=["_id"]).to_excel(ctx.p("rrna", "Table_16S_pairwise_similarity.xlsx"), index=False)
    with open(ctx.p("rrna", "EzBioCloud_pairwise_16S_sequences.fasta"), "w") as fh:
        for j, sq in recs.items():
            fh.write(f">{lab.get(j, j)}\n{str(sq)}\n")
    return {"focal": focal, "labels": lab, "table": T}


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

def ncbi_report_cached(ctx, acc):
    """Rapport NCBI Datasets d'un assemblage (annotation PGAP, CheckM, niveau), mis en cache dans 00_Infos/ncbi_reports."""
    acc = str(acc or "")
    if not re.match(r"^GC[AF]_\d+", acc):
        return {}
    d = ctx.p("infos", "ncbi_reports")
    d.mkdir(exist_ok=True)
    f = d / f"{acc}.json"
    if not f.exists():
        try:
            hdr = {"api-key": ctx.api_key} if ctx.api_key else {}
            js = http_get(ctx, f"{NCBI_DS}/genome/accession/{acc}/dataset_report", headers=hdr).json()
            f.write_text(json.dumps(js))
        except Exception as e:
            log.debug(f"[NCBI] rapport {acc} : {e}")
            return {}
    js = json.loads(f.read_text())
    reps = js.get("reports") or []
    if not reps:
        return {}
    s = summarise_report(reps[0])
    gc_ = reps[0].get("annotation_info", {}).get("stats", {}).get("gene_counts", {})
    s["pseudogenes"] = gc_.get("pseudogene", "")
    s["noncoding"] = gc_.get("non_coding", "")
    s["annot_src"] = "GenBank" if acc.startswith("GCA_") else "RefSeq"
    # assemblage GenBank non annoté : nombres de l'annotation PGAP de l'assemblage RefSeq jumeau (D-89)
    pair = str(s.get("paired") or "")
    if str(s.get("genes", "")) in ("", "None") and acc.startswith("GCA_") and pair.startswith("GCF_"):
        rs = ncbi_report_cached(ctx, pair)
        if str(rs.get("genes", "")) not in ("", "None"):
            s["genes"], s["cds"], s["annot_src"] = rs["genes"], rs.get("cds", ""), "RefSeq"
        for k in ("checkm_completeness", "checkm_contamination"):
            if str(s.get(k, "")) in ("", "None") and str(rs.get(k, "")) not in ("", "None"):
                s[k] = rs[k]
    return s


def user_public_acc(r):
    """Numéro GCA/GCF d'une souche de l'utilisateur déjà déposée (indiqué ou dans le nom du fichier), sinon ""."""
    for v in (r.get("acc_genome", ""), r.get("assembly", ""), r.get("label", "")):
        m = re.search(r"GC[AF]_\d+\.\d+", str(v or ""))
        if m:
            return m.group(0)
    return ""


def annot_counts(rep_):
    """(gènes, CDS) de l'annotation NCBI ; « N (RefSeq) » quand ils viennent de l'assemblage RefSeq (D-89)."""
    g, c = str(rep_.get("genes", "") or ""), str(rep_.get("cds", "") or "")
    if rep_.get("annot_src") == "RefSeq" and str(rep_.get("assembly", "")).startswith("GCA_"):
        g, c = (f"{g} (RefSeq)" if g else ""), (f"{c} (RefSeq)" if c else "")
    return g, c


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
            acc16, len16 = (str(r.get("acc_16S", "") or "") or "pending"), (str(len(seq)) if seq is not None else "n.d.")
            pub = user_public_acc(r)
            asm, level = (pub or str(r.get("acc_genome", "") or "") or "pending"), "Contig"
            rep_ = ncbi_report_cached(ctx, pub) if pub else {}
            level = rep_.get("level") or level
            genes, cds = annot_counts(rep_)
            genes = genes or "n.d."
            Q = qc_load(ctx).get(i) or {}
            if str(rep_.get("checkm_completeness", "")) not in ("", "None"):   # CheckM publié par NCBI (D-89)
                comp, cont = fnum(rep_["checkm_completeness"], 2), fnum(rep_.get("checkm_contamination", 0) or 0, 2)
            else:
                comp = fnum(Q.get("completeness"), 2) if Q.get("completeness") is not None else "n.d."
                cont = fnum(Q.get("contamination"), 2) if Q.get("contamination") is not None else "n.d."
            faa = ctx.p("qc", "proteins", f"{i}.faa")
            if not cds:
                cds = f"{n_proteins(faa)}†" if faa.exists() else "n.d."
        else:
            size, gc = r.get("size_bp", ""), r.get("gc", "")
            if str(size) in ("", "nan") or str(gc) in ("", "nan"):
                st = genome_stats_user(ctx, r)
                size, gc = st.get("size_bp", size), st.get("gc", gc)
            acc16 = r.get("acc_16S", "") or "n.d."
            len16 = (x.get("len_deposit", "") if len(x) else "") or "n.d."
            asm, level = r["assembly"], (r.get("level", "") if str(r.get("level", "")) not in ("", "nan") else "n.d.")
            rep_ = ncbi_report_cached(ctx, r["assembly"])
            pick = lambda k: (r.get(k, "") if str(r.get(k, "")) not in ("", "nan") else rep_.get(k, ""))
            level = level if level != "n.d." else (rep_.get("level") or "n.d.")
            gR, cR = annot_counts(rep_)
            genes = (str(r.get("genes", "")) if str(r.get("genes", "")) not in ("", "nan") else gR) or "n.d."
            cds = (str(r.get("cds", "")) if str(r.get("cds", "")) not in ("", "nan") else cR) or "n.d."
            comp, cont = fnum(pick("checkm_completeness"), 2), fnum(pick("checkm_contamination"), 2)
            Q = qc_load(ctx).get(i) or {}
            if comp in ("", "–", "nan") and Q.get("completeness") is not None:
                comp = fnum(Q["completeness"], 2) + "‡"
            if cont in ("", "–", "nan") and Q.get("contamination") is not None:
                cont = fnum(Q["contamination"], 2) + "‡"
            faa = ctx.p("qc", "proteins", f"{i}.faa")
            if cds == "n.d." and faa.exists():
                cds = f"{n_proteins(faa)}†"
            if str(size) in ("", "nan"):
                size, gc = rep_.get("size_bp", size), rep_.get("gc", gc)
        try:
            size_mb = fnum(float(size) / 1e6, 1)
        except (TypeError, ValueError):
            size_mb = "n.d."
        rows.append([label_md(D, i, novel_style=True), acc16, len16, accession_genome({"assembly": asm, "role": r["role"]}) if asm != "pending" else "pending",
                     size_mb, level, fnum(gc, 1), re.sub(r"\.0\b", "", str(genes)), re.sub(r"\.0\b", "", str(cds)), comp, cont])
        rows[-1] = [("n.d." if x in ("–", "", "nan") else x) for x in rows[-1]]
    return rows


TABLE1_TOP = [("Species", 1), ("16S rRNA gene sequences", 2), ("Genomic features", 8)]
TABLE1_SUB = ["Species", "Accession number", "Length (bp)", "Assembly accession", "Size (Mb)", "Assembly level",
              "GC %", "Genes", "CDSs", "Completeness (%)\\*", "Contamination (%)\\*"]
TABLE1_W = [7.0, 1.9, 1.4, 2.9, 1.2, 2.1, 1.1, 1.2, 1.2, 2.1, 2.3]


def table4_block(D, focal, others, og, focal_rows=False):
    """Tableau 4 : dDDH (d4), ANI et AAI entre la/les souche(s) focale(s) et les souches types.
    focal_rows : les souches focales sont aussi en lignes (reclassement : valeurs entre les espèces à reclasser, D-73)."""
    if focal_rows:
        others = list(focal) + [o for o in others if o not in focal]
    C = D.get("caai")
    has_c = C is not None and any(f in C.index for f in focal)
    k = 4 if has_c else 3
    top = [("Species", 1)] + [(label_md(D, f, novel_style=True), k) for f in focal]
    sub = ["Species"] + (["dDDH (d4)\\*", "ANI", "AAI"] + (["cAAI‡"] if has_c else [])) * len(focal)
    rows = []
    for j in others + og:
        lab = label_md(D, j) + ("\\*\\*" if j in og else "")
        row = [lab]
        for f in focal:
            if j == f:
                row += ["–"] * k
                continue
            a_ = ani_pair(D["ani"], f, j)
            mark = "†" if tuple(sorted((f, j))) in D.get("anib", set()) else ""
            row += [ddh_txt(D["ddh"], f, j), (fnum(a_, 1) + mark) if not pd.isna(a_) else "<75", fnum(aai_pair(D["aai"], f, j), 1)]
            if has_c:
                cv = caai_pair(C, f, j)
                row.append(fnum(cv, 1) if not pd.isna(cv) else "n.d.")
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


PHYS_ORDER = [("Nitrate", 0), ("Urease", 0), ("H2S", 0), ("Indole", 0), ("Hydrolysis of", 2), ("Acid from", 3), ("Utilization of", 4)]


def phys_rank(k):
    for pre, r in PHYS_ORDER:
        if k.startswith(pre):
            return (r, k.lower())
    return (1, k.lower())   # activités enzymatiques (API ZYM, etc.)


def phys_table(ctx, D, cols, rb=None, only_diff=False, max_rows=None):
    """Tous les caractères physiologiques/biochimiques extraits des descriptions originales (et amendées) des espèces
    comparées. only_diff=True : seulement les caractères dont l'état diffère entre au moins deux souches renseignées."""
    ph = D.get("phys")
    if ph is None or not len(ph):
        return None
    sp_of = {i: D["g"].loc[i, "species"] for i in cols}
    sub = ph[ph["Species"].isin(sp_of.values())]
    if not len(sub):
        return None
    val = {(r["Species"], r["Characteristic"]): r["Value"] for _, r in sub.iterrows()}
    chars = sorted(set(sub["Characteristic"]), key=phys_rank)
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
    for c in chars:
        row = [c]
        known = []
        for i in cols:
            if D["g"].loc[i, "role"] == "user":
                row.append(TBC)
            else:
                v = val.get((sp_of[i], c), "")
                row.append(v or "ND")
                if v:
                    known.append(v)
        if only_diff and len(set(known)) < 2:
            continue
        body.append(row)
    if max_rows:
        body = body[:max_rows]
    return (head, body) if body else None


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

    def with_users(blk, rest):
        """Souches non types de l'étude ajoutées en lignes du Tableau 4 (D-93) : toutes pour une nouvelle espèce,
        celles de la même grappe (ANI ≥ 90 % avec une souche du bloc) en reclassification."""
        us = []
        for u in users:
            if u in blk:
                continue
            v = [ani_pair(D["ani"], f, u) for f in blk]
            v = [x for x in v if not pd.isna(x)]
            if mode != "reclass" or (v and max(v) >= 90):
                us.append(u)
        us.sort(key=lambda u: -max([x for x in (ani_pair(D["ani"], f, u) for f in blk) if not pd.isna(x)] or [0]))
        return us + [o for o in rest if o not in us]

    if focal:
        blk0 = focal if mode != "reclass" else focal[:2]
        t4.append(table4_block(D, blk0, with_users(blk0, others[:nmax]), D["og"], focal_rows=mode == "reclass"))
        if mode == "reclass" and len(focal) > 2:
            for k in range(2, len(focal), 2):
                blk = focal[k:k + 2]
                t4.append(table4_block(D, blk, with_users(blk, ranked_by_ani(D, blk)[:nmax]), D["og"], focal_rows=True))
    cmp_cols = (focal + others[:3]) if mode in ("novel", "member") else (focal or others[:4])
    t2 = traits_table(ctx, D, cmp_cols, TRAIT_ROWS_PHENO, rb, add_gc=True)
    pd_ = phys_table(ctx, D, cmp_cols, rb, only_diff=True, max_rows=int(ctx.cfg.get("table2_max_phys", 25)))
    if pd_:
        gc_row = t2[1][-1]
        t2 = (t2[0], t2[1][:-1] + pd_[1] + [gc_row])
    t_phys_all = phys_table(ctx, D, cmp_cols, rb)
    t3 = traits_table(ctx, D, cmp_cols, TRAIT_ROWS_CHEMO, rb)
    return dict(focal=focal, others=others, t1=t1, t2=t2, t3=t3, t4=t4, cmp_cols=cmp_cols, t_phys_all=t_phys_all)


def table_captions(D, plan, ctx=None):
    mode, focal = D["mode"], plan["focal"]
    genus = f"*{D['g'].loc[D['ing'][0], 'species'].split()[0]}*" if D["ing"] else "*Genus*"
    fl = label_md(D, focal[0], novel_style=True) if focal else ""
    og = label_md(D, D["og"][0]) if D["og"] else ""
    cx = ", cAAI" if D.get("caai") is not None else ""
    c1 = ("16S rRNA gene and genome sequence features of the strains analysed",
          ["\\*Quality analysis (CheckM) as reported by NCBI for public assemblies, including already deposited genomes of this "
           "study [checkm]; for genomes not yet deposited, values from the genome quality control (CheckM2 or bac120 marker "
           "estimate). Genes and CDSs from the NCBI Prokaryotic Genome Annotation Pipeline (PGAP) annotation of each assembly; "
           "(RefSeq), counts from the PGAP annotation of the paired RefSeq assembly when the GenBank assembly is not annotated; † CDSs predicted with Prodigal (genome not yet "
           "annotated by PGAP); ‡ value from the genome quality control of this study (not reported by NCBI). n.d., not "
           "determined; pending, accession number to be assigned after deposition in GenBank."])
    if mode == "novel":
        c2 = f"Differential characteristics of strain {fl} and the type strains of the nearest recognized species of the genus {genus}"
        c3 = f"Differential chemotaxonomic characteristics of strain {fl} in comparison with the closely related type strains"
        c4 = (f"Overall genome relatedness (dDDH, ANI, AAI{cx}; %) of strain {fl} with the type strains of {genus} species"
              + (" and the other strains of this study" if len(D["gt"][D["gt"].role == "user"]) > 1 else ""))
    elif mode == "reclass":
        c2 = f"Differential characteristics of the type strains of the species of the genus {genus} studied"
        c3 = "Chemotaxonomic characteristics of the type strains studied"
        c4 = (f"Overall genome relatedness (dDDH, ANI, AAI{cx}; %) between the type strains studied and their closest relatives in "
              f"the genus {genus}; the first rows give the values between the type strains proposed for reclassification"
              + ("; the non-type strains of this study follow" if len(D["gt"][D["gt"].role == "user"]) else ""))
    else:
        c2 = f"Characteristics of the type strains of the genus {genus} studied"
        c3 = "Chemotaxonomic characteristics of the type strains studied"
        c4 = f"Overall genome relatedness (dDDH, ANI, AAI{cx}; %) of strain {fl} with the type strains of {genus} species"
    n2 = ("Data for the reference type strains were extracted automatically from the original species descriptions "
          "(reference given after each name) [VERIFY against the original articles]; data for the strain(s) of this "
          "study are to be completed. +, positive; −, negative; w, weakly positive; v, variable; ND, no data available. "
          "G+C contents were calculated from the genome sequences.")
    n3 = ("Data for the reference type strains were extracted automatically from the original species descriptions "
          "[VERIFY against the original articles]. ND, no data available.")
    n4 = ["\\* dDDH from GGDC formula d4, which does not depend on genome length and is therefore suited to draft genomes.",
          (f"\\*\\* {og} was used as an outgroup." if og else ""),
          ("† ANIb value (BLASTN; Goris et al. 2007), computed for genome pairs below the detection limit of "
           f"{'skani' if (ctx is not None and ani_tool_used(ctx) == 'skani') else 'FastANI'}." if D.get("anib") else
           "<75, ANI below the detection limit of FastANI (distantly related genomes).")]
    if D.get("caai") is not None:
        n4.append("‡ cAAI, core-proteome average amino acid identity computed over the concatenated alignment of the single-copy "
                  "core proteins used for the core-genome phylogeny (Kuzmanović et al. 2022).")
    if not D["ddh"]:
        n4.append("n.d., not determined (TYGS results not yet imported) [TO BE COMPLETED: dDDH values from TYGS].")
    return dict(c1=c1, c2=(c2, [n2]), c3=(c3, [n3]), c4=(c4, [x for x in n4 if x]))


def step_tables(ctx):
    D = taxo_data(ctx)
    gt = D["gt"]
    out = ctx.d["tab"]
    plan = table_plan(ctx, D)
    cap = table_captions(D, plan, ctx)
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
    try:  # D-57 : tableau Word des caractères phénotypiques, prêt pour la rédaction
        dp = Document(str(Path(__file__).with_name("ijsem_template.docx"))) if Path(__file__).with_name("ijsem_template.docx").exists() else Document()
        dp.core_properties.author = ""
        dp.add_paragraph(f"Phenotypic characteristics — {ctx.name}", style="Heading 1")
        docx_table(dp, 1, cap["c2"][0], None, h2, b2, notes=cap["c2"][1])
        docx_table(dp, 2, cap["c3"][0], None, h3, b3, notes=cap["c3"][1])
        if plan.get("t_phys_all"):
            hp, bp = plan["t_phys_all"]
            docx_table(dp, 3, "Physiological and biochemical characteristics of the strains compared (all tests reported in the "
                       "original and emended species descriptions, completed with the model articles)", None, hp, bp,
                       notes=["+, positive; −, negative; w, weakly positive; v, variable; ND, no data. Values were text-mined from "
                              "the species descriptions and the model articles and must be checked against them."])
        dp.save(out / "Phenotypic_characteristics.docx")
        log.info("[Tableaux] Tableau Word des caractères phénotypiques -> 07_Tableaux/Phenotypic_characteristics.docx")
    except Exception as e:
        log.warning(f"[Tableaux] tableau Word des caractères phénotypiques non créé : {e}")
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
        if plan.get("t_phys_all"):
            xlsx_table(xw, "All physiological traits", None, *plan["t_phys_all"])
        ph = D.get("phys")
        if ph is not None and len(ph):
            refs = ph[ph["Species"].isin([D["g"].loc[i, "species"] for i in plan["cmp_cols"]])]
            refs = refs[["Species", "Reference"]].drop_duplicates()
            refs.to_excel(xw, sheet_name="References", index=False)
            pd.DataFrame({"Note": ["+, positive; −, negative; w, weakly positive; v, variable; ND, no data in the original "
                                   "(or emended) description. Values were text-mined from the species descriptions and MUST "
                                   "be checked against the articles listed in the sheet References."]}).to_excel(xw, sheet_name="README", index=False)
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

def _major(vs):
    m = re.match(r"\s*(\d+)", str(vs or ""))
    return int(m.group(1)) if m else 0


def iq_key(version):
    """Référence d'IQ-TREE qui correspond à la version utilisée (D-86)."""
    return "iqtree3" if _major(version) >= 3 else "iqtree2"


def raxml_keys(version):
    return ("raxmlng", "raxmlng2") if _major(version) >= 2 else ("raxmlng",)


def easycgtree_versions(ctx):
    """Versions des programmes fournis avec EasyCGTree (utilisés pour l'arbre du core génome, pas ceux de l'environnement)."""
    d = Path(ctx.cfg.get("easycgtree_dir", "tools/EasyCGTree")).expanduser() / "bin"
    out = {}
    for name, cmd in (("IQ-TREE", ["iqtree2", "--version"]), ("Prodigal", ["prodigal", "-v"]), ("HMMER", ["hmmsearch", "-h"]),
                      ("MUSCLE", ["muscle5", "-version"]), ("trimAl", ["trimal", "--version"]), ("FastTree", ["FastTreeMP"])):
        b = d / cmd[0]
        if b.exists():
            out[name] = re.sub(r"\.(linux|osx|win)\w*$", "", tool_version([str(b)] + cmd[1:]))
    return out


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
        "skani": tool_version(["skani", "--version"]) if which("skani") else pipv("pyskani"),
        "BLAST+": tool_version(["blastn", "-version"]),
        "DIAMOND": tool_version(["diamond", "version"]),
        "MUSCLE": re.sub(r"\.(linux|osx|win)\w*$", "", tool_version(["muscle", "-version"])),
        "IQ-TREE": tool_version([which("iqtree3", "iqtree", "iqtree2") or "iqtree", "--version"]),
        "RapidNJ": "2.3.2",
        "RAxML-NG": tool_version(["raxml-ng", "--version"]) if which("raxml-ng") else "?",
        "FastME": tool_version(["fastme", "--version"]) if which("fastme") else "?",
        "MPBoot": tool_version([which("mpboot", "mpboot-avx") or "mpboot", "-h"]),
        "barrnap": tool_version(["barrnap", "--version"]),
        "EasyCGTree": "4.2",
        "Prodigal": tool_version(["prodigal", "-v"]),
        "HMMER": tool_version(["hmmsearch", "-h"]),
        "trimAl": tool_version(["trimal", "--version"]),
        "FastTree": tool_version([which("FastTree", "fasttree") or "FastTree"]),
        "PHYLIP": (lambda o: (re.search(r"version (3\.\d+)", o) or re.search(r"(3\.\d{2,3})", o) or [None, "3.697"])[1])(
            subprocess.run(["bash", "-c", "echo Y | dnapars 2>&1 | head -5"], capture_output=True, text=True, timeout=20).stdout
            if which("dnapars") else ""),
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
        *([("Genome quality", "CheckM2 / NCBI CheckM / bac120 marker estimate (HMMER)", v.get("HMMER", "?"),
            f"completeness ≥{qc_th(ctx, 'completeness_min'):g}%, contamination ≤{qc_th(ctx, 'contamination_max'):g}%; duplicate genomes flagged",
            "mimag", "qc")] if ctx.p("qc", "qc_genomes.json").exists() else []),
        (("ANI", "skani", v.get("skani", "?"), "default parameters; ANI reliable above ~82%", "skani", "ani")
         if ani_tool_used(ctx) == "skani" else
         ("ANI", "FastANI", v.get("FastANI", "?"), "k-mer 16; fragment length 3000 bp; minimum fraction 0.2; reciprocal values averaged", "fastani", "ani")),
        *([("ANIb (pairs below the ANI tool's detection limit)", "BLAST+ blastn", v.get("BLAST+", "?"),
            "1,020-nt fragments; -xdrop_gap_final 150, -penalty -1, -reward 1; hits ≥30% identity over ≥70% of the fragment",
            "goris2007", "ani")] if anib_pairs(ctx) else []),
        *([("POCPu (genus delineation)", "DIAMOND blastp --very-sensitive", v.get("DIAMOND", "?"),
            "e-value <1e-5; identity >40%; alignment >50% of the query protein; unique matches only", "pocpu", "pocp")]
          if (pocp_load(ctx).get("queries") or {}) else []),
        *([("AAI (estimation)", "FastAAI", v.get("FastAAI", "?"), "universal single-copy protein tetramers", "fastaai", "ani")]
          if aai_tool_used(ctx) != "exact" else []),
        ("AAI (exact, values > 90%)", "DIAMOND (reciprocal best hits)", v.get("DIAMOND", "?"), "blastp; identity ≥30%; alignment ≥70% of the shorter protein", "diamond", "ani"),
        ("Gene prediction for AAI/core genome", "Prodigal", v.get("Prodigal", "?"), "default (single genome mode)", "prodigal", "ani"),
        ("ANI/AAI heatmap", "SciPy + Matplotlib", f"{v.get('SciPy', '?')} / {v.get('Matplotlib', '?')}", "hierarchical clustering: average linkage, Euclidean distance on ANI profiles", "scipy", "ani"),
        ("16S alignment", "MUSCLE", v.get("MUSCLE", "?"), "-align (default)", "muscle5", "trees16s"),
        (lambda M: ("16S ML tree", {"iqtree": "IQ-TREE" + (" + ModelFinder" if M["model"].lower() in ("auto", "mfp", "") else ""),
                                    "raxml": "RAxML-NG", "fasttree": "FastTree"}[M["app"]],
                    v.get({"iqtree": "IQ-TREE", "raxml": "RAxML-NG", "fasttree": "FastTree"}[M["app"]], "?"),
                    f"model {M.get('model_used') or M['model']}; " + ({"ufboot": f"UFBoot2 {bs} + SH-aLRT {bs} replicates",
                                                                      "bootstrap": f"{bs} standard bootstrap replicates",
                                                                      "shlike": "SH-like local supports"}[M["support"]]),
                    {"iqtree": iq_key(v.get("IQ-TREE")), "raxml": raxml_keys(v.get("RAxML-NG"))[-1], "fasttree": "fasttree2"}[M["app"]], "trees16s"))(tree16_saved(ctx)),
        (lambda M: ("16S NJ tree", "FastME" if M.get("nj_app") == "fastme" else "RapidNJ",
                    v.get("FastME" if M.get("nj_app") == "fastme" else "RapidNJ", "?"),
                    f"{'BIONJ' if M.get('nj_method') == 'bionj' else 'NJ'}; {NJ_MODEL_TXT.get(M['nj'], NJ_MODEL_TXT['kimura'])[0]} distances; {bs} bootstrap replicates",
                    "fastme" if M.get("nj_app") == "fastme" else "rapidnj", "trees16s"))(tree16_saved(ctx)),
        (lambda M: ("16S MP tree", "PHYLIP DNAPARS + SEQBOOT + CONSENSE" if M.get("mp_app") == "phylip" else "MPBoot",
                    v.get("PHYLIP", "3.697") if M.get("mp_app") == "phylip" else v.get("MPBoot", "?"),
                    f"{bs} bootstrap data sets; majority-rule consensus" if M.get("mp_app") == "phylip" else f"-bb {bs} (bootstrap approximation)",
                    "phylip" if M.get("mp_app") == "phylip" else "mpboot", "trees16s"))(tree16_saved(ctx)),
        ("Core-genome phylogeny", "EasyCGTree", v.get("EasyCGTree", "?"),
         (lambda c: f"marker set {c['hmm']}; {CORE_APPROACH[c['tree']]}; {CORE_APP[c['tree_app']]}; trimAl {c['trim']}; "
                    f"{c.get('n_genes') or '?'} core genes")(core_saved(ctx)), "easycgtree", "coretree"),
        ("Core-gene detection", "HMMER (hmmsearch)", v.get("HMMER", "?"), f"{core_saved(ctx)['hmm']} profile HMMs; e-value 1e-10; gene and genome cut-offs 0.8", "hmmer", "coretree"),
        ("Alignment trimming", "trimAl", v.get("trimAl", "?"), f"{core_saved(ctx)['trim']} mode", "trimal", "coretree"),
        ((lambda c: ("Core-genome ML tree", "FastTree", v.get("FastTree", "?"), "JTT+CAT; SH-like local supports", "fasttree2", "coretree")
          if c["tree_app"] == "fasttree" else
          ("Core-genome ML tree", "IQ-TREE (called by EasyCGTree)", easycgtree_versions(ctx).get("IQ-TREE", "?"), f"ModelFinder; UFBoot2 {bs}; SH-aLRT {bs}",
           iq_key(easycgtree_versions(ctx).get("IQ-TREE")), "coretree"))(core_saved(ctx))),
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


def methods_not_included_sentence(ctx, G):
    NI = not_included_table(ctx)
    if not len(NI) and not ctx.p("infos", "genomes_remplaces.tsv").exists():
        return f"A type-strain genome was available for every species of the genus {G}."
    if not len(NI):
        NI = pd.DataFrame(columns=["Species", "Type strain", "Assembly", "Reason", "Detail"])
    miss = NI[NI["Assembly"] == "—"]
    man = NI[NI["Reason"].str.contains("manual inspection|authors", case=False)]
    bits = []
    # génomes écartés après comparaison du 16S déposé (Sanger) de la souche type avec les copies du génome (D-85)
    ex = excluded_load(ctx)
    ex16 = ex[ex["reason"].astype(str).str.startswith("16S")] if len(ex) else ex
    rep_f = ctx.p("infos", "genomes_remplaces.tsv")
    if rep_f.exists():   # génomes remplacés par un autre génome de la souche type (D-90)
        RP = pd.read_csv(rep_f, sep="\t", dtype=str).fillna("")
        if len(RP):
            det = [f"{md_species(r['species'])} ({r['old_assembly']}: {r['old_problem']}; replaced by {r['new_assembly']}, "
                   f"{r['new_identity']}% identity with {r['deposit']})" for _, r in RP.iterrows()]
            bits.append("only type-strain assemblies whose 16S rRNA gene copies matched the 16S rRNA gene sequence deposited for "
                        "the type strain (Sanger sequencing) were retained; when the first assembly failed this check, the other "
                        "type-strain assemblies available in NCBI were tested in turn and the first one that passed was used: "
                        + andjoin(det))
    exv = ex16[ex16["reason"].astype(str).str.contains("could not be verified")] if len(ex16) else ex16
    if len(exv):
        bits.append(f"the assembl{'ies' if len(exv) > 1 else 'y'} of "
                    + andjoin([f"{md_species(r['species'])} {strain_T(r.get('strain', ''))} ({r.get('assembly', '')})" for _, r in exv.iterrows()])
                    + f" contained only short 16S rRNA gene fragments that could not be compared with the deposited sequence, and no "
                      f"other type-strain assembly passed the check; {'they were' if len(exv) > 1 else 'it was'} therefore excluded "
                      f"from the genome-based analyses (Table ⟦ST:s16⟧)")
        miss = miss[~miss["Species"].isin(set(exv["species"]))]
        man = man[~man["Species"].isin(set(exv["species"]))]
        ex16 = ex16[~ex16.index.isin(exv.index)]
    if len(ex16):
        _, thr = exclude_16S_settings(ctx)
        det = []
        for _, r in ex16.iterrows():
            m = re.search(r"best identity ([\d.]+)% between (\S+)", str(r.get("detail", "")))
            det.append(f"{md_species(r['species'])} {strain_T(r.get('strain', ''))} ({r.get('assembly', '')}"
                       + (f"; {m.group(1)}% identity with the deposited sequence {m.group(2)}" if m else "") + ")")
        bits.append(f"the 16S rRNA gene sequences deposited for the type strains (obtained by Sanger sequencing) were compared with "
                    f"the 16S rRNA gene copies extracted from the corresponding genome assemblies; the assembl{'ies' if len(ex16) > 1 else 'y'} of "
                    + andjoin(det) + f", whose 16S rRNA gene copies shared less than {thr:g}% identity with the deposited sequence, "
                    f"{'were' if len(ex16) > 1 else 'was'} considered not to correspond to the type strain and {'were' if len(ex16) > 1 else 'was'} "
                    f"excluded from the genome-based analyses (Table ⟦ST:s16⟧)")
        miss = miss[~miss["Species"].isin(set(ex16["species"]))]
        man = man[~man["Species"].isin(set(ex16["species"]))]
    if len(miss):
        bits.append(f"no type-strain genome assembly was available for {andjoin([md_species(x) for x in miss['Species']])}")
    if len(man):
        bits.append(f"the assembly of {andjoin([md_species(x) for x in man['Species']])} was not used "
                    f"{tbc('reason, e.g. duplicate of another strain, contamination, wrong strain')}")
    if not bits:
        return "Species without a usable genome are listed in Table ⟦ST:notincl⟧."
    if len(bits) == 1 and bits[0].startswith("only type-strain assemblies"):
        return bits[0][0].upper() + bits[0][1:] + " (Table ⟦ST:s16⟧)."
    t = "; ".join(bits)
    focal_mode = ctx.p("infos", "especes_focales.txt").exists() and ctx.p("infos", "especes_focales.txt").read_text().strip()
    return (t[0].upper() + t[1:] + (". These species could not be included in the genome-based comparisons (Table ⟦ST:notincl⟧)."
            if focal_mode else ". These species were kept in the 16S rRNA gene phylogeny whenever a deposited sequence "
            "was available, but could not be included in the genome-based comparisons (Table ⟦ST:notincl⟧)."))


def other_strains_sentence(ctx, D, r, date):
    """D-43 : sans souche de l'utilisateur dans la paire à reclasser, dire si NCBI contient d'autres génomes des deux espèces."""
    grp = next((c for c in D.get("clusters", []) if r["senior"] in c and r["junior"] in c), [r["senior"], r["junior"]])
    if any(str(x).startswith("USER_") for x in grp):
        return ""
    g = D["g"]
    sps = [g.loc[r["senior"], "species"], g.loc[r["junior"], "species"]]
    counts = {sp_: ncbi_other_genomes(ctx, sp_) for sp_ in sps}
    if any(v is None for v in counts.values()):
        return (f"No strain other than the type strains was included for {andjoin([md_species(x) for x in sps])} "
                f"{tbc('check NCBI for other genome assemblies of these species')}.")
    extra = {k: max(0, v - 1) for k, v in counts.items()}
    if not any(extra.values()):
        return (f"Apart from those of the type strains, no genome assemblies of {andjoin([md_species(x) for x in sps])} were "
                f"available in NCBI (accessed {date}), so the comparison rests on the type strains alone.")
    bits = [f"{n} additional assembl{'y' if n == 1 else 'ies'} of {md_species(k)}" for k, n in extra.items() if n]
    return (f"Besides the type-strain genomes, NCBI held {andjoin(bits)} (accessed {date}); "
            f"{tbc('consider adding these strains to confirm that the two species form a single genomic group')}.")


def smash_results_text(D, SMASH, short, rb):
    g = D["g"]
    parts = []
    for gid, r in SMASH.items():
        regs = r.get("regions", [])
        types = defaultdict(int)
        for reg in regs:
            for t_ in [x.strip() for x in re.split(r"[,;]", reg["Type"]) if x.strip()]:
                types[t_] += 1
        top = ", ".join(f"{t} ({n})" for t, n in sorted(types.items(), key=lambda t: -t[1])[:4])
        nm = short(gid) if gid in g.index else gid
        parts.append(f"{nm} harboured {len(regs)} region{'s' if len(regs) != 1 else ''}" + (f", mainly {top}" if top else ""))
    known = []
    for gid, r in SMASH.items():
        for reg in r.get("regions", []):
            sim = str(reg.get("Similarity", ""))
            if reg.get("Most similar known cluster") and (sim.lower() == "high" or (sim.endswith("%") and float(sim[:-1] or 0) >= 70)):
                known.append(f"{reg['Most similar known cluster']} ({short(gid) if gid in g.index else gid}, {reg['Type']})")
    txt = ("According to antiSMASH, " + "; ".join(parts) + " (Tables ⟦ST:smash⟧ and ⟦ST:smashpa⟧; Fig. ⟦SF:smash⟧).")
    if known:
        txt += f" Regions with high similarity to characterised clusters of the MIBiG database included {andjoin(list(dict.fromkeys(known))[:6])}."
    else:
        txt += " None of the regions showed high similarity to a characterised MIBiG cluster, which suggests potentially novel metabolites."
    return txt + " " + tbc("compare the BGC repertoires with those reported in recent descriptions of species of the genus")


def osmo_results_text(OSMO, mode, rb):
    oc = [c for c in OSMO.columns if c not in ("Category", "Gene", "Product", "Profile")]
    if not oc:
        return ""
    cats = list(dict.fromkeys(OSMO["Category"]))
    present_all, diff = [], []
    for _, r in OSMO.iterrows():
        vals = [int(r[c]) for c in oc]
        if all(v > 0 for v in vals):
            present_all.append(r["Gene"])
        elif any(v > 0 for v in vals):
            who = [c for c in oc if int(r[c]) > 0]
            diff.append(f"*{r['Gene']}*" + f" ({andjoin([md_species(' '.join(w.split()[:2])) for w in who])} only)")
    by_cat = []
    for c in cats:
        sub_ = OSMO[OSMO["Category"] == c]
        hit = [x for x in sub_["Gene"] if all(int(sub_.loc[sub_["Gene"] == x, k].iloc[0]) > 0 for k in oc)]
        if hit:
            by_cat.append(f"{c.lower()} ({', '.join('*' + h + '*' if re.match(r'^[a-z]{3}[A-Z]$', h) else h for h in hit)})")
    txt = ("All genomes compared encoded genes for " + andjoin(by_cat) if by_cat else "No osmoadaptation gene was shared by all genomes") 
    txt += " (Table ⟦ST:osmo⟧)."
    if diff:
        txt += " Differences in gene content concerned " + andjoin(diff[:8]) + "."
        if mode == "reclass":
            txt += " " + tbc("discuss whether these differences are consistent with the salt requirements reported in the original descriptions")
    else:
        txt += (" The two genomes shared the same osmoadaptation gene set, so the differing salt requirements reported in the "
                "original descriptions are not reflected in their gene content." if mode == "reclass" and len(oc) == 2 else
                " The genomes did not differ in the presence of these genes.")
    return txt


# =====================================================================
#  v1.14 : rédaction (règles, sans IA) — introduction, historique des espèces, abstract (D-50, D-51)
# =====================================================================

def _consensus(D, col, min_frac=0.6):
    lit = D["lit"]
    if not len(lit):
        return None, []
    lit = lit[lit.index.isin(D["g"].loc[D["ing"], "species"])]
    cnt, keys, n = defaultdict(int), defaultdict(list), 0
    for sp_, r in lit.iterrows():
        v = str(r.get(col, "")).strip().lower()
        if not v:
            continue
        n += 1
        cnt[v] += 1
        keys[v].append(D["desc"].get(sp_, ""))
    if not n:
        return None, []
    v, c = max(cnt.items(), key=lambda kv: kv[1])
    return (v, sorted({k for k in keys[v] if k})) if c / n >= min_frac else (None, [])


GENUS_THEMES = [  # (motif dans titres/résumés, formulation) — thèmes d'intérêt du genre, cités d'après les articles
    (r"halophil|halotoleran|hypersaline|saline|salt", "tolerate or require high salt concentrations"),
    (r"thermophil|hot spring|thermotoleran", "grow at elevated temperatures"),
    (r"psychro|cold[- ]adapted|antarctic|arctic|glacier", "are adapted to cold environments"),
    (r"antibiotic|antimicrobial|antibacterial|antifungal|bioactive|secondary metabolite|biosynthetic gene cluster", "produce bioactive secondary metabolites"),
    (r"amylase|cellulase|xylanase|protease|lipase|chitinase|extracellular enzyme", "produce extracellular hydrolytic enzymes"),
    (r"plant growth|rhizosphere|endophyt|phytohormone|nitrogen fixation|siderophore", "interact with plants"),
    (r"degrad|bioremediation|hydrocarbon|pesticide|pollut|xenobiotic", "degrade pollutants or xenobiotic compounds"),
    (r"pathogen|clinical|infection|patient|hospital", "have been recovered from clinical sources"),
    (r"gut|intestin|insect|animal host|symbio", "are associated with animal hosts"),
]


def genus_interest_paragraph(D, rb, G):
    """Paragraphe d'introduction sur l'intérêt du genre et sa dynamique taxonomique, tiré des titres et résumés des
    articles du genre (bibliographie) et des années de description des espèces ; chaque affirmation est citée (D-72)."""
    bib = D.get("bib")
    out = []
    if bib is not None and len(bib):
        txts = {k: (str(r.get("title", "")) + " " + str(r.get("abstract", ""))).lower() for k, r in bib.iterrows()}
        found = []
        for pat, phrase in GENUS_THEMES:
            ks = [k for k, t in txts.items() if re.search(pat, t)]
            if len(ks) >= 2 or (ks and len(txts) <= 4):
                found.append((len(ks), phrase, ks[:4]))
        found.sort(key=lambda x: -x[0])
        if found:
            bits = [f"{ph} {rb.cite(*ks)}" for _, ph, ks in found[:4]]
            out.append(f"Several members of the genus {G} " + andjoin(bits) + ".")
    gt = D["gt"]
    yrs = pd.to_numeric(gt.loc[gt.role == "ingroup", "year"], errors="coerce") if "year" in gt else pd.Series(dtype=float)
    if len(yrs.dropna()) >= 3:
        this = dt.date.today().year
        recent = gt.loc[(gt.role == "ingroup") & (yrs >= this - 5)]
        if len(recent):
            names = [md_species(x) for x in recent["species"].tolist()[:4]]
            keys = [D["desc"].get(x, "") for x in recent["species"]]
            out.append(("The genus has expanded rapidly in recent years: " if len(recent) >= 4 else "")
                       + (f"{len(recent)} of its species with genome sequences were described since {this - 5}, including "
                          if len(recent) >= 4 else f"Species described since {this - 5} include ") + andjoin(names)
                       + (f" {rb.cite(*[k for k in keys if k][:4])}" if any(keys) else "") + ".")
    return " ".join(out)


def genus_traits_sentence(D, rb, G):
    """Caractères du genre (consensus des descriptions originales) et plage de G+C des génomes des souches types."""
    bits, keys = [], []
    gram, k1 = _consensus(D, "Gram stain")
    if gram:
        g_ = "Gram-stain-positive" if "pos" in gram else ("Gram-stain-negative" if "neg" in gram else f"Gram-stain-{gram}")
        bits.append(g_)
        keys += k1
    oxy, k2 = _consensus(D, "Oxygen requirement")
    if oxy:
        bits.append(oxy.replace("strictly ", "strictly ").strip())
        keys += k2
    mot, k3 = _consensus(D, "Motility")
    if mot:
        bits.append("non-motile" if re.search(r"non|not|−|-", mot) else "motile")
        keys += k3
    morph, k4 = _consensus(D, "Cell morphology")
    gt = D["gt"]
    gc = pd.to_numeric(gt.loc[gt.role == "ingroup", "gc"], errors="coerce").dropna()
    out = ""
    mtxt = ""
    if morph:
        ml = morph.lower()
        mtxt = ("that form branched mycelium" if "mycel" in ml else "with rod-shaped cells" if "rod" in ml else
                "with coccoid cells" if "cocc" in ml else "with filamentous cells" if "filament" in ml else "")
    if bits or mtxt:
        out = (f"Members of the genus {G} are " + ", ".join(bits) + (" " if bits else "")
               + (f"bacteria {mtxt}" if mtxt else "bacteria") + f" {rb.cite(*sorted(set(keys + (k4 if mtxt else []))))}".rstrip())
        if len(gc) >= 2:
            out += f", and the genomic DNA G+C contents of the type strains range from {fnum(gc.min(), 1)} to {fnum(gc.max(), 1)} mol%"
        out += ". "
    elif len(gc) >= 2:
        out = f"The genomic DNA G+C contents of the type strains of {G} range from {fnum(gc.min(), 1)} to {fnum(gc.max(), 1)} mol%. "
    return out


def _bib_row(D, key):
    bib = D.get("bib")
    if bib is None or not key or key not in bib.index:
        return {}
    r = bib.loc[key]
    return r.to_dict() if hasattr(r, "to_dict") else {}


def _desc_text(ctx, D, sp_):
    """Texte disponible de la description originale d'une espèce : texte intégral (PDF en accès libre) et/ou résumé."""
    key = D["desc"].get(sp_, "")
    r = _bib_row(D, key)
    full_txt = ""
    pdf = str(r.get("pdf", "") or "")
    if pdf:
        t_ = ctx.p("articles", "text", Path(pdf).stem + ".txt")
        if t_.exists():
            full_txt = t_.read_text(errors="ignore")
    return full_txt, str(r.get("abstract", "") or ""), r


def reclass_history_paragraph(ctx, D, r, rb, full, short):
    """Historique de la paire à reclasser (D-51) : qui a décrit chaque espèce, quand, à partir de quelle souche et de
    quelle origine, et pourquoi les deux espèces n'avaient pas été comparées."""
    g = D["g"]
    a, b = r["senior"], r["junior"]
    sa, sb = g.loc[a, "species"], g.loc[b, "species"]
    out = []
    for i, sp_ in ((a, sa), (b, sb)):
        k = D["desc"].get(sp_, "")
        src = D["lit"].loc[sp_, "Isolation source"] if (len(D["lit"]) and sp_ in D["lit"].index) else ""
        src = re.split(r",|;|\(|\s+designated\b|\s+strain\b", str(src))[0].strip()
        if len(src) > 70:
            src = src[:70].rsplit(" ", 1)[0]
        out.append(f"{full(i)} was described on the basis of strain {Tm(g.loc[i, 'strain2'])}"
                   + (f", isolated from {src}" if src else "") + (f" {rb.cite(k)}" if k else f" {tbc('reference')}") + ".")
    ya, yb = str(r.get("year_senior", "") or g.loc[a].get("year", "")), str(r.get("year_junior", "") or g.loc[b].get("year", ""))
    ft_b, ab_b, rb_b = _desc_text(ctx, D, sb)
    ra_ = _bib_row(D, D["desc"].get(sa, ""))
    au_a = set(str(ra_.get("authors", "")).split(";")[:3])
    au_b = set(str(rb_b.get("authors", "")).split(";")[:3])
    diff_groups = bool(au_a and au_b and not (au_a & au_b) and all(au_a) and all(au_b))
    ep_a = sa.split()[-1]
    if ya and ya == yb and ya != "9999":
        out.append(f"Both species were proposed in {ya}" + (" by different research groups" if diff_groups else "")
                   + ", so neither description could include the other species as a reference.")
    elif ft_b:
        if re.search(rf"\b{re.escape(ep_a)}\b", ft_b, re.I):
            out.append(f"Although {md_abbr(sa)} was considered in the description of {md_abbr(sb)}, the two species were "
                       f"separated on the basis of {tbc('criteria used at the time, e.g. 16S rRNA gene similarity, wet-lab DDH, phenotype')}"
                       f", before genome-based indices were routinely used.")
        else:
            out.append(f"The description of {md_abbr(sb)} ({yb}) did not include {md_abbr(sa)} ({ya}) among the reference strains, "
                       f"so the two type strains had never been compared directly.")
    else:
        out.append(f"{tbc(f'explain why {sb} and {sa} were not compared when {sb} was described (check the original article)')}.")
    return " ".join(out)


def reclass_history_short(D):
    g = D["g"]
    bits = []
    for r in D["reclass"]:
        ya, yb = str(r.get("year_senior", "")), str(r.get("year_junior", ""))
        if ya and yb and "9999" not in (ya, yb):
            bits.append(f"{md_abbr(g.loc[r['senior'], 'species'])} ({ya}) and {md_abbr(g.loc[r['junior'], 'species'])} ({yb})")
    if not bits or len(bits) > 2:
        return ""
    return f"The type strains of {andjoin(bits)}, described separately, had not been compared with genome-based methods. "


def reclass_tree_sentence(ctx, D):
    """Phrase de l'abstract sur la phylogénie, fondée sur les arbres réellement obtenus (pas d'affirmation par défaut)."""
    trees = tree_files(ctx)
    og = D["og"][0] if D["og"] else None
    ok, ko = [], []
    for k_, lab in (("ML", "16S rRNA gene"), ("core", "core-genome")):
        tf = trees.get(k_)
        if tf is None or not Path(tf).exists():
            continue
        res = []
        for r in D["reclass"]:  # paire seule, ou grappe entière quand une espèce a plusieurs synonymes
            grp = next((c for c in D.get("clusters", []) if r["senior"] in c and r["junior"] in c), [r["senior"], r["junior"]])
            try:
                t = Phylo.read(tf, "newick")
                if og and og in {c.name for c in t.get_terminals()}:
                    t.root_with_outgroup(og)
                names = {c.name for c in t.common_ancestor(*grp).get_terminals()}
                res.append(names == set(grp))
            except Exception:
                res.append(None)
        if res and all(x is True for x in res):
            ok.append(lab)
        elif any(x is False for x in res):
            ko.append(lab)
    many = len(D["reclass"]) > 1
    if many:
        return (f"Each pair formed a single clade in the {andjoin(ok)} tree{'s' if len(ok) > 1 else ''}. " if ok and not ko else
                (f"The pairs did not all form exclusive clades in the {andjoin(ko)} tree{'s' if len(ko) > 1 else ''} {tbc('discuss')}. " if ko else ""))
    if ok and not ko:
        return f"The two type strains formed a single clade in the {andjoin(ok)} trees. "
    if ok and ko:
        return f"They formed a single clade in the {andjoin(ok)} tree, but not in the {andjoin(ko)} tree. "
    if ko:
        return f"They did not form an exclusive clade in the {andjoin(ko)} tree{'s' if len(ko) > 1 else ''} {tbc('discuss')}. "
    return ""


# =====================================================================
#  v1.14 : caractères phénotypiques complétés à partir des articles modèles (D-56)
# =====================================================================

def model_pdfs(ctx):
    mdir = Path(str(ctx.cfg.get("model_articles_dir", "modeles_articles") or "modeles_articles")).expanduser()
    return sorted(mdir.glob("*.pdf")) if mdir.exists() else []


def fill_traits_from_models(ctx, lit, phys, species):
    """Les caractères viennent d'abord des articles de description des espèces ; les cases vides sont complétées avec les
    articles modèles qui décrivent (ou émendent) ces mêmes espèces. La source est indiquée dans « Text used »."""
    pdfs = model_pdfs(ctx)
    if not pdfs or not species:
        return lit, phys
    tdir = ctx.p("articles", "text_models")
    tdir.mkdir(exist_ok=True)
    added = 0
    for f in pdfs:
        txt = pdf_text(f, tdir / (f.stem + ".txt"))
        if not txt:
            continue
        head = " ".join(txt[:3000].split())
        for sp_ in species:
            ep = sp_.split()[-1]
            g_ = sp_.split()[0]
            pat = rf"({re.escape(g_)}|{re.escape(g_[0])}\.)\s+{re.escape(ep)}"
            if not re.search(pat + r"(\s+sp\.\s*nov|\s+comb\.\s*nov)", head, re.I) and \
                    not re.search(r"emended description of (the species )?" + pat, txt, re.I):
                continue
            sec = description_section(txt, ep)
            if not sec:
                continue
            tr = extract_traits(sec, head[:300])
            if sp_ not in lit.index:
                lit.loc[sp_] = ""
            filled = []
            for k_, v_ in tr.items():
                if v_ and k_ in lit.columns and not str(lit.loc[sp_, k_]).strip():
                    lit.loc[sp_, k_] = v_
                    filled.append(k_)
            ph = extract_physiology(sec)
            have = set(phys.loc[phys["Species"] == sp_, "Characteristic"]) if len(phys) else set()
            new_rows = [{"Species": sp_, "Characteristic": k_, "Value": v_, "Reference": f"model article: {f.name}",
                         "Reference key": ""} for k_, v_ in ph.items() if k_ not in have]
            if new_rows:
                phys = pd.concat([phys, pd.DataFrame(new_rows)], ignore_index=True).fillna("")
            if filled or new_rows:
                if "Text used" in lit.columns:
                    lit.loc[sp_, "Text used"] = (str(lit.loc[sp_, "Text used"]) + " + model article").strip(" +")
                added += 1
                log.info(f"[Articles modèles] {sp_} : {len(filled)} caractère(s) et {len(new_rows)} test(s) complétés depuis {f.name}")
    if added:
        log.info(f"[Articles modèles] {added} espèce(s) complétée(s) à partir des articles modèles")
    return lit, phys


def cazy_results_text(CZC, CZF, mode):
    cols = list(CZC.columns)
    nm = lambda c: md_species(" ".join(c.split()[:2])) + (" " + Tm(" ".join(c.split()[2:])) if len(c.split()) > 2 else "")
    parts = []
    for c in cols:
        tot = int(CZC.loc["Total CAZyme genes", c]) if "Total CAZyme genes" in CZC.index else int(CZC[c].sum())
        cl = ", ".join(f"{k} ({int(CZC.loc[k, c])})" for k in ["GH", "GT", "CE", "PL", "AA", "CBM"] if k in CZC.index and int(CZC.loc[k, c]))
        parts.append(f"{nm(c)} encoded {tot} CAZyme genes ({cl})")
    txt = "According to run_dbcan, " + "; ".join(parts) + " (Tables ⟦ST:cazy⟧ and ⟦ST:cazypa⟧; Fig. ⟦SF:cazy⟧)."
    if len(cols) >= 2 and len(CZF):
        only = []
        for f in CZF.index:
            pres = [c for c in cols if int(CZF.loc[f, c]) > 0]
            if 0 < len(pres) < len(cols) and len(pres) == 1:
                only.append(f"{f} ({nm(pres[0])})")
        if only:
            txt += " Families found in a single genome included " + andjoin(only[:8]) + "."
        else:
            txt += " The genomes shared the same CAZyme families."
    return txt + " " + tbc("relate the CAZyme repertoire to the substrates used in the phenotypic tests and to the ecology of the strains")


def gtdb_results_text(ctx, D, short):
    nwk = ctx.p("fig", "FigS_GTDBTk_bac120.nwk")
    if not nwk.exists():
        return ""
    og = D["og"][0] if D["og"] else None
    out = []
    if D["reclass"]:
        for r in D["reclass"]:
            mono, sup = pair_clade(nwk, r["senior"], r["junior"], og)
            if mono is True:
                out.append(f"{short(r['senior'])} and {short(r['junior'])} formed an exclusive clade" + (f" (SH-like support {sup}%)" if sup else ""))
            elif mono is False:
                out.append(f"{short(r['senior'])} and {short(r['junior'])} did not form an exclusive clade")
    for u in D["novel"]:
        sc = sister_clade(nwk, u, og)
        if sc and sc[0]:
            out.append(f"strain {short(u)} clustered with {andjoin([short(x) for x in sc[0][:3]])}")
    if not out:
        return "The GTDB-Tk bac120 tree (Fig. ⟦SF:gtdb⟧) " + tbc("describe the topology and compare it with the EasyCGTree core-genome tree") + "."
    agree = None
    core = ctx.p("fig", "Fig4_core_genome_bac120.nwk")
    if D["reclass"] and core.exists():
        res = [pair_clade(nwk, r["senior"], r["junior"], og)[0] == pair_clade(core, r["senior"], r["junior"], og)[0] for r in D["reclass"]]
        agree = all(res)
    tail = ("" if agree is None else (", in agreement with the EasyCGTree core-genome tree (Fig. ⟦F:core⟧)" if agree else
            f", which differs from the EasyCGTree core-genome tree (Fig. ⟦F:core⟧) {tbc('discuss')}"))
    return "In the GTDB-Tk bac120 tree (Fig. ⟦SF:gtdb⟧), " + "; ".join(out) + tail + "."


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
    ml = ctx.p("rrna", "phylogenie_16S", "ML_16S.nwk")
    return {"ML": ml if ml.exists() else ctx.p("rrna", "phylogenie_16S", "ML_iqtree.treefile"),
            "NJ": ctx.p("rrna", "phylogenie_16S", "NJ_rapidnj.nwk"),
            "MP": ctx.p("rrna", "phylogenie_16S", "MP_mpboot.treefile"),
            "core": ctx.p("fig", "Fig4_core_genome_bac120.nwk"),
            "GBDP": ctx.p("fig", "Fig1_GBDP_TYGS.nwk")}


def genome_feature_counts(ctx, gid, fl):
    """Gènes prédits (Prodigal) et copies d'ARNr 16S (barrnap) de la souche étudiée ; le reste (PGAP) à compléter (D-71)."""
    parts = []
    try:
        faa = ctx.p("qc", "proteins", f"{gid}.faa")
        if faa.exists():
            n = sum(1 for l_ in open(faa) if l_.startswith(">"))
            parts.append(f"Prodigal predicted {n:,} protein-coding genes")
    except Exception:
        pass
    try:
        f16 = ctx.p("rrna", "extraites_des_genomes", f"{gid}_16S.fasta")
        if f16.exists():
            n16 = sum(1 for _ in SeqIO.parse(f16, "fasta"))
            parts.append(f"barrnap detected {n16} 16S rRNA gene cop{'ies' if n16 != 1 else 'y'}"
                         + (" (several of them partial, at contig ends)" if any(len(r.seq) < 1200 for r in SeqIO.parse(f16, "fasta")) else ""))
    except Exception:
        pass
    txt = (andjoin(parts)[0].upper() + andjoin(parts)[1:] + " in the genome of strain " + fl + ". ") if parts else ""
    return txt + tbc("numbers of genes, CDSs, pseudogenes, tRNA and ncRNA genes from the PGAP annotation")


def _chemo_query_result(ctx, gid):
    f = ctx.p("chemo", "chemotaxonomy_results.json") if "chemo" in ctx.d else None
    try:
        res = json.loads(f.read_text()) if f and f.exists() else {}
    except Exception:
        res = {}
    for q, R in (res.get("queries") or {}).items():
        return q, R, res
    return None, None, res


def novel_abstract_facts(ctx, D, f0, fl, G, short, clade_phrase, SMASH, CZC, OSMO):
    """Phrases du résumé tirées des résultats eux-mêmes : valeurs les plus élevées, position phylogénomique,
    chimiotaxonomie in silico, gènes de métabolites secondaires et CAZymes (D-71)."""
    out = []
    gt = D["gt"]
    try:
        c = closest_to(ctx, f0, gt)
    except Exception:
        c = None
    if c and not pd.isna(c["ANI"]):
        vals = [f"ANI {fnum(c['ANI'], 1)}%"] + ([f"AAI {fnum(c['AAI'], 1)}%"] if not pd.isna(c["AAI"]) else []) \
               + ([f"dDDH {c['dDDH_txt']}%"] if c["dDDH"] is not None else [])
        out.append(f"The highest values were obtained with {short(c['ref'])} ({', '.join(vals)}). ")
    try:
        cp = clade_phrase(f0)
        ph = [k for k in ("GBDP", "core") if k in cp]
        if ph:
            nb = [x for x in cp[ph[0]][0] if x in D["g"].index]
            if nb:
                lst = [short(x) for x in nb[:2]] + ([f"{len(nb) - 2} other type strain{'s' if len(nb) > 3 else ''}"] if len(nb) > 2 else [])
                out.append(f"In the {'whole-genome' if ph[0] == 'GBDP' else 'core-genome'} phylogeny, it formed a lineage with "
                           f"{andjoin(lst)}. ")
    except Exception:
        pass
    q, R, res = _chemo_query_result(ctx, f0)
    if R:
        nn = R["nearest"][0]
        out.append(f"In silico chemotaxonomy, based on the enzymes of the fatty acid, polar lipid, peptidoglycan and quinone "
                   f"pathways, placed the strain closest to the genus *{nn}*. ")
    extra = []
    if SMASH and f0 in SMASH:
        regs = SMASH[f0].get("regions", [])
        types = defaultdict(int)
        for r in regs:
            for t_ in re.split(r"[,;]", r["Type"]):
                if t_.strip():
                    types[t_.strip()] += 1
        top = [t for t, _ in sorted(types.items(), key=lambda x: -x[1])[:3]]
        extra.append(f"{len(regs)} biosynthetic gene cluster regions" + (f" (mainly {andjoin(top)})" if top else ""))
    if len(CZC):
        col = next((cc for cc in CZC.columns if D["g"].loc[f0, "label"] == cc or str(cc).startswith(str(D["g"].loc[f0, "species"]))), None) \
            if f0 in D["g"].index else None
        if col is not None and "Total CAZyme genes" in CZC.index:
            extra.append(f"{int(CZC.loc['Total CAZyme genes', col])} carbohydrate-active enzyme genes")
    if len(OSMO):
        oc = next((cc for cc in OSMO.columns if f0 in D["g"].index and str(cc).startswith(str(D["g"].loc[f0, "species"]))), None)
        if oc is not None:
            ect = OSMO[(OSMO["Gene"].astype(str).str.match(r"^ect[ABC]$")) & (pd.to_numeric(OSMO[oc], errors="coerce") > 0)]
            if len(ect) >= 3:
                extra.append("the ectoine biosynthesis genes *ectABC*")
    if extra:
        out.append("Its genome encodes " + andjoin(extra) + ". ")
    return "".join(out)


def novel_evidence_summary(ctx, D, f0, fl, G, short, clade_phrase):
    """Bilan des lignes de preuve pour la conclusion (chaque élément vient des résultats calculés)."""
    ev = []
    try:
        rk = rank_16S(ctx, D, f0)
        if rk:
            ev.append(f"a 16S rRNA gene sequence similarity of at most {rk[0][1]:.2f}% with the type strains of {G} "
                      f"(closest, {short(rk[0][0])})")
    except Exception:
        pass
    try:
        c = closest_to(ctx, f0, D["gt"])
        if c and not pd.isna(c["ANI"]):
            ev.append(f"ANI and AAI values of at most {fnum(c['ANI'], 1)}% and "
                      f"{fnum(c['AAI'], 1) if not pd.isna(c['AAI']) else 'n.d.'}%"
                      + (f" and a dDDH value of {c['dDDH_txt']}%" if c["dDDH"] is not None else "")
                      + ", below the species thresholds")
    except Exception:
        pass
    try:
        cp = clade_phrase(f0)
        if any(k in cp for k in ("GBDP", "core")):
            ev.append("a distinct lineage in the phylogenomic trees")
    except Exception:
        pass
    q, R, _ = _chemo_query_result(ctx, f0)
    if R:
        ev.append(f"an in silico chemotaxonomic profile closest to the genus *{R['nearest'][0]}*")
    if not ev:
        return ""
    return f"In summary, strain {fl} shows " + andjoin(ev) + "."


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
    ev = easycgtree_versions(ctx)   # versions réellement appelées par EasyCGTree
    vv = lambda k: f" v{ev[k]}" if ev.get(k) and ev[k] != "?" else ""
    t = (f"To further confirm the {aim}, a core-genome phylogenomic tree was reconstructed with EasyCGTree "
         f"v{v.get('EasyCGTree', '?')} {rb.cite('easycgtree')} from {len(D['gt'])} genomes, including {og_md} as an outgroup. "
         f"Open reading frames were predicted with Prodigal{vv('Prodigal')} {rb.cite('prodigal')}, and {core_marker_txt(hmm, rb)} was identified "
         f"with HMMER{vv('HMMER')} {rb.cite('hmmer')} (e-value 1e-10; genes present in ≥80% of the genomes and genomes containing ≥80% of "
         f"the genes were retained). Each orthologous protein set was aligned with MUSCLE{vv('MUSCLE')} {rb.cite('muscle5')} and trimmed with "
         f"trimAl{vv('trimAl')} {rb.cite('trimal')} (‘{trim}’ mode). ")
    app_txt = (f"FastTree{vv('FastTree')} under the JTT (Jones–Taylor–Thornton) + CAT model {rb.cite('fasttree2')}" if app == "fasttree" else
               f"IQ-TREE{vv('IQ-TREE')} {rb.cite(iq_key(ev.get('IQ-TREE')))} with the best-fit model selected by ModelFinder {rb.cite('modelfinder')}, {bs} "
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
    app = (f"FastTree2 (JTT+CAT) {rb.cite('fasttree2')}" if cs["tree_app"] == "fasttree" else
           f"IQ-TREE {rb.cite(iq_key(easycgtree_versions(ctx).get('IQ-TREE')))}")
    head = {"sm": f"Phylogenomic tree (maximum likelihood) of the concatenated alignment of {n} conserved core proteins",
            "st": f"Core-genes species tree (supertree) summarising {n} maximum-likelihood gene trees",
            "cs": f"Majority-rule consensus of {n} maximum-likelihood core-gene trees"}[cs["tree"]]
    sup = ("Numbers at the nodes are ASTRAL local posterior probabilities." if cs["tree"] == "st" else
           "Numbers at the nodes are the percentages of gene trees supporting each node." if cs["tree"] == "cs" else
           "Numbers at the nodes are ultrafast bootstrap support values (%)." if cs["tree_app"] == "iqtree" else
           "Numbers at the nodes are SH-like local support values.")
    tail = (f" Bar, {scale_of(ctx, 'Fig4_core_genome_bac120')} substitutions per amino acid position." if cs["tree"] == "sm" else "")
    return (f"{head} ({cs['hmm']} marker set) inferred with EasyCGTree {rb.cite('easycgtree')} and {app}"
            + (" and ASTRAL " + rb.cite('astral_w') if cs['tree'] == 'st' else "") + f", including {who} and the type strains of "
            f"{G} species. {sup} Outgroup, {og_md}; assembly accessions follow strain designations.{tail}")


# =====================================================================
#  Numérotation des figures / tableaux / matériel supplémentaire par ordre de citation
# =====================================================================
NUM_TOK = re.compile(r"⟦(F|SF|T|ST|DS):([a-z0-9_]+)⟧")
NUM_DEFAULT = {"F": ["gbdp", "heat", "ml16", "core", "chem"],
               "SF": ["nj16", "mp16", "gtdb", "tlc", "chemdot", "dist", "smash", "cazy"],
               "T": ["t1", "t2", "t3", "t4"],
               "ST": ["s16", "pw16", "notincl", "s2orig", "physall", "chemmark", "chemdisc", "smash", "smashpa", "cazy", "cazypa", "osmo"],
               "DS": ["genomes", "aln16", "chemmat"]}
NUM_PREFIX = {"F": "", "T": "", "SF": "S", "ST": "S", "DS": "S"}
FIG_FILES = {("F", "gbdp"): "Fig1_GBDP_TYGS", ("F", "heat"): "Fig2_Heatmap_ANI_AAI", ("F", "ml16"): "Fig3_16S_ML",
             ("F", "core"): "Fig4_core_genome_bac120", ("SF", "nj16"): "FigS1_16S_NJ", ("SF", "mp16"): "FigS2_16S_MP"}


def numbering_from_texts(texts, extra=()):
    """Numéros attribués dans l'ordre de première citation (texts = paragraphes du corps, dans l'ordre de lecture) ;
    les éléments jamais cités prennent les numéros suivants, dans l'ordre de `extra` puis l'ordre par défaut."""
    order = {c: [] for c in NUM_DEFAULT}
    for s in list(texts) + list(extra):
        for m in NUM_TOK.finditer(s or ""):
            if m.group(2) not in order[m.group(1)]:
                order[m.group(1)].append(m.group(2))
    mp = {}
    for c, seq in order.items():
        seq = seq + [k for k in NUM_DEFAULT[c] if k not in seq]
        for n, k in enumerate(seq, 1):
            mp[f"{c}:{k}"] = f"{NUM_PREFIX[c]}{n}"
    return mp


def num_sub(s, mp):
    return NUM_TOK.sub(lambda m: mp.get(f"{m.group(1)}:{m.group(2)}", "?"), s)


def _doc_paragraphs_all(doc):
    yield from doc.paragraphs
    for tb in doc.tables:
        for row in tb.rows:
            for c in row.cells:
                yield from c.paragraphs


def apply_numbering(doc, stop_marker="Figure captions", mp=None):
    """Remplace les jetons ⟦X:clé⟧ par les numéros (ordre de citation dans le corps du texte) et remet dans l'ordre
    les légendes et les blocs de tableaux. Renvoie le dictionnaire de numérotation."""
    if mp is None:
        body, caps, inside = [], [], True
        for p in doc.paragraphs:
            if p.text.strip() == stop_marker:
                inside = False
            (body if inside else caps).append(p.text)
        mp = numbering_from_texts(body, caps)
    for p in _doc_paragraphs_all(doc):
        if "⟦" in p.text:
            for r in p.runs:
                if "⟦" in r.text:
                    r.text = num_sub(r.text, mp)
            if "⟦" in p.text:   # jeton coupé entre deux runs : on recolle le texte dans le premier run
                txt = num_sub(p.text, mp)
                for r in p.runs[1:]:
                    r.text = ""
                p.runs[0].text = txt
    _reorder_captions(doc)
    tord = [mp.get(f"T:{k}") for k in NUM_DEFAULT["T"]]
    if tord != sorted(tord, key=lambda x: int(re.sub(r"\D", "", x) or 0)):
        log.warning(f"[Article] Tableaux principaux cités dans un ordre différent de leur placement : {tord} — vérifier l'ordre des tableaux")
    return mp


def _lab_key(text):
    m = re.match(r"^(Fig\.|Table|Dataset)\s+(S?)(\d+)([a-z]?)", text.strip())
    if not m:
        return None
    kind = {"Fig.": 0, "Table": 1, "Dataset": 2}[m.group(1)]
    return (kind, int(m.group(3)), m.group(4))


def _reorder_captions(doc):
    """Dans chaque suite continue de légendes (« Fig. n … », « Table Sn … »), trie par numéro.
    Un paragraphe-image qui précède immédiatement sa légende la suit dans le déplacement."""
    body = doc.element.body
    W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    kids = list(body)
    i = 0
    while i < len(kids):
        groups = []
        j = i
        while j < len(kids):
            el = kids[j]
            if el.tag != W + "p":
                break
            txt = "".join(x.text or "" for x in el.iter(W + "t"))
            has_img = el.find(".//" + W + "drawing") is not None
            if has_img and j + 1 < len(kids) and kids[j + 1].tag == W + "p" and \
                    _lab_key("".join(x.text or "" for x in kids[j + 1].iter(W + "t"))):
                k = _lab_key("".join(x.text or "" for x in kids[j + 1].iter(W + "t")))
                groups.append((k, [el, kids[j + 1]]))
                j += 2
                continue
            k = _lab_key(txt)
            if not k or not txt.startswith(("Fig.", "Dataset", "Table S")):
                break
            groups.append((k, [el]))
            j += 1
        if len(groups) > 1:
            anchor = kids[i - 1] if i > 0 else None
            for _, els in groups:
                for el in els:
                    body.remove(el)
            ordered = [el for _, els in sorted(groups, key=lambda x: x[0]) for el in els]
            pos = list(body).index(anchor) + 1 if anchor is not None else 0
            for el in ordered:
                body.insert(pos, el)
                pos += 1
            kids = list(body)
            i = i + sum(len(e) for _, e in groups)
        else:
            i = max(j, i + 1)


def dataset_s1_genomes(ctx, D, out):
    """Dataset S1 : génomes utilisés (accession, niveau d'assemblage, taille, contigs, N50, G+C, complétude, contamination)."""
    Q = qc_load(ctx)
    rows = []
    for i in list(D["ing"]) + [u for u in D["gt"].loc[D["gt"].role == "user", "id"] if u not in D["ing"]] + list(D["og"]):
        r = D["g"].loc[i]
        q = Q.get(i) or {}
        pub = user_public_acc(r) if r["role"] == "user" else ""
        rep_ = ncbi_report_cached(ctx, r.get("assembly", "")) if r["role"] != "user" else (ncbi_report_cached(ctx, pub) if pub else {})
        gR, cR = annot_counts(rep_)
        rows.append({"Taxon": plain(label_md(D, i, novel_style=True)), "Role": {"user": "strain of this study", "outgroup": "outgroup"}.get(r["role"], "type strain"),
                     "Assembly accession": r.get("assembly", "") if r["role"] != "user" else (pub or "pending"),
                     "Assembly level": r.get("level", "") or rep_.get("level", ""),
                     "Size (bp)": q.get("size_bp", r.get("size_bp", "")), "Contigs": q.get("contigs", ""), "N50 (bp)": q.get("n50", ""),
                     "G+C (mol%)": q.get("gc", r.get("gc", "")), "Genes (PGAP)": gR, "CDSs (PGAP)": cR,
                     "Completeness (%)": q.get("completeness", r.get("checkm_completeness", "")),
                     "Contamination (%)": q.get("contamination", r.get("checkm_contamination", "")),
                     "Quality method": q.get("qc_method", ""), "QC status": q.get("status", "")})
    # souches types sans génome (16S seul) : code de la souche type + accession 16S entre parenthèses (D-88)
    src = ctx.p("rrna", "16S_sequence_sources.tsv")
    if src.exists():
        S = pd.read_csv(src, sep="\t", dtype=str).fillna("")
        for _, r in S[S["Role"].str.contains("no genome", na=False)].iterrows():
            acc = r.get("Accession / origin", "")
            n_og = sum(1 for x in rows if x.get("Role") == "outgroup")
            rows.insert(len(rows) - n_og, {"Taxon": f"{r['Strain']} ({acc})" if acc else r["Strain"],
                         "Role": "type strain (no genome available; 16S rRNA gene sequence only)",
                         "Assembly accession": "not available"})
    pd.DataFrame(rows).to_excel(out, index=False)
    return out


def supplementary_docx(ctx, D, rb, mp, title, authors, affiliations, corresp, scaps, extra_tables, ds_caps):
    """Supplementary_material.docx au format du modèle (titre, auteurs, affiliations, figures avec image + légende,
    tableaux avec légende et note, légendes des datasets)."""
    from docx import Document
    from docx.shared import Pt, Inches
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(12)

    def P(text, bold=False, size=None, align=WD_ALIGN_PARAGRAPH.JUSTIFY, style="Normal"):
        p = doc.add_paragraph(style=style)
        add_rich(p, num_sub(text, mp), bold_all=bold, size=size)
        p.alignment = align
        p.paragraph_format.line_spacing = 2.0 if style == "Normal" else None
        return p
    P(f"Supplementary material for: {plain(num_sub(title, mp)) if '*' not in title else num_sub(title, mp)}", bold=True)
    P(authors)
    doc.add_heading("Author affiliations", level=2)
    for a in affiliations:
        a = str(a)
        P(re.sub(r"^(\d+)\s*[:.]?\s*", r"\1 : ", a))
    doc.add_heading("Corresponding author", level=2)
    P(corresp)
    figs = [(lab, txt, f) for lab, txt, f in scaps]
    if figs:
        doc.add_heading("Supplementary figures", level=2)
        for lab, txt, f in sorted(figs, key=lambda x: _lab_key(num_sub(x[0], mp)) or (9, 99, "")):
            if f is not None and Path(f).exists():
                pic = doc.add_paragraph()
                pic.alignment = WD_ALIGN_PARAGRAPH.CENTER
                pic.add_run().add_picture(str(f), width=Inches(6.0))
            p = doc.add_paragraph()
            add_rich(p, num_sub(lab, mp) + ". ", bold_all=True)
            add_rich(p, num_sub(txt, mp))
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.line_spacing = 2.0
    if extra_tables:
        doc.add_heading("Supplementary tables", level=2)
        for lab, cap, head, rows, note in sorted(extra_tables, key=lambda x: _lab_key(num_sub(x[0], mp)) or (9, 99, "")):
            p = doc.add_paragraph()
            add_rich(p, num_sub(lab, mp) + ". ", bold_all=True)
            add_rich(p, num_sub(cap, mp))
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            if not head:
                continue
            tb = doc.add_table(rows=1, cols=len(head))
            tb.style = "Table Grid"
            for k, h in enumerate(head):
                c = tb.rows[0].cells[k]
                c.paragraphs[0].text = ""
                add_rich(c.paragraphs[0], h, bold_all=True, size=9)
            for row in rows:
                cells = tb.add_row().cells
                for k, v_ in enumerate(row):
                    add_rich(cells[k].paragraphs[0], "" if v_ is None else str(v_), size=8)
            from docx.shared import Cm
            first = 3.0 if len(head) > 4 else 5.0
            wd = [first] + [max(1.2, (16.5 - first) / max(len(head) - 1, 1))] * (len(head) - 1)
            tb.autofit = False
            for j, col in enumerate(tb.columns):
                col.width = Cm(wd[j])
            for row in tb.rows:
                for j, c in enumerate(row.cells):
                    c.width = Cm(wd[j])
                    for par_ in c.paragraphs:
                        par_.paragraph_format.line_spacing = 1.0
            if note:
                P("Note. " + note, size=10)
    if ds_caps:
        labs = [num_sub(l, mp) for l, _ in ds_caps]
        doc.add_heading("Legends for " + (andjoin(labs).replace("Dataset ", "") and "Datasets " + andjoin([x.replace("Dataset ", "") for x in labs]) if len(labs) > 1 else labs[0]), level=2)
        for lab, txt in sorted(ds_caps, key=lambda x: _lab_key(num_sub(x[0], mp)) or (9, 99, "")):
            p = doc.add_paragraph()
            add_rich(p, num_sub(lab, mp) + ". ", bold_all=True)
            add_rich(p, num_sub(txt, mp))
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    out = ctx.p("article", "Supplementary_material.docx")
    doc.save(out)
    return out


# =====================================================================
#  CONTRÔLE DE SIMILARITÉ (anti-plagiat) du manuscrit généré
# =====================================================================
SIM_N = 8


def _sim_words(t):
    t = t.replace("\u00ad", "")
    t = re.sub(r"-\s*\n\s*", "", t)
    t = re.sub(r"\[[\d,\s–-]+\]", " ", t)
    t = re.sub(r"\([A-Z][^()]{0,60}\d{4}[a-z]?\)", " ", t)
    return re.findall(r"[a-z0-9%.+]+", t.lower())


def _sim_hash(gram):
    return int.from_bytes(hashlib.blake2b(" ".join(gram).encode(), digest_size=4).digest(), "little")


def sim_shingles(text):
    w = _sim_words(text)
    return [_sim_hash(w[i:i + SIM_N]) for i in range(len(w) - SIM_N + 1)]


def similarity_check(ctx, docx_path):
    """Compare le texte du manuscrit (hors références) à un corpus d'articles de taxonomie : les articles modèles fournis
    par le labo (empreintes non réversibles, reference_shingles.npy, livré avec le script) et les textes des articles du
    genre téléchargés dans 03_Articles/text. Signale les paragraphes qui reprennent des suites de 8 mots identiques."""
    import numpy as np
    from docx import Document
    corpus = {}
    ref = Path(__file__).with_name("reference_shingles.npz")
    if ref.exists():
        z = np.load(ref, allow_pickle=False)
        for k in z.files:
            corpus[f"model article {k}"] = set(z[k].tolist())
    mdir = Path(str(ctx.cfg.get("model_articles_dir", "modeles_articles") or "modeles_articles")).expanduser()
    for f in sorted(mdir.glob("*.pdf")) if mdir.exists() else []:
        try:
            r = subprocess.run(["pdftotext", str(f), "-"], capture_output=True, text=True) if which("pdftotext") else None
            txt = r.stdout if r is not None else pdf_text(f, ctx.p("infos", f"model_{safe_id(f.stem)}.txt"))
            if txt.strip():
                corpus[f"your model article {f.stem}"] = set(sim_shingles(txt))
        except Exception:
            pass
    for f in sorted(ctx.p("articles", "text").glob("*.txt")) if ctx.p("articles", "text").exists() else []:
        try:
            corpus[f.stem] = set(sim_shingles(f.read_text(errors="ignore")))
        except Exception:
            pass
    if not corpus:
        return None
    d = Document(str(docx_path))
    rows, tot, hit = [], 0, 0
    prev = ""
    for p in d.paragraphs:
        txt = p.text.strip()
        if txt in ("References",) or p.style.name == "Bibliography":
            break
        skip = prev == "Abbreviations"
        prev = txt or prev
        if len(txt.split()) < 10 or skip:
            continue
        sh = sim_shingles(txt)
        if not sh:
            continue
        src = defaultdict(int)
        h = 0
        for s in sh:
            found = [k for k, v in corpus.items() if s in v]
            if found:
                h += 1
                for k in found:
                    src[k] += 1
        tot += len(sh)
        hit += h
        if h:
            best = max(src.items(), key=lambda x: x[1])[0]
            rows.append({"Overlap (%)": round(100 * h / len(sh), 1), "Main source": best, "Paragraph": txt[:400]})
    glob_ = round(100 * hit / tot, 1) if tot else 0.0
    out = ctx.p("article", "Similarity_report.xlsx")
    df = pd.DataFrame(rows).sort_values("Overlap (%)", ascending=False) if rows else pd.DataFrame(columns=["Overlap (%)", "Main source", "Paragraph"])
    with pd.ExcelWriter(out) as xw:
        pd.DataFrame({"Item": ["Text compared (8-word sequences)", "Sequences also found in the corpus (%)", "Corpus",
                               "Note"],
                      "Value": [tot, glob_, f"{len(corpus)} articles (model articles of the lab + open-access articles of the genus)",
                                "Paragraphs above 15% should be reworded before submission; references, standard method names "
                                "and nomenclature (names, authorities) inevitably overlap."]}).to_excel(xw, sheet_name="Summary", index=False)
        df.to_excel(xw, sheet_name="Paragraphs", index=False)
    log.info(f"[Similarité] {glob_} % des suites de 8 mots du manuscrit (hors références) se retrouvent dans le corpus "
             f"({len(corpus)} articles) ; {int((df['Overlap (%)'] > 15).sum()) if len(df) else 0} paragraphe(s) > 15 % "
             f"-> 08_Article_IJSEM/{out.name}")
    return glob_


# =====================================================================
#  ARTICLE MODÈLE : structure (titres de sections) reprise dans le manuscrit
# =====================================================================
HEAD_PATTERNS = [
    ("abstract", r"abstract"),
    ("introduction", r"introduction|background"),
    ("methods", r"(?:materials? and )?methods?|experimental procedures"),
    ("results_discussion", r"results and discussions?"),
    ("results", r"results"),
    ("discussion", r"discussion"),
    ("taxonomic_conclusions", r"taxonomic conclusions?|taxonomic proposals?"),
    ("conclusion", r"conclusions?(?: and (?:future )?perspectives)?|concluding remarks"),
    ("description", r"(?:emended )?description of .{3,90}"),
    ("acknowledgements", r"acknowledge?ments?"),
    ("funding", r"funding(?: information)?"),
    ("contributions", r"author(?:s’|s'|s)? contributions?|author contributions?"),
    ("conflicts", r"conflicts? of interests?|competing interests?|declarations?(?: of interests?)?"),
    ("ethics", r"ethic(?:s|al) (?:statement|approval)|ethics approval.*"),
    ("data", r"data availability(?: statement)?"),
    ("references", r"references|literature cited"),
]


def model_structure(pdf):
    """Titres de sections d'un article modèle (dans l'ordre), avec leur casse : sert à nommer et présenter les sections
    du manuscrit comme dans le modèle."""
    txt = ""
    if which("pdftotext"):
        r = subprocess.run(["pdftotext", "-l", "40", str(pdf), "-"], capture_output=True, text=True)
        txt = r.stdout or ""
    if not txt.strip():
        try:
            from pypdf import PdfReader
            txt = "\n".join((pg.extract_text() or "") for pg in PdfReader(str(pdf)).pages[:40])
        except Exception as e:
            log.warning(f"[Modèle] Lecture impossible de {Path(pdf).name} : {e}")
            return None
    txt = txt.replace("\u00ad", "")
    found, seen = [], set()
    for line in txt.splitlines():
        s = re.sub(r"\s+", " ", line).strip().strip(".:")
        s = re.sub(r"^\d+(\.\d+)*\.?\s+", "", s)
        if not (3 <= len(s) <= 95):
            continue
        for key, pat in HEAD_PATTERNS:
            if re.fullmatch(pat, s, re.I):
                if key == "description":
                    if not re.match(r"(?:emended )?description of", s, re.I) or len(s.split()) > 12:
                        break
                    if key in seen:
                        break
                elif key in seen:
                    break
                seen.add(key)
                letters = [c for c in s if c.isalpha()]
                up = s.isupper() or (len(letters) > 3 and sum(c.isupper() for c in letters) / len(letters) > 0.45)
                found.append({"key": key, "text": s.upper() if up else s, "upper": up})
                break
    if len([f for f in found if f["key"] in ("introduction", "methods", "results", "results_discussion", "discussion",
                                             "conclusion", "taxonomic_conclusions", "description")]) < 2:
        log.warning(f"[Modèle] {Path(pdf).name} : trop peu de titres reconnus, structure du modèle IJSEM par défaut conservée")
        return None
    main = [f for f in found if f["key"] in ("introduction", "methods", "results", "results_discussion", "discussion")]
    return {"file": Path(pdf).name, "headings": found, "upper": bool(main) and all(f["upper"] for f in main)}


def merge_model_structures(mss):
    """Plusieurs articles modèles : pour chaque section, la forme du titre la plus fréquente ; majuscules si la majorité
    des modèles les emploie. L'ordre suit le premier modèle, complété par les sections des autres."""
    from collections import Counter
    mss = [m for m in mss if m]
    if not mss:
        return None
    if len(mss) == 1:
        return mss[0]
    order, forms = [], {}
    for m in mss:
        for h in m["headings"]:
            if h["key"] not in forms:
                order.append(h["key"])
                forms[h["key"]] = []
            forms[h["key"]].append(h)
    # results_discussion contre results/discussion séparés : la majorité décide
    n_rd = sum(1 for m in mss if any(h["key"] == "results_discussion" for h in m["headings"]))
    n_rs = sum(1 for m in mss if any(h["key"] == "results" for h in m["headings"]))
    drop = {"results", "discussion"} if n_rd >= n_rs else {"results_discussion"}
    heads = []
    for k in order:
        if k in drop:
            continue
        hs = forms[k]
        if k != "description" and len(hs) * 2 < len(mss) and k not in ("introduction", "methods", "results",
                                                                      "results_discussion", "discussion", "references"):
            continue  # section présente dans une minorité de modèles
        up = sum(h["upper"] for h in hs) * 2 > len(hs)
        best_ = Counter(h["text"].lower() for h in hs).most_common(1)[0][0]
        orig = next((h["text"] for h in hs if h["text"].lower() == best_ and not h["upper"]), None) or best_
        txt = orig.upper() if up else orig[0].upper() + orig[1:]
        heads.append({"key": k, "text": txt, "upper": up})
    up_all = sum(m["upper"] for m in mss) * 2 > len(mss)
    return {"file": ", ".join(m["file"] for m in mss), "headings": heads, "upper": up_all}


def _case_like(text, upper):
    return text.upper() if upper else text


def apply_model_structure(doc, ms, S, cfg):
    """Renomme les titres du manuscrit comme dans l'article modèle (libellés et majuscules)."""
    if not ms:
        return []
    H = {h["key"]: h for h in ms["headings"]}
    ours = {"abstract": r"abstract", "introduction": r"introduction", "methods": r"materials and methods",
            "results_discussion": r"results and discussion", "conclusion": r"conclusion", "taxonomic_conclusions": r"taxonomic conclusions",
            "acknowledgements": r"acknowledgements", "ethics": r"ethical statement", "data": r"data availability",
            "conflicts": r"conflict of interest|competing interests", "contributions": r"author contributions",
            "funding": r"funding"}
    done = []
    for p in doc.paragraphs:
        txt = p.text.strip()
        if not txt or len(txt) > 120:
            continue
        is_head = p.style.name.startswith("Heading") or p.style.name in ("Bibliography",) or (p.runs and all(r.bold for r in p.runs if r.text.strip()))
        if not is_head:
            continue
        new = None
        for key, pat in ours.items():
            if re.fullmatch(pat, txt, re.I):
                if key == "results_discussion":
                    m = H.get("results_discussion") or H.get("results")
                    new = (m["text"] if m["key"] == "results_discussion" else _case_like("Results and discussion", m["upper"])) if m else None
                elif key == "conclusion":
                    m = H.get("conclusion") or H.get("taxonomic_conclusions")
                    new = m["text"] if m else None
                elif key in H:
                    new = H[key]["text"]
                break
        if new is None and re.match(r"(?:emended )?description of", txt, re.I) and "description" in H:
            new = txt.upper() if H["description"]["upper"] else txt
        if new is None and ms["upper"] and p.style.name in (S("Heading 1"), "Heading 1") and txt != txt.upper():
            new = txt.upper()
        if new and new != txt:
            for r in p.runs[1:]:
                r.text = ""
            if p.runs:
                p.runs[0].text = new
            done.append(f"{txt} -> {new}")
    return done


def step_article(ctx):
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    cfg = ctx.cfg
    _hist_m, _pair_m = wanted_metrics(ctx)
    HP = [("POCPu" if x == "POCP" else x) for x in (ctx.p("fig", "heatmap_pair.txt").read_text().split("/")
                                                     if ctx.p("fig", "heatmap_pair.txt").exists() else _pair_m)]
    DIST = distribution_load(ctx)
    M16 = tree16_saved(ctx)
    SMASH = {}
    if antismash_enabled(ctx):
        try:
            SMASH = antismash_collect(ctx, wait_min=0)
            if SMASH:
                SMASH_D, SMASH_C = antismash_tables(ctx, SMASH, ctx.analysis_set())
        except Exception as e:
            log.warning(f"[antiSMASH] {e}")
            SMASH = {}
    OSMO = osmo_load(ctx) if osmo_enabled(ctx) else pd.DataFrame()
    GTI = gtdbtk_info(ctx) if gtdbtk_enabled(ctx) else {}
    CZC, CZF, CZM = cazy_load(ctx) if cazy_enabled(ctx) else (pd.DataFrame(), pd.DataFrame(), {})
    DISTN = [("POCPu" if x == "POCP" else x) for x in DIST]
    v = tool_versions(ctx)
    D = taxo_data(ctx)
    g, gt, mode = D["g"], D["gt"], D["mode"]
    J = journal_cfg(ctx)
    rb = RefBook(D["bib"], J["cite"], J["reflist"])
    plan = table_plan(ctx, D, rb=None)
    cap = table_captions(D, plan, ctx)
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
    _vseed = safe_id(ctx.name) + str(cfg.get("text_variant_seed", ""))

    def V(key, *vs):
        """Formulations originales interchangeables : le choix dépend du taxon (et de text_variant_seed), si bien que
        deux manuscrits produits par l'outil ne reprennent pas les mêmes phrases."""
        return vs[int(hashlib.md5((_vseed + key).encode()).hexdigest(), 16) % len(vs)]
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
    new_genus = str(cfg.get("new_genus_name", "") or "").strip()
    if mode == "novel" and not new_genus and f0 is not None and any(c.get("id") == f0 and (c.get("verdict") or {}).get("code") == "novel_genus" for c in coherence_load(ctx)):
        log.warning("[Article] Le rapport de cohérence indique un genre nouveau probable : indiquez new_genus_name pour rédiger "
                    "« gen. nov., sp. nov. »")
    sp_genus = new_genus or genus_name
    newsp = (f"*{sp_genus} {epithet}* " + ("gen. nov., sp. nov." if new_genus else "sp. nov.")) if mode == "novel" else ""
    nov_md = f"strain {fl}" if mode == "novel" else ""

    def full(i):
        return f"{md_species(g.loc[i, 'species'])} {g.loc[i, 'authority']}".strip()

    def short(i):
        sp_, st_ = str(g.loc[i, 'species']), str(g.loc[i, 'strain2'] or "")
        if st_ and st_.rstrip("T") in sp_:   # nom complet déjà porteur de la souche (génome de l'utilisateur) : pas de répétition
            return md_abbr(sp_)
        return f"{md_abbr(sp_)} {Tm(st_)}".strip()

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
    # transferts de genre demandés (cfg transfers) : comb. nov. / gen. nov. (ICNP Règles 27, 33a, 34a, 41a)
    TR = []
    for tr in (cfg.get("transfers") or []):
        if not isinstance(tr, dict) or not tr.get("species") or not tr.get("to_genus"):
            continue
        hit_ = [i for i in g.index if g.loc[i, "species"].lower() == str(tr["species"]).strip().lower()]
        if not hit_:
            log.warning(f"[Article] Transfert demandé pour {tr['species']} : espèce absente de l'analyse, ignoré")
            continue
        TR.append(dict(i=hit_[0], to=str(tr["to_genus"]).strip(), new_genus=bool(tr.get("new_genus")),
                       epithet=str(tr.get("epithet", "") or "").strip()))
    new_gen_names = sorted({x["to"] for x in TR if x["new_genus"]})
    if TR and mode != "novel":
        title = (title if mode == "reclass" else f"Genome-based reclassification within the genus {G}") + \
            (", with the proposal of " + andjoin([f"*{n_}* gen. nov." for n_ in new_gen_names]) if new_gen_names else "")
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
    P("AAI, average amino acid identity; ANI, average nucleotide identity; dDDH, digital DNA–DNA hybridization; "
      "GBDP, Genome BLAST Distance Phylogeny; GGDC, Genome-to-Genome Distance Calculator; LPSN, List of Prokaryotic "
      "names with Standing in Nomenclature; ML, maximum likelihood; MP, maximum parsimony; NJ, neighbour joining; "
      "OGRI, overall genome relatedness indices; POCPu, percentage of conserved proteins (unique matches); TYGS, "
      "Type (Strain) Genome Server.")
    P("Accession numbers", bold=True)
    if mode == "novel":
        P(V("acc", f"Strain {fl}: 16S rRNA gene, GenBank {tbc('16S accession')}; draft genome, GenBank {tbc('genome accession')}.",
            f"The 16S rRNA gene and draft genome sequences of strain {fl} are available from GenBank under accession numbers "
            f"{tbc('16S accession')} and {tbc('genome accession')}, respectively.",
            f"Sequences obtained for strain {fl} have been deposited in GenBank ({tbc('16S accession')}, 16S rRNA gene; "
            f"{tbc('genome accession')}, whole genome)."))
    else:
        P(V("acc2", "Accession numbers of every 16S rRNA gene and genome sequence used here are given in Table ⟦T:t1⟧.",
            "All sequences analysed are public; their GenBank accession numbers appear in Table ⟦T:t1⟧."))
    H2("ORCID identifiers")
    P(cfg.get("orcid", "") or f"16-digit ORCID of the authors: {tbc('ORCID')}", style="Normal")

    # =========================================================== ABSTRACT
    H1("Abstract ")
    if mode == "novel":
        top16 = rk16[0] if rk16 else None
        s, gc, _ = gstats(f0)
        abs_ = V("abs1", f"Strain {fl}, a {tbc('bacterium: Gram reaction, shape')} recovered from {tbc('isolation source and location')}, "
                         f"was characterised by combining genome sequence analyses with phenotypic and chemotaxonomic data. ",
                 f"The taxonomic position of strain {fl}, obtained from {tbc('isolation source and location')}, was examined "
                 f"with a polyphasic strategy centred on whole-genome comparisons. ",
                 f"We report the characterisation of strain {fl}, a {tbc('bacterium: Gram reaction, shape')} isolated from "
                 f"{tbc('isolation source and location')}, using genomic, phenotypic and chemotaxonomic methods. ")
        if top16:
            abs_ += V("abs2", f"Its 16S rRNA gene sequence placed it in the genus {G}, closest to {short(top16[0])} "
                              f"({top16[1]:.2f}% similarity). ",
                      f"On the basis of 16S rRNA gene sequences, the strain fell within the genus {G}; its nearest neighbour "
                      f"was {short(top16[0])}, with {top16[1]:.2f}% sequence similarity. ",
                      f"16S rRNA gene sequence comparisons assigned the strain to {G} (highest similarity, {top16[1]:.2f}%, with "
                      f"{short(top16[0])}). ")
        abs_ += V("abs3", f"Digital DNA–DNA hybridization (dDDH), average nucleotide identity (ANI) and average amino acid identity "
                          f"(AAI) values between strain {fl} and the type strains of {G} species all fell short of the "
                          f"thresholds used for species delineation (70% for dDDH; 95–96% for ANI and AAI). ",
                  f"None of the overall genome relatedness indices computed against the type strains of the genus (dDDH, ANI, AAI) "
                  f"reached the species boundaries of 70% (dDDH) and 95–96% (ANI, AAI). ",
                  f"Genome relatedness to every recognised {G} species stayed below the species cut-offs, whether measured by "
                  f"dDDH (<70%), ANI or AAI (<95–96%). ")
        abs_ += novel_abstract_facts(ctx, D, f0, fl, G, short, clade_phrase, SMASH, CZC, OSMO)
        abs_ += (f"{tbc('main phenotypic and chemotaxonomic features: cell-wall diamino acid, polar lipids, menaquinones, major fatty acids')}. "
                 + V("abs4", f"The draft genome is {fnum(s / 1e6, 1)} Mbp long, with a DNA G+C content of {fnum(gc, 1)} mol%. ",
                     f"Its genome ({fnum(s / 1e6, 1)} Mbp) has a G+C content of {fnum(gc, 1)} mol%. ",
                     f"Genome size and DNA G+C content were {fnum(s / 1e6, 1)} Mbp and {fnum(gc, 1)} mol%, respectively. ")
                 + V("abs5", f"We therefore propose that strain {fl} represents a novel species, {newsp}, with {fl} "
                             f"(= {tbc('culture collection numbers')}) as the type strain.",
                     f"Strain {fl} is consequently described as the type strain (= {tbc('culture collection numbers')}) of a new "
                     f"species, for which the name {newsp} is proposed.",
                     f"These data support the description of a new species, {newsp}; the type strain is {fl} "
                     f"(= {tbc('culture collection numbers')})."))
    elif mode == "reclass":
        sent = []
        if len(D["reclass"]) > 2:
            anis = [r["ANI"] for r in D["reclass"]]
            aais = [r["AAI"] for r in D["reclass"] if not pd.isna(r["AAI"])]
            dds = [r["dDDH"] for r in D["reclass"] if r["dDDH"] is not None]
            sent.append(f"{len(D['reclass'])} pairs of type strains shared "
                        + (f"dDDH values of {fnum(min(dds), 1)}–{fnum(max(dds), 1)}%, " if dds else "")
                        + f"ANI values of {fnum(min(anis), 1)}–{fnum(max(anis), 1)}%"
                        + (f" and AAI values of {fnum(min(aais), 1)}–{fnum(max(aais), 1)}%" if aais else ""))
        for r in (D["reclass"] if len(D["reclass"]) <= 2 else []):
            sent.append(f"the type strains of {md_abbr(g.loc[r['senior'], 'species'])} ({Tm(g.loc[r['senior'], 'strain2'])}) and "
                        f"{md_abbr(g.loc[r['junior'], 'species'])} ({Tm(g.loc[r['junior'], 'strain2'])}) shared "
                        + (f"a dDDH value of {r['dDDH_txt']}%, " if r["dDDH"] is not None else "")
                        + f"ANI of {r['ANI']:.1f}% and AAI of {fnum(r['AAI'], 1)}%"
                        + (f", and 16S rRNA gene sequence similarity of {r['r16'][0]:.2f}%" if r["r16"] else ""))
        abs_ = (V("rabs1", f"Type-strain genome sequences now available for the genus {G} were used to revisit species limits in the genus, "
                           f"combining overall genome relatedness indices with 16S rRNA gene and core-genome phylogenies. ",
                  f"We re-examined the species of the genus {G} with genome-scale data: digital DNA–DNA hybridization (dDDH), "
                  f"average nucleotide identity (ANI), average amino acid identity (AAI), and phylogenies of the 16S rRNA gene "
                  f"and of conserved core genes. ",
                  f"Species boundaries within {G} were reassessed from the genome sequences of the type strains, using "
                  f"dDDH, ANI, AAI and phylogenetic reconstructions based on 16S rRNA genes and core genes. ")
                + reclass_history_short(D)
                + V("rabs2", "Pairwise comparisons showed that ", "The analyses revealed that ", "Among all pairs compared, ")
                + "; ".join(sent)
                + (V("rabs3", ", all above the cut-offs for species delineation (70% dDDH; 95–96% ANI and AAI). ",
                     ", values that exceed the species thresholds of 70% (dDDH) and 95–96% (ANI, AAI). ",
                     ", well beyond the 70% (dDDH) and 95–96% (ANI, AAI) boundaries used to separate species. ")
                   if min(r["ANI"] for r in D["reclass"]) >= 97 else
                   ", above the cut-offs for species delineation (70% dDDH; 95–96% ANI and AAI). ")
                + reclass_tree_sentence(ctx, D)
                + V("rabs5", "Following the principle of priority, we propose ", "In application of the priority rule, we propose ",
                    "According to the priority of publication, we propose ")
                + ("; ".join(f"that {full(r['junior'])} be regarded as a later heterotypic synonym of {full(r['senior'])}"
                             for r in D["reclass"]) if len(D["reclass"]) <= 2 else
                   "that " + andjoin([md_species(g.loc[r['junior'], 'species']) for r in D["reclass"]])
                   + " be regarded as later heterotypic synonyms of " + andjoin([md_species(g.loc[r['senior'], 'species']) for r in D["reclass"]])
                   + ", respectively") + ".")
        if not D["ddh"]:
            abs_ += f" {tbc('dDDH values from TYGS')}"
    else:
        n_user = int((gt.role == "user").sum())
        abs_ = (f"{tbc('abstract')} Genome-based analyses (dDDH, ANI, AAI, 16S rRNA gene and core-genome phylogenies) of "
                + (f"{len(D['ing'])} type strains of the genus {G} are reported." if D["ing"] else
                   f"{n_user} genome{'s' if n_user != 1 else ''} of this study, assigned to the genus {G}, are reported."))
    P(abs_, style="Paragraph")
    p = doc.add_paragraph(style=S("Paragraph"))
    add_rich(p, "Keywords ", bold_all=True)
    add_rich(p, kw_txt.replace(f"{genus_name} {epithet} sp. nov.", newsp) if mode == "novel" else kw_txt)

    # =========================================================== INTRODUCTION
    H1("Introduction")
    gi = D["ginfo"].iloc[0] if len(D["ginfo"]) else {}
    parent = f"a member of the family *{str(gi.get('parent_slug', '')).capitalize()}*" if gi is not None and gi.get("parent_kind") == "family" else ""
    auth = str(gi.get("genus_full", "") or "").replace(genus_name, "").strip() if gi is not None else ""
    auth = re.sub(r"\bcorrig\.\s*", "", auth).strip()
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
    fam = f" in the family *{str(gi.get('parent_slug', '')).capitalize()}*" if parent else ""
    intro = V("intro1", f"The genus {G}" + (f", {parent}," if parent else "") + f" was proposed by {auth_txt} {rb.cite(*prop_key)}".rstrip(),
              f"{G} was established{fam} by {auth_txt} {rb.cite(*prop_key)}".rstrip(),
              f"First described by {auth_txt} {rb.cite(*prop_key)}".rstrip() + f", the genus {G}" + (f" belongs to the family *{str(gi.get('parent_slug', '')).capitalize()}*" if parent else " is the subject of this study"))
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
    lpsn_ref = f"(https://lpsn.dsmz.de/genus/{genus_name.lower()}, accessed {today.day} {today.strftime('%B %Y')})"
    intro += V("intro2",
               f". To date, this genus contains {n_sp} species with validly published names"
               + (f", including {md_species(ts_name)} as the type species" if ts_name else "")
               + f", according to the List of Prokaryotic Names with Standing in Nomenclature (LPSN) {rb.cite('lpsn')} {lpsn_ref}. ",
               f". The List of Prokaryotic Names with Standing in Nomenclature (LPSN) {rb.cite('lpsn')} currently records {n_sp} "
               f"species with validly published names in the genus" + (f", {md_species(ts_name)} being the type species" if ts_name else "")
               + f" {lpsn_ref}. ",
               f". At the time of writing, {n_sp} species with validly published names were listed for {G} in the LPSN "
               f"{rb.cite('lpsn')} {lpsn_ref}" + (f"; the type species is {md_species(ts_name)}" if ts_name else "") + ". ")
    intro += genus_traits_sentence(D, rb, G) + habitat_sentence(D, rb, G) + " " + chemo_sentence(D, rb)
    P(intro)
    _gi = genus_interest_paragraph(D, rb, G)
    if _gi:
        P(_gi)
    if mode == "novel":
        P(V("intro3", f"During {tbc('context of the study: survey, habitat, aim')}, strain {fl} was recovered from {tbc('sample and location')}. "
                      f"Here we describe its characterisation by genome-based and phenotypic methods, which shows that it belongs "
                      f"to a species of {G} not yet described.",
            f"As part of {tbc('context of the study: survey, habitat, aim')}, we obtained strain {fl} from {tbc('sample and location')}. "
            f"Genome sequencing and a polyphasic characterisation, reported here, indicate that it represents a new species "
            f"of the genus {G}.",
            f"Strain {fl} was isolated from {tbc('sample and location')} in the course of {tbc('context of the study: survey, habitat, aim')}. "
            f"This study establishes its taxonomic position and proposes it as the type strain of a novel {G} species."))
    elif mode == "reclass":
        txt = []
        for r in D["reclass"]:
            txt.append(reclass_history_paragraph(ctx, D, r, rb, full, short))
        P(" ".join(dict.fromkeys(txt)) + " "
          + V("intro4", f"Overall genome relatedness indices (OGRI) have become the reference criteria for delineating prokaryotic "
                        f"species {rb.cite('chun2018', 'riesco2024')}, and the type-strain genomes now available allow these early "
                        f"descriptions to be tested. Here, we compared these type strains using dDDH, ANI, AAI and phylogenies "
                        f"of the 16S rRNA gene and core genes.",
              f"Since species are now delimited primarily with genome relatedness indices {rb.cite('chun2018', 'riesco2024')}, "
              f"we revisited the relationship between these type strains with dDDH, ANI and AAI, supported by 16S rRNA gene "
              f"and core-genome phylogenies.",
              f"With the genome sequences of both type strains now public, their relationship can be assessed with the "
              f"overall genome relatedness indices recommended for species delineation {rb.cite('chun2018', 'riesco2024')}. "
              f"This study reports such a comparison, together with 16S rRNA gene and phylogenomic analyses."))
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
        ref_ch = short(closest) if closest else tbc('reference strain')
        P("[TO BE ADAPTED] " + V("chm", f"Strain {fl} and its closest phylogenomic relative, {ref_ch}, were grown side by side in "
                                        f"{tbc('medium and conditions')} to provide biomass for chemotaxonomy. Cellular fatty acids "
                                        f"were extracted, methylated and identified with the MIDI Sherlock system {rb.cite('sasser1990')}; "
                                        f"the diamino acid of the peptidoglycan was identified as described previously "
                                        f"{rb.cite('schleifer1972')}; polar lipids were resolved by two-dimensional thin-layer "
                                        f"chromatography {rb.cite('minnikin1984')} and revealed with group-specific reagents "
                                        f"{rb.cite('tindall2007')}.",
                                 f"For chemotaxonomic comparisons, biomass of strain {fl} and of {ref_ch} was harvested after growth "
                                 f"in {tbc('medium and conditions')}. Fatty acid methyl esters were analysed following the MIDI "
                                 f"procedure {rb.cite('sasser1990')}, the peptidoglycan diamino acid was determined from whole-cell "
                                 f"hydrolysates {rb.cite('schleifer1972')}, and polar lipids were separated by two-dimensional TLC "
                                 f"{rb.cite('minnikin1984')} before detection with specific spray reagents {rb.cite('tindall2007')}.")
          + f" {tbc('menaquinone analysis and whole-cell sugars')}.", style="Normal")
    else:
        H2("Phenotypic and chemotaxonomic data")
        P(f"Phenotypic and chemotaxonomic data of the type strains were compiled from the original species descriptions "
          f"(Tables ⟦T:t2⟧ and ⟦T:t3⟧). [VERIFY: values were extracted automatically and must be checked against the original articles]",
          style="Paragraph")
    # ---- jeu de génomes et cohérence 16S déposée / génome (Table S1 du modèle)
    asm_db = "RefSeq" if str(cfg.get("assembly_source", "genbank")).lower() == "refseq" else "GenBank"
    og_why = ("a type strain of a closely related genus" if str(cfg.get("outgroup", "auto")).strip().lower() not in ("", "auto")
              else "the type strain of a closely related genus, endosymbionts and reduced genomes being avoided")
    H2("Genome dataset and 16S rRNA gene sequence consistency")
    if str(cfg.get("user_genomes_only", False)).lower() in ("true", "1", "yes", "oui"):
        P(f"The comparisons were restricted to the {int((gt.role == 'user').sum())} genome(s) of this "
          f"study" + (f" and the outgroup ({og_md})" if D["og"] else "") + "; type-strain genomes of the genus "
          f"{G} were not included {tbc('justify, or rerun with the type strains for a taxonomic description')}.", style="Paragraph")
    P(f"The species of the genus {G} with validly published and correct names were taken from the LPSN {rb.cite('lpsn')} "
      f"on {step_date(ctx, 'lpsn')}. For every type strain, the assemblies labelled as type material in NCBI {asm_db} were "
      f"retrieved through the NCBI Datasets API {rb.cite('ncbi_datasets')} on {step_date(ctx, 'genomes')}; where a strain had "
      f"more than one assembly, the most complete one (highest assembly level, then fewest contigs and largest N50) was kept. "
      f"{og_md} served as the outgroup ({og_why}). Accessions, assembly levels, sizes and quality values of all genomes are "
      f"given in Dataset ⟦DS:genomes⟧, and gene and CDS counts were taken from the NCBI PGAP annotation of each assembly "
      f"(Table ⟦T:t1⟧).", style="Paragraph")
    P(f"Before any genome-based comparison, each assembly was checked against the strain it is attributed to. The 16S rRNA "
      f"gene sequence deposited in GenBank for each type strain (the PCR-derived sequence cited in the LPSN or, when none was "
      f"cited, the deposit located in the NCBI Nucleotide database by strain designation) was compared with every 16S rRNA "
      f"gene copy recovered in silico from the corresponding assembly with barrnap v{v.get('barrnap', '?')} "
      f"{rb.cite('barrnap')}. Each copy was aligned with the deposit using MUSCLE v{v.get('MUSCLE', '?')} {rb.cite('muscle5')} "
      f"and identity was computed over the span shared by both sequences. The best- and the worst-matching copies are both "
      f"reported, so that a divergent or contaminating copy cannot be hidden by a well-matching one (Table ⟦ST:s16⟧); "
      f"identities below {float(cfg.get('s16_consistency_min', 99.0)):g}% were flagged for inspection"
      + (f", and assemblies whose best-matching copy fell below {exclude_16S_settings(ctx)[1]:g}% were considered "
         f"misattributed or contaminated and excluded from the genome-based analyses" if exclude_16S_settings(ctx)[0] else "")
      + ". " + methods_not_included_sentence(ctx, G), style="Paragraph")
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
    nm16 = lambda x: md_species(' '.join(x.split()[:2])) + ' ' + ' '.join(x.split()[2:])
    rows16 = src16.to_dict(orient="records") if len(src16) else []
    focal_lab = g.loc[f0, "label"] if f0 is not None else None
    gen16 = [r["Strain"] for r in rows16 if str(r["16S source used for trees"]).startswith("Extracted")
             and r["Strain"] != focal_lab and r.get("Role") != "user"]
    usr16 = [r["Strain"] for r in rows16 if str(r["16S source used for trees"]).startswith("Extracted")
             and r["Strain"] != focal_lab and r.get("Role") == "user"]
    part16 = [r for r in rows16 if r["16S source used for trees"] == "GenBank deposited sequence" and str(r.get("Note", "")).startswith("partial")]
    nt16 = [r["Strain"] for r in rows16 if "not the type strain" in str(r.get("Note", ""))]
    if gen16:
        P(f"For the type strain{'s' if len(gen16) > 1 else ''} of {andjoin([nm16(x) for x in gen16])}, no deposited 16S rRNA gene "
          f"sequence longer than the genome copies was available, and the longest copy extracted from the genome assembly was used "
          f"(see 16S_sequence_sources).", style="Paragraph")
    if part16:
        P(f"The partial deposited 16S rRNA gene sequence{'s' if len(part16) > 1 else ''} of "
          + andjoin([f"{nm16(r['Strain'])} ({r['Accession / origin']}, {r['Length (bp)']} bp)" for r in part16])
          + f" {'were' if len(part16) > 1 else 'was'} used, as {'they were' if len(part16) > 1 else 'it was'} longer than the 16S rRNA gene "
            f"copies recovered from the genome assembl{'ies' if len(part16) > 1 else 'y'}.", style="Paragraph")
    if usr16:
        P(f"For {andjoin([nm16(x) for x in usr16])}, no Sanger sequence was supplied and the 16S rRNA gene sequence was extracted "
          f"from the genome assembly.", style="Paragraph")
    if nt16:
        P(f"Only type strains were included in the 16S rRNA gene trees; {andjoin([nm16(x) for x in nt16])}, which "
          f"{'are not type strains' if len(nt16) > 1 else 'is not a type strain'}, {'were' if len(nt16) > 1 else 'was'} not included.",
          style="Paragraph")
    L16, C16 = aln16_stats(ctx)
    P(f"The phylogenetic relationships {('of strain ' + fl + ' with') if mode == 'novel' else 'among'} the type strains of the "
      f"genus {G} were studied based on 16S rRNA gene sequences. Sequences were aligned with MUSCLE v{v.get('MUSCLE', '?')} "
      f"{rb.cite('muscle5')}" + (f", yielding a final alignment of {L16:,} nucleotide positions, of which {C16:.1f} % were constant "
      f"sites (Dataset ⟦DS:aln16⟧)" if L16 else " (alignment provided as Dataset ⟦DS:aln16⟧)") + f". Phylogenetic analysis was performed using the maximum-likelihood {rb.cite('felsenstein1981')}, "
      f"neighbour-joining {rb.cite('saitou1987')} and maximum-parsimony {rb.cite('fitch1971')} algorithms. The maximum-likelihood "
      f"tree was inferred with {ml16_texts(M16, rb, v)[0]}. The neighbour-joining "
      f"tree was built with {nj16_program_text(M16, rb, v)} using {nj16_text(M16, rb)}, and the "
      f"maximum-parsimony tree with {mp16_program_text(M16, rb, v, bs)}; bootstrap values were determined based "
      f"on {bs} replications {rb.cite('felsenstein1985')}. {og_md} was used as an outgroup.", style="Paragraph")
    try:
        PW16 = pw16_table(ctx, D)
    except Exception as e:
        log.warning(f"[16S] similarités deux à deux : {e}")
        PW16 = None
    if PW16:
        fl16 = andjoin([label_md(D, f) for f in PW16["focal"]])
        P(f"Pairwise 16S rRNA gene sequence similarities between {fl16} and the type strains of all species of the genus {G} "
          f"(including species without a sequenced genome) were calculated from global pairwise alignments over the region "
          f"shared by both sequences, following the procedure of the EzBioCloud Pairwise Nucleotide Sequence Alignment for "
          f"Taxonomy tool {rb.cite('ezbiocloud', 'myers1988')} (Biopython v{v.get('Biopython', '?')} {rb.cite('biopython')}; "
          f"Table ⟦ST:pw16⟧).", style="Paragraph")
    H2("Genome sequencing and analysis ")
    if mode == "novel":
        P(f"{tbc('genomic DNA extraction, sequencing platform, read length and coverage')}. "
          + V("seq", f"Reads were assembled de novo with {tbc('assembler and version')}, and the assembly was annotated with the NCBI "
                     f"Prokaryotic Genome Annotation Pipeline (PGAP); completeness and contamination were estimated with "
                     f"{tbc('CheckM / CheckM2 version')} {rb.cite('checkm')}.",
              f"A de novo assembly was produced with {tbc('assembler and version')}. Genome annotation relied on PGAP, and genome "
              f"quality (completeness, contamination) was evaluated with {tbc('CheckM / CheckM2 version')} {rb.cite('checkm')}."),
          style="Paragraph")
    P(V("ogri", f"Pairwise digital DNA–DNA hybridization (dDDH) values were obtained from the Genome-to-Genome Distance Calculator "
                f"(GGDC) implemented in TYGS {rb.cite('ggdc2013', 'tygs2022')} with its recommended settings, and formula d4 values are "
                f"reported. ",
        f"Digital DNA–DNA hybridization (dDDH) was estimated with GGDC through the TYGS server {rb.cite('ggdc2013', 'tygs2022')} "
        f"(recommended settings; formula d4 reported). ",
        f"To test {('whether strain ' + fl + ' constitutes a separate species') if mode == 'novel' else 'species limits'}, dDDH "
        f"values were calculated by the GGDC of TYGS {rb.cite('ggdc2013', 'tygs2022')}, using formula d4 under the recommended "
        f"settings. ")
      + f"ANI was computed with "
      f"{('skani v' + str(v.get('skani', '?')) + ' ' + rb.cite('skani')) if ani_tool_used(ctx) == 'skani' else ('FastANI v' + str(v.get('FastANI', '?')) + ' ' + rb.cite('fastani'))}"
      + (f"; for genome pairs below its detection limit, ANI was calculated with the ANIb method {rb.cite('goris2007')} "
         f"using BLASTN v{v.get('BLAST+', '?')} {rb.cite('blast')} (1,020-nt fragments; hits with ≥30% identity over ≥70% of "
         f"the fragment)" if anib_pairs(ctx) else "")
      + (f". AAI was calculated for every pair of genomes from reciprocal best hits found with DIAMOND v{v.get('DIAMOND', '?')} "
         f"{rb.cite('diamond')} between proteins predicted with Prodigal (≥30% identity over ≥70% of the shorter protein) "
         f"{rb.cite('konstantinidis2005')}. " if aai_tool_used(ctx) == "exact" else
         f". AAI was estimated with FastAAI v{v.get('FastAAI', '?')} {rb.cite('fastaai')}; when the estimate exceeded 90% or "
         f"disagreed with ANI, AAI was recomputed from reciprocal best hits found with DIAMOND v{v.get('DIAMOND', '?')} "
         f"{rb.cite('diamond')} (≥30% identity over ≥70% of the shorter protein) {rb.cite('konstantinidis2005')}. ")
      + (f"Core-proteome AAI (cAAI) {rb.cite('kuzmanovic2022')} was calculated as the proportion of identical residues over "
         f"the gap-free positions shared by each pair of sequences in the concatenated alignment of the single-copy core "
         f"proteins used for the core-genome phylogeny. " if D.get("caai") is not None else "")
      + V("heat", f"{HP[0]} (upper triangle) and {HP[1]} (lower triangle) values were plotted as a heatmap. Genomes were ordered "
                  f"according to the UPGMA dendrogram shown beside the heatmap, computed from the Euclidean distances between their "
                  f"{HP[0]} profiles (the vector of {HP[0]} values of each genome against all genomes) and rooted with the outgroup "
                  f"{og_md} (SciPy v{v.get('SciPy', '?')} "
                  f"{rb.cite('scipy')}; Matplotlib v{v.get('Matplotlib', '?')} {rb.cite('matplotlib')}).",
          f"A heatmap of {HP[0]} (upper triangle) and {HP[1]} (lower triangle) values was drawn with SciPy v{v.get('SciPy', '?')} "
          f"{rb.cite('scipy')} and Matplotlib v{v.get('Matplotlib', '?')} {rb.cite('matplotlib')}; genomes were ordered by a UPGMA "
          f"dendrogram of the Euclidean distances between their {HP[0]} profiles, shown beside the heatmap.")
      + (f" To look for natural discontinuities that could mark the genus boundary, the frequency distribution of the pairwise "
         f"{andjoin(DISTN)} values among the type strains was plotted as a histogram with 1% bins, following Du et al. "
         f"{rb.cite('du2022')} (Fig. ⟦SF:dist⟧)." if DISTN else ""),
      style="Paragraph")
    if ctx.p("qc", "qc_genomes.json").exists():
        Qm = {r.get("qc_method") for r in qc_load(ctx).values()}
        P(f"Genome completeness and contamination were assessed "
          + (f"with CheckM2 {rb.cite('checkm2')}" if "CheckM2" in Qm else
             f"from the 120 bacterial single-copy marker genes {rb.cite('gtdb_bac120')} detected with HMMER v{v.get('HMMER', '?')} "
             f"{rb.cite('hmmer')} using gathering thresholds (completeness = markers found; contamination = additional copies)")
          + f"; values for public type-strain assemblies were taken from NCBI {rb.cite('checkm')}. Genomes were considered suitable "
          f"for taxonomy with ≥{qc_th(ctx, 'completeness_min'):g}% completeness and ≤{qc_th(ctx, 'contamination_max'):g}% "
          f"contamination {rb.cite('riesco2024', 'mimag')}.", style="Paragraph")
    if (pocp_load(ctx).get("queries") or {}):
        P(f"To assess genus-level relationships, the percentage of conserved proteins with unique matches (POCPu) "
          f"{rb.cite('pocp', 'pocpu')} was calculated between the strain(s) under study and the {pocp_load(ctx).get('k', 5)} most "
          f"closely related type strains (by AAI), and among these type strains, from DIAMOND v{v.get('DIAMOND', '?')} "
          f"{rb.cite('diamond')} blastp searches in very-sensitive mode (e-value <1e-5, identity >40%, alignment over >50% of "
          f"the query protein).", style="Paragraph")
    P(V("gbdp", f"A whole-genome tree was obtained from the Type (Strain) Genome Server (TYGS) {rb.cite('tygs2019')}: intergenomic "
                f"GBDP distances were turned into a FastME tree {rb.cite('fastme')}, supported by 100 pseudo-bootstrap "
                f"replicates, rooted at its midpoint {rb.cite('farris1972')} and drawn with PhyD3 {rb.cite('phyd3')}.",
        f"Genome BLAST Distance Phylogeny (GBDP) distances computed by TYGS {rb.cite('tygs2019')} served to infer a balanced "
        f"minimum-evolution tree with FastME {rb.cite('fastme')}; branch support came from 100 pseudo-bootstrap replicates, "
        f"and the midpoint-rooted tree {rb.cite('farris1972')} was displayed with PhyD3 {rb.cite('phyd3')}.",
        f"The TYGS platform {rb.cite('tygs2019')} was also used for whole-genome phylogeny: FastME {rb.cite('fastme')} "
        f"inferred the tree from GBDP distances, 100 pseudo-bootstrap replicates provided branch support, and the tree was "
        f"midpoint-rooted {rb.cite('farris1972')} and visualised in PhyD3 {rb.cite('phyd3')}."))
    H2("Core genes-based phylogeny")
    P(core_methods_text(ctx, D, rb, v, fl if mode == "novel" else "", og_md), style="Normal")
    if GTI:
        P(f"An independent phylogenomic tree was inferred with GTDB-Tk v{GTI.get('version', '?')} {rb.cite('gtdbtk2')} "
          f"(de novo workflow): the 120 bacterial single-copy marker proteins (bac120) {rb.cite('gtdb2022')} were identified in "
          f"genes predicted with Prodigal, aligned and concatenated, the alignment was trimmed with the GTDB bacterial mask "
          f"({GTI.get('columns', '?')} amino acid positions retained), and the tree was inferred with FastTree "
          f"{rb.cite('fasttree2')} under the WAG + Gamma model, with SH-like local supports. The tree was computed from the "
          f"genomes of this study only (no GTDB reference genomes) and rooted with {og_md} (Fig. ⟦SF:gtdb⟧).", style="Paragraph")
    CH = chemo_load(ctx)
    CHT = chemo_texts(ctx, CH[0], CH[1], CH[2], rb) if CH else None
    def chemo_tok(x):
        return (x.replace("Fig. X", "Fig. ⟦F:chem⟧").replace("Fig. S1", "Fig. ⟦SF:chemdot⟧")
                 .replace("Table S1", "Table ⟦ST:chemmark⟧").replace("Table S2", "Table ⟦ST:chemdisc⟧")
                 .replace("Dataset S1", "Dataset ⟦DS:chemmat⟧"))
    if CHT:
        CHT = {k: ([chemo_tok(x) for x in v_] if isinstance(v_, list) else v_) for k, v_ in CHT.items()}
        H2("In silico chemotaxonomic analysis")
        figdot = "Fig. ⟦SF:chemdot⟧"
        for t_ in CHT["methods"]:
            P(t_.replace("Fig. X", "Fig. ⟦F:chem⟧").replace("Fig. S1", figdot), style="Paragraph")

    if SMASH or len(OSMO) or len(CZC):
        H2("Secondary metabolite gene clusters, carbohydrate-active enzymes and osmoadaptation genes")
    if len(CZC):
        mm = CZM.get("methods", ["diamond", "hmm"])
        mtxt = andjoin([{"diamond": "DIAMOND searches against the CAZy database", "hmm": "HMMER searches against the dbCAN HMM profiles",
                         "dbCANsub": "dbCAN-sub profiles"}[x] for x in mm])
        cv = CZM.get("versions", {}) or {}
        dbl = str(cv.get("database", ""))
        mdb = re.match(r"db_v(\d+)-(\d+)-(\d+)_(\d+)-(\d+)-(\d+)", dbl)
        dbtxt = (f"dbCAN database v{mdb.group(1)}.{mdb.group(2)}.{mdb.group(3)}, released "
                 f"{dt.date(int(mdb.group(6)), int(mdb.group(5)), int(mdb.group(4))).strftime('%-d %B %Y')}") if mdb else "dbCAN database"
        mtxt2 = andjoin([{"diamond": f"the CAZy database with DIAMOND v{v.get('DIAMOND', '?')} {rb.cite('diamond')}",
                          "hmm": f"the dbCAN HMM profiles with pyHMMER v{cv.get('pyhmmer') or '?'} {rb.cite('pyhmmer')}",
                          "dbCANsub": "the dbCAN-sub HMM profiles"}[x] for x in mm])
        gl = andjoin([md_species(' '.join(c.split()[:2])) + (' ' + ' '.join(c.split()[2:]) if len(c.split()) > 2 else '') for c in CZC.columns])
        two = len(CZC.columns) == 2
        if CZM.get("mode") == "prok":
            P(f"{'Both' if two else 'The'} genomes of {gl} were screened for carbohydrate-active enzymes (CAZymes) {rb.cite('cazy2022')} "
              f"with the standalone run_dbcan tool (v{cv.get('run_dbcan') or '?'}) {rb.cite('dbcan3')}, which calls open reading frames "
              f"with Pyrodigal v{cv.get('pyrodigal') or '?'} {rb.cite('pyrodigal')} before searching the predicted proteins against "
              f"{mtxt2} ({dbtxt}) {rb.cite('dbcan2')}; a gene was counted as a CAZyme when "
              f"{'both methods' if CZM.get('min_tools', 2) >= 2 and len(mm) == 2 else 'at least two methods' if CZM.get('min_tools', 2) >= 2 else 'the method'} "
              f"agreed. Resulting hits were binned into the standard CAZy classes (glycoside hydrolases, GH; glycosyltransferases, GT; "
              f"polysaccharide lyases, PL; carbohydrate esterases, CE; auxiliary activities, AA; carbohydrate-binding modules, CBM); "
              f"comparing the family complements of the {'two genomes' if two else 'genomes'} then identified which families are shared "
              f"and which are genome-specific (Tables ⟦ST:cazy⟧ and ⟦ST:cazypa⟧; Fig. ⟦SF:cazy⟧). "
              + ("This analysis was interpreted as supplementary evidence of genomic and functional coherence between the strains."
                 if CZM.get("scope") == "reclass" else
                 "This analysis was used to compare the carbohydrate-active enzyme repertoire of the strain(s) studied with those of the "
                 "other genomes of the dataset."), style="Paragraph")
        else:   # résultats d'une version antérieure (protéines Prodigal)
            P(f"Carbohydrate-active enzymes (CAZymes) {rb.cite('cazy2022')} were annotated in the proteins of {gl} "
              f"with run_dbcan (dbCAN3) {rb.cite('dbcan3')}, combining {mtxt}; a gene was counted as a CAZyme when "
              f"{'both methods' if CZM.get('min_tools', 2) >= 2 and len(mm) == 2 else 'at least two methods' if CZM.get('min_tools', 2) >= 2 else 'the method'} "
              f"agreed. Glycoside hydrolases (GH), glycosyltransferases (GT), polysaccharide lyases (PL), carbohydrate esterases "
              f"(CE), auxiliary activities (AA) and carbohydrate-binding modules (CBM) were compared between strains "
              f"(Tables ⟦ST:cazy⟧ and ⟦ST:cazypa⟧; Fig. ⟦SF:cazy⟧).", style="Paragraph")
    if SMASH:
        vers = sorted({r.get("version", "") for r in SMASH.values() if r.get("version")})
        P(f"Biosynthetic gene clusters (BGCs) of secondary metabolites were predicted in the genomes of "
          f"{andjoin([short(i) if i in g.index else i for i in SMASH])} with the antiSMASH web server "
          f"(version {', '.join(vers) or '?'}) {rb.cite('antismash8')}, using relaxed detection strictness, gene prediction with "
          f"Prodigal, KnownClusterBlast and comparison with the MIBiG database {rb.cite('mibig4')}. The number and types of BGC "
          f"regions were compared between strains (Tables ⟦ST:smash⟧ and ⟦ST:smashpa⟧; Fig. ⟦SF:smash⟧).", style="Paragraph")
    if len(OSMO):
        oc = [c for c in OSMO.columns if c not in ("Category", "Gene", "Product", "Profile")]
        P(("To assess whether the differing salt requirements reported in the original species descriptions correspond to a "
           "difference in osmoadaptation gene content, the" if mode == "reclass" else "The") +
          f" genomes of {andjoin([md_species(' '.join(c.split()[:2])) + (' ' + ' '.join(c.split()[2:]) if len(c.split()) > 2 else '') for c in oc])} "
          f"were screened for the bacterial compatible-solute biosynthesis, transport and ion-homeostasis gene set (ectoine, "
          f"trehalose, glycine betaine/proline, and potassium/sodium transport systems) {rb.cite('empadinhas2008')}. Proteins "
          f"predicted with Prodigal v{v.get('Prodigal', '?')} {rb.cite('prodigal')} were searched with hmmsearch (HMMER "
          f"v{v.get('HMMER', '?')}) {rb.cite('hmmer')} against gene-specific NCBIfam/TIGRFAM and Pfam profile HMMs "
          f"{rb.cite('ncbifam', 'interpro2025')} using their trusted cut-offs, and the presence and copy number of each gene "
          f"were compared (Table ⟦ST:osmo⟧).", style="Paragraph")

    # =========================================================== RESULTS AND DISCUSSION
    H1("Results and discussion")
    who_ = ('strain ' + fl) if mode == 'novel' else 'the type strains studied'
    P(V("rd0", f"The results below place {who_} using {'phenotypic and chemotaxonomic data together with ' if mode == 'novel' else ''}"
               f"16S rRNA gene phylogenies and whole-genome comparisons.",
        f"The taxonomic position of {who_} was examined at several levels: {'phenotype, chemotaxonomy, ' if mode == 'novel' else ''}"
        f"16S rRNA gene phylogeny and genome-based relatedness.",
        f"Evidence from {'phenotypic, chemotaxonomic, ' if mode == 'novel' else ''}phylogenetic and phylogenomic analyses is "
        f"presented in turn for {who_}."))
    sub("Morphological, physiological and chemotaxonomic characteristics")
    if mode == "novel":
        P(f"{tbc('morphology, growth on media, colour of colonies/mycelium, growth ranges (temperature, pH, NaCl) and main physiological features of strain ' + plain(fl))} "
          f"Detailed physiological characteristics are provided in Table ⟦T:t2⟧ and the species description"
          + ("; the complete set of characters reported for the reference type strains, with their sources, is given in "
             "Table ⟦ST:physall⟧." if plan.get("t_phys_all") else "."), style="Paragraph")
        P(f"{tbc('chemotaxonomic characteristics: cell-wall diamino acid, whole-cell sugars, polar lipids (Fig. ⟦SF:tlc⟧), major fatty acids (Table ⟦T:t3⟧) and menaquinones')}")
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
                  + "; ".join(bits) + " (Tables ⟦T:t2⟧ and ⟦T:t3⟧). [VERIFY]")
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
           + " | ".join(lines) + " (Tables ⟦T:t2⟧ and ⟦T:t3⟧). " if lines else "") + tbc("comparison and discussion of the phenotypic differences")
          + " [VERIFY]", style="Paragraph")
    s1f = ctx.p("rrna", "Table_S1_16S_deposit_vs_genome.tsv")
    try:
        S1 = pd.read_csv(s1f, sep="\t", dtype=str).fillna("") if s1f.exists() else table_s1_16S(ctx)
    except Exception as e:
        log.warning(f"[Article] Table S1 16S : {e}")
        S1 = pd.DataFrame()
    S1_all = S1.copy()   # le tableau supplémentaire garde toutes les souches, même sans copie comparable (D-89)
    if len(S1):
        sub("Genome dataset and 16S rRNA gene sequence consistency")
        S1 = S1[pd.to_numeric(S1["Best identity (%)"], errors="coerce").notna()]
        bi = S1["Best identity (%)"].astype(float)
        thr = float(cfg.get("s16_consistency_min", 99.0))
        low = S1[bi < thr]
        txt = (f"For the {len(S1)} type strains with both a deposited 16S rRNA gene sequence and a genome assembly, the deposit "
               f"matched the genome-extracted copies with best-copy identities of {bi.min():.2f}–{bi.max():.2f}% (median "
               f"{bi.median():.2f}%; Table ⟦ST:s16⟧)")
        st_ = S1["Status"] if "Status" in S1 else pd.Series(["kept"] * len(S1))
        exc = S1[st_ == "excluded"]
        low = low[~low.index.isin(exc.index)]
        if len(exc):
            one = len(exc) == 1
            txt += ((". The assembly attributed to " if one else ". The assemblies attributed to ")
                    + andjoin([f"*{r['Species']}* {r['Strain']}" for _, r in exc.iterrows()])
                    + (" did not match the deposited sequence of the type strain (best identity " if one else
                       " did not match the deposited sequences of the type strains (best identities ")
                    + andjoin([f"{r['Best identity (%)']}%" for _, r in exc.iterrows()])
                    + ("), which indicates a misattributed or contaminated assembly; it was therefore excluded from all "
                       "genome-based analyses, and the species was represented in the 16S rRNA gene phylogeny by its "
                       "deposited sequence only (Table ⟦ST:notincl⟧)" if one else
                       "), which indicates misattributed or contaminated assemblies; they were therefore excluded from all "
                       "genome-based analyses, and these species were represented in the 16S rRNA gene phylogeny by their "
                       "deposited sequences only (Table ⟦ST:notincl⟧)"))
        if len(low):
            txt += ("; slightly lower values were obtained for " if len(exc) else ". Lower values were obtained for ") + \
                   andjoin([f"*{r['Species']}* {r['Strain']} ({r['Best identity (%)']}%)" for _, r in low.iterrows()]) + \
                   f", which remained above the exclusion threshold and were kept {tbc('explain: sequencing errors in the older deposit, or intragenomic heterogeneity')}"
        if not len(exc) and not len(low):
            txt += ", confirming that each assembly corresponds to the strain to which it is attributed"
        P(txt + ".", style="Paragraph")
    sub("Phylogenetic characteristics")
    if mode in ("novel", "member") and f0:
        if rk16:
            a1 = rk16[0]
            follow = f", followed by {short(rk16[1][0])} ({rk16[1][1]:.2f}%)" if len(rk16) > 1 else ""
            last = rk16[1][1] if len(rk16) > 1 else a1[1]
            acc16 = tbc('accession') if mode == 'novel' else (g.loc[f0, 'acc_16S'] or 'n.d.')
            L16 = len(seq16) if seq16 is not None else '?'
            P(V("r16", f"Strain {fl} yielded a 16S rRNA gene sequence of {L16} bp (GenBank {acc16}). Compared with the type strains "
                       f"of {G}, it was most similar to {short(a1[0])} ({a1[1]:.2f}%){follow}; similarities to the remaining "
                       f"type strains did not exceed {last:.2f}%.",
                f"The {L16}-bp 16S rRNA gene sequence of strain {fl} (GenBank {acc16}) placed it among members of {G}. "
                f"The highest similarity was with {short(a1[0])} ({a1[1]:.2f}%){follow}, and all other type strains showed "
                f"{last:.2f}% or less.",
                f"Pairwise comparisons of the 16S rRNA gene sequence of strain {fl} ({L16} bp; GenBank {acc16}) identified "
                f"{short(a1[0])} as its closest relative ({a1[1]:.2f}% similarity){follow}; values for the other {G} "
                f"type strains were at most {last:.2f}%."))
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
            trees_ = "the maximum-likelihood (Fig. ⟦F:ml16⟧), neighbour-joining (Fig. ⟦SF:nj16⟧) and maximum-parsimony (Fig. ⟦SF:mp16⟧) trees"
            if same:
                P(V("tree16", f"In {trees_}, strain {fl} grouped with {nb_txt}" + (f" (support: {sup})" if sup else "") + ".",
                    f"The three 16S rRNA gene-based reconstructions agreed: strain {fl} fell in the clade containing {nb_txt} in "
                    f"{trees_}" + (f" (support: {sup})" if sup else "") + ".",
                    f"Whatever the treeing method, strain {fl} clustered with {nb_txt} (" + trees_.replace("the ", "", 1)
                    + (f"; support: {sup}" if sup else "") + ")."))
            else:
                P(f"In the maximum-likelihood tree (Fig. ⟦F:ml16⟧), strain {fl} clustered with {nb_txt}, but its position changed "
                  f"in the neighbour-joining and maximum-parsimony trees (Figs ⟦SF:nj16⟧ and ⟦SF:mp16⟧) {tbc('discuss')}.")
    else:
        for r in D["reclass"] + [r for res in D["interps"] for r in res if r["kind"] == "distinct"][:3]:
            ok = cluster_txt(ctx, r["senior"], r["junior"])
            s16 = f"Their 16S rRNA gene sequences shared {r['r16'][0]:.2f}% similarity. " if r["r16"] else ""
            P(f"{s16}" + V("rtree", f"In the 16S rRNA gene trees (Fig. ⟦F:ml16⟧, Figs ⟦SF:nj16⟧ and ⟦SF:mp16⟧) and the core-genome tree "
                                   f"(Fig. ⟦F:core⟧), {short(r['senior'])} and {short(r['junior'])} {ok}.",
                           f"Considering the three 16S rRNA gene trees (Fig. ⟦F:ml16⟧, Figs ⟦SF:nj16⟧ and ⟦SF:mp16⟧) together with "
                           f"the core-genome phylogeny (Fig. ⟦F:core⟧), {short(r['senior'])} and {short(r['junior'])} {ok}."))
    sub("Genomic characteristics")
    if mode == "novel":
        s, gc, st = gstats(f0)
        auth16 = ""
        if f_src == "Sanger" and len(D["r16"]) and f0 in D["r16"].index and D["r16"].loc[f0, "identity_max"]:
            auth16 = V("auth16", f"The Sanger-derived 16S rRNA gene sequence of strain {fl} matched the copy recovered from its genome "
                                 f"({D['r16'].loc[f0, 'identity_max']}% identity), confirming that the genome belongs to the strain studied. ",
                       f"Identity between the PCR-amplified 16S rRNA gene and the genome-encoded copy reached "
                       f"{D['r16'].loc[f0, 'identity_max']}%, which confirms the authenticity of the assembly. ")
        elif f_src != "Sanger":
            auth16 = f"{tbc('authenticity: comparison of the Sanger and genome-derived 16S rRNA gene sequences')} "
        P(f"{auth16}" + V("gsize", "The assembled genome of strain ", "The draft genome of strain ", "Assembly of the genome of strain ")
          + f"{fl} " + V("gsize2", "comprises", "totals", "measures") + f" {fnum(s / 1e6, 1)} Mbp ({int(s):,} bp)"
          + (f", in {st.get('contigs')} contigs (N50 {fnum(st.get('n50', 0) / 1000, 1)} kb)" if st.get("contigs") else "")
          + f", with a DNA G+C content of {fnum(gc, 1)}% (Table ⟦T:t1⟧). "
          + ((lambda Q: (f"Its estimated completeness is {fnum(Q['completeness'], 1)}% and its contamination "
                         f"{fnum(Q['contamination'], 1)}% ("
                         + ("CheckM2 " + rb.cite('checkm2') if Q.get('qc_method') == 'CheckM2' else
                            "estimated from the 120 bacterial single-copy marker genes " + rb.cite('gtdb_bac120', 'hmmer') + " [VERIFY with CheckM2]")
                         + "). " + ("These values are within" if Q['completeness'] >= 95 and Q['contamination'] <= 5 else
                                    "[VERIFY: these values are outside]") + " ")
              if Q and Q.get("completeness") is not None else
              f"Its estimated completeness is {tbc('%')} and its contamination {tbc('%')}. These values are within ")
             (qc_load(ctx).get(f0)))
          + f"the limits recommended for genome-based taxonomy (≥95% completeness, ≤5% contamination) "
          f"{rb.cite('checkm', 'riesco2024')} (Table ⟦T:t1⟧). "
          + genome_feature_counts(ctx, f0, fl))
        cp = clade_phrase(f0)
        ph = [k for k in ("GBDP", "core") if k in cp]
        nb = cp[ph[0]][0] if ph else []
        nb_txt = (andjoin([short(x) for x in nb[:2] if x in g.index]) + (f" and {len(nb) - 2} other type strains" if len(nb) > 2 else "")) if nb else ""
        pos_ = ((f"grouped with {nb_txt}" + (" (Fig. ⟦F:core⟧; the GBDP tree is still to be imported from TYGS)" if "GBDP" not in cp else ""))
                if nb_txt else tbc("position in the phylogenomic trees"))
        P(V("phg", f"Whole-genome (GBDP; Fig. ⟦F:gbdp⟧) and core-genome (Fig. ⟦F:core⟧) phylogenies refined this picture: strain {fl} {pos_}. ",
            f"At the genome scale, both the GBDP tree (Fig. ⟦F:gbdp⟧) and the core-gene tree (Fig. ⟦F:core⟧) showed that strain {fl} {pos_}. ",
            f"Phylogenomic reconstructions confirmed the 16S rRNA gene results; in the GBDP (Fig. ⟦F:gbdp⟧) and core-genome "
            f"(Fig. ⟦F:core⟧) trees, strain {fl} {pos_}. ")
          + V("ogr", f"Between strain {fl} and the type strains of all {G} species, ",
              f"Compared with every {G} type strain, strain {fl} gave ",
              f"Against the type strains of the genus, ")
          + (f"dDDH, ANI and AAI values of {rng(d_all)}, {rng(a_all)} and {rng(b_all)}, respectively, " if a_all else "dDDH, ANI and AAI values ")
          + V("ogr2", f"well below the species boundaries (70% dDDH; 95–96% ANI; 95% AAI) {rb.cite('ggdc2013', 'fastani', 'konstantinidis2005')} "
                      f"(Table ⟦T:t4⟧; Fig. ⟦F:heat⟧).",
              f"that remain under the thresholds accepted for species delineation (70%, 95–96% and 95%, respectively) "
              f"{rb.cite('ggdc2013', 'fastani', 'konstantinidis2005')} (Table ⟦T:t4⟧; Fig. ⟦F:heat⟧).")
          + ("" if D["ddh"] else f" {tbc('dDDH values from TYGS')}")
          + pocp_sentence(ctx, f0, fl, G, rb)
          + V("ogr3", f" Taken together, relatedness indices and phylogenomic placement indicate that strain {fl} belongs to a "
                      f"species of {G} that has not been described.",
              f" Genome-based evidence therefore separates strain {fl} from all recognised species of {G}.",
              f" These genomic data consistently support the recognition of strain {fl} as a new species of {G}."))
    elif mode == "reclass":
        P(f"The genome sizes of the type strains studied ranged from "
          f"{fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'size_bp'], errors='coerce').min() / 1e6, 1)} to "
          f"{fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'size_bp'], errors='coerce').max() / 1e6, 1)} Mbp, with G+C contents "
          f"of {fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'gc'], errors='coerce').min(), 1)}–"
          f"{fnum(pd.to_numeric(gt.loc[gt.role == 'ingroup', 'gc'], errors='coerce').max(), 1)}%; all genome assemblies met the "
          f"quality criteria (≥95% completeness, ≤5% contamination) recommended for taxonomic purposes {rb.cite('checkm', 'riesco2024')} (Table ⟦T:t1⟧).")
        for r in D["reclass"]:
            dd_ = (f"a dDDH value of {r['dDDH_txt']}%" if r["dDDH"] is not None else f"{tbc('dDDH (TYGS)')}")
            P(V("rsh", f"Between {short(r['senior'])} and {short(r['junior'])}, {dd_}, ANI of {r['ANI']:.1f}% and AAI of "
                       f"{fnum(r['AAI'], 1)}% were obtained (Table ⟦T:t4⟧; Fig. ⟦F:heat⟧), exceeding the species cut-offs "
                       f"(70% dDDH; 95–96% ANI; 95% AAI) {rb.cite('ggdc2013', 'fastani', 'konstantinidis2005')}.",
                f"The two type strains, {short(r['senior'])} and {short(r['junior'])}, gave {dd_}, an ANI of {r['ANI']:.1f}% and an "
                f"AAI of {fnum(r['AAI'], 1)}% (Table ⟦T:t4⟧; Fig. ⟦F:heat⟧); each index is above the threshold used to separate "
                f"species {rb.cite('ggdc2013', 'fastani', 'konstantinidis2005')}.")
              + (f" With a dDDH between 70 and 79%, the pair falls in the range proposed for distinguishing subspecies "
                 f"{rb.cite('subspecies2014')}." if r["kind"] == "subspecies" else ""))
            other_txt = other_strains_sentence(ctx, D, r, step_date(ctx, "genomes"))
            if other_txt:
                P(other_txt)
            ys, yj = str(r.get("year_senior", "")), str(r.get("year_junior", ""))
            same_year = ys and ys == yj and ys != "9999"
            if r["kind"] == "subspecies":
                ep_s, ep_j = g.loc[r['senior'], 'species'].split()[1], g.loc[r['junior'], 'species'].split()[1]
                sp_s = g.loc[r['senior'], 'species']
                P(f"Under Rule 50b of the International Code of Nomenclature of Prokaryotes (ICNP) {rb.cite('icnp2023')}, a species "
                  f"lowered to the rank of subspecies keeps its epithet, and Rule 45 requires the subspecies containing the type "
                  f"strain of the species to bear the species epithet. We therefore propose *{sp_s} subsp. {ep_j}* comb. nov. "
                  f"for {full(r['junior'])}, which, by Rule 40d, also establishes *{sp_s} subsp. {ep_s}* for the subspecies that "
                  f"includes the type strain of {md_species(sp_s)}."
                  + (f" {tbc('Both epithets date from ' + ys + ': check which was validly published first (Rule 42)')}" if same_year else ""))
            elif same_year:
                P(f"Both names were validly published in {ys}. Rule 42 of the ICNP {rb.cite('icnp2023')} retains the earliest "
                  f"legitimate epithet when taxa are united; when two epithets share the same date, the authors who first unite "
                  f"the taxa choose between them, and that choice must be followed. We retain {full(r['senior'])} and propose "
                  f"{full(r['junior'])} as its later heterotypic synonym {tbc('confirm the exact dates of valid publication (IJSEM issue / Validation List); if they differ, the earlier name has priority')}.")
            else:
                P(V("r42", f"Because {full(r['senior'])} was validly published before {full(r['junior'])}, Rule 42 of the ICNP "
                           f"{rb.cite('icnp2023')} gives priority to the earlier epithet; we therefore propose that "
                           f"{full(r['junior'])} be treated as a later heterotypic synonym of {full(r['senior'])}.",
                    f"Applying Rule 42 of the ICNP {rb.cite('icnp2023')}, under which the earliest legitimate epithet is retained when "
                    f"two species are united, we propose {full(r['junior'])} as a later heterotypic synonym of {full(r['senior'])}, "
                    f"which has priority ({ys} versus {yj})."))
    else:
        for u, ref in D["member"]:
            c = pair_values(ctx, u, ref)   # valeurs avec l'espèce de rattachement elle-même (aussi entre génomes personnels)
            ani_t = f"an ANI value of {fnum(c['ANI'], 1)}%" if not pd.isna(c["ANI"]) else tbc("ANI")
            aai_t = f"an AAI value of {fnum(c['AAI'], 1)}%" if not pd.isna(c["AAI"]) else tbc("AAI")
            P(f"Strain {md_species(g.loc[u, 'species'])} shared {ani_t}, {aai_t} and "
              + (f"a dDDH value of {c['dDDH_txt']}%" if c["dDDH"] is not None else tbc("dDDH (TYGS)"))
              + f" with {short(ref)}, indicating that it belongs to this species (Table ⟦T:t4⟧).")
        if not D["member"]:
            P(f"No pair of type strains exceeded the species delineation thresholds. {tbc('discussion')}")
    if D.get("caai") is not None and D["mode"] in ("novel", "reclass", "member"):
        foc_ = (D["novel"] or [m[0] for m in D["member"]] or [x for r in D["reclass"] for x in (r["senior"], r["junior"])])[:2]
        cv, inner = [], []
        for f_ in foc_:
            for j_ in [x for x in D["ing"] if x != f_]:
                c_ = caai_pair(D["caai"], f_, j_)
                if pd.isna(c_):
                    continue
                if j_ in foc_:
                    if f_ < j_:
                        inner.append((c_, f_, j_))
                else:
                    cv.append((c_, f_, j_))
        if cv or inner:
            cv.sort(key=lambda t: -t[0])
            top_ = inner[0] if inner else cv[0]
            rest_ = cv if inner else cv[1:]
            P(f"Core-proteome AAI values (Table ⟦T:t4⟧) followed the same pattern, the highest value ({fnum(top_[0], 1)}%) being "
              f"obtained between {short(top_[1])} and {short(top_[2])}" + (f", whereas values with the other type strains ranged from "
              f"{fnum(min(t[0] for t in rest_), 1)} to {fnum(max(t[0] for t in rest_), 1)}%" if rest_ else "") + ".")
    if DIST:
        parts_ = []
        for m_, r_ in DIST.items():
            nmx = "POCPu" if m_ == "POCP" else m_
            tr_ = r_.get("troughs") or []
            parts_.append(f"{nmx} values ranged from {fnum(r_['min'], 1)} to {fnum(r_['max'], 1)}% (n = {r_['n']} pairs)"
                          + (f", with a trough at about {andjoin([f'{t:g}%' for t in tr_])}" if tr_ else ""))
        P(f"The frequency distribution of the pairwise values among the type strains (Fig. ⟦SF:dist⟧) was examined following "
          f"Du et al. {rb.cite('du2022')}: " + "; ".join(parts_) + ". "
          + tbc("interpret the troughs as possible genus boundaries and compare with the 50% POCP and ~65% AAI thresholds"))
    if CHT:
        sub("In silico chemotaxonomic analysis")
        for t_ in CHT["results"]:
            P(t_.replace("Fig. X", "Fig. ⟦F:chem⟧").replace("Fig. S1", figdot), style="Paragraph")
    if SMASH:
        sub("Secondary metabolite biosynthetic gene clusters")
        P(smash_results_text(D, SMASH, short, rb), style="Paragraph")
    if len(CZC):
        sub("Carbohydrate-active enzymes")
        P(cazy_results_text(CZC, CZF, mode), style="Paragraph")
    if GTI:
        P(gtdb_results_text(ctx, D, short), style="Paragraph")
    if len(OSMO):
        sub("Osmoadaptation gene content")
        P(osmo_results_text(OSMO, mode, rb), style="Paragraph")
    H2("Conclusion")
    if mode == "novel":
        ev_ = novel_evidence_summary(ctx, D, f0, fl, G, short, clade_phrase)
        if ev_:
            P(ev_, style="Paragraph")
        P(V("conc", f"Phylogenetic, genomic, phenotypic and chemotaxonomic data concur in distinguishing strain {fl} from the "
                    f"recognised species of {G}. We therefore propose the new species {newsp.rstrip('.')}., with {fl} as its type strain.",
            f"Strain {fl} differs from all {G} species with validly published names in its genome relatedness values, its "
            f"phylogenetic position and its phenotype. It is proposed as the type strain of {newsp.rstrip('.')}.",
            f"On the basis of the evidence presented, strain {fl} is considered to represent a novel species of the genus {G}, "
            f"for which we propose the name {newsp.rstrip('.')}."), style="Paragraph")
    elif mode == "reclass":
        P(V("rconc", "Genome relatedness indices and phylogenies converge on the same conclusion, which leads us to propose ",
            "Together, these results justify ", "All lines of genomic evidence support ")
          + "; ".join((f"the union of {full(r['junior'])} with {md_species(g.loc[r['senior'], 'species'])} at subspecies level"
                       if r["kind"] == "subspecies" else
                       f"the reclassification of {full(r['junior'])} as a later heterotypic synonym of {full(r['senior'])}")
                      for r in D["reclass"]) + ".", style="Paragraph")
    else:
        P(tbc("conclusion"), style="Paragraph")

    # =========================================================== DESCRIPTIONS
    if mode == "novel":
        s, gc, _ = gstats(f0)
        if new_genus:
            # ICNP Règles 27(2) et 33a : nom suivi de « gen. nov. », étymologie, propriétés, espèce type (Note 2 de la Règle 27 :
            # le genre et l'espèce doivent être validement publiés ensemble)
            hp = doc.add_paragraph(style=S("Heading 1"))
            add_rich(hp, f"Description of *{new_genus}* gen. nov.")
            P(f"*{new_genus}* ({tbc('etymology of the genus name: pronunciation, Latin/Greek elements, gender')}).")
            P(f"{tbc('genus-level traits shared by the members: Gram reaction, cell shape, motility, oxygen requirement, major menaquinone(s), polar lipids, major fatty acids, peptidoglycan diamino acid')} "
              f"The genomic DNA G+C content of the type species is {fnum(gc, 1)} mol%. The genus is separated from its closest "
              f"relatives by its position in phylogenomic trees and by POCPu values below the genus boundary "
              f"{tbc('verify the POCPu and AAI values in the text')}. The type species is *{new_genus} {epithet}*.")
        hp = doc.add_paragraph(style=S("Heading 1"))
        add_rich(hp, f"Description of *{sp_genus} {epithet}* " + ("sp. nov." if not new_genus else "sp. nov."))
        P(f"*{sp_genus} {epithet}* ({tbc('etymology: pronunciation, Latin form and meaning')}).")
        P(f"{tbc('cell morphology, Gram reaction, oxygen requirement, colony/mycelium characteristics, growth ranges and optima (temperature, pH, NaCl), substrates used, enzymatic activities, chemotaxonomic features')} "
          f"The genome is approximately {fnum(s / 1e6, 1)} Mbp long and its DNA G+C content is {fnum(gc, 1)} mol% (genome-derived).")
        P(V("ts", f"The type strain, {fl} (= {tbc('two culture collection numbers in different countries (ICNP Rule 30(3b))')}), was isolated from "
                  f"{tbc('isolation source, location, country')}. GenBank accession numbers: 16S rRNA gene, {tbc('16S accession')}; "
                  f"genome, {tbc('genome accession')}.",
            f"The type strain is {fl} (= {tbc('two culture collection numbers in different countries (ICNP Rule 30(3b))')}), recovered from "
            f"{tbc('isolation source, location, country')}. Its 16S rRNA gene and genome sequences are available in GenBank under "
            f"{tbc('16S accession')} and {tbc('genome accession')}, respectively."))
    elif mode == "reclass":
        for r in D["reclass"]:
            sen, jun = r["senior"], r["junior"]
            k = D["desc"].get(g.loc[sen, "species"], "")
            size = fnum(float(g.loc[sen, 'size_bp']) / 1e6, 2) if str(g.loc[sen, 'size_bp']) not in ("", "nan") else "?"
            by = ""
            if k and rb.text(k):
                ay = _author_year(rb.text(k))
                by = re.sub(r" ((?:19|20)\d{2}|n\.d\.)$", r" (\1)", ay)
            amend = emended_amendments(D, sen, jun)
            amend_txt = " ".join(amend) if amend else tbc("characteristics that differ between the type strains")
            ts = str(g.loc[sen, 'lpsn_type_strains']).split("; ")
            ts_txt = f"{Tm(ts[0])}" + (f" (= {' = '.join(Tm(x) for x in ts[1:])})" if len(ts) > 1 else "")
            if r["kind"] == "subspecies":
                # ICNP Règle 46 : la création d'une sous-espèce crée automatiquement la sous-espèce type (Deinococcus, modèle)
                spn = g.loc[sen, "species"]
                ep1, ep2 = spn.split()[1], g.loc[jun, "species"].split()[1]
                for sub_i, ep in ((sen, ep1), (jun, ep2)):
                    hp = doc.add_paragraph(style=S("Heading 1"))
                    add_rich(hp, f"Description of *{spn} subsp. {ep}* subsp. nov.")
                    other_ep = ep2 if ep == ep1 else ep1
                    tsi = str(g.loc[sub_i, 'lpsn_type_strains']).split("; ")
                    P(f"*{spn} subsp. {ep}* ({ep}. {tbc('etymology as in the original description')}).")
                    P(f"The description is as provided by {by or tbc('authors (year)')} {rb.cite(k) if k else ''} with the following "
                      f"additions. *{spn} subsp. {ep}* subsp. nov. can be differentiated from *{spn} subsp. {other_ep}* subsp. nov. "
                      f"by OGRI values (ANI and dDDH) {tbc('and phenotypic characteristics')}. The genomic G+C content of the type "
                      f"strain is {fnum(g.loc[sub_i, 'gc'], 1)}% and its genome size is "
                      f"{fnum(float(g.loc[sub_i, 'size_bp']) / 1e6, 1) if str(g.loc[sub_i, 'size_bp']) not in ('', 'nan') else '?'} Mbp.")
                    P(f"The type strain is {Tm(tsi[0])}" + (f" (= {' = '.join(Tm(x) for x in tsi[1:])})" if len(tsi) > 1 else "")
                      + f". The GenBank assembly accession number of the genome of the type strain is {g.loc[sub_i, 'assembly']}"
                      + (f" and the accession number of its 16S rRNA gene sequence is {g.loc[sub_i, 'acc_16S']}" if g.loc[sub_i, 'acc_16S'] else "")
                      + ".")
                continue
            hp = doc.add_paragraph(style=S("Heading 1"))
            add_rich(hp, f"Emended description of {md_species(g.loc[sen, 'species'])} {g.loc[sen, 'authority']}")
            P(f"Synonym: {full(jun)}.")
            giv = rb.cite(k) if (k and rb.style == "authoryear") else f"by {by or tbc('authors (year)')} {rb.cite(k) if k else tbc('reference')}"
            P(f"The description is as given {giv} with the "
              f"following amendments. {amend_txt} The genome size of the type strain is {size} Mbp and the G+C content of its "
              f"genomic DNA is {fnum(g.loc[sen, 'gc'], 1)} mol% (genome-derived). [VERIFY amendments against the original descriptions]")
            a16_ = g.loc[sen, 'acc_16S'] or tbc('16S accession')
            P(V("ets", f"The type strain is {ts_txt}. GenBank accession numbers: 16S rRNA gene, {a16_}; genome assembly, {g.loc[sen, 'assembly']}.",
                f"Type strain: {ts_txt}. Its 16S rRNA gene sequence ({a16_}) and genome assembly ({g.loc[sen, 'assembly']}) are "
                f"available from GenBank."))

    # ---------------- comb. nov. et gen. nov. demandés (transfers)
    this_auth = str(cfg.get("authority_this_study", "") or "").strip() or tbc("authors of this study and year, e.g. Saker et al. 2027")
    if TR:
        H2("Taxonomic conclusions")
        P(V("tconc", "On the basis of the genome relatedness indices (AAI, POCPu) and phylogenomic placements reported above, we propose ",
            "Genus-level evidence (AAI, POCPu and core-genome phylogeny) leads us to propose ")
          + andjoin([f"the transfer of {full(x['i'])} to " + (f"the new genus *{x['to']}*" if x["new_genus"] else f"the genus *{x['to']}*")
                     for x in TR]) + f". {tbc('summarise the genus-level evidence: AAI and POCPu ranges, monophyly')}")
        done_gen = set()
        for x in TR:
            i = x["i"]
            old = g.loc[i, "species"]
            ep = x["epithet"] or old.split()[1]
            auth = str(g.loc[i, "authority"] or "")
            m_ = re.match(r"^(?:corrig\.\s*)?\(([^)]+)\)", auth)
            basauth = m_.group(1) if m_ else re.sub(r"^corrig\.\s*", "", auth)
            newname = f"{x['to']} {ep}"
            if x["new_genus"] and x["to"] not in done_gen:
                done_gen.add(x["to"])
                hp = doc.add_paragraph(style=S("Heading 1"))
                add_rich(hp, f"Description of *{x['to']}* gen. nov.")
                P(f"*{x['to']}* ({tbc('etymology of the new genus name, with gender')}).")
                ts_ = [y for y in TR if y["to"] == x["to"]][0]
                tsname = f"{x['to']} {ts_['epithet'] or g.loc[ts_['i'], 'species'].split()[1]}"
                P(f"{tbc('genus-level characteristics: cell morphology, Gram reaction, motility, oxygen relation, peptidoglycan, menaquinones, polar lipids, major fatty acids, and the traits separating it from the closest genera')} "
                  f"The genomic DNA G+C content of the type species is {fnum(g.loc[ts_['i'], 'gc'], 1)} mol%. "
                  f"Type species: *{tsname}* comb. nov.")
            hp = doc.add_paragraph(style=S("Heading 1"))
            add_rich(hp, f"Description of *{newname}* ({basauth}) comb. nov.")
            P(f"Basonym: {md_species(old)} {auth}.")
            P(f"*{ep}* ({tbc('etymology as in the original description; adapt the gender of an adjectival epithet to the new genus (Rules 12c and 41a)')}).")
            k = D["desc"].get(old, "")
            ts = str(g.loc[i, 'lpsn_type_strains']).split("; ")
            giv = (f"{rb.cite(k)}" if (k and rb.style == "authoryear") else
                   f"by {(_author_year(rb.text(k)) if k and rb.text(k) else tbc('authors (year)'))} {rb.cite(k) if k else ''}")
            P(f"The description is as given for {md_species(old)} {giv}. {tbc('main features of the species, if desired')} The type strain is {Tm(ts[0])}"
              + (f" (= {' = '.join(Tm(y) for y in ts[1:])})" if len(ts) > 1 else "")
              + f". GenBank accession numbers: 16S rRNA gene, {g.loc[i, 'acc_16S'] or tbc('16S accession')}; genome assembly, "
              f"{g.loc[i, 'assembly']}. The genomic DNA G+C content of the type strain is {fnum(g.loc[i, 'gc'], 1)} mol%. "
              f"Authority of the new combination: *{newname}* ({basauth}) {this_auth} (Rule 34a).")

    # =========================================================== TABLES
    H2("Tables")
    rbn = lambda s: s.replace("[checkm]", rb.cite("checkm"))
    set_orientation(doc, landscape=True)
    docx_table(doc, "⟦T:t1⟧", cap["c1"][0], *plan["t1"], notes=[rbn(n) for n in cap["c1"][1]], widths=TABLE1_W)
    set_orientation(doc, landscape=False)
    plan_rb = table_plan(ctx, D, rb=rb)  # en-têtes des tableaux 2/3 avec les numéros de références
    docx_table(doc, "⟦T:t2⟧", cap["c2"][0], None, *plan_rb["t2"], notes=cap["c2"][1])
    docx_table(doc, "⟦T:t3⟧", cap["c3"][0], None, *plan_rb["t3"], notes=cap["c3"][1])
    for k, blk in enumerate(plan["t4"]):
        num = "⟦T:t4⟧" if len(plan["t4"]) == 1 else f"⟦T:t4⟧{'abcdefghij'[k]}"
        docx_table(doc, num, cap["c4"][0], *blk, notes=cap["c4"][1])

    # =========================================================== FIGURE CAPTIONS
    P("Figure captions", style="Normal", bold=True)
    who = f"strain {fl}" if mode == "novel" else "the type strains studied"
    rel = (f"This illustrates the taxonomic position of strain {fl} relative to the other species of the genus."
           if mode == "novel" else f"This illustrates the relationships among the type strains of the genus {G}.")
    caps = [
        ("Fig. ⟦F:gbdp⟧", V("cgbdp", f"Whole-genome GBDP tree (TYGS) of {who} and the type strains of {G} species, inferred with FastME "
                                    f"{rb.cite('fastme')} from intergenomic distances (formula d5, which also scales the branches). "
                                    f"Values at nodes are pseudo-bootstrap supports (100 replicates); midpoint rooting "
                                    f"{rb.cite('farris1972')}; outgroup, {og_md}. Assembly accessions are in parentheses.",
                          f"Genome BLAST Distance Phylogeny (GBDP) tree computed by TYGS for {who} and the type strains of the genus "
                          f"{G}. FastME {rb.cite('fastme')} was applied to d5 distances, which define the branch lengths; numbers "
                          f"above branches are pseudo-bootstrap values from 100 replicates. The tree is rooted at its midpoint "
                          f"{rb.cite('farris1972')}, with {og_md} as outgroup; GenBank assembly accessions follow each name.")
                   
                   + ("" if ctx.p("fig", "Fig1_GBDP_TYGS.png").exists() else f" {tbc('import the TYGS results to generate this figure')}")),
        ("Fig. ⟦F:heat⟧", f"Heatmap of pairwise {HP[0]} (upper triangle) and {HP[1]} (lower triangle) values (%) between {who} and the type "
                   f"strains of the genus {G}. Rows and columns are ordered according to hierarchical clustering (average "
                   f"linkage, Euclidean distance) of the {HP[0]} values; the dendrogram is shown on the left. "
                   + ("Values ≥95% correspond to the species delineation threshold (dashed line on the colour scale). "
                      if any(x in ("ANI", "AAI", "cAAI") for x in HP) else "")
                   + ("The dotted line marks the 50% POCP genus boundary. " if "POCPu" in HP else "")
                   + ("n.d., ANI not determined (below the FastANI detection limit of about 75%). " if "ANI" in HP else "n.d., not determined. ")
                   + "GenBank assembly accession numbers are given in parentheses."),
        ("Fig. ⟦F:ml16⟧", V("cml", f"Maximum-likelihood tree {ml16_texts(M16, rb, v)[2]} of nearly full-length 16S rRNA gene "
                                  f"sequences of {who} and the type strains of {G}{(', inferred with ' + TREE16_ML_APPS[M16['app']] + ' under the ' + model + ' model') if model else ''}. "
                                  f"Node labels give {ml16_texts(M16, rb, v)[1]}, shown when "
                                  f"≥{ctx.cfg.get('show_support_min', 70)}%. Outgroup, {og_md}; GenBank accessions in parentheses. "
                                  f"Bar, {scale_of(ctx, 'Fig3_16S_ML')} substitutions per nucleotide position.",
                         f"16S rRNA gene phylogeny of {who} and the type strains of the genus {G}, reconstructed by maximum likelihood "
                         f"{ml16_texts(M16, rb, v)[2]} ({TREE16_ML_APPS[M16['app']]}{(', ' + model) if model else ''}). Supports ("
                         f"{ml16_texts(M16, rb, v)[1]}) are shown at nodes when ≥{ctx.cfg.get('show_support_min', 70)}%. The tree is "
                         f"rooted with {og_md}; accession numbers follow strain designations. Bar, "
                         f"{scale_of(ctx, 'Fig3_16S_ML')} substitutions per nucleotide position.")),
        ("Fig. ⟦F:core⟧", core_caption(ctx, D, rb, who, G, og_md)),
    ]
    if CHT:
        caps.append(("Fig. ⟦F:chem⟧", CHT["legends"][0]))
    for lab, txt in caps:
        p = doc.add_paragraph(style=S("Normal"))
        add_rich(p, lab + " ", bold_all=True)
        add_rich(p, txt)
    H1("Supplementary material captions")
    scaps = [
        ("Fig. ⟦SF:nj16⟧", V("cnj", f"{'BIONJ' if M16.get('nj_method') == 'bionj' else 'Neighbour-joining'} tree {rb.cite('gascuel1997' if M16.get('nj_method') == 'bionj' else 'saitou1987')} ({nj16_text(M16, rb)}) of 16S rRNA gene sequences of {who} and "
                                   f"the type strains of {G}. Bootstrap percentages ({bs} resamplings) are given when "
                                   f"≥{ctx.cfg.get('show_support_min', 70)}%. Outgroup, {og_md}. Bar, "
                                   f"{scale_of(ctx, 'FigS1_16S_NJ')} substitutions per nucleotide position.",
                          f"16S rRNA gene tree of {who} and the type strains of the genus {G} built by neighbour joining "
                          f"{rb.cite('saitou1987')} ({nj16_text(M16, rb)}). Nodes show bootstrap support "
                          f"(%, {bs} resamplings) when ≥{ctx.cfg.get('show_support_min', 70)}%; rooted with {og_md}. Bar, "
                          f"{scale_of(ctx, 'FigS1_16S_NJ')} substitutions per nucleotide position.")),
        ("Fig. ⟦SF:mp16⟧", V("cmp", f"Maximum-parsimony {'majority-rule consensus ' if M16.get('mp_app') == 'phylip' else ''}tree "
                                   f"{rb.cite('fitch1971', 'phylip' if M16.get('mp_app') == 'phylip' else 'mpboot')} of 16S rRNA gene sequences of {who} and the "
                                   f"type strains of {G}. Bootstrap percentages ({bs} resamplings) are given when "
                                   f"≥{ctx.cfg.get('show_support_min', 70)}%. Rooted with {og_md}",
                          f"16S rRNA gene tree of {who} and the type strains of the genus {G} inferred by maximum parsimony "
                          f"{rb.cite('fitch1971', 'phylip' if M16.get('mp_app') == 'phylip' else 'mpboot')}. Nodes show bootstrap support (%, {bs} resamplings) when "
                          f"≥{ctx.cfg.get('show_support_min', 70)}%; the outgroup is {og_md}")
                    + (f". Bar, {scale_of(ctx, 'FigS2_16S_MP')} substitutions per site."
                       if scale_of(ctx, 'FigS2_16S_MP') != "cladogram" else "; drawn as a cladogram (branch lengths not to scale).")),
    ]
    if CHT:
        scaps.append(("Fig. ⟦SF:chemdot⟧", CHT["legends"][1]))
    if DIST:
        scaps.append(("Fig. ⟦SF:dist⟧",
                      f"Frequency distribution of the pairwise {andjoin(DISTN)} values (%) among the type strains of the genus {G}"
                      + (" and the strain(s) of this study" if mode == "novel" else "") +
                      f", summarised as a histogram with a bin width of 1% (method of Du et al. {rb.cite('du2022')}). "
                      f"ANI was computed with {'skani' if ani_tool_used(ctx) == 'skani' else 'FastANI'}, AAI with FastAAI "
                      f"(exact DIAMOND reciprocal-best-hit values above 90%), cAAI over the concatenated alignment of the "
                      f"single-copy core proteins, and POCPu from DIAMOND blastp unique matches (e-value <1e-5, identity >40%, "
                      f"alignment >50% of the query). Arrows point to the troughs of the distributions, which may mark "
                      f"natural boundaries between genera."))
    if mode == "novel":
        scaps.append(("Fig. ⟦SF:tlc⟧", f"Two-dimensional thin-layer chromatogram of the polar lipids of strain {fl} {tbc('staining reagents')}."))
    # tableaux et jeux de données supplémentaires
    genera_s1 = andjoin(list(dict.fromkeys([f"*{g.loc[i, 'species'].split()[0]}*" for i in list(D["ing"]) + list(D["og"])])))
    stabs = []
    S1 = S1_all
    if len(S1):
        for c_ in ("Best identity (%)", "Best differences (n)", "Worst identity (%)", "Worst differences (n)", "Aligned length (bp)"):
            if c_ in S1:
                S1[c_] = S1[c_].fillna("").astype(str).replace({"": "–", "nan": "–"})
        s1rows = S1.sort_values("role", key=lambda c: c.map({"outgroup": 2}).fillna(0))
        has_rec = "Reconstructed 16S (bp)" in S1.columns and S1["Reconstructed 16S (bp)"].fillna("").astype(str).str.len().gt(0).any()
        s1cols = (["Species", "Strain", "Deposit accession", "16S copies", "Copy length (bp)"]
                  + (["Reconstructed 16S (bp)"] if has_rec else [])
                  + ["Best identity (%)", "Best differences (n)", "Worst identity (%)", "Worst differences (n)", "Aligned length (bp)"])
        if has_rec:
            S1["Reconstructed 16S (bp)"] = S1["Reconstructed 16S (bp)"].fillna("").astype(str).replace({"": "–", "nan": "–"})
            s1rows = S1.sort_values("role", key=lambda c: c.map({"outgroup": 2}).fillna(0))
        note = table_s1_note(ctx, S1, G)
        if has_rec:
            recs = S1[S1["Reconstructed 16S (bp)"] != "–"]
            note += (" For " + andjoin([f"*{r['Species']}*" for _, r in recs.iterrows()]) + ", whose assemblies contained only "
                     "fragmented 16S rRNA gene copies (contig breaks within the rRNA operon), the fragments were placed on the "
                     "deposited sequence by BLASTn and joined into a single reconstructed sequence; identity was computed on "
                     "the reconstructed sequence over the positions covered by the genome fragments. Copies shorter than "
                     "300 bp were not compared individually.")
        found = ctx.p("rrna", "16S_deposits_found_by_strain_code.tsv")
        if found.exists() and found.stat().st_size > 1:
            ff = pd.read_csv(found, sep="\t", dtype=str).fillna("")
            if len(ff):
                note += (" The deposits of " + andjoin([f"{md_abbr(x)}" for x in ff.iloc[:, 0]]) +
                         " were not cited in the LPSN and were located in the NCBI Nucleotide database by strain designation.")
                for _, fr in ff.iterrows():
                    sp_, acc_, ttl = fr["species"], fr["accession"], str(fr.get("title", ""))
                    if sp_.lower() not in ttl.lower():
                        filed = re.match(r"^(.*?)(?:\s+strain|\s+16S|\s+gene|$)", ttl).group(1).strip()
                        note += (f" {md_abbr(sp_)}'s deposit ({acc_}) is filed under another designation, *{filed}*, rather "
                                 f"than the current binomial [VERIFY: earlier name of the same strain, or mismatched deposit].")
        shortf = S1[S1["Best identity (%)"] == "–"]
        if len(shortf):
            note += (" For " + andjoin([f"*{r['Species']}* {r['Strain']}".strip() for _, r in shortf.iterrows()])
                     + (", the assembly contains" if len(shortf) == 1 else ", the assemblies contain")
                     + " only short 16S rRNA gene fragments (<300 bp, contig breaks within the rRNA operon) that could not be "
                       "placed on the deposited sequence; no identity could therefore be calculated (–).")
        for _, r in S1[(S1["role"] == "outgroup") & (S1["Best identity (%)"] != "–")].iterrows():
            note += f" *{r['Species']}* {r['Strain']}, the outgroup, matched its genome assembly at {r['Best identity (%)']}%."
        exS1 = S1[S1.get("Status", pd.Series([""] * len(S1))) == "excluded"] if "Status" in S1 else S1.iloc[0:0]
        if len(exS1):
            note += (" † Assembly excluded from all genome-based analyses because its 16S rRNA gene copies did not match the "
                     f"deposited sequence of the type strain (best identity below {exclude_16S_settings(ctx)[1]:g}%), which "
                     "indicates a misattributed or contaminated assembly; the species was kept in the 16S rRNA gene "
                     "phylogeny with its deposited sequence (Table ⟦ST:notincl⟧).")
        stabs.append(("Table ⟦ST:s16⟧",
                      f"Comparison of NCBI-deposited 16S rRNA gene sequences with those extracted from the corresponding genome "
                      f"assemblies of {genera_s1} type strains used in this study. Each NCBI-deposited 16S rRNA gene sequence "
                      f"was aligned against every 16S rRNA gene copy recovered in silico from the corresponding whole-genome "
                      f"assembly (barrnap), scored by MUSCLE v5 alignment over the mutual core span of the alignment.",
                      s1cols, [[(f"*{r[c]}*" + ("†" if str(r.get("Status", "")) == "excluded" else "") if c == "Species"
                                 else (Tm(r[c]) if c == "Strain" else r[c])) for c in s1cols]
                               for _, r in s1rows.iterrows()], note))
    NI = not_included_table(ctx)
    if len(NI):
        nmiss = int((NI["Assembly"] == "—").sum())
        nex = len(NI) - nmiss
        stabs.append(("Table ⟦ST:notincl⟧",
                      f"Species of the genus {G} with validly published names that are absent from the genome-based analyses "
                      f"(ANI, AAI, POCP, core-genome phylogeny and chemotaxonomic gene content), with the reason for each. Type-strain "
                      f"assemblies were searched in NCBI through the NCBI Datasets API (type material only); assemblies were "
                      f"excluded either after manual inspection or when the 16S rRNA gene copies recovered from the assembly "
                      f"(barrnap) did not match the deposited 16S rRNA gene sequence of the type strain (MUSCLE v5 alignment).",
                      ["Species", "Type strain", "Assembly", "Reason", "Detail"],
                      [[f"*{r['Species']}*", Tm(r["Type strain"]), r["Assembly"], r["Reason"], r["Detail"]] for _, r in NI.iterrows()],
                      f"{nmiss} species had no type-strain genome in NCBI and {nex} assembly(ies) were excluded. Species without a "
                      f"usable genome were retained in the 16S rRNA gene phylogeny whenever a deposited sequence was available."))
    if mode == "reclass":
        rows_o = []
        for r in D["reclass"]:
            a_, b_ = r["senior"], r["junior"]
            sa_, sb_ = rrna_seq(ctx, a_), rrna_seq(ctx, b_)
            s16 = pair_identity(str(sa_), str(sb_))[0] if (sa_ is not None and sb_ is not None) else None
            rows_o.append([f"{md_abbr(g.loc[b_, 'species'])} vs {md_abbr(g.loc[a_, 'species'])}", tbc("original value"),
                           f"{s16:.2f}" if s16 else "n.d.", tbc("original wet-lab DDH"),
                           (r.get("dDDH_txt") or "n.d."), tbc("reference")])
        stabs.append(("Table ⟦ST:s2orig⟧", "Original (pre-genomic) versus genome-derived 16S rRNA gene and DNA–DNA relatedness "
                      "values for the pair(s) of type strains studied.",
                      ["Pair", "Original 16S similarity (%)", "Genome-derived 16S similarity (%)", "Original wet-lab DDH (%)",
                       "Genome-derived dDDH (%)", "Reference (original)"], rows_o,
                      "Genome-derived dDDH values (formula d4) are given with their confidence intervals."))
    plan_rb2 = table_plan(ctx, D, rb=rb)
    if plan_rb2.get("t_phys_all"):
        hd, bd = plan_rb2["t_phys_all"]
        stabs.append(("Table ⟦ST:physall⟧", "Physiological and biochemical characteristics of the strains compared. Data were "
                      "compiled from the original (and, where available, emended) species descriptions cited for each type "
                      "strain; traits were extracted from the description text (enzyme activities, acid production, substrate "
                      "utilisation, hydrolysis, nitrate reduction, H2S and indole production, urease) and harmonised to a common "
                      "notation.", hd, bd,
                      "+, positive; −, negative; w, weakly positive; v, variable; ND, no data. Values were text-mined from the "
                      "cited descriptions and must be checked against them before submission."))
    if CHT:
        stabs.append(("Table ⟦ST:chemmark⟧", "Diagnostic chemotaxonomic marker enzymes of the menaquinone (classical pathway), "
                      "polar lipid and fatty acid pathways. Enzymes were identified by their EC numbers in the BV-BRC (RASTtk) "
                      "annotation of each genome; for the strain(s) studied, presence or absence is given, and for each reference "
                      "genus, the number of type strains carrying the enzyme over the number of type strains analysed "
                      "(provided as a separate Excel file).", None, None, ""))
        stabs.append(("Table ⟦ST:chemdisc⟧", "Enzymes that best separate the genus studied from each compared genus, ranked by the "
                      "difference in the proportion of type strains carrying each enzyme (EC numbers from the BV-BRC annotation of "
                      "each genome; provided as a separate Excel file).", None, None, ""))
    if SMASH and len(SMASH_C):
        cols_ = list(SMASH_C.columns)
        labs_ = [label_md(D, c) if c in g.index else c for c in cols_]
        stabs.append(("Table ⟦ST:smash⟧",
                      f"Biosynthetic gene cluster (BGC) regions predicted by antiSMASH "
                      f"(version {', '.join(sorted({r.get('version', '') for r in SMASH.values() if r.get('version')})) or '?'}; web "
                      f"server, relaxed strictness, Prodigal gene prediction, KnownClusterBlast against MIBiG) in the genomes "
                      f"compared: number of regions of each BGC type per strain.",
                      ["BGC type"] + labs_,
                      [[t_] + [str(int(SMASH_C.loc[t_, c])) for c in cols_] for t_ in SMASH_C.index],
                      "A region assigned to several types (hybrid) is counted under each type; the total is the number of distinct "
                      "regions. The coordinates, most similar known clusters (MIBiG) and similarity confidence of every region are "
                      "given in the file antiSMASH_comparison.xlsx."))
        types_ = [t_ for t_ in SMASH_C.index if t_ != "Total regions"]
        stabs.append(("Table ⟦ST:smashpa⟧",
                      "Presence (+) or absence (−) of each type of biosynthetic gene cluster (BGC) region predicted by antiSMASH "
                      "in the genomes compared.",
                      ["BGC type"] + labs_,
                      [[t_] + [("+" if int(SMASH_C.loc[t_, c]) > 0 else "−") for c in cols_] for t_ in types_],
                      "+, at least one region of this type detected; −, no region of this type detected (relaxed strictness). "
                      "Hybrid regions are counted under each of their types."))
        scaps.append(("Fig. ⟦SF:smash⟧", "Number of biosynthetic gene cluster regions of each type predicted by antiSMASH in the "
                      "genomes compared (relaxed detection strictness). Hybrid regions are counted under each of their types."))
    if len(CZC):
        stabs.append(("Table ⟦ST:cazy⟧",
                      "Carbohydrate-active enzyme (CAZyme) content of the genomes compared, annotated with run_dbcan "
                      + (f"v{(CZM.get('versions') or {}).get('run_dbcan')} " if (CZM.get('versions') or {}).get('run_dbcan') else "")
                      + ("(Pyrodigal gene calls; " if CZM.get("mode") == "prok" else "(dbCAN3; ")
                      + andjoin({"diamond": "DIAMOND against CAZy", "hmm": "dbCAN HMMs", "dbCANsub": "dbCAN-sub"}[x] for x in CZM.get("methods", ["diamond", "hmm"]))
                      + "): number of domains of each class and total number of CAZyme genes.",
                      ["Class"] + [md_species(" ".join(c.split()[:2])) + (" " + Tm(" ".join(c.split()[2:])) if len(c.split()) > 2 else "") for c in CZC.columns],
                      [[k] + [str(int(CZC.loc[k, c])) for c in CZC.columns] for k in CZC.index],
                      "GH, glycoside hydrolases; GT, glycosyltransferases; PL, polysaccharide lyases; CE, carbohydrate esterases; "
                      "AA, auxiliary activities; CBM, carbohydrate-binding modules. Counts per family are given in "
                      "CAZymes_comparison.xlsx."))
        if len(CZF):
            stabs.append(("Table ⟦ST:cazypa⟧",
                          "Presence (+) or absence (−) of each carbohydrate-active enzyme (CAZyme) family, annotated with run_dbcan "
                          "(dbCAN3), in the genomes compared.",
                          ["Family"] + [md_species(" ".join(c.split()[:2])) + (" " + Tm(" ".join(c.split()[2:])) if len(c.split()) > 2 else "") for c in CZF.columns],
                          [[f_] + [("+" if int(CZF.loc[f_, c]) > 0 else "−") for c in CZF.columns] for f_ in CZF.index],
                          "+, at least one domain of the family detected; −, family not detected. Families are grouped by class "
                          "(GH, GT, PL, CE, AA, CBM); copy numbers are given in CAZymes_comparison.xlsx."))
        scaps.append(("Fig. ⟦SF:cazy⟧", "Number of carbohydrate-active enzyme domains of each class (GH, GT, PL, CE, AA, CBM) "
                      "predicted with run_dbcan (dbCAN3) in the genomes compared."))
    if PW16:
        fc = PW16["focal"]
        T16 = PW16["table"]
        heads = [PW16["labels"].get(f, f) for f in fc]
        stabs.append(("Table ⟦ST:pw16⟧",
                      "Pairwise 16S rRNA gene sequence similarity (%) between " + andjoin([label_md(D, f) for f in fc])
                      + f" and the type strains of the species of the genus {G}, calculated by global pairwise alignment as in the "
                      "EzBioCloud Pairwise Nucleotide Sequence Alignment for Taxonomy tool.",
                      ["Strain"] + heads,
                      [[md_strain_text(r["Strain"])] + [str(r.get(h, "")) + (f" ({r.get(h + ' (differences/positions)', '')})"
                                                          if r.get(h + " (differences/positions)", "") else "") for h in heads]
                       for _, r in T16.iterrows()],
                      "Values in parentheses: nucleotide differences/aligned positions. –, same strain. Type strains without a "
                      "sequenced genome are compared through their deposited 16S rRNA gene sequence."))
    if GTI:
        scaps.append(("Fig. ⟦SF:gtdb⟧", f"Phylogenomic tree inferred with GTDB-Tk v{GTI.get('version', '?')} (de novo workflow) from the "
                      f"concatenated, GTDB-masked alignment of the 120 bacterial marker proteins (bac120; {GTI.get('columns', '?')} "
                      f"amino acid positions) of {who} and the type strains of {G}, with FastTree (WAG + Gamma). Values at nodes are "
                      f"SH-like local supports (%) ≥70%. Outgroup, {og_md}. GenBank assembly accessions in parentheses."))
    if len(OSMO):
        oc = [c for c in OSMO.columns if c not in ("Category", "Gene", "Product", "Profile")]
        stabs.append(("Table ⟦ST:osmo⟧",
                      "Presence and copy number of compatible-solute biosynthesis, transport and ion-homeostasis genes "
                      "(Empadinhas & da Costa 2008) in the genomes compared. Genes were identified by hmmsearch (HMMER) with "
                      "gene-specific NCBIfam/TIGRFAM and Pfam profile HMMs at their trusted cut-offs, on proteins predicted with "
                      "Prodigal.",
                      ["Category", "Gene", "Product", "Profile"] + [md_species(" ".join(c.split()[:2])) + (" " + Tm(" ".join(c.split()[2:])) if len(c.split()) > 2 else "") for c in oc],
                      [[r["Category"], f"*{r['Gene']}*" if re.match(r"^[a-z]{3}[A-Z]$", str(r["Gene"])) else r["Gene"], r["Product"], r["Profile"]]
                       + [("–" if int(r[c]) == 0 else str(int(r[c]))) for c in oc] for _, r in OSMO.iterrows()],
                      "Numbers are copy numbers; –, not detected at the trusted cut-off of the profile (a divergent homologue "
                      "cannot be excluded). The proteins matched by each profile and their bit scores are listed in "
                      "Osmoadaptation_genes.xlsx."))
    dcaps = [("Dataset ⟦DS:genomes⟧", "Genome assemblies used in this study: NCBI accession, strain, assembly level, number of "
                                      "contigs, N50, genome size, G+C content, and completeness and contamination estimated with "
                                      "CheckM (lineage-specific marker genes); type strains are marked with a superscript T. Type strains without an "
                                      "available genome are listed by their strain designation followed by the accession number "
                                      "of their 16S rRNA gene sequence in parentheses."),
             ("Dataset ⟦DS:aln16⟧", "Multiple sequence alignment (MUSCLE v5) of the 16S rRNA gene sequences used to infer the "
                                    "maximum-likelihood (Fig. ⟦F:ml16⟧), neighbour-joining (Fig. ⟦SF:nj16⟧) and maximum-parsimony "
                                    "(Fig. ⟦SF:mp16⟧) trees, in FASTA format.")]
    if CHT:
        dcaps.append(("Dataset ⟦DS:chemmat⟧", "Chemotaxonomic gene matrix of the strain(s) studied and of the reference type strains: "
                                             "number of copies of each enzyme (EC number) of the KEGG menaquinone, polar lipid, fatty "
                                             "acid and peptidoglycan pathways found in the BV-BRC (RASTtk) annotation of each genome."))
    for lab, txt in scaps + [(l_, c_) for l_, c_, *_ in stabs] + dcaps:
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
    P(V("coi", "None of the authors has a conflict of interest to declare.", "The authors report no conflict of interest.",
        "No conflict of interest exists for any of the authors."), style="Paragraph")
    P("Data availability", style="Normal", bold=True)
    if mode == "novel":
        P(V("dav", f"Sequences generated in this study are available in GenBank ({tbc('16S accession')}, 16S rRNA gene of strain {fl}; "
                   f"{tbc('genome accession')}, its genome). Accessions of the public sequences analysed are listed in Table ⟦T:t1⟧.",
            f"The 16S rRNA gene ({tbc('16S accession')}) and genome ({tbc('genome accession')}) sequences of strain {fl} have been "
            f"deposited in GenBank; Table ⟦T:t1⟧ gives the accession numbers of all other sequences used."), style="Normal")
    else:
        P("All genome and 16S rRNA gene sequences analysed in this study are publicly available in GenBank under the accession "
          "numbers listed in Table ⟦T:t1⟧.", style="Normal")
    P("Ethical statement", style="Normal", bold=True)
    P(V("eth", "No experiments involving humans or animals were carried out in this work.",
        "This work involved no human participants and no animal experimentation."), style="Footnotes")

    # =========================================================== ARTICLE MODÈLE (structure)
    mdir = Path(str(cfg.get("model_articles_dir", "modeles_articles") or "modeles_articles")).expanduser()
    smodels = [x.strip() for x in str(cfg.get("structure_model", "") or "").split(",") if x.strip()]
    ms_note = "Structure: default IJSEM model (MS_H202)."
    if smodels:
        found_ = []
        for sm_ in smodels:
            mp_ = mdir / sm_ if not Path(sm_).is_absolute() else Path(sm_)
            if mp_.exists():
                ms1 = model_structure(mp_)
                if ms1:
                    found_.append(ms1)
            else:
                log.warning(f"[Modèle] Article modèle introuvable : {mp_}")
        MS = merge_model_structures(found_)
        if MS:
            chg = apply_model_structure(doc, MS, S, cfg)
            ms_note = (f"Structure taken from {len(found_)} model article(s): {', '.join(m['file'] for m in found_)}\n"
                       "Headings used (most frequent form): " + " | ".join(h["text"] for h in MS["headings"])
                       + "\nRenamed headings:\n  " + "\n  ".join(chg or ["(none)"]))
            log.info(f"[Modèle] Titres de sections repris de {len(found_)} article(s) modèle(s) ({len(chg)} titre(s) adapté(s))")
    (ctx.p("article", "Model_structure.txt")).write_text(ms_note + "\n")

    # =========================================================== NUMÉROS D'ACCESSION DE VOTRE SOUCHE
    if f0 is not None and g.loc[f0, "role"] == "user":
        rep_ = {}
        a16_ = str(g.loc[f0].get("acc_16S", "") or "") if "acc_16S" in g.columns else ""
        ag_ = str(g.loc[f0].get("acc_genome", "") or "") if "acc_genome" in g.columns else ""
        if a16_:
            rep_[tbc("16S accession")] = a16_
        if ag_:
            rep_[tbc("genome accession")] = ag_
        if rep_:
            for par_ in _doc_paragraphs_all(doc):
                if any(k_ in par_.text for k_ in rep_):
                    txt_ = par_.text
                    for k_, v_ in rep_.items():
                        txt_ = txt_.replace(k_, v_)
                    done_ = False
                    for r_ in par_.runs:
                        if any(k_ in r_.text for k_ in rep_):
                            for k_, v_ in rep_.items():
                                r_.text = r_.text.replace(k_, v_)
                    if any(k_ in par_.text for k_ in rep_) and par_.runs:  # texte coupé entre deux runs
                        for r_ in par_.runs[1:]:
                            r_.text = ""
                        par_.runs[0].text = txt_
            log.info(f"[Article] Numéros d'accession de la souche {fstrain} insérés : " + ", ".join(rep_.values()))

    # =========================================================== NUMÉROTATION (ordre de citation)
    NUMS = apply_numbering(doc)
    abs_words, inside_ = 0, False
    for par_ in doc.paragraphs:
        if par_.text.strip().startswith("Abstract"):
            inside_ = True
            continue
        if inside_ and par_.style.name == S("Heading 1"):
            break
        if inside_:
            abs_words += len(re.sub(r"\[(?:TO BE|VERIFY)[^\]]*\]", "x", par_.text).split())
    if abs_words > J["abstract_max"]:
        log.warning(f"[Article] Résumé : {abs_words} mots (> {J['abstract_max']} autorisés par {J['short']}) — à raccourcir")
    (ctx.p("infos", "numbering.json")).write_text(json.dumps(NUMS, indent=1))
    try:
        sfig_file = {"SF:nj16": ctx.p("fig", "FigS1_16S_NJ.png"), "SF:mp16": ctx.p("fig", "FigS2_16S_MP.png"),
                     "SF:chemdot": ctx.d["chemo"] / "FigS_chemotax_dotplot.png",
                     "SF:dist": ctx.p("fig", "FigS_Frequency_distribution.png"),
                     "SF:smash": ctx.p("fig", "FigS_antiSMASH_BGC.png"),
                     "SF:cazy": ctx.p("fig", "FigS_CAZymes.png"),
                     "SF:gtdb": ctx.p("fig", "FigS_GTDBTk_bac120.png")}
        sc3 = [(lab, txt, sfig_file.get(NUM_TOK.search(lab).group(1) + ":" + NUM_TOK.search(lab).group(2))) for lab, txt in scaps]
        st3 = list(stabs)
        affs = cfg.get("affiliations") or [tbc("affiliations")]
        supplementary_docx(ctx, D, rb, NUMS, title, cfg.get("authors", tbc("authors")), affs,
                           (f"{ca}, 🖂 {ce}" if ca else ce) or tbc("corresponding author and e-mail"), sc3, st3, dcaps)
        dataset_s1_genomes(ctx, D, ctx.p("article", f"Dataset_{NUMS['DS:genomes']}_genomes.xlsx"))
        alignment_pdf_for(ctx, label=f"Dataset {NUMS['DS:aln16']}",
                          figs=f"Fig. {NUMS['F:ml16']}, Fig. {NUMS['SF:nj16']} and Fig. {NUMS['SF:mp16']}")
        sub_dir = ctx.p("article", "Figures_and_files_for_submission")
        if sub_dir.exists():
            shutil.rmtree(sub_dir)
        sub_dir.mkdir()
        for (c_, k_), stem in FIG_FILES.items():
            for ext in (".tif", ".png", ".pdf"):
                src = ctx.p("fig", stem + ext)
                if src.exists():
                    shutil.copy(src, sub_dir / f"Fig_{NUMS[c_ + ':' + k_]}{ext}")
        for src, key in ((ctx.p("rrna", "Dataset_S2_16S_alignment.pdf"), "DS:aln16"),
                         (ctx.p("rrna", "Dataset_S2_16S_alignment.fasta"), "DS:aln16"),
                         (ctx.p("rrna", "Dataset_S2_16S_alignment.docx"), "DS:aln16"),
                         (ctx.p("rrna", "Table_16S_pairwise_similarity.xlsx"), "ST:pw16"),
                         (ctx.d["chemo"] / "DatasetS1_chemotax_matrix.xlsx", "DS:chemmat"),
                         (ctx.d["chemo"] / "TableS1_chemotax_markers.xlsx", "ST:chemmark"),
                         (ctx.d["chemo"] / "TableS2_discriminating_enzymes.xlsx", "ST:chemdisc"),
                         (ctx.d["chemo"] / "Fig_chemotaxonomy.png", "F:chem"),
                         (ctx.d["chemo"] / "FigS_chemotax_dotplot.png", "SF:chemdot"),
                         (ctx.p("fig", "FigS_Frequency_distribution.png"), "SF:dist"),
                         (ctx.p("fig", "FigS_Frequency_distribution.tif"), "SF:dist"),
                         (ctx.p("fig", "FigS_antiSMASH_BGC.png"), "SF:smash"),
                         (ctx.d["smash"] / "antiSMASH_comparison.xlsx", "ST:smash"),
                         (ctx.d["smash"] / "antiSMASH_presence_absence.xlsx", "ST:smashpa"),
                         (ctx.d["cazy"] / "CAZymes_presence_absence.xlsx", "ST:cazypa"),
                         (ctx.d["osmo"] / "Osmoadaptation_genes.xlsx", "ST:osmo"),
                         (ctx.p("fig", "FigS_CAZymes.png"), "SF:cazy"),
                         (ctx.d["cazy"] / "CAZymes_comparison.xlsx", "ST:cazy"),
                         (ctx.p("fig", "FigS_GTDBTk_bac120.png"), "SF:gtdb"),
                         (ctx.p("fig", "FigS_GTDBTk_bac120.tif"), "SF:gtdb")):
            if src.exists() and key in NUMS:
                pre = "Fig" if key.startswith(("F:", "SF:")) else ("Table" if key.startswith("ST:") else "Dataset")
                shutil.copy(src, sub_dir / f"{pre}_{NUMS[key]}{src.suffix}")
        shutil.copy(ctx.p("article", f"Dataset_{NUMS['DS:genomes']}_genomes.xlsx"), sub_dir)
        pd.DataFrame([{"Item": k_, "Number": v_} for k_, v_ in NUMS.items()]).to_csv(sub_dir / "numbering.tsv", sep="\t", index=False)
    except Exception as e:
        log.warning(f"[Article] Matériel supplémentaire : {e}")
        import traceback
        log.debug(traceback.format_exc())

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
    out = ctx.p("article", f"Manuscript_{J['short']}_{safe_id(ctx.name)}.docx")
    for old_ in list(ctx.d["article"].glob("Manuscript_*.docx")):
        if old_.name != out.name:
            old_.unlink(missing_ok=True)
    doc.save(out)
    for old_ in ctx.d["article"].glob("Manuscrit_IJSEM_*.docx"):
        try:
            old_.unlink()
        except OSError:
            log.warning(f"[Article] Ancien fichier {old_.name} ouvert ailleurs : non supprimé")
    pd.DataFrame({"No.": range(1, len(rb.order) + 1), "Key": rb.order,
                  "Reference": [rb.text(k) for k in rb.order], "DOI": [rb.doi(k) for k in rb.order]}).to_csv(ctx.p("article", "Manuscript_references.tsv"), sep="\t", index=False)
    methods_references(ctx, v, methods=(mpar, rb))
    try:
        similarity_check(ctx, out)
    except Exception as e:
        log.warning(f"[Similarité] contrôle impossible : {e}")
    (ctx.p("article", "README.txt")).write_text(
        f"Manuscript generated automatically for {J['name']} (structure of the IJSEM model MS_H202).\n"
        f"Instructions to authors: {J['url']}\n"
        + "".join(f"  - {n_}\n" for n_ in J["notes"]) +
        "Figures, tables and supplementary items are numbered in their order of first citation in the text "
        "(00_Infos/numbering.json; renamed copies in Figures_and_files_for_submission/).\n"
        "Supplementary_material.docx follows the layout of the supplementary file of the model (figures, tables S, datasets).\n"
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
        if subtitle:
            fig.text(x0, y, subtitle, fontdict={"family": "monospace", "size": 5}, va="top")
            y -= 16 / 72 / H
        else:
            y -= 6 / 72 / H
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
        st = re.sub(r"[^\w.\-]+", "_", strain_T(strain_of(r))).strip("_") if r["role"] != "user" else ""
        out[r["id"]] = "__".join(x for x in (sp_, st, tag) if x)
    return out


def aln16_stats(ctx):
    """(positions alignées, % de sites constants) de l'alignement 16S utilisé pour les arbres (Dataset S2).
    Site constant : colonne où toutes les séquences portent la même base (gaps et bases ambiguës ignorés), comme IQ-TREE/MEGA."""
    aln = ctx.p("rrna", "Dataset_S2_alignement_16S.fasta")
    if not aln.exists():
        return None, None
    rep = ctx.p("rrna", "phylogenie_16S") / "ML_iqtree.iqtree"   # chiffre rapporté par IQ-TREE pour l'arbre ML
    if rep.exists():
        t = rep.read_text(errors="ignore")
        mL = re.search(r"with (\d+) columns", t)
        mC = re.search(r"Number of constant sites:\s*\d+\s*\(=\s*([\d.]+)% of all sites\)", t)
        if mL and mC:
            return int(mL.group(1)), float(mC.group(1))
    seqs = [str(r.seq).upper() for r in SeqIO.parse(aln, "fasta")]
    if not seqs:
        return None, None
    L = max(len(x) for x in seqs)
    seqs = [x.ljust(L, "-") for x in seqs]
    const = sum(1 for c in range(L) if len({x[c] for x in seqs} & set("ACGTU")) <= 1)
    return L, 100.0 * const / L


def alignment_pdf_for(ctx, label="Dataset S2", figs="Fig. 3, Fig. S1 and Fig. S2"):
    aln = ctx.p("rrna", "Dataset_S2_alignement_16S.fasta")
    if not aln.exists():
        return
    gt = gt_with_excluded16(ctx, ctx.analysis_set())   # y compris les souches types sans génome (D-89)
    ids = alignment_ids(ctx, gt)
    recs = list(SeqIO.parse(aln, "fasta"))
    # même alignement en FASTA avec les identifiants explicites
    with open(ctx.p("rrna", "Dataset_S2_16S_alignment.fasta"), "w") as fo:
        for r in recs:
            fo.write(f">{ids.get(r.id, r.id)}\n{str(r.seq)}\n")
    L = max(len(r.seq) for r in recs)
    out = ctx.p("rrna", "Dataset_S2_16S_alignment.pdf")
    alignment_pdf(aln, ids, out,
                  title=f"{label}. Multiple sequence alignment of the 16S rRNA gene sequences used to build {figs} "
                        f"({len(recs)} taxa).",
                  subtitle="")
    try:   # même jeu de données en Word (D-91)
        alignment_docx(recs, ids, ctx.p("rrna", "Dataset_S2_16S_alignment.docx"),
                       title=f"{label}. Multiple sequence alignment of the 16S rRNA gene sequences used to build {figs} "
                             f"({len(recs)} taxa).")
    except Exception as e:
        log.warning(f"[16S] Dataset S2 en Word non produit : {e}")
    ctx.p("rrna", "Alignment_16S.pdf").unlink(missing_ok=True)
    log.info(f"[16S] Alignement lisible -> 02_Sequences_16S_rRNA/{out.name} (+ .docx)")


def alignment_docx(recs, names, out, title, block=150, name_w=52, fs=5.5):
    """Dataset S2 en Word : page US Letter paysage, police à chasse fixe (Courier New), blocs « position a-b »,
    mêmes identifiants que le PDF."""
    from docx import Document
    from docx.shared import Pt, Inches
    from docx.enum.section import WD_ORIENT
    from docx.oxml.ns import qn
    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = Inches(11), Inches(8.5)
    for m in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, m, Inches(0.5))
    st = doc.styles["Normal"]
    st.font.name = "Courier New"
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Courier New")
    st.font.size = Pt(fs)
    st.paragraph_format.space_after = Pt(0)
    st.paragraph_format.space_before = Pt(0)
    st.paragraph_format.line_spacing = 1.0
    h = doc.add_paragraph()
    r = h.add_run(title)
    r.bold, r.font.size, r.font.name = True, Pt(9), "Times New Roman"
    L = max(len(x.seq) for x in recs)
    rows = [(names.get(x.id, x.id)[:name_w].ljust(name_w + 1), str(x.seq).upper().ljust(L, "-")) for x in recs]
    for c0 in range(0, L, block):
        c1 = min(c0 + block, L)
        p = doc.add_paragraph()
        p.paragraph_format.keep_with_next = True
        p.paragraph_format.space_before = Pt(fs)
        p.add_run(" " * (name_w + 1) + f"position {c0 + 1}-{c1}")
        for k, (nm, sq) in enumerate(rows):
            p = doc.add_paragraph()
            if k < len(rows) - 1:
                p.paragraph_format.keep_with_next = True   # un bloc ne se coupe pas d'une page à l'autre
            p.add_run(nm + sq[c0:c1])
    doc.save(out)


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
        sel = [pick_best(v) | {"name": k} for k, v in sorted(cands.items())]
        for s_ in sel:
            q_ = _qual(s_)
            rows.append({"genus": gname, "name": s_["name"], "strain": s_["strain"], "assembly": s_["assembly"],
                         "paired": s_["paired"], "qual": q_ if q_ is not None else -1e9})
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
    ec_col = next((cols[k] for k in ("ec_number", "ec", "ec_numbers", "ec_no") if k in cols), None)
    if ec_col:  # colonne EC sans préfixe (Prokka, Bakta, RAST)
        rx0 = re.compile(r"(\d+\.(?:\d+|-)\.(?:\d+|-)\.(?:n?\d+|-))")
        for v_ in df[ec_col]:
            for ec in set(rx0.findall(str(v_))):
                for pid, ecs in ecmaps.items():
                    if ec in ecs:
                        cnt[f"{pid}|{ec}"] += 1
        if cnt:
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


# =====================================================================
#  16S CONTRE LES SOUCHES TYPES (base NCBI 16S_ribosomal_RNA, BLAST local)
# =====================================================================
DB16S_URL = "https://ftp.ncbi.nlm.nih.gov/blast/db/16S_ribosomal_RNA.tar.gz"
FASTA_RX = re.compile(r"\.(fasta|fa|fna|fas)(\.gz)?$", re.I)


def db16s(cfg):
    """Base BLAST des 16S de souches types (NCBI), téléchargée une fois dans le cache (≈ 75 Mo)."""
    root = Path(cfg.get("cache_dir") or (Path.home() / ".cache" / "taxogenomics")).expanduser()
    d = root / "16S_ribosomal_RNA"
    db = d / "16S_ribosomal_RNA"
    if not (d / "16S_ribosomal_RNA.nsq").exists() or time.time() - (d / "16S_ribosomal_RNA.nsq").stat().st_mtime > 60 * 86400:
        import tarfile
        d.mkdir(parents=True, exist_ok=True)
        tgz = d / "16S.tar.gz"
        with requests.get(DB16S_URL, stream=True, timeout=300, headers=UA) as r:
            r.raise_for_status()
            with open(tgz, "wb") as fh:
                for ch in r.iter_content(1 << 20):
                    fh.write(ch)
        with tarfile.open(tgz) as tf:
            tf.extractall(d)
        tgz.unlink()
    return db


def genome_16S_seq(fasta):
    """Copie 16S la plus longue d'un génome (barrnap, coordonnées GFF), ou None."""
    if not which("barrnap"):
        return None
    with tempfile.TemporaryDirectory() as td:
        src = Path(fasta)
        if str(src).endswith(".gz"):
            plain = Path(td) / "g.fasta"
            plain.write_bytes(gzip.open(src).read())
            src = plain
        r = subprocess.run(["barrnap", "--kingdom", "bac", "--quiet", str(src)], capture_output=True, text=True, timeout=900)
        best = None
        for line in r.stdout.splitlines():
            f = line.split("\t")
            if len(f) >= 9 and "16S" in f[8]:
                st, en = int(f[3]), int(f[4])
                if best is None or en - st > best[2] - best[1]:
                    best = (f[0], st, en, f[6])
        if not best:
            return None
        for rec in SeqIO.parse(str(src), "fasta"):
            if rec.id == best[0]:
                sq = rec.seq[best[1] - 1:best[2]]
                sq = str(sq.reverse_complement() if best[3] == "-" else sq)
                return sq if len(sq) >= 1000 else None
    return None


def blast16s(cfg, seq, nmax=500):
    """BLAST d'une séquence 16S contre les souches types : [(genre, espèce, identité %, longueur alignée)]."""
    if not (seq and which("blastn")):
        return []
    db = db16s(cfg)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        fh.write(">q\n" + seq + "\n")
        q = fh.name
    r = subprocess.run(["blastn", "-query", q, "-db", str(db), "-outfmt", "6 sacc stitle pident length bitscore",
                        "-max_target_seqs", str(nmax), "-max_hsps", "1"], capture_output=True, text=True, timeout=600)
    os.unlink(q)
    hits = []
    for line in r.stdout.splitlines():
        acc, title, pid, ln, bit = line.split("\t")
        w = title.replace("[", "").replace("]", "").split()
        if len(w) < 2 or w[0].lower() in ("uncultured", "candidatus", "bacterium") or not w[0][:1].isupper():
            continue
        if int(ln) < 0.8 * len(seq):
            continue
        hits.append((w[0], " ".join(w[:2]), float(pid), int(ln), float(bit)))
    hits.sort(key=lambda h: -h[4])
    return [h[:4] for h in hits]


def resolve_lpsn_auto(cfg):
    """Pas de lien LPSN : genre déduit de vos génomes (nom du fichier, organisme NCBI des souches déposées, puis BLAST
    de leur 16S contre les souches types). Renvoie le lien LPSN du genre."""
    from collections import Counter
    votes, why = Counter(), []
    d = Path(cfg.get("user_genomes_dir", "mes_genomes")).expanduser()
    for st in cfg.get("user_accession_strains") or []:
        acc = re.sub(r"\s+", "", str((st or {}).get("assembly", ""))).upper()
        g = None
        if re.match(r"^GC[AF]_\d+", acc):
            try:
                js = requests.get(f"{NCBI_DS}/genome/accession/{acc}/dataset_report", headers=UA, timeout=60).json()
                org = js["reports"][0]["organism"]["organism_name"]
                g = org.replace("[", "").split()[0]
                why.append(f"{acc} : organisme NCBI « {org} »")
            except Exception:
                pass
        if not g and str((st or {}).get("name", "")).strip():
            g = str(st["name"]).split()[0]
        if g and g[0].isupper() and g.lower() not in ("unclassified", "bacterium"):
            votes[g.capitalize()] += 1
    files = [f for f in (sorted(d.iterdir()) if d.exists() else []) if f.is_file() and FASTA_RX.search(f.name)
             and not f.name.upper().startswith("OUTGROUP_") and not re.search(r"_16S\.", f.name, re.I)]
    for f in files:
        tok = re.split(r"[_\s.\-]+", f.name)[0]
        g = None
        if re.match(r"^[A-Z][a-z]{3,}$", tok):
            try:
                r = requests.get(f"https://lpsn.dsmz.de/genus/{tok.lower()}", headers=UA, timeout=30)
                if r.status_code == 200 and "genus" in r.text.lower():
                    g = tok
                    why.append(f"{f.name} : genre « {tok} » lu dans le nom du fichier (existe dans LPSN)")
            except Exception:
                pass
        if not g:
            seq = genome_16S_seq(f)
            hits = blast16s(cfg, seq, 50) if seq else []
            if hits:
                g = hits[0][0]
                why.append(f"{f.name} : 16S la plus proche = {hits[0][1]} ({hits[0][2]:.2f} %)")
        if g:
            votes[g] += 1
    if not votes:
        sys.exit("Aucun lien LPSN et genre impossible à déduire de vos génomes : indiquez un lien LPSN.")
    genus = votes.most_common(1)[0][0]
    url = f"https://lpsn.dsmz.de/genus/{genus.lower()}"
    print(f"[LPSN] Aucun lien fourni : genre déduit de vos génomes = {genus} -> {url}")
    for w in why:
        print("   - " + w)
    if len(votes) > 1:
        print(f"   (vos génomes désignent plusieurs genres : {dict(votes)} ; le plus fréquent est retenu)")
    root = Path(cfg.get("output_root", ".")).expanduser()
    root.mkdir(parents=True, exist_ok=True)
    (root / "RESOLVED_LPSN.txt").write_text(url + "\n")
    return url


def chemo_auto_genera(ctx, target, gt, n_genera=4):
    """Genres voisins les plus proches pour la chimiotaxonomie : BLAST de la 16S de votre souche (sinon d'une souche type
    du genre étudié) contre les 16S de souches types ; les genres sont classés par meilleure identité."""
    rows = list(gt[gt.role == "user"].itertuples()) + list(gt[(gt.role == "ingroup") & (gt.get("focal", "") == "oui")].itertuples()) \
        + list(gt[gt.role == "ingroup"].itertuples())
    seq, src = None, ""
    for r in rows:
        try:
            seq = genome_16S_seq(genome_file(ctx, r.id))
        except Exception:
            seq = None
        if seq:
            src = r.label if hasattr(r, "label") else r.species
            break
    if not seq:
        log.warning("[Chimio] Détection automatique des genres voisins impossible (pas de 16S extraite)")
        return []
    best = {}
    for g, sp_, pid, ln in blast16s(ctx.cfg, seq, 1000):
        if g != target and g not in best:
            best[g] = (pid, sp_)
    out = sorted(best, key=lambda g: -best[g][0])[:n_genera]
    log.info(f"[Chimio] Genres voisins détectés automatiquement (16S de {src}) : "
             + ", ".join(f"{g} ({best[g][0]:.2f} % avec {best[g][1]})" for g in out))
    pd.DataFrame([{"Genus": g, "Best 16S identity (%)": round(best[g][0], 2), "Closest type strain": best[g][1]}
                  for g in sorted(best, key=lambda g: -best[g][0])[:15]]).to_csv(
        ctx.d["chemo"] / "auto_neighbour_genera.tsv", sep="\t", index=False)
    return out


def chemo_ref_matrix_file(ctx):
    """Matrice de référence fournie (même format que le Dataset S1 : Pathway name, Pathway ID, EC number, puis une colonne
    par souche) : mes_genomes/REFMATRIX__<nom>.xlsx/.csv/.tsv (D-77)."""
    d = user_genome_dir(ctx)
    for f in sorted(d.iterdir()) if d.exists() else []:
        if f.is_file() and re.match(r"^REFMATRIX__.+\.(xlsx|xls|csv|tsv|txt)$", f.name, re.I):
            return f
    return None


def chemo_read_matrix(f):
    """Lit la matrice : {souche: {"voie|EC": n}} pour les souches de référence (nom binomial) et les autres colonnes à part."""
    if f.suffix.lower() in (".xlsx", ".xls"):
        d = pd.read_excel(f, dtype=str)
    else:
        d = pd.read_csv(f, sep=None, engine="python", dtype=str)
    cols = {c.lower().strip(): c for c in d.columns}
    ec_c = next((cols[c] for c in cols if c.startswith("ec")), None)
    pid_c = next((cols[c] for c in cols if "pathway" in c and "id" in c), None)
    if ec_c is None or pid_c is None:
        raise RuntimeError("Matrice de référence : colonnes « Pathway ID » et « EC number » introuvables")
    pid = d[pid_c].replace("", np.nan).ffill().astype(str).str.extract(r"(\d+)")[0].str.zfill(5)
    keys = [f"{p_}|{str(e).strip().rstrip('.')}" for p_, e in zip(pid, d[ec_c])]
    meta = {ec_c, pid_c} | {cols[c] for c in cols if c.startswith("pathway")}
    refs, others = {}, {}
    for c in d.columns:
        if c in meta:
            continue
        v = pd.to_numeric(d[c], errors="coerce").fillna(0).astype(int).tolist()
        prof = {k: n for k, n in zip(keys, v) if n > 0}
        nm = re.sub(r"\s+", " ", str(c)).strip()
        (refs if re.match(r"^[A-Z][a-z]+ [a-z][a-z-]+", nm) and " sp." not in nm else others)[nm] = prof
    return refs, others


def chemo_ref_annotation_files(ctx):
    """Annotations fournies pour des souches de référence absentes de BV-BRC : mes_genomes/REFANNOT__Genre_espece.<ext>."""
    d = user_genome_dir(ctx)
    out = []
    for f in sorted(d.iterdir()) if d.exists() else []:
        m = re.match(r"^REFANNOT__(.+?)\.(tsv|csv|txt|xlsx|xls|gff|gff3)$", f.name, re.I)
        if f.is_file() and m:
            name = re.sub(r"_+", " ", m.group(1)).strip()
            if name.split():
                out.append((name, name.split()[0].capitalize(), f))
    return out


def parse_chemo_genera(txt):
    """« Saccharopolyspora (n=20), Lentzea:24, Nocardiopsis » -> (["Saccharopolyspora", "Lentzea", "Nocardiopsis"],
    {"Saccharopolyspora": 20, "Lentzea": 24}). Sans nombre : toutes les souches types disponibles (plafond 40)."""
    genera, limits = [], {}
    for item in re.split(r"[,;\n]+", str(txt or "")):
        item = item.strip()
        if not item:
            continue
        m = re.match(r"^([A-Za-z][A-Za-z-]*)\s*(?:\(?\s*(?:n\s*)?[=:]?\s*(\d+)\s*\)?)?\s*$", item)
        if not m:
            log.warning(f"[Chimio] genre non compris, ignoré : {item!r}")
            continue
        g = m.group(1).capitalize()
        if g not in genera:
            genera.append(g)
        if m.group(2) and int(m.group(2)) > 0:
            limits[g] = int(m.group(2))
    return genera, limits


def step_chemotax(ctx):
    """Chimiotaxonomie in silico : profils de gènes (EC) des voies KEGG des acides gras, lipides polaires,
    peptidoglycane et quinones ; PCA, PCoA Bray–Curtis, distances aux centroïdes des genres, Ward, marqueurs."""
    gt = ctx.analysis_set()
    target = gt.loc[gt.role == "ingroup", "species"].iloc[0].split()[0] if (gt.role == "ingroup").any() else ctx.name
    raw = str(ctx.cfg.get("chemotax_genera", "") or "").strip()
    if raw.lower().startswith("auto"):
        m_ = re.search(r"n\s*=?\s*(\d+)", raw)
        n_auto = int(m_.group(1)) if m_ else int(ctx.cfg.get("chemotax_auto_n", 20))
        extra, lim_extra = parse_chemo_genera(re.sub(r"^auto\s*(\(\s*n\s*=?\s*\d+\s*\))?\s*[,;]?", "", raw, flags=re.I))
        auto = chemo_auto_genera(ctx, target, gt, int(ctx.cfg.get("chemotax_auto_genera", 4)))
        genera_cfg = list(dict.fromkeys(auto + extra))
        limits = {g: n_auto for g in auto}
        limits.update(lim_extra)
    else:
        genera_cfg, limits = parse_chemo_genera(raw)
    mfile = chemo_ref_matrix_file(ctx)
    if mfile is not None:
        return step_chemotax_matrix(ctx, target, mfile)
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
    # nombre maximal d'espèces par genre : on garde les génomes de meilleure qualité parmi ceux annotés dans BV-BRC
    nmax_def = int(ctx.cfg.get("chemotax_max_per_genus", 40))
    keep = []
    for gname in genera:
        sub = ref[ref["genus"] == gname].copy()
        sub["_ok"] = sub["bvbrc_id"].astype(str).str.len() > 0
        sub = sub.sort_values(["_ok", "qual", "name"], ascending=[False, False, True])
        lim = limits.get(gname, nmax_def)
        n_ok = 0
        for i, r in sub.iterrows():
            if r["_ok"] and n_ok >= lim:
                report.append({"Strain": r["name"], "Genus": gname, "Assembly": r["assembly"], "Annotation": r["bvbrc_id"],
                               "Status": f"excluded: limit of {lim} species for {gname} (lower genome quality)"})
                continue
            n_ok += int(bool(r["_ok"]))
            keep.append(i)
        if gname in limits:
            log.info(f"[Chimio] {gname} : limite de {lim} espèce(s) demandée -> {min(n_ok, lim)} retenue(s) (meilleure qualité de génome)")
            if n_ok < lim:
                log.warning(f"[Chimio] {gname} : seulement {n_ok} souche(s) type(s) annotée(s) disponible(s) (< {lim} demandées)")
    ref = ref.loc[keep]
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
    # souches de référence absentes de BV-BRC : annotation fournie par l'utilisatrice (REFANNOT__Genre_espece.tsv)
    for name, gname, f in chemo_ref_annotation_files(ctx):
        c = chemo_counts_export(f, ecmaps)
        if not c:
            report.append({"Strain": name, "Genus": gname, "Assembly": "", "Annotation": f.name,
                           "Status": "excluded: annotation file not readable / no EC numbers"})
            continue
        if gname not in genera:
            genera.append(gname)
            log.info(f"[Chimio] {gname} ajouté (annotation fournie pour {name})")
        if name in counts:
            log.info(f"[Chimio] {name} : annotation fournie utilisée à la place de celle de BV-BRC")
        counts[name] = c
        genus_of[name] = gname
        report = [r_ for r_ in report if r_["Strain"] != name]
        report.append({"Strain": name, "Genus": gname, "Assembly": "user-provided", "Annotation": f"user file ({f.name})",
                       "Status": "included (annotation provided by user)"})
    _chemotax_core(ctx, gt, target, genera, counts, genus_of, report, ecmaps)


def step_chemotax_matrix(ctx, target, mfile):
    """Chimiotaxonomie sur une matrice de référence fournie (par ex. le Dataset S1 d'une étude précédente) : mêmes
    souches de référence et mêmes comptes que l'étude d'origine ; la souche étudiée vient de son annotation BV-BRC,
    ou à défaut des colonnes non binomiales de la matrice (par ex. « H148 ») (D-77)."""
    gt = ctx.analysis_set()
    ecmaps = kegg_ec_maps(ctx)
    refs, others = chemo_read_matrix(mfile)
    if len(refs) < 5:
        raise RuntimeError(f"Matrice de référence {mfile.name} : moins de 5 souches de référence (colonnes « Genre espèce »)")
    counts = dict(refs)
    genus_of = {n: n.split()[0] for n in refs}
    report = [{"Strain": n, "Genus": genus_of[n], "Assembly": "", "Annotation": f"reference matrix ({mfile.name})",
               "Status": "included (reference matrix)"} for n in refs]
    for name, gname, f in chemo_ref_annotation_files(ctx):   # annotations fournies : ajoutées ou à la place de la matrice
        c = chemo_counts_export(f, ecmaps)
        if c:
            counts[name], genus_of[name] = c, gname
            report = [r_ for r_ in report if r_["Strain"] != name]
            report.append({"Strain": name, "Genus": gname, "Assembly": "user-provided", "Annotation": f"user file ({f.name})",
                           "Status": "included (annotation provided by user)"})
    genera = list(dict.fromkeys([target] + [genus_of[n] for n in counts]))
    genera = [g for g in genera if any(genus_of[n] == g for n in counts)]
    log.info(f"[Chimio] Matrice de référence {mfile.name} : {len(refs)} souches ({', '.join(genera)})"
             + (f" ; autres colonnes : {', '.join(others)}" if others else ""))
    _chemotax_core(ctx, gt, target if target in genera else genera[0], genera, counts, genus_of, report, ecmaps,
                   matrix_queries=others)


def _chemotax_core(ctx, gt, target, genera, counts, genus_of, report, ecmaps, matrix_queries=None):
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
    if not queries and matrix_queries:   # pas d'annotation pour la souche étudiée : colonne(s) de la matrice fournie
        for nm, c in matrix_queries.items():
            counts[nm] = c
            queries.append(nm)
            report.append({"Strain": nm, "Genus": "query", "Assembly": "", "Annotation": "reference matrix column",
                           "Status": "included (query strain, from the reference matrix)"})
    pd.DataFrame(report).to_csv(ctx.d["chemo"] / "chemotaxonomy_strains_report.tsv", sep="\t", index=False)
    refs_in = [n for n in counts if n not in queries]
    if len(refs_in) < 5 or len({genus_of[n] for n in refs_in}) < 2:
        raise RuntimeError("Trop peu de souches de référence annotées dans BV-BRC (au moins 5, dans 2 genres)")
    # matrice souche x gène (voie|EC) — lignes : liste KEGG intégrée + toutes les EC observées
    keys = [f"{p}|{e}" for p, ecs in CHEMO_EC_FALLBACK.items() for e in ecs]
    # liste d'enzymes du modèle du labo (KEGG, 105 EC) ; les autres EC observées seulement sur option (D-69) : des enzymes
    # rares hors liste, surpondérées par les z-scores, déplaçaient la souche dans la classification de Ward
    if str(ctx.cfg.get("chemotax_extra_ec", False)).lower() in ("true", "1", "yes", "oui"):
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
    # orientation des axes identique à scikit-learn (svd_flip), comme la méthode du labo : mêmes signes de PC1/PC2
    Vt = Vt * np.sign(Vt[np.arange(len(Vt)), np.abs(Vt).argmax(1)])[:, None]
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
    # position dans la classification de Ward : plus petit groupe contenant la souche et au moins 3 références (D-70)
    labs_w = list(Pall.index)
    for q in queries:
        qi, n0, mem = labs_w.index(q), len(labs_w), {}
        for t_, (a_, b_, _, _) in enumerate(Zw):
            m_ = mem.get(int(a_), [int(a_)]) + mem.get(int(b_), [int(b_)])
            mem[n0 + t_] = m_
            refs_ = [labs_w[i] for i in m_ if labs_w[i] in genus_of and labs_w[i] not in queries]
            if qi in m_ and len(refs_) >= 3:
                gc_ = defaultdict(int)
                for r_ in refs_:
                    gc_[genus_of[r_]] += 1
                top_ = max(gc_, key=gc_.get)
                res["queries"][q]["ward"] = {"genus": top_, "n": len(refs_), "n_top": gc_[top_], "genera": dict(gc_),
                                             "sisters": refs_[:6]}
                break
    res["cent2"] = {g: [float(cent[g][0]), float(cent[g][1])] for g in gen_arr}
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
        DD_ = pd.DataFrame(disc).assign(absd=lambda d: d["Difference (points)"].abs()).sort_values("absd", ascending=False) \
            .drop(columns="absd").head(40)
        DD_.to_excel(ctx.d["chemo"] / "TableS2_discriminating_enzymes.xlsx", index=False)
        res["disc_top"] = DD_.head(6).to_dict(orient="records")
        res["disc_g0"] = g0
    (ctx.d["chemo"] / "chemotaxonomy_results.json").write_text(json.dumps(res, indent=1))
    chemo_figures(ctx, X, Pall, Pco, cent, pco_cent, gen_arr, genus_of, queries, res, Zw, var, pco_var, K, Kmax, tS1, target)
    chemo_sections(ctx, res, tS1, gen_arr, queries, target)
    log.info(f"[Chimio] {len(refs_in)} souches de référence, {len(queries)} souche(s) étudiée(s), {len(keys)} gènes, "
             f"K = {K} -> 09_Chemotaxonomy/")


GENUS_COLORS = ["#6a3d9a", "#e31a1c", "#b15928", "#33a02c", "#1f78b4", "#ff7f00", "#a6cee3", "#fb9a99", "#b2df8a", "#cab2d6"]


def chemo_figures(ctx, X, Pall, Pco, cent, pco_cent, gen_arr, genus_of, queries, res, Zw, var, pco_var, K, Kmax, tS1, target):
    with plt.rc_context({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans", "mathtext.default": "regular"}):
        _chemo_main_figure(ctx, Pall, Pco, cent, pco_cent, gen_arr, genus_of, queries, res, Zw, var, pco_var, K, Kmax, target)
    # dot plot des marqueurs (Fig. S1)
    chemo_dotplot(ctx, tS1, gen_arr, queries)


def _it(txt):
    """Texte en italique (mathtext), espaces conservées."""
    return r"$\it{" + str(txt).replace(" ", r"\ ") + "}$"


def _species_label_math(nm, query=False):
    """Nom d'espèce en italique ; « Genus sp. H148T » -> Genus sp. H148ᵀ (sp. et code en romain)."""
    nm = str(nm)
    m = re.match(r"^(\S+) sp\.? (.+)$", nm)
    if m:
        return _it(m.group(1)) + " sp. " + _strain_mathtext(m.group(2))
    w = nm.split(" subsp. ")
    out = _it(w[0]) + ((" subsp. " + _it(w[1])) if len(w) > 1 else "")
    return out


def _robust_limits(ax, P, gen_arr, col, keep_pts, q=(3, 97), pad=0.12):
    """Axes limités au gros du nuage (percentiles), en gardant les souches étudiées et le centroïde ; les points
    au-delà sont dessinés au bord sous forme de triangles pointant vers leur position, avec une note."""
    allp = np.vstack([P.loc[v].values[:, :2] for v in gen_arr.values()] + [np.atleast_2d(x) for x in keep_pts])
    lims = []
    for d in (0, 1):
        lo, hi = np.percentile(allp[:, d], q)
        for x in keep_pts:
            lo, hi = min(lo, x[d]), max(hi, x[d])
        span = (hi - lo) or 1.0
        lo, hi = lo - pad * span, hi + pad * span
        full = (allp[:, d].min(), allp[:, d].max())
        lims.append((max(lo, full[0] - pad * span), min(hi, full[1] + pad * span)))
    (x0, x1), (y0, y1) = lims
    n_out = 0
    for g, v in gen_arr.items():
        for x, y in P.loc[v].values[:, :2]:
            if x0 <= x <= x1 and y0 <= y <= y1:
                continue
            n_out += 1
            mk = "<" if x < x0 else ">" if x > x1 else "v" if y < y0 else "^"
            ax.scatter(min(max(x, x0), x1), min(max(y, y0), y1), marker=mk, s=70, color=col[g], edgecolor="black",
                       linewidth=0.6, zorder=4, clip_on=False)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    if n_out:
        ax.text(0.99, 0.01, f"{n_out} point{'s' if n_out > 1 else ''} beyond the axes (triangles at the edge)", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=8.5, color="#555555")
    return n_out


def _chemo_main_figure(ctx, Pall, Pco, cent, pco_cent, gen_arr, genus_of, queries, res, Zw, var, pco_var, K, Kmax, target):
    """Figure de chimiotaxonomie au format du modèle du labo (A PCA, B PCoA, C distances, D stabilité, E Ward)."""
    from scipy.cluster.hierarchy import dendrogram
    q0 = queries[0] if queries else None
    # couleurs : genre de la souche (cible) en violet, puis les autres genres du plus proche au plus éloigné
    order = list(gen_arr)
    if q0 and q0 in res.get("queries", {}):
        dist = res["queries"][q0]["dist"]
        order = sorted(gen_arr, key=lambda g: (g != target, dist.get(g, 1e9)))
    elif target in order:
        order = [target] + [g for g in order if g != target]
    col = {g: GENUS_COLORS[k % len(GENUS_COLORS)] for k, g in enumerate(order)}
    qlab = (_strain_mathtext(q0) + " (novel)") if q0 else ""
    fig = plt.figure(figsize=(21.6, 15.7))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.72], hspace=0.30, wspace=0.30, left=0.035, right=0.995, top=0.975, bottom=0.12)

    def clean(ax):
        for sp_ in ("top", "right"):
            ax.spines[sp_].set_visible(False)
        ax.tick_params(labelsize=10)

    # (A) PCA et (B) PCoA
    for k, (P, title, cc, xl, yl) in enumerate([
            (Pall.iloc[:, :2], "(A) PCA ordination", cent, f"PC1 ({100 * var[0]:.1f}%)", f"PC2 ({100 * var[1]:.1f}%)"),
            (Pco, "(B) PCoA ordination (Bray–Curtis)", pco_cent, f"PCoA1 ({100 * pco_var[0]:.1f}%)", f"PCoA2 ({100 * pco_var[1]:.1f}%)")]):
        ax = fig.add_subplot(gs[0, k])
        ax.axhline(0, color="grey", lw=0.9, ls="--", zorder=0)
        ax.axvline(0, color="grey", lw=0.9, ls="--", zorder=0)
        for g, v in gen_arr.items():
            pts = P.loc[v].values[:, :2]
            conf_ellipse(ax, pts, col[g])
            ax.scatter(pts[:, 0], pts[:, 1], s=55, color=col[g], alpha=0.85, edgecolor="white", linewidth=0.6,
                       label=f"{_it(g)} (n={len(v)})", zorder=3)
        if target in cc:
            c2 = np.asarray(cc[target])[:2]
            ax.scatter(*c2, marker="X", s=420, color=col.get(target, "#6a3d9a"), edgecolor="black", linewidth=1.8, zorder=5,
                       label=f"{_it(target)} centroid")
        for q in queries:
            qp = P.loc[q].values[:2]
            ax.scatter(*qp, marker="*", s=650, color="black", zorder=6, label=qlab if q == q0 else _strain_mathtext(q))
            if target in cc and q == q0:
                c2 = np.asarray(cc[target])[:2]
                ax.plot([qp[0], c2[0]], [qp[1], c2[1]], "k--", lw=1.6, zorder=4)
                dd = np.linalg.norm(qp - c2)
                ax.annotate(f"D = {dd:.2f}", qp, xytext=(-18, -38), textcoords="offset points", fontsize=12, fontweight="bold",
                            ha="center", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#595959", lw=1.2), zorder=7,
                            arrowprops=dict(arrowstyle="-", color="#595959", lw=0.8))
        ax.legend(fontsize=9, loc="upper left", frameon=True, framealpha=0.9, markerscale=0.8, handletextpad=0.4, borderpad=0.4)
        ax.set_title(title, fontsize=14, fontweight="bold", loc="left")
        ax.set_xlabel(xl, fontsize=11)
        ax.set_ylabel(yl, fontsize=11)
        clean(ax)
    # (C) distances aux centroïdes
    ax = fig.add_subplot(gs[0, 2])
    if q0:
        R = res["queries"][q0]
        gs_ = R["nearest"][::-1]
        ax.barh(range(len(gs_)), [R["dist"][g] for g in gs_], height=0.8, color=[col[g] for g in gs_], edgecolor="black", linewidth=1.2)
        for k2, g in enumerate(gs_):
            ax.text(R["dist"][g] + 0.1, k2 + 0.3, f"{R['dist'][g]:.2f}", fontsize=11, fontweight="bold")
            m_, s_ = R["within"][g]
            ax.errorbar(m_, k2, xerr=s_, fmt="s", color="grey", ms=7, capsize=4, elinewidth=1.2,
                        label="Within-group mean ± SD" if k2 == 0 else None, zorder=4)
        near = ax.patches[len(gs_) - 1]
        near.set_edgecolor("#ffd700")
        near.set_linewidth(4)
        ax.set_yticks(range(len(gs_)))
        ax.set_yticklabels(gs_, fontstyle="italic", fontsize=14)
        ax.legend(fontsize=9.5, loc="lower right")
        ax.set_xlim(0, max(max(R["dist"].values()), max(m + s for m, s in R["within"].values())) * 1.12)
    ax.set_xlabel(f"Euclidean distance (K={K}, {100 * res['cumK']:.0f}% var)", fontsize=11)
    ax.set_title("(C) Distance to genus centroids", fontsize=14, fontweight="bold", loc="left")
    ax.tick_params(labelsize=10)
    # (D) stabilité selon K
    ax = fig.add_subplot(gs[0, 3])
    ax.grid(True, color="#dfdfdf", lw=0.8)
    ax.set_axisbelow(True)
    if q0:
        ks = list(range(2, Kmax + 1))
        for g in gen_arr:
            ax.plot(ks, res["queries"][q0]["dk"][g], marker="o", ms=4.5, lw=2.2, color=col[g], label=g)
        ax.axvline(K, color="#404040", ls="--", lw=2.4, label=f"K={K} ({100 * res['cumK']:.0f}% var)")
        h_, l_ = ax.get_legend_handles_labels()
        lg = ax.legend(h_, l_, fontsize=10, loc="center right")
        for t in lg.get_texts()[:len(gen_arr)]:
            t.set_fontstyle("italic")
    ax.set_xlabel("Number of Principal Components (K)", fontsize=11)
    ax.set_ylabel("Euclidean Distance to Centroid", fontsize=11)
    ax.set_title("(D) Distance stability across K", fontsize=14, fontweight="bold", loc="left")
    clean(ax)
    # (E) Ward
    ax = fig.add_subplot(gs[1, :])
    labs = list(Pall.index)
    dendrogram(Zw, labels=labs, ax=ax, color_threshold=0, above_threshold_color="#333333", leaf_font_size=8,
               leaf_rotation=90)
    for coll in ax.collections:
        coll.set_linewidth(1.1)
    leaf_names = [t.get_text() for t in ax.get_xticklabels()]
    ax.set_xticklabels([(re.sub(r"T$", r"$^{\\mathrm{T}}$", nm) if nm in queries else _species_label_math(nm)) for nm in leaf_names])
    for t, nm in zip(ax.get_xticklabels(), leaf_names):
        if nm in queries:
            t.set_color(col.get(target, "black"))
            t.set_fontstyle("italic")
            t.set_fontsize(11)
        else:
            t.set_color(col.get(genus_of.get(nm, ""), "black"))
            t.set_fontsize(8)
    ax.set_ylabel("Ward distance", fontsize=14)
    ax.set_title(f"(E) Hierarchical clustering (Ward's method, K={K} PCs)", fontsize=14, fontweight="bold", loc="left")
    ax.tick_params(axis="y", labelsize=10)
    clean(ax)
    ax.tick_params(axis="x", length=0)
    out = ctx.d["chemo"] / "Fig_chemotaxonomy.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    save_tiff(fig, Path(out))
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    save_svg(fig, out.with_suffix(".svg"))
    plt.close(fig)




# =====================================================================
#  EXPLICATIONS DES FIGURES (fenêtre « Comprendre cette figure » + guide de lecture)
# =====================================================================

def _fr(x, d=1):
    try:
        return f"{float(x):.{d}f}".replace(".", ",")
    except Exception:
        return str(x)


def _explain_heatmap(ctx):
    f_ani, f_aai, f_set = ctx.p("ogri", "ANI_matrice.tsv"), ctx.p("ogri", "AAI_matrice.tsv"), ctx.p("infos", "jeu_analyse.tsv")
    if not (f_ani.exists() and f_set.exists()):
        return None
    A = pd.read_csv(f_ani, sep="\t", index_col=0)
    A = (A + A.T) / 2 if A.shape[0] == A.shape[1] else A
    B = pd.read_csv(f_aai, sep="\t", index_col=0) if f_aai.exists() else None
    gs_ = pd.read_csv(f_set, sep="\t", dtype=str).fillna("")
    lab = dict(zip(gs_["id"], gs_["label"]))
    og = set(gs_.loc[gs_["role"] == "outgroup", "id"])
    foc = list(gs_.loc[gs_.get("focal", "") == "oui", "id"]) or list(gs_.loc[gs_["role"] == "user", "id"])
    tool = (ctx.p("infos", "ani_tool.txt").read_text().strip() if ctx.p("infos", "ani_tool.txt").exists() else "fastani")
    tool_name = {"fastani": "FastANI", "skani": "skani"}.get(tool, tool)
    th = ctx.cfg.get("thresholds", {}) or {}
    t_ani, t_aai = float(th.get("ani_species", 95)), float(th.get("aai_species", 95))
    ids = [i for i in A.index if i in lab]
    n = len(ids)
    nan_pairs = int(np.isnan(A.loc[ids, ids].values[np.triu_indices(n, 1)]).sum()) if n > 1 else 0
    E = {"title": "Heatmap ANI / AAI",
         "what": ["Chaque case compare deux génomes. Au-dessus de la diagonale : l'ANI (identité moyenne des nucléotides) ; "
                  "en dessous : l'AAI (identité moyenne des acides aminés). Plus la case est foncée, plus les deux souches sont proches."],
         "how": [f"{n} génomes de souches types (et vos souches) comparés deux à deux.",
                 f"ANI calculée avec {tool_name} ; les paires sous le seuil de détection de l'outil (≈ 75–80 %) n'ont pas de valeur"
                 + (f" ({nan_pairs} paire(s) ici : case grisée ou valeur la plus basse)." if nan_pairs else "."),
                 "AAI estimée avec FastAAI, puis recalculée exactement (meilleurs hits réciproques, DIAMOND) pour les paires "
                 "au-dessus de 90 % ou quand l'estimation contredisait l'ANI.",
                 "Ordre des souches : classification hiérarchique (UPGMA) sur les valeurs d'ANI, d'où le dendrogramme sur le côté : "
                 "les souches voisines dans la figure sont les plus semblables."],
         "read": [f"Seuil de l'espèce : ANI ≥ {_fr(t_ani, 0)}–96 % = même espèce (Riesco et Trujillo 2024). En dessous : espèces différentes.",
                  f"L'AAI confirme l'ANI pour les espèces (≥ {_fr(t_aai, 0)} %) ; pour le genre, elle n'a pas de seuil fixe : "
                  "elle se lit avec le POCPu et les arbres (rapport de cohérence).",
                  "Les blocs foncés le long de la diagonale correspondent aux groupes d'espèces proches."],
         "result": [], "check": []}
    for f in foc:
        if f not in A.index:
            continue
        row = A.loc[f].drop([f] + [o for o in og if o in A.columns], errors="ignore").dropna().sort_values(ascending=False)
        if row.empty:
            continue
        best, v = row.index[0], float(row.iloc[0])
        aai, best_aai = None, best
        if B is not None and f in B.index:
            rb_ = pd.to_numeric(B.loc[f].drop([f] + [o for o in og if o in B.columns], errors="ignore"), errors="coerce").dropna()
            if len(rb_):
                best_aai, aai = rb_.idxmax(), float(rb_.max())
        top = "; ".join(f"{lab.get(i, i)} : {_fr(x, 2)} %" for i, x in row.head(3).items())
        E["result"].append(f"{lab.get(f, f)} — espèces les plus proches par ANI : {top}.")
        if v >= 96:
            E["result"].append(f"L'ANI avec {lab.get(best, best)} ({_fr(v, 2)} %) dépasse 96 % : votre souche appartient très "
                               "probablement à cette espèce (pas d'espèce nouvelle sur ce critère).")
        elif v >= t_ani:
            E["result"].append(f"L'ANI avec {lab.get(best, best)} ({_fr(v, 2)} %) est dans la zone 95–96 % : cas limite. "
                               "La décision s'appuie alors sur le dDDH (TYGS, seuil 70 %) et les arbres.")
        else:
            E["result"].append(f"Aucune souche type n'atteint {_fr(t_ani, 0)} % d'ANI avec votre souche (maximum {_fr(v, 2)} %, avec "
                               f"{lab.get(best, best)}) : elle représente une espèce distincte de toutes celles analysées, sous "
                               "réserve du dDDH (TYGS).")
        if v < 80:
            E["result"].append("En dessous d'environ 80 %, l'ANI devient peu précise (l'outil n'aligne plus qu'une petite partie "
                               "des génomes) : pour une souche aussi éloignée, c'est l'AAI qui renseigne.")
        if aai is not None:
            if aai < 65:
                E["result"].append(f"AAI la plus élevée : {_fr(aai, 2)} % (avec {lab.get(best_aai, best_aai)}). Une AAI inférieure à environ 65 % "
                                   "avec toutes les souches types suggère que votre souche n'appartient à aucun des genres analysés "
                                   "(genre nouveau possible ou genre voisin non inclus) : à confirmer par le POCPu et l'arbre du core génome.")
            else:
                E["result"].append(f"AAI la plus élevée : {_fr(aai, 2)} % (avec {lab.get(best_aai, best_aai)}).")
    syn = []
    for i_, a_ in enumerate(ids):
        for b_ in ids[i_ + 1:]:
            x = A.loc[a_, b_]
            if a_ not in foc and b_ not in foc and a_ not in og and b_ not in og and pd.notna(x) and float(x) >= t_ani:
                syn.append(f"{lab.get(a_, a_)} / {lab.get(b_, b_)} ({_fr(x, 2)} %)")
    if syn:
        E["result"].append("Paires de souches types au-dessus du seuil d'espèce (synonymes possibles, voir rapport de cohérence) : "
                           + "; ".join(syn[:6]) + ("…" if len(syn) > 6 else "") + ".")
    E["check"] = ["L'ANI seule ne suffit pas : le dDDH (TYGS) et les arbres doivent aller dans le même sens (rapport de cohérence).",
                  "Une espèce du genre absente de la figure n'a pas de génome de souche type sur NCBI : vérifier sa 16S (Table S1)."]
    if nan_pairs:
        E["check"].append("Les paires sans valeur ANI sont très éloignées (< ≈ 75–80 %) : ce n'est pas une erreur.")
    return E


def _explain_chemo(ctx):
    f = ctx.d["chemo"] / "chemotaxonomy_results.json"
    if not f.exists():
        return None, None
    r = json.loads(f.read_text())
    gen = r.get("genera", {})
    gtxt = ", ".join(f"{g} (n = {n})" for g, n in gen.items())
    E = {"title": "Chimiotaxonomie in silico — PCA, PCoA, distances, Ward",
         "what": ["La figure compare le « profil chimiotaxonomique prédit » de votre souche à celui des souches types de plusieurs "
                  "genres : quels gènes des voies des ménaquinones, des lipides polaires, des acides gras et du peptidoglycane sont "
                  "présents dans chaque génome. Elle répond à la question : de quel genre votre souche est-elle la plus proche par ces caractères ?"],
         "how": [f"{r.get('n_genes', '?')} enzymes (numéros EC) des voies KEGG concernées, cherchées dans l'annotation de chaque génome "
                 f"(BV-BRC/RAST) ; {r.get('n_ref', '?')} souches types de référence : {gtxt}.",
                 "Chaque souche devient une ligne de présence/absence des enzymes.",
                 f"(A) PCA : résumé de ces profils sur deux axes (PC1 {_fr(100 * r.get('pc1', 0))} %, PC2 {_fr(100 * r.get('pc2', 0))} % de la variation).",
                 f"(B) PCoA : même idée avec une distance de Bray–Curtis (PCoA1 {_fr(100 * r.get('pco1', 0))} %, PCoA2 {_fr(100 * r.get('pco2', 0))} %).",
                 f"(C) Distance de votre souche au centre de chaque genre, calculée sur les K = {r.get('K')} premiers axes, qui "
                 f"gardent {_fr(100 * r.get('cumK', 0), 0)} % de l'information (pas seulement les 2 axes dessinés).",
                 "(D) La même distance quand on fait varier K : vérifie que la conclusion ne dépend pas de ce choix.",
                 "(E) Classification de Ward : arbre de ressemblance des profils, couleurs par genre."],
         "read": ["(A)(B) Chaque point est une souche type, l'ellipse entoure 95 % d'un genre ; l'étoile est votre souche, la croix "
                  "le centre du genre visé, D la distance qui les sépare.",
                  "(C) La barre la plus courte (contour doré) = genre le plus proche. Le carré gris et son trait = distance habituelle "
                  "d'une souche de ce genre à son propre centre (moyenne ± écart-type) : si votre barre est dans cette plage, votre "
                  "souche se comporte comme un membre normal du genre.",
                  "(D) Si la courbe du genre le plus proche reste la plus basse sur toute la largeur, la conclusion est stable.",
                  "(E) Votre souche (en gras) doit se placer parmi les souches du genre le plus proche."],
         "result": [], "check": []}
    for q, R in r.get("queries", {}).items():
        nn, d = R["nearest"], R["dist"]
        g1 = nn[0]
        line = f"{q} : genre le plus proche = {g1} (D = {_fr(d[g1], 2)})"
        if len(nn) > 1:
            g2 = nn[1]
            line += f", puis {g2} (D = {_fr(d[g2], 2)}), soit {_fr(d[g2] / d[g1] if d[g1] else 0, 1)} fois plus loin."
        E["result"].append(line)
        m_, s_ = R["within"][g1]
        if d[g1] <= m_ + s_:
            E["result"].append(f"La distance au centre de {g1} ({_fr(d[g1], 2)}) est dans la dispersion habituelle des souches du "
                               f"genre ({_fr(m_, 2)} ± {_fr(s_, 2)}) : profil typique de {g1}.")
        else:
            E["result"].append(f"La distance au centre de {g1} ({_fr(d[g1], 2)}) dépasse la dispersion habituelle du genre "
                               f"({_fr(m_, 2)} ± {_fr(s_, 2)}) : profil un peu atypique, à discuter avec les autres preuves.")
        E["result"].append("Le genre le plus proche reste le même quel que soit K (panneau D) : conclusion stable." if R.get("always_nearest")
                           else "Le genre le plus proche change selon K (panneau D) : conclusion fragile, à ne pas surinterpréter.")
        pco = R.get("pco_d", {})
        if pco:
            gp = min(pco, key=pco.get)
            E["result"].append(f"La PCoA (Bray–Curtis) {'confirme' if gp == g1 else 'ne confirme pas'} : le plus proche y est {gp}.")
    small = [g for g, n in gen.items() if n < 3]
    E["check"] = ["Ce sont des caractères prédits à partir des gènes : ils orientent, mais ne remplacent pas les analyses de "
                  "laboratoire (quinones, lipides polaires, acides gras).",
                  "Le résultat dépend de la qualité de l'annotation : un génome très fragmenté peut « perdre » des gènes."]
    if small:
        E["check"].append(f"Genre(s) avec moins de 3 souches ({', '.join(small)}) : pas d'ellipse et dispersion peu fiable.")
    # Fig. S (marqueurs)
    S = None
    t_ = ctx.d["chemo"] / "TableS1_chemotax_markers.xlsx"
    if t_.exists():
        T = pd.read_excel(t_, dtype=str).fillna("")
        qs = list(r.get("queries", {}))
        S = {"title": "Chimiotaxonomie — marqueurs diagnostiques",
             "what": ["Pour 16 enzymes clés des ménaquinones (MK), des lipides polaires et des acides gras : présence ou absence chez "
                      "votre souche (colonne de gauche) et pourcentage des souches types de chaque genre qui possèdent le gène."],
             "how": ["Recherche du numéro EC de chaque enzyme dans l'annotation des génomes (mêmes génomes que la figure principale).",
                     "Pourcentage = nombre de souches types du genre ayant le gène / nombre de souches types du genre (n indiqué en haut)."],
             "read": ["Rond plein = gène présent chez votre souche ; rond vide = absent.",
                      "Pour les genres, taille et couleur du rond suivent le pourcentage (le chiffre est écrit à côté).",
                      "Un gène présent chez votre souche et chez la plupart des souches d'un genre (≥ 80 %) est un caractère partagé ; "
                      "un gène absent chez elle mais présent chez presque toutes (ou l'inverse) est un caractère distinctif."],
             "result": [], "check": ["Absence d'un gène ≠ preuve d'absence du composé : l'enzyme peut être mal annotée ou remplacée "
                                     "par une voie alternative (ex. voie de la futalosine pour les ménaquinones)."]}
        if qs and qs[0] in T.columns:
            q = qs[0]
            g1 = r["queries"][q]["nearest"][0] if q in r.get("queries", {}) else None
            if g1 and g1 in T.columns:
                diff = []
                for _, row in T.iterrows():
                    try:
                        a_, b_ = map(int, str(row[g1]).split("/"))
                    except Exception:
                        continue
                    pct = 100 * a_ / b_ if b_ else 0
                    pres = str(row[q]).strip() == "+"
                    if pres and pct <= 20:
                        diff.append(f"{row['Gene']} présent chez votre souche, rare chez {g1} ({pct:.0f} %)")
                    elif not pres and pct >= 80:
                        diff.append(f"{row['Gene']} absent chez votre souche, présent chez {pct:.0f} % des {g1}")
                S["result"].append(f"Comparée à {g1} (genre le plus proche), votre souche "
                                   + ("présente ces différences : " + "; ".join(diff) + "." if diff else
                                      "a le même profil que la majorité des souches du genre pour ces 16 enzymes."))
            mk = T[T["Pathway"].str.startswith("Menaquinone")]
            if len(mk):
                np_ = int((mk[q].str.strip() == "+").sum())
                S["result"].append(f"Voie classique des ménaquinones : {np_}/{len(mk)} enzymes présentes chez votre souche.")
    return E, S


def build_explanations(ctx):
    """06_Figures/Explanations.json (lu par le site) et 06_Figures/Guide_de_lecture.docx."""
    out = {}
    try:
        h = _explain_heatmap(ctx)
        if h:
            out["Fig2_Heatmap_ANI_AAI"] = h
    except Exception as e:
        log.warning(f"[Explications] heatmap : {e}")
    try:
        c, s_ = _explain_chemo(ctx)
        if c:
            out["Fig_chemotaxonomy"] = c
        if s_:
            out["FigS_chemotax_dotplot"] = s_
    except Exception as e:
        log.warning(f"[Explications] chimiotaxonomie : {e}")
    try:
        t16 = _explain_s16(ctx)
        if t16:
            out["Table_S1_16S"] = t16
    except Exception as e:
        log.warning(f"[Explications] Table S1 (16S) : {e}")
    if not out:
        return
    ctx.p("fig", "Explanations.json").write_text(json.dumps(out, ensure_ascii=False, indent=1))
    try:
        from docx import Document
        doc = Document()
        doc.add_heading("Guide de lecture des résultats", 0)
        doc.add_paragraph(f"Analyse : {ctx.name}. Les explications reprennent les chiffres de cette analyse.")
        heads = [("what", "Ce que montre la figure ou le tableau"), ("how", "Comment il a été obtenu"), ("read", "Comment le lire"),
                 ("result", "Ce qu'elle dit pour cette analyse"), ("check", "Points de vigilance")]
        for k, E in out.items():
            doc.add_heading(E["title"], 1)
            for key, h_ in heads:
                if E.get(key):
                    doc.add_heading(h_, 2)
                    for line in E[key]:
                        doc.add_paragraph(line, style="List Bullet" if len(E[key]) > 1 else None)
        doc.save(ctx.p("fig", "Guide_de_lecture.docx"))
    except Exception as e:
        log.warning(f"[Explications] guide Word : {e}")
    log.info(f"[Explications] {len(out)} figure(s) expliquée(s) -> 06_Figures/Explanations.json, Guide_de_lecture.docx")

def _explain_s16(ctx):
    """Explication du tableau de vérification « 16S déposé / 16S extrait du génome » (Table S1), avec les chiffres de l'analyse."""
    f = ctx.p("rrna", "Table_S1_16S_deposit_vs_genome.tsv")
    if not f.exists():
        return None
    S = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    if S.empty:
        return None
    S["b"] = pd.to_numeric(S["Best identity (%)"], errors="coerce")
    S["w"] = pd.to_numeric(S["Worst identity (%)"], errors="coerce")
    on, thr = exclude_16S_settings(ctx)
    flag = float(ctx.cfg.get("s16_consistency_min", 99.0))
    st = S["Status"] if "Status" in S else pd.Series(["kept"] * len(S))
    exc = S[st == "excluded"]
    low = S[(S["b"] < flag) & (st != "excluded")]
    multi = S[pd.to_numeric(S["16S copies"], errors="coerce").fillna(1) > 1]
    het = multi[(multi["b"] - multi["w"]) >= 1.0]
    name = lambda r: f"{r['Species']} {r['Strain']}".strip()
    E = {"title": "Vérification du 16S : séquence déposée contre génome (Table S1)",
         "what": ["Pour chaque souche type, ce tableau compare la séquence du gène de l'ARNr 16S déposée dans GenBank "
                  "(obtenue autrefois par PCR et séquençage Sanger) avec les copies du même gène retrouvées dans l'assemblage "
                  "du génome. Si le génome appartient bien à la souche annoncée, les deux doivent être presque identiques.",
                  "C'est un contrôle d'authenticité : il détecte un génome attribué à la mauvaise souche, un génome contaminé, "
                  "ou un dépôt 16S erroné, avant de calculer ANI, AAI, POCP et arbres."],
         "how": ["Le 16S déposé est celui cité par le LPSN ; à défaut, il est cherché dans NCBI Nucleotide par le code de la souche.",
                 "Les copies du 16S sont extraites du génome avec barrnap (un génome en porte souvent plusieurs, 1 à 15 selon les "
                 "bactéries) ; les fragments de moins de 300 pb (bout de contig) sont ignorés.",
                 "Chaque copie est alignée sur la séquence déposée avec MUSCLE v5 ; l'identité est calculée sur la partie commune "
                 "aux deux séquences (les extrémités non séquencées du dépôt ne comptent pas comme des différences).",
                 "On garde la meilleure ET la moins bonne copie : une copie divergente ou contaminante ne peut pas être cachée par "
                 "une bonne copie."],
         "read": ["Colonnes : nombre de copies du 16S dans le génome, longueur des copies, identité de la meilleure copie (et nombre "
                  "de différences), identité de la moins bonne copie, longueur alignée.",
                  "≥ 99,5 % : correspondance normale (les quelques différences viennent surtout d'erreurs de lecture des anciens "
                  "dépôts Sanger).",
                  f"{_fr(thr, 2)}–{_fr(flag, 0)} % : à surveiller. Souvent un vieux dépôt de mauvaise qualité, parfois un mélange.",
                  f"< {_fr(thr, 2)} % : la différence dépasse le seuil qui sépare deux espèces au niveau du 16S (98,65 %, Kim et al. "
                  "2014) : le génome n'est très probablement pas celui de la souche type annoncée, ou il est contaminé.",
                  "Écart de plus de 1 % entre la meilleure et la moins bonne copie d'un même génome : copies hétérogènes "
                  "(cas connu chez certains genres) ou contamination par une autre bactérie."],
         "result": [], "check": []}
    E["result"].append(f"{len(S)} souches types vérifiées ; identité de la meilleure copie de {_fr(S['b'].min(), 2)} à "
                       f"{_fr(S['b'].max(), 2)} % (médiane {_fr(S['b'].median(), 2)} %).")
    if len(exc):
        E["result"].append("Génome(s) écarté(s) des analyses génomiques (ANI, AAI, POCP, core génome, chimiotaxonomie) : "
                           + " ; ".join(f"{name(r)} ({_fr(r['b'], 2)} %, {r['Best differences (n)']} différences)" for _, r in exc.iterrows())
                           + ". Ces espèces restent dans les arbres 16S avec leur séquence déposée, et le manuscrit explique "
                             "pourquoi (tableau supplémentaire des espèces absentes).")
    elif on:
        E["result"].append(f"Aucun génome sous le seuil de {_fr(thr, 2)} % : tous les assemblages ont été gardés.")
    else:
        E["result"].append("Le contrôle automatique est désactivé : aucun génome n'a été écarté, même sous le seuil.")
    if len(low):
        E["result"].append("Valeurs basses mais au-dessus du seuil d'exclusion (gardées) : "
                           + " ; ".join(f"{name(r)} ({_fr(r['b'], 2)} %)" for _, r in low.iterrows()) + ".")
    if len(het):
        E["result"].append("Copies hétérogènes dans le même génome : "
                           + " ; ".join(f"{name(r)} (meilleure {_fr(r['b'], 2)} %, moins bonne {_fr(r['w'], 2)} %)" for _, r in het.iterrows()) + ".")
    one = S[pd.to_numeric(S["16S copies"], errors="coerce").fillna(0) == 1]
    if len(one):
        E["check"].append(f"{len(one)} génome(s) avec une seule copie du 16S retrouvée : souvent un assemblage fragmenté où "
                          "les copies identiques se superposent ; la comparaison reste valable mais repose sur une seule copie.")
    E["check"] += [
        "Un dépôt 16S ancien peut contenir des erreurs de lecture : une valeur entre le seuil et 99 % ne prouve pas que le génome "
        "est faux. Vérifiez le numéro GCA et, si possible, un autre dépôt 16S de la même souche.",
        "Si un génome écarté vous semble correct, décochez le contrôle automatique ou baissez le seuil ; à l'inverse, vous "
        "pouvez écarter un génome à la main (champ « Génomes à écarter »).",
        "Vos propres souches ne sont pas écartées automatiquement : leur 16S Sanger est comparé au génome dans le rapport de cohérence.",
    ]
    return E


CHEMO_GROUP_LABELS = {"Menaquinone, classical pathway": "MK, classical", "Menaquinone, futalosine pathway": "MK, futalosine"}


def _strain_mathtext(name):
    """« Actinopolyspora sp. H148T » -> « H148$^{\\mathrm{T}}$ » (code de souche seul, T en exposant)."""
    nm = str(name or "query strain").strip()
    code = nm.split()[-1] if (" sp. " in nm or " sp " in nm) else nm
    code = code.replace("$", "")
    if len(code) > 2 and code.endswith("T") and not code.endswith("ST"):
        return code[:-1] + r"$^{\mathrm{T}}$"
    return code


def chemo_dotplot(ctx, tS1, gen_arr, queries):
    with plt.rc_context({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans", "mathtext.default": "regular"}):
        _chemo_dotplot(ctx, tS1, gen_arr, queries)


def _chemo_dotplot(ctx, tS1, gen_arr, queries):
    """Fig. S1 au format du modèle du labo : souche étudiée (présent/absent) + % des souches types de chaque genre,
    groupes de voies métaboliques en accolades à droite, légende des symboles en bas."""
    from matplotlib.lines import Line2D
    cmap = plt.cm.Blues
    NAVY, EDGE, PCT = "#08306b", "#4a4a4a", "#333333"
    size = lambda pct: 15 + 1.95 * pct                     # surface du point (pt²) selon le %
    colr = lambda pct: cmap(0.25 + 0.75 * pct / 100)
    S_STRAIN = 175
    T = tS1.reset_index(drop=True)
    gl = list(gen_arr)
    q0 = queries[0] if queries else None
    cols_ = ([q0] if q0 else []) + gl
    n, m = len(T), len(cols_)
    W = 1.9 + 0.62 * m + 1.25
    H = 0.31 * n + 2.6
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([1.75 / W, 1.15 / H, (0.62 * m) / W, (0.31 * n) / H])
    ax.set_xlim(-0.5, m - 0.5)
    ax.set_ylim(-0.6, n - 0.4)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for i, r in T.iterrows():
        y = n - 1 - i
        for j, c in enumerate(cols_):
            if c == q0:
                pres = str(r[c]).strip() == "+"
                ax.scatter(j, y, s=S_STRAIN, facecolor=NAVY if pres else "white", edgecolor=NAVY,
                           linewidth=0.8 if pres else 2.0, zorder=3)
            else:
                a_, b_ = map(int, str(r[c]).split("/"))
                pct = 100 * a_ / b_ if b_ else 0
                ax.scatter(j, y, s=size(pct), color=colr(pct), edgecolor=EDGE, linewidth=0.6, zorder=3)
                ax.text(j + 0.27, y, f"{pct:.0f}", va="center", ha="left", fontsize=6.5, color=PCT)
        # étiquette du gène : nom en italique (sauf s'il commence par un chiffre, ex. 4CL), EC en romain
        gname, ec = str(r["Gene"]), str(r["EC"])
        lab = (gname if gname[:1].isdigit() else r"$\it{" + gname + "}$") + f" ({ec})"
        ax.text(-0.75, y, lab, ha="right", va="center", fontsize=8.5)
    # en-têtes inclinés
    for j, c in enumerate(cols_):
        if c == q0:
            lab = _strain_mathtext(c)
        else:
            lab = r"$\it{" + str(c).replace(" ", r"\ ") + "}$" + f" (n = {len(gen_arr[c])})"
        ax.text(j - 0.15, n - 0.15, lab, rotation=30, ha="left", va="bottom", fontsize=8.5, rotation_mode="anchor")
    # séparateur vertical souche | genres
    if q0:
        ax.plot([0.5, 0.5], [-0.6, n - 0.35], color="black", lw=0.9, clip_on=False)
    # groupes : traits fins gris entre groupes + accolades à droite
    paths = list(T["Pathway"])
    starts = [0] + [i for i in range(1, n) if paths[i] != paths[i - 1]]
    ends = starts[1:] + [n]
    for b0 in starts[1:]:
        yb = n - b0 - 0.5
        ax.plot([-0.95 if q0 else -0.5, m - 0.15], [yb, yb], color="#d0d0d0", lw=0.8, clip_on=False, zorder=1)
    xb = m - 0.05
    for s0, e0 in zip(starts, ends):
        ytop, ybot = n - 1 - s0 + 0.35, n - e0 - 0.35
        ax.plot([xb, xb + 0.12, xb + 0.12, xb], [ytop, ytop, ybot, ybot], color="black", lw=1.1, clip_on=False)
        ax.text(xb + 0.3, (ytop + ybot) / 2, CHEMO_GROUP_LABELS.get(paths[s0], paths[s0]), va="center", ha="left", fontsize=8.5)
    # légende
    st = _strain_mathtext(q0) if q0 else "query strain"
    fig.text(0.5, 0.86 / H, f"Strain {st}: present or absent;  genera: % of type strains", ha="center", va="bottom", fontsize=7.5)
    hd = [Line2D([], [], ls="", marker="o", ms=np.sqrt(S_STRAIN), mfc=NAVY, mec=NAVY, mew=0.8),
          Line2D([], [], ls="", marker="o", ms=np.sqrt(S_STRAIN), mfc="white", mec=NAVY, mew=2.0)]
    hd += [Line2D([], [], ls="", marker="o", ms=np.sqrt(size(p_)), mfc=colr(p_), mec=EDGE, mew=0.6) for p_ in (10, 50, 100)]
    fig.legend(hd, ["present", "absent", "10 %", "50 %", "100 %"], loc="upper center", bbox_to_anchor=(0.5, 0.76 / H),
               ncol=5, frameon=False, fontsize=7.5, handletextpad=0.6, columnspacing=1.6, borderaxespad=0)
    out = ctx.d["chemo"] / "FigS_chemotax_dotplot.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    save_tiff(fig, Path(out))
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    save_svg(fig, out.with_suffix(".svg"))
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
                  f"{_chemo_cluster_sentence(res)}")
        Rp.append(f"In K-dimensional PCA space, strain {ql} was nearest to the *{nn[0]}* centroid (D = {R['dist'][nn[0]]:.2f}){dtxt} "
                  f"(Fig. X C). The distance to the *{nn[0]}* centroid was {'below' if R['dist'][nn[0]] < m else 'above'} the "
                  f"within-genus mean of *{nn[0]}* ({m:.2f} ± {s_:.2f}). *{nn[0]}* was "
                  + ("the closest genus for every number of components tested" if R["always_nearest"] else
                     "not the closest genus for every number of components tested")
                  + f" (K = 2 to {res['K'] + 5}; Fig. X D). {_chemo_ward_sentence(R, ql)}")
        if q0 in tS1.columns:
            pres = [g for g, q in zip(tS1["Gene"], tS1[q0]) if q == "+"]
            absn = [g for g, q in zip(tS1["Gene"], tS1[q0]) if q != "+"]
            Rp.append(f"Strain {ql} carried {len(pres)} of the {len(tS1)} diagnostic marker genes "
                      f"({', '.join('*' + x + '*' for x in pres)}) and lacked {', '.join('*' + x + '*' for x in absn) or 'none'} "
                      f"(Fig. S1, Table S1). {_chemo_disc_sentence(res, q0, ql)}")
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
         f"Diagnostic chemotaxonomic marker enzymes of the classical menaquinone (MK) pathway, polar lipid and fatty acid "
         f"biosynthesis in {('strain ' + ql) if q0 else 'the query strain'} and the type strains of the reference genera. Enzymes "
         f"were detected by their EC numbers in the BV-BRC (RASTtk) annotation of each genome. For the strain studied, filled and "
         f"open circles indicate presence or absence of the gene; for each genus, dot size and colour give the percentage of type "
         f"strains carrying the gene (n, number of type strains analysed)."]
    return {"methods": M, "results": Rp, "legends": L}


def chemo_load(ctx):
    f = ctx.d["chemo"] / "chemotaxonomy_results.json"
    t = ctx.d["chemo"] / "TableS1_chemotax_markers.xlsx"
    if not (f.exists() and t.exists()):
        return None
    res = json.loads(f.read_text())
    return res, pd.read_excel(t, dtype=str).fillna(""), list(res.get("queries", {}).keys())


def _chemo_cluster_sentence(res):
    """Position des genres sur PC1/PC2 d'après leurs centroïdes (D-70)."""
    c2 = res.get("cent2") or {}
    if len(c2) < 2:
        return ""
    pos = sorted(c2, key=lambda g: c2[g][0])
    lo, hi = pos[0], pos[-1]
    side = lambda v: "positive" if v > 0 else "negative"
    txt = (f"Along PC1, the *{lo}* type strains were centred at {side(c2[lo][0])} values ({c2[lo][0]:.2f}) and the *{hi}* "
           f"type strains at {side(c2[hi][0])} values ({c2[hi][0]:.2f})")
    mid = pos[1:-1]
    if mid:
        txt += ", the centroids of " + andjoin([f"*{g}*" for g in mid]) + " lying in between"
    py = sorted(c2, key=lambda g: c2[g][1])
    if py[0] not in (lo, hi) or py[-1] not in (lo, hi):
        txt += f"; PC2 mainly separated *{py[-1]}* ({c2[py[-1]][1]:.2f}) from *{py[0]}* ({c2[py[0]][1]:.2f})"
    return txt + " (Fig. X A)."


def _chemo_ward_sentence(R, ql):
    w = R.get("ward")
    if not w:
        return ""
    others = {g: n for g, n in w["genera"].items() if g != w["genus"]}
    txt = (f"In the Ward dendrogram, strain {ql} joined a group of {w['n']} type strain{'s' if w['n'] > 1 else ''}, "
           + (f"all of the genus *{w['genus']}*" if not others else
              f"{w['n_top']} of the genus *{w['genus']}* and " + andjoin([f"{n} of *{g}*" for g, n in others.items()])))
    agree = w["genus"] == R["nearest"][0]
    txt += (f", consistent with the centroid distances (Fig. X E)." if agree else
            f"; this differs from the centroid analysis, which placed it nearest to *{R['nearest'][0]}* (Fig. X E). "
            + tbc("discuss the discrepancy between the Ward dendrogram and the centroid distances"))
    return txt


def _chemo_disc_sentence(res, q0, ql):
    top = [d for d in (res.get("disc_top") or []) if abs(d.get("Difference (points)", 0)) >= 40][:3]
    if not top:
        return ""
    g0 = res.get("disc_g0", "")
    parts = []
    for d in top:
        gs = d.get(f"% {g0}")
        parts.append(f"EC {d['EC']} ({d.get('Pathway(s)', '').split(';')[0]}; {gs}% of *{g0}* versus "
                     f"{d['% compared genus']}% of *{d['Compared genus']}* type strains"
                     + (f"; {'present' if d.get(q0) == '+' else 'absent'} in strain {ql}" if q0 in d else "") + ")")
    return "The enzymes that best separated *" + g0 + "* from the other genera were " + andjoin(parts) + " (Table S2)."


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
        doc.add_paragraph(f"{k_}.\t{rb.with_doi(key, rb.text(key))}")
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
    hist, pair = wanted_metrics(ctx)
    try:
        ani, aai, _ = load_ogri(ctx)
        keep = [i for i in ids if i in ani.index]
        m1, m2 = metric_matrix(ctx, pair[0], keep), metric_matrix(ctx, pair[1], keep)
        if m1 is None or m2 is None:
            miss = pair[0] if m1 is None else pair[1]
            log.warning(f"[Figures] {miss} non disponible pour la heatmap : paire ANI/AAI utilisée")
            pair = ["ANI", "AAI"]
            m1, m2 = metric_matrix(ctx, "ANI", keep), metric_matrix(ctx, "AAI", keep)
        # les génomes absents d'un indice (ex. outgroup sans POCP) gardent leur place : cases « n.d. »
        labels = {i: italic_label(g_.loc[i, "species"], strain_T(g_.loc[i, "strain"]), f"({accession_genome(g_.loc[i])})")
                  for i in keep}
        if pair[0] != "ANI":  # l'ordre des lignes suit le premier indice ; valeurs manquantes complétées pour le regroupement
            m1 = m1.copy()
        og_ids = [i for i in keep if g_.loc[i, "role"] == "outgroup"]
        split_heatmap(m1, m2, labels, ctx.p("fig", "Fig2_Heatmap_ANI_AAI.png"), focal=set(focal),
                      decimals=int(ctx.cfg.get("heatmap_decimals", 0) or 0), names=tuple(pair),
                      outgroup=og_ids[0] if og_ids else None)
        ctx.p("fig", "heatmap_pair.txt").write_text("/".join(pair))
        done.append(f"Fig2 ({pair[0]}/{pair[1]})")
    except Exception as e:
        log.warning(f"[Figures] heatmap non redessinée : {e}")
    if hist:
        try:
            ing_ids = [i for i in ids if g_.loc[i, "role"] in ("ingroup", "user")]
            if distribution_figure(ctx, hist, ing_ids, ctx.p("fig", "FigS_Frequency_distribution.png")):
                done.append("distribution")
        except Exception as e:
            log.warning(f"[Figures] distribution des fréquences non dessinée : {e}")
    else:
        for f_ in [ctx.p("ogri", "distribution_frequences.json")]:
            if f_.exists():
                f_.unlink()
    wd = ctx.p("rrna", "phylogenie_16S")
    og16 = ogs[0] if ogs else None
    boxes = reclass_groups(ctx) if str(ctx.cfg.get("tree_reclass_boxes", True)).lower() not in ("false", "0", "no") else []
    if boxes:
        log.info(f"[Figures] {len(boxes)} grappe(s) à reclasser encadrée(s) en couleur dans les arbres")
    lab16 = tree_labels(gt_with_excluded16(ctx, gt), with_16S=True)
    minsup = float(ctx.cfg.get("show_support_min", 70))
    M16 = tree16_saved(ctx)
    ml16f = wd / "ML_16S.nwk" if (wd / "ML_16S.nwk").exists() else wd / "ML_iqtree.treefile"
    for name, tf, kind in [("Fig3_16S_ML", ml16f, M16.get("ml_kind", "iqtree")),
                           ("FigS1_16S_NJ", wd / "NJ_rapidnj.nwk", "bootstrap"),
                           ("FigS2_16S_MP", wd / "MP_mpboot.treefile", "bootstrap")]:
        if tf.exists():
            try:
                draw_tree(tf, lab16, ctx.p("fig", f"{name}.png"), outgroup=og16, support_kind=kind,
                          min_support=minsup, title=None, highlight=focal, cladogram="_MP" in name, boxes=boxes)
                export_itol(tf, gt_with_excluded16(ctx, gt), ctx.p("fig", f"{name}_pour_iTOL.nwk"), with_16S=True)
                done.append(name.split("_")[0])
            except Exception as e:
                log.warning(f"[Figures] {name} non redessinée : {e}")
    labg = tree_labels(gt, genome_acc=True)
    for name, kind, ms, og_ in [("Fig4_core_genome_bac120", core_support_kind(core_saved(ctx)), 50, og16), ("Fig1_GBDP_TYGS", "bootstrap", 50, None),
                                ("FigS_GTDBTk_bac120", "bootstrap", 70, og16)]:
        nwk = ctx.p("fig", f"{name}.nwk")
        if nwk.exists():
            try:
                draw_tree(nwk, labg, ctx.p("fig", f"{name}.png"), outgroup=og_, support_kind=kind, min_support=ms,
                          highlight=focal, boxes=boxes)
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


# =====================================================================
#  QUALITÉ DES GÉNOMES (étape qc)
#  Normes minimales : Chun et al. 2018 ; Riesco & Trujillo 2024 ;
#  seuils « haute qualité » MIMAG (Bowers et al. 2017) : complétude ≥ 90 %, contamination ≤ 5 %.
# =====================================================================

QC_DEF = {"completeness_min": 95.0, "contamination_max": 5.0, "contigs_max": 500, "n50_min": 10000, "size_fold_max": 1.5}


def qc_th(ctx, k):
    return float((ctx.cfg.get("qc") or {}).get(k, QC_DEF[k]))


def proteins_of(ctx, gid):
    """Protéines prédites d'un génome (Prodigal), mises en cache dans 10_…/proteins (réutilise FastAAI si possible)."""
    d = ctx.p("qc", "proteins")
    d.mkdir(exist_ok=True)
    out = d / f"{gid}.faa"
    if out.exists() and out.stat().st_size > 0:
        return out
    pdir = ctx.p("ogri", "fastaai", "predicted_proteins")
    if pdir.exists():
        for f in pdir.glob(f"{gid}.fasta*"):
            out.write_bytes(gzip.open(f).read() if f.suffix == ".gz" else f.read_bytes())
            if out.stat().st_size > 0:
                return out
    run(["prodigal", "-i", genome_file(ctx, gid), "-a", out, "-q", "-o", os.devnull])
    return out


def n_proteins(faa):
    with open(faa) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def qc_marker_hmm(ctx):
    for d in (Path(ctx.cfg.get("easycgtree_dir", "tools/EasyCGTree")).expanduser(),):
        d = d if d.is_absolute() else Path(__file__).resolve().parent / d
        if (d / "HMM" / "bac120.hmm").exists():
            return d / "HMM" / "bac120.hmm"
    try:
        return install_easycgtree(ctx) / "HMM" / "bac120.hmm"
    except Exception as e:
        log.warning(f"[QC] Marqueurs bac120 indisponibles : {e}")
        return None


def marker_qc(ctx, gid, hmm):
    """Estimation complétude/contamination par 120 marqueurs universels à copie unique (bac120, seuils GA).
    Complétude = marqueurs trouvés / 120 ; contamination ≈ copies supplémentaires / 120 (principe de CheckM)."""
    faa = proteins_of(ctx, gid)
    out = ctx.p("qc", "markers", f"{gid}.tbl")
    out.parent.mkdir(exist_ok=True)
    if not out.exists():
        run(["hmmsearch", "--tblout", out, "--noali", "--cut_ga", "--cpu", str(ctx.threads), "-o", os.devnull, hmm, faa])
    hits = defaultdict(set)
    for line in open(out):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        hits[f[2]].add(f[0])
    n = sum(1 for line in open(hmm) if line.startswith("NAME"))
    found = len(hits)
    extra = sum(len(v) - 1 for v in hits.values() if len(v) > 1)
    return {"markers_found": found, "markers_total": n, "completeness": round(100 * found / n, 1),
            "contamination": round(100 * extra / n, 1), "qc_method": "bac120 markers (estimate)"}


def checkm2_qc(ctx, ids):
    """CheckM2 si installé avec sa base (variable CHECKM2DB ou config checkm2_db)."""
    exe = which("checkm2")
    db = ctx.cfg.get("checkm2_db") or os.environ.get("CHECKM2DB")
    if not exe or not db or not ids:
        return {}
    wd = ctx.p("qc", "checkm2")
    inp = wd / "input"
    shutil.rmtree(wd, ignore_errors=True)
    inp.mkdir(parents=True)
    for i in ids:
        shutil.copy(genome_file(ctx, i), inp / f"{i}.fasta")
    run([exe, "predict", "--threads", str(ctx.threads), "-x", "fasta", "--input", inp, "--output-directory", wd / "out",
         "--database_path", db, "--force"], log_file=wd / "checkm2.log")
    rep = pd.read_csv(wd / "out" / "quality_report.tsv", sep="\t")
    return {r["Name"]: {"completeness": round(float(r["Completeness"]), 1), "contamination": round(float(r["Contamination"]), 1),
                        "qc_method": "CheckM2"} for _, r in rep.iterrows()}


def seq_fingerprint(f):
    h = []
    for rec in SeqIO.parse(f, "fasta"):
        h.append(hashlib.md5(str(rec.seq).upper().encode()).hexdigest())
    return hashlib.md5("".join(sorted(h)).encode()).hexdigest()


def step_qc(ctx):
    add_user_genomes(ctx)
    gt = ctx.genome_table()
    if gt.empty:
        log.warning("[QC] Aucun génome")
        return
    user_ids = list(gt.loc[gt.role == "user", "id"])
    cm2 = checkm2_qc(ctx, user_ids)
    hmm = None
    rows = []
    ingroup_sizes = []
    for _, r in gt.iterrows():
        i = r["id"]
        f = genome_file(ctx, i)
        if not f.exists():
            continue
        st = fasta_stats(f)
        row = {"id": i, "label": r.get("label", i), "role": r.get("role", ""), "file": f.name, **st,
               "completeness": None, "contamination": None, "qc_method": "", "fingerprint": seq_fingerprint(f)}
        pub = user_public_acc(r) if r.get("role") == "user" else ""
        rep_u = ncbi_report_cached(ctx, pub) if pub else {}
        if i in cm2:
            row.update(cm2[i])
        elif str(rep_u.get("checkm_completeness", "")) not in ("", "None"):
            row.update({"completeness": float(rep_u["checkm_completeness"]),
                        "contamination": float(rep_u.get("checkm_contamination") or 0), "qc_method": "NCBI (CheckM)"})
        elif r.get("role") != "user" and str(r.get("checkm_completeness", "")).strip() not in ("", "nan"):
            row.update({"completeness": float(r["checkm_completeness"]),
                        "contamination": float(r["checkm_contamination"] or 0), "qc_method": "NCBI (CheckM)"})
        else:
            hmm = hmm or qc_marker_hmm(ctx)
            if hmm:
                try:
                    row.update(marker_qc(ctx, i, hmm))
                except Exception as e:
                    log.warning(f"[QC] {i} : estimation impossible ({e})")
        if r.get("role") == "ingroup":
            ingroup_sizes.append(st["size_bp"])
        rows.append(row)
    med = float(np.median(ingroup_sizes)) if ingroup_sizes else None
    fp = defaultdict(list)
    for row in rows:
        fp[row["fingerprint"]].append(row["id"])
    cmin, cmax = qc_th(ctx, "completeness_min"), qc_th(ctx, "contamination_max")
    for row in rows:
        issues, warns = [], []
        if row["completeness"] is not None and row["completeness"] < cmin:
            issues.append(f"completeness {row['completeness']}% < {cmin:g}%")
        if row["contamination"] is not None and row["contamination"] > cmax:
            issues.append(f"contamination {row['contamination']}% > {cmax:g}%")
        if row["contigs"] > qc_th(ctx, "contigs_max"):
            warns.append(f"{row['contigs']} contigs")
        if row["n50"] < qc_th(ctx, "n50_min"):
            warns.append(f"N50 {row['n50']} bp")
        if med and (row["size_bp"] > qc_th(ctx, "size_fold_max") * med or row["size_bp"] < med / qc_th(ctx, "size_fold_max")):
            warns.append(f"size {row['size_bp'] / 1e6:.2f} Mb vs genus median {med / 1e6:.2f} Mb")
        dup = [j for j in fp[row["fingerprint"]] if j != row["id"]]
        if dup:
            issues.append("identical sequence content to " + ", ".join(dup))
        if row["completeness"] is None:
            warns.append("completeness/contamination not assessed")
        row["issues"] = "; ".join(issues)
        row["warnings"] = "; ".join(warns)
        row["status"] = "problem" if issues else ("warning" if warns else "ok")
    df = pd.DataFrame(rows).drop(columns=["fingerprint"])
    df.to_csv(ctx.p("qc", "Genome_quality.tsv"), sep="\t", index=False)
    with pd.ExcelWriter(ctx.p("qc", "Genome_quality.xlsx")) as xw:
        out = df.rename(columns={"label": "Strain", "role": "Role", "file": "File", "size_bp": "Size (bp)", "gc": "G+C (mol%)",
                                 "contigs": "Contigs", "n50": "N50 (bp)", "completeness": "Completeness (%)",
                                 "contamination": "Contamination (%)", "qc_method": "Method", "status": "Status",
                                 "issues": "Problems", "warnings": "Warnings"}).drop(columns=["id"])
        out.to_excel(xw, sheet_name="Genome quality", index=False)
        pd.DataFrame({"Note": [
            f"Criteria used: completeness ≥{cmin:g}% and contamination ≤{cmax:g}% (as in the lab's IJSEM manuscripts, "
            "Riesco & Trujillo 2024; the MIMAG high-quality draft criteria of Bowers et al. 2017 are ≥90% / ≤5%).",
            "Methods: CheckM2 when installed; NCBI CheckM values for public type-strain assemblies; otherwise an estimate "
            "from the 120 bacterial single-copy marker genes (bac120, HMMER with gathering thresholds): completeness = markers "
            "found / 120, contamination = extra copies / 120. The estimate is indicative; confirm borderline genomes with CheckM2.",
            "Identical sequence content = the same genome supplied twice (check the files in mes_genomes)."]}).to_excel(
            xw, sheet_name="README", index=False)
    json.dump(rows, open(ctx.p("qc", "qc_genomes.json"), "w"), indent=1, default=str)
    bad = df[df.status == "problem"]
    for _, r in df[df.role == "user"].iterrows():
        comp = f"{r['completeness']}%" if r["completeness"] is not None else "n.d."
        log.info(f"[QC] {r['label']} : {r['size_bp'] / 1e6:.2f} Mb, {r['contigs']} contigs, N50 {r['n50']} bp, "
                 f"complétude {comp} ({r['qc_method'] or '—'}) -> {r['status'].upper()}")
    for _, r in bad.iterrows():
        log.warning(f"[QC] PROBLÈME {r['label']} : {r['issues']}")
    log.info(f"[QC] {len(df)} génomes contrôlés : {int((df.status == 'ok').sum())} OK, "
             f"{int((df.status == 'warning').sum())} à surveiller, {len(bad)} problème(s) -> {DIRS['qc']}/Genome_quality.xlsx")


def qc_load(ctx):
    f = ctx.p("qc", "qc_genomes.json")
    return {r["id"]: r for r in json.load(open(f))} if f.exists() else {}


# =====================================================================
#  ANI : FastANI (défaut) ou skani (option ani_tool: skani)
# =====================================================================

def ani_tool(ctx):
    t = str(ctx.cfg.get("ani_tool", "fastani")).lower()
    if t == "skani":
        if which("skani"):
            return "skani"
        try:
            import pyskani  # noqa
            return "skani"
        except Exception:
            log.warning("[ANI] skani introuvable : FastANI utilisé")
    return "fastani"


def aai_tool_used(ctx):
    f = ctx.p("infos", "aai_tool.txt")
    return f.read_text().strip() if f.exists() else "fastaai"


def ani_tool_used(ctx):
    f = ctx.p("infos", "ani_tool.txt")
    return f.read_text().strip() if f.exists() else "fastani"


def run_skani(ctx, queries, refs, out):
    res = {}
    if which("skani"):
        ql, rl = out.with_suffix(".ql"), out.with_suffix(".rl")
        ql.write_text("\n".join(str(q) for q in queries) + "\n")
        rl.write_text("\n".join(str(r) for r in refs) + "\n")
        run(["skani", "dist", "--ql", ql, "--rl", rl, "-t", str(ctx.threads), "-o", out],
            log_file=ctx.p("ogri", "skani.log"))
        for r in pd.read_csv(out, sep="\t").itertuples(index=False):
            res[(genome_id_from_path(r[1]), genome_id_from_path(r[0]))] = float(r[2])
        return res
    import pyskani
    db = pyskani.Database()
    for r in refs:  # noms = identifiants ; la requête porte un préfixe (pyskani refuse un nom déjà présent)
        db.sketch(genome_id_from_path(r), *[bytes(rec.seq) for rec in SeqIO.parse(r, "fasta")])
    lines = []
    for q in queries:
        qid = genome_id_from_path(q)
        for h in db.query("query::" + qid, *[bytes(rec.seq) for rec in SeqIO.parse(q, "fasta")]):
            res[(qid, h.reference_name)] = round(100 * h.identity, 4)
            lines.append(f"{h.reference_name}\t{qid}\t{100 * h.identity:.4f}\t{100 * h.reference_fraction:.2f}\t{100 * h.query_fraction:.2f}")
    out.write_text("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\n" + "\n".join(lines) + "\n")
    return res


def run_ani(ctx, queries, refs, out):
    if ani_tool(ctx) == "skani":
        return run_skani(ctx, queries, refs, out)
    return run_fastani(ctx, queries, refs, out)


ANI_LIMIT = {"fastani": 75, "skani": 82}


# =====================================================================
#  POCPu : rang du genre (Qin et al. 2014 ; Pauvert, Hitch & Clavel 2025)
# =====================================================================

def pocpu_pair(ctx, a, b):
    """POCPu = (C_ab + C_ba) / (T_a + T_b) × 100, correspondances uniques ; DIAMOND blastp --very-sensitive,
    e-value < 1e-5, identité > 40 %, alignement > 50 % de la protéine requête."""
    wd = ctx.p("qc", "pocp")
    wd.mkdir(exist_ok=True)
    pa, pb = proteins_of(ctx, a), proteins_of(ctx, b)

    def conserved(q, t):
        db = wd / f"{t.stem}.dmnd"
        if not db.exists():
            run(["diamond", "makedb", "--in", t, "-d", db, "--quiet"])
        out = wd / f"{q.stem}__{t.stem}.tsv"
        if not out.exists():
            run(["diamond", "blastp", "-q", q, "-d", db, "-o", out, "--quiet", "--very-sensitive", "--evalue", "1e-5",
                 "--id", "40", "--query-cover", "50", "--max-target-seqs", "1", "--threads", str(ctx.threads),
                 "--outfmt", "6", "qseqid", "sseqid"])
        with open(out) as fh:
            return len({line.split("\t")[0] for line in fh if line.strip()})
    ca, cb = conserved(pa, pb), conserved(pb, pa)
    return round(100 * (ca + cb) / max(n_proteins(pa) + n_proteins(pb), 1), 2)


def pocp_queries(ctx, gt):
    q = list(gt.loc[gt.role == "user", "id"])
    if "focal" in gt.columns:
        q += [i for i in gt.loc[gt.focal == "oui", "id"] if i not in q]
    return q


def step_pocp(ctx):
    if not which("diamond"):
        log.warning("[POCPu] DIAMOND introuvable : étape ignorée")
        return
    gt = ctx.analysis_set()
    _, aai, _ = load_ogri(ctx)
    queries = pocp_queries(ctx, gt)
    hist, pair = wanted_metrics(ctx)
    if "POCP" in hist or "POCP" in pair or str(ctx.cfg.get("pocp_all_pairs", False)).lower() in ("true", "1", "yes", "oui"):
        allids = [i for i in gt["id"] if i in set(gt.loc[gt.role.isin(["ingroup", "user"]), "id"])]
        log.info(f"[POCPu] toutes les paires ({len(allids)} génomes) pour l'histogramme / la heatmap")
        step_pocp_all(ctx, allids)
    if not queries:
        log.info("[POCPu] Pas de souche étudiée (mode étude du genre) : POCPu ciblé non calculé")
        json.dump({"queries": {}, "reference": []}, open(ctx.p("qc", "pocp.json"), "w"))
        return
    k = int(ctx.cfg.get("pocp_n", 5))
    ing = [i for i in gt.loc[gt.role == "ingroup", "id"] if i not in queries]
    out = {"queries": {}, "reference": [], "threshold": 50.0, "k": k}
    refset = set()
    rows = []
    for qid in queries:
        near = sorted(ing, key=lambda j: -(aai_pair(aai, qid, j) if not pd.isna(aai_pair(aai, qid, j)) else 0))[:k]
        refset.update(near)
        vals = []
        for j in near:
            v = pocpu_pair(ctx, qid, j)
            vals.append({"ref": j, "POCPu": v, "AAI": aai_pair(aai, qid, j)})
            rows.append({"Query": qid, "Reference": j, "POCPu (%)": v, "AAI (%)": aai_pair(aai, qid, j)})
            log.info(f"[POCPu] {qid} vs {j} : {v:.1f} %")
        out["queries"][qid] = vals
    refs = sorted(refset)
    for x in range(len(refs)):
        for y in range(x + 1, len(refs)):
            v = pocpu_pair(ctx, refs[x], refs[y])
            out["reference"].append({"a": refs[x], "b": refs[y], "POCPu": v})
            rows.append({"Query": refs[x], "Reference": refs[y], "POCPu (%)": v, "AAI (%)": aai_pair(aai, refs[x], refs[y]),
                         "Note": "between type strains of the genus"})
    json.dump(out, open(ctx.p("qc", "pocp.json"), "w"), indent=1, default=float)
    labels = dict(zip(gt["id"], gt["label"]))
    if not rows:  # ex. analyse limitée à vos génomes : POCPu entre vos souches
        for x in range(len(queries)):
            for y in range(x + 1, len(queries)):
                v = pocpu_pair(ctx, queries[x], queries[y])
                rows.append({"Query": queries[x], "Reference": queries[y], "POCPu (%)": v, "AAI (%)": aai_pair(aai, queries[x], queries[y])})
        if not rows:
            log.info("[POCPu] aucune paire à comparer")
            return
    df = pd.DataFrame(rows)
    df["Query"] = df["Query"].map(lambda i: labels.get(i, i))
    df["Reference"] = df["Reference"].map(lambda i: labels.get(i, i))
    df.to_excel(ctx.p("qc", "POCPu.xlsx"), index=False)
    if out["reference"]:
        r = [d["POCPu"] for d in out["reference"]]
        log.info(f"[POCPu] Entre souches types du genre : {min(r):.1f}–{max(r):.1f} %")



def pocp_sentence(ctx, qid, fl, G, rb):
    """Phrase POCPu pour les Résultats (rang du genre)."""
    P_ = pocp_load(ctx)
    pv = (P_.get("queries") or {}).get(qid) or []
    if not pv:
        return ""
    vals = [x["POCPu"] for x in pv]
    ref = [x["POCPu"] for x in P_.get("reference", [])]
    s = (f" The POCPu values between strain {fl} and the {len(vals)} most closely related type strains ranged from "
         f"{fnum(min(vals), 1)} to {fnum(max(vals), 1)}%"
         + (f", compared with {fnum(min(ref), 1)}–{fnum(max(ref), 1)}% between these type strains" if ref else "")
         + f" {rb.cite('pocp', 'pocpu')}.")
    if max(vals) < 50 and (not ref or max(vals) < min(ref)):
        s += (f" These values are below the 50% genus boundary and the range observed within the genus {G}, "
              f"which suggests that strain {fl} may represent a novel genus [VERIFY: consider the proposal of a novel genus].")
    return s

def pocp_load(ctx):
    f = ctx.p("qc", "pocp.json")
    return json.load(open(f)) if f.exists() else {}


# =====================================================================
#  COHÉRENCE DES PREUVES (étape coherence) : matrice 16S / ANI / AAI / dDDH / POCPu / phylogénie / QC
# =====================================================================

GENUS_TH = {"aai": 65.0, "r16": 94.5}  # Konstantinidis et al. 2017 (AAI ~65 %) ; Yarza et al. 2014 (16S 94.5 %)


# =====================================================================
#  v1.10 : AAI du protéome core (cAAI), matrice POCPu complète, distribution des fréquences (D-44 à D-46)
# =====================================================================

def core_aai_matrix(ctx):
    """cAAI : identité moyenne des acides aminés sur l'alignement concaténé des protéines core à copie unique
    (supermatrice EasyCGTree), sites où les deux séquences ont un acide aminé (Kuzmanović et al. 2022, cpAAI)."""
    sm = ctx.p("fig", "core_genome_supermatrice.fasta")
    out = ctx.p("ogri", "cAAI_matrice.tsv")
    if not sm.exists() or str(ctx.cfg.get("caai", True)).lower() in ("false", "0", "no", "non"):
        return None
    if out.exists() and out.stat().st_mtime >= sm.stat().st_mtime:
        return pd.read_csv(out, sep="\t", index_col=0)
    recs = list(SeqIO.parse(sm, "fasta"))
    if len(recs) < 2:
        return None
    gt = ctx.genome_table()
    known = set(gt["id"]) if len(gt) else set()
    ids = []
    for r in recs:
        i = r.id
        cands = [i, i.replace("-", "_")]
        ids.append(next((c for c in cands if c in known), i.replace("-", "_")))
    L = min(len(r.seq) for r in recs)
    A = np.array([np.frombuffer(str(r.seq)[:L].upper().encode(), dtype=np.uint8) for r in recs])
    valid = (A != ord("-")) & (A != ord("X")) & (A != ord("?")) & (A != ord("*"))
    n = len(ids)
    M = np.full((n, n), np.nan)
    for a in range(n):
        M[a, a] = 100.0
        for b in range(a + 1, n):
            both = valid[a] & valid[b]
            k = int(both.sum())
            if k:
                M[a, b] = M[b, a] = round(100.0 * float((A[a][both] == A[b][both]).sum()) / k, 2)
    df = pd.DataFrame(M, index=ids, columns=ids)
    df.to_csv(out, sep="\t")
    log.info(f"[cAAI] AAI du protéome core calculée pour {n} génomes ({L} positions alignées) -> {DIRS['ogri']}/cAAI_matrice.tsv")
    return df


def caai_pair(caai, a, b):
    try:
        return float(caai.loc[a, b])
    except Exception:
        return float("nan")


def pocp_matrix(ctx):
    f = ctx.p("ogri", "POCPu_matrice.tsv")
    return pd.read_csv(f, sep="\t", index_col=0) if f.exists() else None


def wanted_metrics(ctx):
    """Indices demandés pour l'histogramme et la heatmap (D-45, D-46)."""
    def lst(v, dflt):
        if v in (None, ""):
            return dflt
        if isinstance(v, str):
            v = re.split(r"[,;/ ]+", v)
        out = []
        for x in v:
            x = str(x).strip().upper().replace("CAAI", "cAAI").replace("POCPU", "POCP")
            if x in ("ANI", "AAI", "cAAI", "POCP") and x not in out:
                out.append(x)
        return out or dflt
    hist = lst(ctx.cfg.get("distribution_metrics"), [])
    pair = lst(ctx.cfg.get("heatmap_pair"), ["ANI", "AAI"])
    if len(pair) == 1:
        pair = pair + ["AAI" if pair[0] != "AAI" else "ANI"]
    return hist, pair[:2]


def metric_matrix(ctx, name, ids=None):
    """Matrice symétrique (DataFrame) d'un indice : ANI, AAI, cAAI ou POCP."""
    if name in ("ANI", "AAI"):
        ani, aai, _ = load_ogri(ctx)
        if name == "AAI":
            M = aai.copy()
        else:
            M = ani.copy()
            for a_ in ani.index:
                for b_ in ani.columns:
                    M.loc[a_, b_] = ani_pair(ani, a_, b_) if a_ != b_ else 100.0
    elif name == "cAAI":
        M = core_aai_matrix(ctx)
    else:
        M = pocp_matrix(ctx)
    if M is None:
        return None
    if ids is not None:
        M = M.reindex(index=ids, columns=ids)
    return M.astype(float)


def step_pocp_all(ctx, ids):
    """POCPu entre toutes les paires de génomes (souches types + vos souches) pour l'histogramme / la heatmap."""
    n = len(ids)
    M = pd.DataFrame(np.nan, index=ids, columns=ids)
    old = pocp_matrix(ctx)
    tot = n * (n - 1) // 2
    k = 0
    for a in range(n):
        M.iloc[a, a] = 100.0
        for b in range(a + 1, n):
            k += 1
            x, y = ids[a], ids[b]
            v = None
            if old is not None and x in old.index and y in old.columns and not pd.isna(old.loc[x, y]):
                v = float(old.loc[x, y])
            if v is None:
                v = pocpu_pair(ctx, x, y)
            M.loc[x, y] = M.loc[y, x] = v
            if k % 25 == 0 or k == tot:
                log.info(f"[POCPu] toutes les paires : {k}/{tot}")
    M.to_csv(ctx.p("ogri", "POCPu_matrice.tsv"), sep="\t")
    return M


def _troughs(centers, counts, lo_frac=0.15):
    """Creux nets de la distribution (minimum local entouré de pics), comme les flèches de Du et al."""
    c = np.asarray(counts, dtype=float)
    if c.sum() < 8:
        return []
    sm = np.convolve(c, [0.25, 0.5, 0.25], mode="same")
    out = []
    peak = sm.max()
    for i in range(1, len(sm) - 1):
        if sm[i] <= sm[i - 1] and sm[i] < sm[i + 1]:
            left, right = sm[:i].max() if i else 0, sm[i + 1:].max()
            depth = min(left, right) - sm[i]
            if depth >= lo_frac * peak and min(left, right) >= 2:
                out.append((float(centers[i]), depth))
    out.sort(key=lambda t: -t[1])
    return [t[0] for t in out[:2]]


METRIC_COLORS = {"ANI": "#2ca02c", "AAI": "#ff7f0e", "cAAI": "#1f77b4", "POCP": "#a0a0a0"}


def distribution_figure(ctx, metrics, ids, out_png):
    """Distribution des fréquences des valeurs par paires (classes de 1 %), courbes avec points, comme Du et al. 2023."""
    if not metrics:
        return None
    res = {}
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    lo_all = 100
    for m in metrics:
        M = metric_matrix(ctx, m, ids)
        if M is None:
            log.warning(f"[Distribution] {m} non disponible : ignoré")
            continue
        V = M.values
        vals = np.array([V[a, b] for a in range(len(ids)) for b in range(a + 1, len(ids)) if np.isfinite(V[a, b])])
        if not len(vals):
            continue
        lo = int(math.floor(vals.min()))
        lo_all = min(lo_all, lo)
        bins = np.arange(lo, 101, 1.0)
        counts, edges = np.histogram(vals, bins=bins)
        centers = edges[:-1]
        tr = _troughs(centers, counts)
        res[m] = {"n": int(len(vals)), "min": float(vals.min()), "max": float(vals.max()), "median": float(np.median(vals)),
                  "troughs": tr, "counts": dict(zip(map(float, centers), map(int, counts)))}
        col = METRIC_COLORS[m]
        lab = "POCPu" if m == "POCP" else m
        ax.plot(centers, counts, "-o", color=col, ms=4, lw=1.6, label=lab)
        for t_ in tr:
            yv = counts[list(centers).index(t_)] if t_ in list(centers) else 0
            ax.annotate(f"{t_:g}%", xy=(t_, yv), xytext=(t_ + 2.5, yv + max(counts) * 0.25 + 1), fontsize=9, color="black",
                        arrowprops=dict(arrowstyle="-|>", color=col, lw=1.4))
    if not res:
        plt.close(fig)
        return None
    lo_plot = max(0, int(lo_all // 10 * 10))
    ax.set_xlim(lo_plot, 100)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Values (%)", fontweight="bold")
    ax.set_ylabel("Frequency", fontweight="bold")
    ax.legend(frameon=False)
    for sp_ in ("top", "right"):
        ax.spines[sp_].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    save_tiff(fig, Path(out_png))
    fig.savefig(Path(out_png).with_suffix(".pdf"), bbox_inches="tight")
    save_svg(fig, Path(out_png).with_suffix(".svg"))
    plt.close(fig)
    json.dump(res, open(ctx.p("ogri", "distribution_frequences.json"), "w"), indent=1)
    rows = []
    for m, r in res.items():
        for c_, n_ in r["counts"].items():
            rows.append({"Index": "POCPu" if m == "POCP" else m, "Class (%)": f"{c_:g}–{c_ + 1:g}", "Pairs (n)": n_})
    pd.DataFrame(rows).to_excel(ctx.p("ogri", "Frequency_distribution.xlsx"), index=False)
    log.info(f"[Distribution] {', '.join(res)} -> 06_Figures/{Path(out_png).name}")
    return res


def distribution_load(ctx):
    f = ctx.p("ogri", "distribution_frequences.json")
    return json.load(open(f)) if f.exists() else {}


# =====================================================================
#  v1.12 : antiSMASH (serveur officiel, toujours la dernière version) et osmoadaptation (D-48, D-49)
# =====================================================================

ANTISMASH_URL = "https://antismash.secondarymetabolites.org"


def extra_scope(ctx, kind="antismash"):
    """Génomes analysés par antiSMASH / osmoadaptation : vos souches ou les grappes d'espèces à reclasser,
    complétées par les souches types les plus proches (ANI) ; sinon les souches types du genre (plafonné)."""
    gt = ctx.analysis_set()
    if gt.empty:
        return []
    # par défaut : tous les génomes étudiés (souches types du genre + vos génomes), comme demandé (D-84) ;
    # option <kind>_scope: closest pour revenir aux seules souches étudiées et à leurs plus proches voisines
    if str(ctx.cfg.get(f"{kind}_scope", "all")).lower() != "closest":
        ids = list(gt.loc[gt.role == "user", "id"]) + list(gt.loc[gt.role == "ingroup", "id"])
        return ids[: int(ctx.cfg.get(f"{kind}_max", 80) or 80)]
    n_near = int(ctx.cfg.get(f"{kind}_n_closest", 3) or 0)
    nmax = int(ctx.cfg.get(f"{kind}_max", 10) or 10)
    ing = list(gt.loc[gt.role == "ingroup", "id"])
    core = list(gt.loc[gt.role == "user", "id"])
    cf = ctx.p("ogri", "clusters_candidats.json")
    if not core and cf.exists():
        for c in json.load(open(cf)):
            if len(c) > 1:
                core += [x for x in c if x not in core]
    if not core:
        return ing[:nmax]
    try:
        ani, _, _ = load_ogri(ctx)
        best = defaultdict(float)
        for q in core:
            for j in ing:
                if j in core:
                    continue
                v = ani_pair(ani, q, j)
                if not pd.isna(v):
                    best[j] = max(best[j], v)
        near = [k for k, _ in sorted(best.items(), key=lambda t: -t[1])][:n_near]
    except Exception:
        near = []
    return (core + near)[:nmax]


def antismash_enabled(ctx):
    return str(ctx.cfg.get("antismash", False)).strip().lower() in ("true", "1", "yes", "oui")


def antismash_jobs_file(ctx):
    return ctx.p("smash", "jobs.json")


def antismash_submit(ctx):
    """Soumet les génomes au serveur antiSMASH (détection « relaxed », KnownClusterBlast, comparaison MIBiG).
    Les calculs tournent pendant les autres étapes ; les résultats sont relevés à l'étape antismash."""
    if not antismash_enabled(ctx):
        return
    ids = extra_scope(ctx, "antismash")
    jf = antismash_jobs_file(ctx)
    jobs = json.load(open(jf)) if jf.exists() else {}
    strict = str(ctx.cfg.get("antismash_strictness", "relaxed") or "relaxed")
    for gid in ids:
        f = genome_file(ctx, gid)
        if not f.exists():
            continue
        sig = f"{f.stat().st_size}:{strict}"
        if gid in jobs and jobs[gid].get("sig") == sig and jobs[gid].get("state") not in ("failed", "error"):
            continue
        try:
            with open(f, "rb") as fh:
                r = ctx.sess.post(f"{ANTISMASH_URL}/api/v1.0/submit", timeout=600,
                                  files={"seq": (f.name, fh)},
                                  data={"email": ctx.email or "", "hmmdetection_strictness": strict, "knownclusterblast": "true",
                                        "cc_mibig": "true", "clusterhmmer": "true", "genefinder": "prodigal"})
            r.raise_for_status()
            jobs[gid] = {"id": r.json()["id"], "sig": sig, "state": "queued", "submitted": dt.datetime.now().isoformat()}
            log.info(f"[antiSMASH] {gid} soumis ({jobs[gid]['id']})")
        except Exception as e:
            log.warning(f"[antiSMASH] soumission impossible pour {gid} : {e}")
        time.sleep(2)
    jobs = {k: v for k, v in jobs.items() if k in ids}
    json.dump(jobs, open(jf, "w"), indent=1)


def _parse_antismash_index(htm):
    from lxml import html as lh
    t = lh.fromstring(htm)
    ver = ""
    m = re.search(r"antiSMASH version ([0-9][0-9.]*)", htm)
    if m:
        ver = m.group(1)
    rows = []
    for tr in t.xpath('//tr[contains(@class,"linked-row")]'):
        tb = tr.getparent().getparent()
        heads = [" ".join(th.text_content().split()).lower() for th in tb.xpath(".//th")]
        cells = [" ".join(td.text_content().split()) for td in tr.xpath("./td")]
        if len(cells) < 4:
            continue
        r = {"Region": cells[0], "Type": cells[1], "From": cells[2], "To": cells[3],
             "Most similar known cluster": "", "MIBiG class": "", "Similarity": ""}
        rest = cells[4:]
        hrest = heads[4:]
        if hrest and "similarity" in hrest[0]:
            r["Similarity"] = rest[0] if rest else ""
            rest = rest[1:]
        elif hrest and "most similar" in hrest[0] and len(rest) >= 3:  # anciennes versions : similarité en %
            r["Similarity"] = rest[-1]
            rest = rest[:-1]
        if rest:
            r["Most similar known cluster"] = rest[0]
        if len(rest) > 1:
            r["MIBiG class"] = rest[1]
        rows.append(r)
    seen, uniq = set(), []  # le tableau des régions figure deux fois dans index.html (vue d'ensemble et onglets)
    for r in rows:
        if r["Region"] not in seen:
            seen.add(r["Region"])
            uniq.append(r)
    return ver, uniq


def antismash_collect(ctx, wait_min=0):
    """Relève les résultats des tâches antiSMASH ; attend au plus wait_min minutes celles qui tournent encore."""
    jf = antismash_jobs_file(ctx)
    if not jf.exists():
        return {}
    jobs = json.load(open(jf))
    t_end = time.time() + 60 * float(wait_min)
    while True:
        pending = 0
        for gid, j in jobs.items():
            if j.get("state") == "done" and ctx.p("smash", f"{gid}.json").exists():
                continue
            try:
                st = ctx.sess.get(f"{ANTISMASH_URL}/api/v1.0/status/{j['id']}", timeout=60).json()
            except Exception as e:
                log.warning(f"[antiSMASH] état de {gid} indisponible : {e}")
                pending += 1
                continue
            j["state"] = st.get("state", "")
            if j["state"] == "done" and st.get("result_url"):
                base = ANTISMASH_URL + st["result_url"].rsplit("/", 1)[0]
                try:
                    htm = ctx.sess.get(base + "/index.html", timeout=120).text
                    ver, regions = _parse_antismash_index(htm)
                    zipname = re.search(r'href="([^"]+\.zip)"', htm)
                    json.dump({"version": ver, "regions": regions, "url": base + "/index.html",
                               "zip": (base + "/" + zipname.group(1)) if zipname else ""},
                              open(ctx.p("smash", f"{gid}.json"), "w"), indent=1)
                    log.info(f"[antiSMASH] {gid} : {len(regions)} région(s) (antiSMASH {ver})")
                except Exception as e:
                    log.warning(f"[antiSMASH] résultats de {gid} illisibles : {e}")
                    pending += 1
            elif j["state"] in ("failed", "error"):
                log.warning(f"[antiSMASH] {gid} : échec côté serveur ({st.get('status', '')})")
            else:
                pending += 1
        json.dump(jobs, open(jf, "w"), indent=1)
        if not pending or time.time() >= t_end:
            break
        log.info(f"[antiSMASH] {pending} génome(s) encore en calcul sur le serveur ; nouvelle vérification dans 2 min")
        time.sleep(120)
    if pending:
        log.warning(f"[antiSMASH] {pending} résultat(s) pas encore prêts : ils seront relevés au prochain lancement "
                    f"(par exemple avec l'import TYGS)")
    return antismash_results(ctx)


def antismash_results(ctx):
    out = {}
    for f in sorted(ctx.d["smash"].glob("*.json")):
        if f.name == "jobs.json":
            continue
        try:
            js = json.load(open(f))
            seen, uniq = set(), []
            for r in js.get("regions", []):
                if r.get("Region") not in seen:
                    seen.add(r.get("Region"))
                    uniq.append(r)
            js["regions"] = uniq
            out[f.stem] = js
        except Exception:
            pass
    return out


# couleurs bien distinctes (palette Glasbey category10, colorcet) : un type = une couleur ; au-delà, hachures en plus
DISTINCT_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
                   "#3a0183", "#004301", "#0fffa9", "#5e0040", "#bcbcff", "#d8afa2", "#b80080", "#004e53", "#6b6500", "#7d0200",
                   "#6126ff", "#ffff9a", "#574964", "#8cb894", "#94fcff", "#028268", "#91ff00", "#8300a0", "#ad8944", "#5b3400",
                   "#ffc0f3", "#ff6f76", "#798cff", "#dd00ff", "#515646", "#00458a", "#ffbf60", "#ff018d", "#bec9cf", "#af98b5",
                   "#b75700", "#027000", "#cd88ff", "#1dd646", "#c0ecc4", "#7a98b5", "#a56089", "#6f8957"]
HATCHES = ["", "///", "...", "xxx", "\\\\\\"]


def distinct_style(k):
    """Couleur (et hachure au-delà de 40 types) unique pour l'élément k d'une légende."""
    return DISTINCT_COLORS[k % len(DISTINCT_COLORS)], HATCHES[(k // len(DISTINCT_COLORS)) % len(HATCHES)]


def presence_absence(M):
    """Tableau + / − (présent / absent) à partir d'un tableau de comptes."""
    return M.apply(lambda col: col.map(lambda v: "+" if pd.to_numeric(v, errors="coerce") > 0 else "−"))


def antismash_tables(ctx, res, gt):
    """Tableau comparatif (nombre de régions par type et par souche), détail des régions et figure en barres empilées."""
    lab = dict(zip(gt["id"], gt["label"])) if len(gt) else {}
    det = []
    for gid, r in res.items():
        for reg in r.get("regions", []):
            for t_ in [x.strip() for x in re.split(r"[,;]", reg["Type"]) if x.strip()]:
                det.append({"id": gid, "Strain": lab.get(gid, gid), "Region": reg["Region"], "Type": t_,
                            "From": reg["From"], "To": reg["To"], "Most similar known cluster": reg["Most similar known cluster"],
                            "MIBiG class": reg["MIBiG class"], "Similarity": reg["Similarity"]})
    D_ = pd.DataFrame(det)
    if D_.empty:
        return D_, pd.DataFrame()
    C = D_.groupby(["Type", "id"]).size().unstack(fill_value=0)
    C = C.loc[C.sum(axis=1).sort_values(ascending=False).index]
    tot = pd.Series({gid: len(r.get("regions", [])) for gid, r in res.items()})
    C.loc["Total regions"] = tot.reindex(C.columns).fillna(0).astype(int)
    with pd.ExcelWriter(ctx.p("smash", "antiSMASH_comparison.xlsx")) as xw:
        C.rename(columns=lab).to_excel(xw, sheet_name="Regions per type")
        presence_absence(C.drop(index="Total regions")).rename(columns=lab).to_excel(xw, sheet_name="Presence-absence")
        D_.drop(columns=["id"]).to_excel(xw, sheet_name="All regions", index=False)
        pd.DataFrame([{"Strain": lab.get(g, g), "antiSMASH version": r.get("version", ""), "Results": r.get("url", "")}
                      for g, r in res.items()]).to_excel(xw, sheet_name="Versions and links", index=False)
    try:  # tableau présence / absence (+ / −) des types de BGC (D-66)
        PA = presence_absence(C.drop(index="Total regions")).rename(columns=lab)
        PA.index.name = "BGC type"
        PA.to_excel(ctx.p("smash", "antiSMASH_presence_absence.xlsx"))
    except Exception as e:
        log.warning(f"[antiSMASH] tableau présence/absence : {e}")
    # figure : barres empilées par type de BGC
    try:
        types = [t for t in C.index if t != "Total regions"]
        cols = [c for c in C.columns]
        fig, ax = plt.subplots(figsize=(max(5.5, 0.9 * len(cols) + 3), 4.2))
        bottom = np.zeros(len(cols))
        for k, t in enumerate(types):
            vals = C.loc[t, cols].values.astype(float)
            col_, hat_ = distinct_style(k)
            ax.bar(range(len(cols)), vals, bottom=bottom, color=col_, hatch=hat_, label=t, edgecolor="white", lw=0.5)
            bottom += vals
        ax.set_xticks(range(len(cols)))
        names = []
        for c in cols:
            w = str(lab.get(c, c)).split()
            names.append(("$\\it{" + w[0][0] + ".\\ " + w[1] + "}$ " + " ".join(w[2:])) if len(w) >= 2 and w[1] != "sp." else lab.get(c, c))
        ax.set_xticklabels(names, rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("Number of BGC regions", fontweight="bold")
        ax.legend(fontsize=7, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", ncol=2 if len(types) > 22 else 1)
        for sp_ in ("top", "right"):
            ax.spines[sp_].set_visible(False)
        fig.tight_layout()
        out = ctx.p("fig", "FigS_antiSMASH_BGC.png")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        save_tiff(fig, out)
        fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
        save_svg(fig, out.with_suffix(".svg"))
        plt.close(fig)
    except Exception as e:
        log.warning(f"[antiSMASH] figure non dessinée : {e}")
    return D_, C


def step_antismash(ctx):
    if not antismash_enabled(ctx):
        log.info("[antiSMASH] option désactivée")
        return
    if not antismash_jobs_file(ctx).exists():
        antismash_submit(ctx)
    res = antismash_collect(ctx, wait_min=float(ctx.cfg.get("antismash_wait_min", 90) or 0))
    if res:
        antismash_tables(ctx, res, ctx.analysis_set())
        log.info(f"[antiSMASH] tableau comparatif -> {DIRS['smash']}/antiSMASH_comparison.xlsx")
    jobs = json.load(open(antismash_jobs_file(ctx))) if antismash_jobs_file(ctx).exists() else {}
    if any(j.get("state") not in ("done", "failed", "error") for j in jobs.values()):
        return "pending"


# ---------------- osmoadaptation (profils HMM spécifiques des gènes, NCBIfam/TIGRFAM et Pfam via InterPro)

OSMO_GENES = [
    ("Ectoine biosynthesis", "ectA", "ncbifam/TIGR02406", "L-2,4-diaminobutyrate acetyltransferase"),
    ("Ectoine biosynthesis", "ectB", "ncbifam/TIGR02407", "L-2,4-diaminobutyrate transaminase"),
    ("Ectoine biosynthesis", "ectC", "ncbifam/NF009806", "ectoine synthase"),
    ("Ectoine biosynthesis", "ectD", "ncbifam/TIGR02408", "ectoine hydroxylase"),
    ("Ectoine uptake", "ehuA", "ncbifam/TIGR03005", "ectoine/hydroxyectoine ABC transporter, ATP-binding"),
    ("Ectoine uptake", "ehuB", "ncbifam/TIGR02995", "ectoine/hydroxyectoine ABC transporter, substrate-binding"),
    ("Ectoine uptake", "ehuC", "ncbifam/TIGR03004", "ectoine/hydroxyectoine ABC transporter, permease"),
    ("Ectoine uptake", "ehuD", "ncbifam/TIGR03003", "ectoine/hydroxyectoine ABC transporter, permease"),
    ("Trehalose biosynthesis", "otsA", "ncbifam/TIGR02400", "trehalose-6-phosphate synthase"),
    ("Trehalose biosynthesis", "otsB", "ncbifam/NF007560", "trehalose-6-phosphate phosphatase"),
    ("Trehalose biosynthesis", "treS", "ncbifam/TIGR02456", "trehalose synthase (maltose α-D-glucosyltransferase)"),
    ("Trehalose biosynthesis", "treY", "ncbifam/TIGR02401", "malto-oligosyltrehalose synthase"),
    ("Trehalose biosynthesis", "treZ", "ncbifam/TIGR02402", "malto-oligosyltrehalose trehalohydrolase"),
    ("Glycine betaine synthesis", "betA", "ncbifam/NF002550", "choline dehydrogenase"),
    ("Glycine betaine synthesis", "betB", "ncbifam/NF009725", "betaine-aldehyde dehydrogenase"),
    ("Glycine betaine/proline uptake", "betT", "ncbifam/NF007399", "choline BCCT transporter"),
    ("Glycine betaine/proline uptake", "BCCT", "ncbifam/NF047988", "glycine betaine BCCT transporter"),
    ("Glycine betaine/proline uptake", "proV", "ncbifam/NF007480", "ProU ABC transporter, ATP-binding"),
    ("Glycine betaine/proline uptake", "proW", "ncbifam/NF008196", "ProU ABC transporter, permease"),
    ("Glycine betaine/proline uptake", "proX", "ncbifam/NF008334", "ProU ABC transporter, substrate-binding"),
    ("Glycine betaine/proline uptake", "proP", "ncbifam/NF007927", "glycine betaine/proline MFS transporter"),
    ("Glycine betaine/proline uptake", "opuA", "ncbifam/TIGR01186", "betaine/proline/choline ABC transporter, ATP-binding (OpuA/OpuC/ProV family)"),
    ("Potassium transport", "kdpA", "ncbifam/TIGR00680", "K+-transporting ATPase subunit A"),
    ("Potassium transport", "kdpB", "ncbifam/TIGR01497", "K+-transporting ATPase subunit B"),
    ("Potassium transport", "kdpC", "ncbifam/TIGR00681", "K+-transporting ATPase subunit C"),
    ("Potassium transport", "trkH/ktrB", "ncbifam/TIGR00933", "Trk/Ktr K+ uptake transporter"),
    ("Potassium transport", "trkA/ktrA", "pfam/PF02254", "Trk/Ktr NAD-binding regulatory subunit (TrkA-N)"),
    ("Potassium transport", "kup", "ncbifam/TIGR00794", "low-affinity K+ uptake protein"),
    ("Potassium transport", "kefB/kefC-like", "ncbifam/NF003714", "K+/H+ antiporter"),
    ("Sodium transport", "nhaA", "ncbifam/TIGR00773", "Na+/H+ antiporter NhaA"),
    ("Sodium transport", "mrpA", "ncbifam/NF009284", "Mrp Na+/H+ antiporter subunit A"),
    ("Sodium transport", "mrpB", "ncbifam/NF009163", "Mrp Na+/H+ antiporter subunit B"),
    ("Sodium transport", "mrpC", "ncbifam/NF005619", "Mrp Na+/H+ antiporter subunit C"),
    ("Sodium transport", "mrpD", "ncbifam/NF005818", "Mrp Na+/H+ antiporter subunit D"),
    ("Sodium transport", "mrpE", "ncbifam/NF006517", "Mrp Na+/H+ antiporter subunit E"),
    ("Sodium transport", "mrpG", "ncbifam/NF009236", "Mrp Na+/H+ antiporter subunit G"),
]


def osmo_enabled(ctx):
    return str(ctx.cfg.get("osmoadaptation", False)).strip().lower() in ("true", "1", "yes", "oui")


def osmo_hmms(ctx):
    """Télécharge (une fois) les profils HMM depuis InterPro et les réunit dans un seul fichier."""
    d = ctx.p("osmo", "hmm")
    d.mkdir(exist_ok=True)
    allf = d / "osmo_profiles.hmm"
    names = {}
    bundled = Path(__file__).with_name("osmo_profiles.hmm.gz")
    if bundled.exists():  # profils livrés avec le pipeline (téléchargés d'InterPro, décembre 2026)
        txt = gzip.decompress(bundled.read_bytes()).decode(errors="ignore")
        allf.write_text(txt)
        accs = {acc.split("/")[1]: (cat, gene, acc, desc) for cat, gene, acc, desc in OSMO_GENES}
        for blk in txt.split("//\n"):
            m = re.search(r"^NAME\s+(\S+)", blk, flags=re.M)
            a = re.search(r"^ACC\s+(\S+)", blk, flags=re.M)
            if m and a and a.group(1).split(".")[0] in accs:
                names[m.group(1)] = accs[a.group(1).split(".")[0]] + (bool(re.search(r"^TC\s", blk, flags=re.M)),)
        if len(names) >= len(OSMO_GENES) - 2:
            return allf, names
        names = {}
    for cat, gene, acc, desc in OSMO_GENES:
        f = d / (acc.replace("/", "_") + ".hmm")
        if not f.exists() or f.stat().st_size < 200:
            try:
                r = http_get(ctx, f"https://www.ebi.ac.uk/interpro/api/entry/{acc}/", params={"annotation": "hmm"}, tries=3)
                f.write_bytes(gzip.decompress(r.content) if r.content[:2] == b"\x1f\x8b" else r.content)
            except Exception as e:
                log.warning(f"[Osmo] profil {acc} indisponible : {e}")
                continue
        txt = f.read_text(errors="ignore")
        m = re.search(r"^NAME\s+(\S+)", txt, flags=re.M)
        if m:
            names[m.group(1)] = (cat, gene, acc, desc, bool(re.search(r"^TC\s", txt, flags=re.M)))
    with open(allf, "w") as fo:
        for f in sorted(d.glob("*_*.hmm")):
            if f.name != allf.name:
                fo.write(f.read_text(errors="ignore").rstrip() + "\n")
    return allf, names


def step_osmo(ctx):
    if not osmo_enabled(ctx):
        log.info("[Osmo] option désactivée")
        return
    if not which("hmmsearch"):
        log.warning("[Osmo] HMMER (hmmsearch) introuvable : étape ignorée")
        return
    ids = extra_scope(ctx, "osmo")
    if not ids:
        return
    hmm, names = osmo_hmms(ctx)
    gt = ctx.analysis_set()
    lab = dict(zip(gt["id"], gt["label"]))
    counts = {}
    hits_rows = []
    for gid in ids:
        faa = proteins_of(ctx, gid)
        if faa is None or not Path(faa).exists():
            continue
        out = ctx.p("osmo", f"{gid}.tbl")
        run(["hmmsearch", "--cut_tc", "--cpu", str(ctx.threads), "--noali", "--tblout", out, hmm, faa],
            log_file=ctx.p("osmo", "hmmsearch.log"), check=False)
        best = {}
        if out.exists():
            for line in open(out):
                if line.startswith("#"):
                    continue
                f_ = line.split()
                if len(f_) < 6:
                    continue
                prot, model, score = f_[0], f_[2], float(f_[5])
                if model in names:
                    best.setdefault(model, set()).add(prot)
                    hits_rows.append({"Strain": lab.get(gid, gid), "Gene": names[model][1], "Profile": names[model][2],
                                      "Protein": prot, "Bit score": score})
        counts[gid] = {names[m][1]: len(v) for m, v in best.items()}
    rows = []
    for cat, gene, acc, desc in OSMO_GENES:
        rows.append({"Category": cat, "Gene": gene, "Product": desc, "Profile": acc.split("/")[1],
                     **{lab.get(g, g): counts.get(g, {}).get(gene, 0) for g in counts}})
    T = pd.DataFrame(rows)
    T.to_csv(ctx.p("osmo", "Osmoadaptation_genes.tsv"), sep="\t", index=False)
    with pd.ExcelWriter(ctx.p("osmo", "Osmoadaptation_genes.xlsx")) as xw:
        T.to_excel(xw, sheet_name="Copy numbers", index=False)
        pd.DataFrame(hits_rows).to_excel(xw, sheet_name="Protein hits", index=False)
    json.dump({"ids": list(counts), "counts": counts}, open(ctx.p("osmo", "osmo.json"), "w"), indent=1)
    log.info(f"[Osmo] {len(counts)} génome(s) analysé(s) ({len(OSMO_GENES)} gènes) -> {DIRS['osmo']}/Osmoadaptation_genes.xlsx")


def osmo_load(ctx):
    f = ctx.p("osmo", "Osmoadaptation_genes.tsv")
    return pd.read_csv(f, sep="\t") if f.exists() else pd.DataFrame()


# =====================================================================
#  Arbre phylogénomique GTDB-Tk (de_novo_wf : identify, align, infer) et CAZymes (run_dbcan)
# =====================================================================

def tool_cache_dir(ctx):
    d = Path(ctx.cfg.get("cache_dir") or (Path.home() / ".cache" / "taxogenomics")).expanduser()
    d.mkdir(parents=True, exist_ok=True)
    return d


def venv_tool(ctx, pkg, exe, version=None):
    """Outil Python installé dans son propre environnement (ses dépendances entrent en conflit avec le pipeline).
    version : version épinglée (réinstallée si une autre est présente)."""
    if which(exe) and pkg != "gtdbtk" and (not version or pkg_version_of(which(exe), pkg) == version):
        return which(exe)
    vd = tool_cache_dir(ctx) / f"{pkg}_venv"
    b = vd / "bin" / exe
    if not b.exists() or (version and pkg_version_of(str(b), pkg) != version):
        log.info(f"[{pkg}] installation{' de la v' + version if version else ''} dans {vd} (une seule fois)")
        if not (vd / "bin" / "pip").exists():
            subprocess.run([sys.executable, "-m", "venv", str(vd)], check=True)
        subprocess.run([str(vd / "bin" / "pip"), "install", "-q", f"{pkg}=={version}" if version else pkg], check=True)
    return str(b) if b.exists() else None


def pkg_version_of(exe, pkg):
    """Version d'un paquet Python installé à côté d'un exécutable (même environnement)."""
    py = Path(exe).parent / "python"
    if not py.exists():
        py = Path(exe).parent / "python3"
    try:
        r = subprocess.run([str(py), "-c", f"import importlib.metadata as m; print(m.version('{pkg}'))"],
                           capture_output=True, text=True, timeout=60)
        return r.stdout.strip()
    except Exception:
        return ""


def gtdbtk_data(ctx):
    """Données GTDB-Tk : GTDBTK_DATA_PATH si présent ; sinon les fichiers de marqueurs et masques livrés par le GTDB
    (paquet « mockup », 26 Mo), suffisants pour un arbre de novo sans génomes de référence GTDB (--skip_gtdb_refs)."""
    env = os.environ.get("GTDBTK_DATA_PATH", "")
    if env and Path(env, "markers").exists() and Path(env, "masks").exists():
        return Path(env), "full"
    d = tool_cache_dir(ctx) / "gtdbtk_markers"
    root = next(iter(sorted(d.glob("release*"))), None) if d.exists() else None
    if root is None:
        d.mkdir(parents=True, exist_ok=True)
        url = "https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_package/mockup_db/mockup.tar.gz"
        tgz = d / "mockup.tar.gz"
        with ctx.sess.get(url, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(tgz, "wb") as fh:
                for ch in r.iter_content(1 << 20):
                    fh.write(ch)
        import tarfile
        with tarfile.open(tgz) as tf:
            tf.extractall(d, filter="data") if sys.version_info >= (3, 12) else tf.extractall(d)
        tgz.unlink()
        root = next(iter(sorted(d.glob("release*"))), None)
    return root, "markers"


def gtdbtk_enabled(ctx):
    return str(ctx.cfg.get("gtdbtk", False)).strip().lower() in ("true", "1", "yes", "oui")


def step_gtdbtk(ctx):
    if not gtdbtk_enabled(ctx):
        log.info("[GTDB-Tk] option désactivée")
        return
    gt = ctx.analysis_set()
    if len(gt) < 4:
        log.warning("[GTDB-Tk] il faut au moins 4 génomes")
        return
    exe = venv_tool(ctx, "gtdbtk", "gtdbtk")
    data, kind = gtdbtk_data(ctx)
    if not exe or data is None:
        log.warning("[GTDB-Tk] installation impossible : étape ignorée")
        return
    wd = ctx.d["gtdb"]
    gdir = wd / "genomes"
    if gdir.exists():
        shutil.rmtree(gdir)
    gdir.mkdir(parents=True)
    for _, r in gt.iterrows():
        f = genome_file(ctx, r["id"])
        if f.exists():
            shutil.copy(f, gdir / f"{r['id']}.fna")
    env = {**os.environ, "GTDBTK_DATA_PATH": str(data),
           "PATH": os.pathsep.join([str(Path(exe).parent), os.environ.get("PATH", "")])}
    lg = wd / "gtdbtk.log"

    def g(*args):
        r = subprocess.run([exe, *map(str, args), "--cpus", str(ctx.threads)], env=env, stdin=subprocess.DEVNULL,
                           capture_output=True, text=True)
        with open(lg, "a") as fh:
            fh.write(r.stdout + r.stderr)
        if r.returncode:
            raise RuntimeError(f"gtdbtk {args[0]} : code {r.returncode} (voir {lg.name})")
    lg.write_text("")
    log.info(f"[GTDB-Tk] identification des 120 marqueurs bac120 dans {len(gt)} génomes")
    g("identify", "--genome_dir", gdir, "--out_dir", wd / "identify", "-x", "fna", "--force")
    log.info("[GTDB-Tk] alignement et masque GTDB")
    if (wd / "align").exists():
        shutil.rmtree(wd / "align")
    g("align", "--identify_dir", wd / "identify", "--out_dir", wd / "align", "--skip_gtdb_refs")
    msa = next(iter((wd / "align").rglob("gtdbtk.bac120.user_msa.fasta*")), None)
    if msa is None:
        raise RuntimeError("alignement bac120 non produit")
    log.info("[GTDB-Tk] arbre FastTree (WAG + Gamma, supports SH-like)")
    if (wd / "infer").exists():
        shutil.rmtree(wd / "infer")
    g("infer", "--msa_file", msa, "--out_dir", wd / "infer", "--gamma")
    tree = next(iter((wd / "infer").rglob("*.unrooted.tree")), None)
    if tree is None:
        raise RuntimeError("arbre GTDB-Tk non produit")
    t = Phylo.read(tree, "newick")
    for c in t.find_clades():  # supports SH-like 0–1 -> %
        if c.confidence is not None and c.confidence <= 1.0:
            c.confidence = round(100 * c.confidence)
        elif c.name and not c.is_terminal():
            try:
                c.confidence = round(100 * float(c.name)) if float(c.name) <= 1 else float(c.name)
                c.name = None
            except ValueError:
                pass
    nwk = ctx.p("fig", "FigS_GTDBTk_bac120.nwk")
    Phylo.write(t, nwk, "newick")
    summ = next(iter((wd / "identify").rglob("gtdbtk.bac120.markers_summary.tsv")), None)
    info = {"data": kind, "n": len(gt)}
    try:
        info["version"] = subprocess.run([exe, "--version"], env=env, stdin=subprocess.DEVNULL, capture_output=True,
                                         text=True).stdout.split("version")[1].split()[0]
    except Exception:
        info["version"] = "?"
    if summ:
        ms = pd.read_csv(summ, sep="\t")
        if "number_unique_genes" in ms.columns:
            info["markers_min"], info["markers_max"] = int(ms["number_unique_genes"].min()), int(ms["number_unique_genes"].max())
    m = re.search(r"Masked bacterial alignment from ([\d,]+) to ([\d,]+)", lg.read_text())
    if m:
        info["columns"] = m.group(2).replace(",", "")
    json.dump(info, open(wd / "gtdbtk_info.json", "w"), indent=1)
    og = list(gt.loc[gt.role == "outgroup", "id"])
    draw_tree(nwk, tree_labels(gt, genome_acc=True), ctx.p("fig", "FigS_GTDBTk_bac120.png"), outgroup=og[0] if og else None,
              support_kind="bootstrap", min_support=70, highlight=list(gt.loc[gt.get("focal", "") == "oui", "id"]) if "focal" in gt else [])
    log.info(f"[GTDB-Tk] -> 06_Figures/FigS_GTDBTk_bac120.png ({info.get('columns', '?')} positions, "
             f"{info.get('markers_min', '?')}–{info.get('markers_max', '?')} marqueurs par génome)")


def gtdbtk_info(ctx):
    f = ctx.p("gtdb", "gtdbtk_info.json")
    return json.load(open(f)) if f.exists() and ctx.p("fig", "FigS_GTDBTk_bac120.nwk").exists() else {}


DBCAN_S3 = "https://dbcan.s3.us-west-2.amazonaws.com/db_v5-2-9_5-5-2026"


DBCAN_VERSION = "5.2.9"   # run_dbcan (PyPI « dbcan ») ; même version que la base dbCAN ci-dessus
CAZY_SCOPE_NOTE = {}


def cazy_scope(ctx):
    """Génomes comparés pour les CAZymes (D-91) : en reclassification, seulement les souches des espèces à reclasser
    (et vos souches de la même grappe) ; pour une nouvelle espèce ou une étude comparative, tout le jeu de données."""
    want = str(ctx.cfg.get("study_type", "auto") or "auto").strip().lower()
    want = {"reclassification": "reclass", "reclass": "reclass"}.get(want, want)
    gt = ctx.analysis_set()
    has_user = bool(len(gt[gt.role == "user"])) if len(gt) else False
    if want == "reclass" or (want in ("", "auto") and not has_user):
        groups = reclass_groups(ctx)
        ids = list(dict.fromkeys(x for g_ in groups for x in g_ if x in set(gt["id"])))
        if len(ids) >= 2:
            CAZY_SCOPE_NOTE["v"] = "reclass"
            log.info(f"[CAZymes] reclassification : comparaison limitée aux {len(ids)} souches à reclasser")
            return ids
    CAZY_SCOPE_NOTE["v"] = "all"
    return extra_scope(ctx, "cazy")


def cazy_enabled(ctx):
    return str(ctx.cfg.get("cazymes", False)).strip().lower() in ("true", "1", "yes", "oui")


def dbcan_db(ctx):
    """Bases dbCAN utilisées : HMM dbCAN (130 Mo) et base DIAMOND CAZy (2,2 Go) ; dbCAN-sub (5 Go) seulement si demandé."""
    d = Path(ctx.cfg.get("dbcan_db_dir") or (tool_cache_dir(ctx) / "dbcan_db")).expanduser()
    d.mkdir(parents=True, exist_ok=True)
    files = ["dbCAN.hmm", "CAZy.dmnd", "fam-substrate-mapping.tsv"]
    if "dbCANsub" in cazy_methods(ctx):
        files.append("dbCAN-sub.hmm")
    for f in files:
        out = d / f
        if out.exists() and out.stat().st_size > 1000:
            continue
        src = f.replace("dbCAN-sub", "dbCAN_sub")
        log.info(f"[CAZymes] téléchargement de {f} (dbCAN, une seule fois)")
        tmp = d / (f + ".part")
        with ctx.sess.get(f"{DBCAN_S3}/{src}", stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(tmp, "wb") as fh:
                for ch in r.iter_content(1 << 22):
                    fh.write(ch)
        tmp.replace(out)
    return d


def cazy_methods(ctx):
    m = ctx.cfg.get("cazy_methods") or ["diamond", "hmm"]
    if isinstance(m, str):
        m = re.split(r"[,;/ ]+", m)
    return [x for x in m if x in ("diamond", "hmm", "dbCANsub")] or ["diamond", "hmm"]


def step_cazy(ctx):
    if not cazy_enabled(ctx):
        log.info("[CAZymes] option désactivée")
        return
    ids = cazy_scope(ctx)
    if not ids:
        return
    exe = venv_tool(ctx, "dbcan", "run_dbcan", version=str(ctx.cfg.get("dbcan_version", DBCAN_VERSION)))
    if not exe:
        log.warning("[CAZymes] run_dbcan non installable : étape ignorée")
        return
    db = dbcan_db(ctx)
    meth = cazy_methods(ctx)
    need = 2 if len(meth) >= 2 else 1
    gt = ctx.analysis_set()
    lab = dict(zip(gt["id"], gt["label"]))
    env = {**os.environ, "PATH": os.pathsep.join([str(Path(exe).parent), os.environ.get("PATH", "")])}
    fam_counts, rows = {}, []
    vers = {"run_dbcan": pkg_version_of(exe, "dbcan"), "pyrodigal": pkg_version_of(exe, "pyrodigal"),
            "pyhmmer": pkg_version_of(exe, "pyhmmer"), "database": DBCAN_S3.rsplit("/", 1)[-1]}
    sig = json.dumps({"v": vers["run_dbcan"], "mode": "prok", "methods": meth})
    for gid in ids:
        od = ctx.d["cazy"] / gid
        ov = od / "overview.tsv"
        pf = od / "params.json"
        if ov.exists() and (not pf.exists() or pf.read_text() != sig):   # autre version ou autre protocole : refait
            shutil.rmtree(od, ignore_errors=True)
        if not ov.exists():
            log.info(f"[CAZymes] {lab.get(gid, gid)} : run_dbcan v{vers['run_dbcan']} (génome, Pyrodigal ; {', '.join(meth)})")
            r = subprocess.run([exe, "CAZyme_annotation", "--mode", "prok", "--input_raw_data", str(genome_file(ctx, gid)),
                                "--output_dir", str(od), "--db_dir", str(db), "--methods", ",".join(meth),
                                "--threads", str(ctx.threads)],
                               env=env, stdin=subprocess.DEVNULL, capture_output=True, text=True)
            if ov.exists():
                pf.write_text(sig)
            (ctx.d["cazy"] / f"{gid}.log").write_text(r.stdout[-5000:] + r.stderr[-5000:])
            if not ov.exists():
                log.warning(f"[CAZymes] {gid} : pas de résultat (voir {gid}.log)")
                continue
        O = pd.read_csv(ov, sep="\t", dtype=str).fillna("-")
        tools = pd.to_numeric(O.get("#ofTools", 0), errors="coerce").fillna(0)
        keep = O[(tools >= need) & (O["Recommend Results"] != "-")]
        cnt = defaultdict(int)
        for rec in keep["Recommend Results"]:
            for fam in set(re.sub(r"\(\d+-\d+\)", "", str(rec)).replace("|", "+").split("+")):
                fam = fam.strip().split("_")[0]
                if re.match(r"^(GH|GT|PL|CE|AA|CBM)\d+$", fam):
                    cnt[fam] += 1
        fam_counts[gid] = dict(cnt)
        rows.append({"id": gid, "Strain": lab.get(gid, gid), "CAZymes (genes)": len(keep)})
    if not fam_counts:
        return
    fams = sorted({f for c in fam_counts.values() for f in c}, key=lambda f: (["GH", "GT", "PL", "CE", "AA", "CBM"].index(re.match(r"[A-Z]+", f).group(0)), int(re.sub(r"\D", "", f))))
    F = pd.DataFrame({lab.get(g, g): [fam_counts[g].get(f, 0) for f in fams] for g in fam_counts}, index=fams)
    classes = ["GH", "GT", "PL", "CE", "AA", "CBM"]
    C = pd.DataFrame({lab.get(g, g): [sum(v for f, v in fam_counts[g].items() if f.startswith(k) and re.match(rf"^{k}\d", f)) for k in classes]
                      for g in fam_counts}, index=classes)
    tot = pd.DataFrame(rows).set_index("Strain")["CAZymes (genes)"]
    C.loc["Total CAZyme genes"] = [int(tot.get(c, 0)) for c in C.columns]
    with pd.ExcelWriter(ctx.p("cazy", "CAZymes_comparison.xlsx")) as xw:
        C.to_excel(xw, sheet_name="Classes")
        F.to_excel(xw, sheet_name="Families")
        presence_absence(F).to_excel(xw, sheet_name="Presence-absence")
        pd.DataFrame({"Note": [f"run_dbcan (dbCAN) with {', '.join(meth)}; a gene is counted as a CAZyme when at least {need} "
                               "method(s) agree (Recommend Results). GH, glycoside hydrolases; GT, glycosyltransferases; PL, "
                               "polysaccharide lyases; CE, carbohydrate esterases; AA, auxiliary activities; CBM, "
                               "carbohydrate-binding modules (a multi-domain gene is counted in each family)."]}).to_excel(xw, sheet_name="README", index=False)
    PA = presence_absence(F)   # présence / absence (+ / −) de chaque famille (D-67)
    PA.index.name = "CAZyme family"
    PA.to_excel(ctx.p("cazy", "CAZymes_presence_absence.xlsx"))
    C.to_csv(ctx.p("cazy", "CAZymes_classes.tsv"), sep="\t")
    F.to_csv(ctx.p("cazy", "CAZymes_families.tsv"), sep="\t")
    json.dump({"methods": meth, "min_tools": need, "ids": list(fam_counts), "versions": vers, "mode": "prok",
               "scope": CAZY_SCOPE_NOTE.get("v", "all")}, open(ctx.p("cazy", "cazy.json"), "w"), indent=1)
    try:
        cols = list(C.columns)
        fig, ax = plt.subplots(figsize=(max(5.5, 0.9 * len(cols) + 3), 4.2))
        bottom = np.zeros(len(cols))
        colors = {"GH": "#1f77b4", "GT": "#ff7f0e", "PL": "#2ca02c", "CE": "#d62728", "AA": "#9467bd", "CBM": "#8c564b"}
        for k in classes:
            vals = C.loc[k, cols].values.astype(float)
            ax.bar(range(len(cols)), vals, bottom=bottom, color=colors[k], label=k, edgecolor="white", lw=0.5)
            bottom += vals
        ax.set_xticks(range(len(cols)))
        names = []
        for c in cols:
            w = str(c).split()
            names.append(("$\\it{" + w[0][0] + ".\\ " + w[1] + "}$ " + " ".join(w[2:])) if len(w) >= 2 and w[1] != "sp." else c)
        ax.set_xticklabels(names, rotation=35, ha="right", fontsize=8)
        ax.set_ylabel("Number of CAZyme domains", fontweight="bold")
        ax.legend(fontsize=8, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
        for sp_ in ("top", "right"):
            ax.spines[sp_].set_visible(False)
        fig.tight_layout()
        out = ctx.p("fig", "FigS_CAZymes.png")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        save_tiff(fig, out)
        fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
        save_svg(fig, out.with_suffix(".svg"))
        plt.close(fig)
    except Exception as e:
        log.warning(f"[CAZymes] figure non dessinée : {e}")
    log.info(f"[CAZymes] {len(fam_counts)} génome(s) -> {DIRS['cazy']}/CAZymes_comparison.xlsx")


def cazy_load(ctx):
    f = ctx.p("cazy", "CAZymes_classes.tsv")
    if not f.exists():
        return pd.DataFrame(), pd.DataFrame(), {}
    meta = json.load(open(ctx.p("cazy", "cazy.json"))) if ctx.p("cazy", "cazy.json").exists() else {}
    return pd.read_csv(f, sep="\t", index_col=0), pd.read_csv(ctx.p("cazy", "CAZymes_families.tsv"), sep="\t", index_col=0), meta


def sanger_vs_genome_16S(ctx, i):
    f_s = ctx.p("rrna", "Sanger_mes_souches", f"{i}.fasta")
    f_g = ctx.p("rrna", "extraites_des_genomes", f"{i}_16S.fasta")
    if not f_s.exists() or not f_g.exists():
        return None
    s = next(SeqIO.parse(f_s, "fasta")).seq
    allc = [c.seq for c in SeqIO.parse(f_g, "fasta")]
    cps = [c for c in allc if len(c) >= 1000]
    if not cps:
        rec = reconstruct_16S(ctx, s, allc, i) if allc else None  # copies fragmentées -> reconstruction (D-64)
        return rec[2] if rec and rec[1] >= 0.6 * len(s) else None
    return max(pair_identity(s, c)[0] for c in cps)


def inside_genus_clade(ctx, qid, gt):
    """True si la souche est DANS le clade (MRCA) des souches types du genre sur l'arbre du core génome ; None sinon."""
    try:
        from Bio import Phylo
        tf = tree_files(ctx).get("core")
        if not tf or not Path(tf).exists():
            return None
        tree = Phylo.read(str(tf), "newick")
        names = {t.name: t for t in tree.get_terminals()}
        og = [i for i in gt.loc[gt.role == "outgroup", "id"] if i in names]
        if og:
            tree.root_with_outgroup(names[og[0]])
        ing = [names[i] for i in gt.loc[gt.role == "ingroup", "id"] if i in names and i != qid]
        if qid not in names or len(ing) < 2:
            return None
        mrca = tree.common_ancestor(ing)
        return qid in {t.name for t in mrca.get_terminals()}
    except Exception as e:
        log.debug(f"[Cohérence] arbre illisible : {e}")
        return None


def evidence_for(ctx, qid, gt):
    th = ctx.th
    c = closest_to(ctx, qid, gt)
    if not c:
        return None
    labels = dict(zip(gt["id"], gt["label"]))
    tool = ani_tool_used(ctx)
    lim = ANI_LIMIT.get(tool, 75)
    ev = []

    def add(key, name, value, shown, threshold, species, genus, note=""):
        ev.append({"key": key, "indicator": name, "value": value, "shown": shown, "threshold": threshold,
                   "species": species, "genus": genus, "note": note})
    r16 = c.get("r16")
    r16 = r16[0] if isinstance(r16, tuple) else r16
    t16 = float(th.get("rrna16s_species", 98.65))
    if r16 is not None:
        add("16S", "16S rRNA gene similarity", r16, f"{r16:.2f}%", f"{t16:g}% (species); {GENUS_TH['r16']:g}% (genus)",
            "same?" if r16 >= t16 else "distinct", "distinct?" if r16 < GENUS_TH["r16"] else "same",
            "16S alone cannot separate closely related species" if r16 >= t16 else "")
    a = c.get("ANI")
    ta = float(th.get("ani_species", 95))
    if a is None or pd.isna(a):
        add("ANI", f"ANI ({'skani' if tool == 'skani' else 'FastANI'})", None, f"< {lim}%", f"{ta:g}–96%", "distinct", "",
            f"below the detection limit of {'skani' if tool == 'skani' else 'FastANI'}")
    else:
        sp = "same" if a >= 96 else ("grey" if a >= ta else "distinct")
        isb = tuple(sorted((qid, c["ref"]))) in anib_pairs(ctx)
        add("ANI", "ANI (ANIb, BLASTN)" if isb else f"ANI ({'skani' if tool == 'skani' else 'FastANI'})", a, f"{a:.2f}%",
            f"{ta:g}–96%", sp, "", "grey zone (95–96%): dDDH decides" if sp == "grey" else
            ("below the FastANI/skani detection limit: ANIb value" if isb else ""))
    b = c.get("AAI")
    tb = float(th.get("aai_species", 95))
    if b is not None and not pd.isna(b):
        add("AAI", "AAI", b, f"{b:.2f}%", f"{tb:g}% (species); ~{GENUS_TH['aai']:g}% (genus)",
            "same?" if b >= tb else "distinct", "distinct?" if b < GENUS_TH["aai"] else "same")
    d = c.get("dDDH")
    td, tsub = float(th.get("dddh_species", 70)), float(th.get("dddh_subspecies", 79))
    if d is None:
        add("dDDH", "dDDH (TYGS, d4)", None, "pending", f"{td:g}%", "pending", "", "submit to TYGS and integrate the results")
    else:
        add("dDDH", "dDDH (TYGS, d4)", d, c.get("dDDH_txt") or f"{d:.1f}%", f"{td:g}% (subspecies {tsub:g}%)",
            "same" if d >= td else "distinct", "", "same species, possibly distinct subspecies" if td <= d < tsub else "")
    P = pocp_load(ctx)
    pv = (P.get("queries") or {}).get(qid) or []
    if pv:
        best = max(pv, key=lambda x: x["POCPu"])
        refv = [x["POCPu"] for x in P.get("reference", [])]
        lo = min(refv) if refv else None
        below = best["POCPu"] < 50 and (lo is None or best["POCPu"] < lo)
        add("POCPu", "POCPu (genus)", best["POCPu"], f"{best['POCPu']:.1f}%",
            "50%" + (f"; within genus {min(refv):.1f}–{max(refv):.1f}%" if refv else ""),
            "", "distinct?" if below else "same", f"highest value, with {labels.get(best['ref'], best['ref'])}")
    ins = inside_genus_clade(ctx, qid, gt)
    if ins is not None:
        add("tree", "Core-genome phylogeny", None, "inside the genus clade" if ins else "outside the genus clade", "—",
            "", "same" if ins else "distinct?")
    Q = qc_load(ctx).get(qid)
    if Q:
        add("QC", "Genome quality", Q.get("completeness"),
            (f"{Q['completeness']}% complete, {Q['contamination']}% contamination" if Q.get("completeness") is not None
             else "not assessed"), f"≥{qc_th(ctx, 'completeness_min'):g}% / ≤{qc_th(ctx, 'contamination_max'):g}%", "", "", Q.get("issues") or Q.get("warnings") or "")
    s16 = sanger_vs_genome_16S(ctx, qid)
    if s16 is not None:
        add("16Scheck", "Sanger 16S vs genome 16S", s16, f"{s16:.2f}%", "≥99.5%", "", "",
            "" if s16 >= 99.5 else "the Sanger sequence and the genome may not come from the same strain")
    return {"id": qid, "label": labels.get(qid, qid), "closest": c["ref"], "closest_label": labels.get(c["ref"], c["ref"]),
            "evidence": ev}


def verdict_of(E):
    ev = E["evidence"]
    sp = [e["species"] for e in ev if e["species"]]
    gn = [e["genus"] for e in ev if e["genus"]]
    conflicts, notes = [], []
    get = {e["key"]: e for e in ev}
    if "ANI" in get and "dDDH" in get and get["dDDH"]["species"] not in ("pending",):
        a_same = get["ANI"]["species"] in ("same", "grey")
        d_same = get["dDDH"]["species"] == "same"
        if a_same != d_same:
            conflicts.append("ANI and dDDH disagree on the species boundary: inspect the grey zone and genome quality")
    if get.get("16S", {}).get("species") == "same?" and get.get("ANI", {}).get("species") == "distinct":
        notes.append("16S similarity is above 98.65% but ANI separates the strains: expected for close species")
    q = get.get("QC")
    if q and ("contamination" in (q.get("note") or "") or "identical" in (q.get("note") or "") or "completeness" in (q.get("note") or "")):
        conflicts.append("genome quality problem: " + q["note"])
    c16 = get.get("16Scheck")
    if c16 and c16["value"] is not None and c16["value"] < 99.5:
        conflicts.append("Sanger and genome 16S differ: possible mix-up of strains")
    sp_same = sum(1 for s in sp if s in ("same",))
    sp_dist = sum(1 for s in sp if s == "distinct")
    g_dist = sum(1 for g in gn if g == "distinct?")
    g_same = sum(1 for g in gn if g == "same")
    pending = [e["indicator"] for e in ev if e["species"] == "pending"]
    if sp_same and not sp_dist:
        code, text = "member", f"same species as {E['closest_label']}"
    elif sp_dist and g_dist >= 2 and g_dist > g_same:
        code, text = "novel_genus", "novel genus probable"
    elif sp_dist and not sp_same:
        code, text = "novel_species", f"novel species (closest: {E['closest_label']})"
    else:
        code, text = "inconclusive", "inconclusive: the indicators disagree"
    if conflicts and code != "inconclusive":
        text += " — check the conflicts"
    agree = sp_dist if code.startswith("novel") else sum(1 for s in sp if s in ("same", "same?", "grey"))
    return {"code": code, "text": text, "agree": agree, "total": len([s for s in sp if s not in ("pending",)]),
            "genus_distinct": g_dist, "genus_same": g_same, "pending": pending, "conflicts": conflicts, "notes": notes}


def step_coherence(ctx):
    gt = ctx.analysis_set()
    if not ctx.p("ogri", "ANI_matrice.tsv").exists():
        log.warning("[Cohérence] ANI non calculée : étape ignorée")
        return
    queries = pocp_queries(ctx, gt)
    res = []
    for qid in queries:
        E = evidence_for(ctx, qid, gt)
        if not E:
            continue
        E["verdict"] = verdict_of(E)
        res.append(E)
        v = E["verdict"]
        log.info(f"[Cohérence] {E['label']} : {v['text']} ({v['agree']}/{v['total']} indices concordants"
                 + (f", en attente : {', '.join(v['pending'])}" if v["pending"] else "") + ")")
        for cf in v["conflicts"]:
            log.warning(f"[Cohérence]   conflit : {cf}")
    json.dump(res, open(ctx.p("qc", "coherence.json"), "w"), indent=1, default=float)
    if not res:
        log.info("[Cohérence] Pas de souche étudiée : rapport non produit")
        return
    rows = []
    for E in res:
        for e in E["evidence"]:
            rows.append({"Strain": E["label"], "Compared with": E["closest_label"], "Indicator": e["indicator"],
                         "Value": e["shown"], "Threshold": e["threshold"], "Species level": e["species"],
                         "Genus level": e["genus"], "Note": e["note"]})
    summ = [{"Strain": E["label"], "Verdict": E["verdict"]["text"], "Code": E["verdict"]["code"],
             "Concordant indicators": f"{E['verdict']['agree']}/{E['verdict']['total']}",
             "Pending": ", ".join(E["verdict"]["pending"]), "Conflicts": " | ".join(E["verdict"]["conflicts"]),
             "Notes": " | ".join(E["verdict"]["notes"])} for E in res]
    with pd.ExcelWriter(ctx.p("qc", "Consistency_report.xlsx")) as xw:
        pd.DataFrame(summ).to_excel(xw, sheet_name="Verdict", index=False)
        pd.DataFrame(rows).to_excel(xw, sheet_name="Evidence matrix", index=False)
    try:
        coherence_docx(ctx, res)
    except Exception as e:
        log.warning(f"[Cohérence] Document Word non créé : {e}")
    log.info(f"[Cohérence] Rapport -> {DIRS['qc']}/Consistency_report.xlsx / .docx")


def coherence_docx(ctx, res):
    from docx import Document
    from docx.shared import Pt, RGBColor
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name = "Calibri"
    st.font.size = Pt(10.5)
    doc.add_heading("Consistency report — taxonomic evidence", 0)
    doc.add_paragraph(f"{ctx.name} · {dt.date.today().strftime('%d %B %Y')} · TAXOGENOMICS v{VERSION}")
    lab = {"same": "same species", "same?": "same species possible", "grey": "grey zone", "distinct": "distinct",
           "distinct?": "distinct genus suggested", "pending": "pending", "": ""}
    for E in res:
        v = E["verdict"]
        doc.add_heading(E["label"], 1)
        p = doc.add_paragraph()
        r = p.add_run(f"Verdict: {v['text']}")
        r.bold = True
        doc.add_paragraph(f"{v['agree']} of {v['total']} species-level indicators concordant"
                          + (f"; pending: {', '.join(v['pending'])}" if v["pending"] else "") + f". Closest type strain: {E['closest_label']}.")
        t = doc.add_table(rows=1, cols=5)
        t.style = "Light Grid Accent 1"
        for k, h in enumerate(["Indicator", "Value", "Threshold", "Reading", "Note"]):
            t.rows[0].cells[k].text = h
        for e in E["evidence"]:
            c = t.add_row().cells
            c[0].text, c[1].text, c[2].text = e["indicator"], str(e["shown"]), e["threshold"]
            c[3].text = " / ".join(x for x in (("species: " + lab.get(e["species"], e["species"])) if e["species"] else "",
                                               ("genus: " + lab.get(e["genus"], e["genus"])) if e["genus"] else "") if x)
            c[4].text = e["note"]
        for cf in v["conflicts"]:
            p = doc.add_paragraph(style="List Bullet")
            rr = p.add_run("Conflict: " + cf)
            rr.font.color.rgb = RGBColor(0xB4, 0x23, 0x18)
        for n in v["notes"]:
            doc.add_paragraph("Note: " + n, style="List Bullet")
    doc.add_heading("Thresholds and sources", 1)
    for s in ["Species: ANI 95–96% (Jain et al. 2018), dDDH 70% (Meier-Kolthoff et al. 2013), 16S rRNA 98.65% (Kim et al. 2014).",
              "Genus (indicative): AAI ~65% (Konstantinidis et al. 2017), POCP/POCPu 50% (Qin et al. 2014; Pauvert et al. 2025), "
              "16S rRNA 94.5% (Yarza et al. 2014), position on the core-genome tree.",
              "Genome quality: completeness ≥90%, contamination ≤5% (Bowers et al. 2017; Riesco & Trujillo 2024)."]:
        doc.add_paragraph(s, style="List Bullet")
    doc.save(ctx.p("qc", "Consistency_report.docx"))


def coherence_load(ctx):
    f = ctx.p("qc", "coherence.json")
    return json.load(open(f)) if f.exists() else []


# =====================================================================
#  FICHE DE VERSION DE L'ANALYSE (reproductibilité)
# =====================================================================

def write_manifest(ctx):
    def sha(f):
        h = hashlib.sha256()
        with open(f, "rb") as fh:
            for ch in iter(lambda: fh.read(1 << 20), b""):
                h.update(ch)
        return h.hexdigest()
    steps = {s: dt.datetime.fromtimestamp(ctx.done_flag(s).stat().st_mtime).isoformat(timespec="seconds")
             for s in STEPS if ctx.is_done(s)}
    vf = ctx.p("infos", "versions_outils.tsv")
    versions = pd.read_csv(vf, sep="\t", header=None, index_col=0)[1].to_dict() if vf.exists() else {}
    inputs = [{"file": f.name, "bytes": f.stat().st_size, "sha256": sha(f)} for f in sorted(user_genome_dir(ctx).glob("*"))
              if f.is_file()] if user_genome_dir(ctx).exists() else []
    gt = ctx.genome_table()
    keys = ["thresholds", "ani_tool", "n_closest", "bootstrap", "core_hmm", "core_tree", "core_tree_app", "core_trim",
            "chemotax_genera", "pocp_n", "qc", "articles_scope", "heatmap_decimals"]
    man = {"pipeline_version": VERSION, "written": dt.datetime.now().isoformat(timespec="seconds"), "lpsn_url": ctx.url,
           "taxon": ctx.name, "rank": ctx.rank, "settings": {k: ctx.cfg.get(k) for k in keys if k in ctx.cfg},
           "ani_tool_used": ani_tool_used(ctx), "steps_completed": steps,
           "data_retrieved": {"LPSN": steps.get("lpsn"), "NCBI genomes": steps.get("genomes"), "16S": steps.get("rrna16s"),
                              "Europe PMC": steps.get("articles")},
           "genomes": [{"id": r["id"], "role": r.get("role", ""), "assembly": r.get("assembly", ""), "label": r.get("label", "")}
                       for _, r in gt.iterrows()] if not gt.empty else [],
           "user_inputs": inputs, "tool_versions": versions}
    json.dump(man, open(ctx.p("infos", "Run_manifest.json"), "w"), indent=1, ensure_ascii=False, default=str)


STEP_FUNCS = {"lpsn": step_lpsn, "genomes": step_genomes, "rrna16s": step_rrna16s, "articles": step_articles,
              "ani": step_ani, "pocp": step_pocp, "qc": step_qc, "coherence": step_coherence, "trees16s": step_trees16s, "coretree": step_coretree, "chemotax": step_chemotax, "tygs": step_tygs,
              "figures": step_figures, "tables": step_tables, "article": step_article,
              "antismash": step_antismash, "osmo": step_osmo, "gtdbtk": step_gtdbtk, "cazy": step_cazy}
ALWAYS_RERUN = {"tygs", "coherence", "figures", "tables", "article"}  # dépendent des résultats TYGS déposés à la main


def check_tools():
    need = {"fastANI": "fastani", "muscle": "muscle", "barrnap": "barrnap", "rapidnj": "rapidnj",
            "perl": "perl", "git": "git"}
    miss = [k for k in need if not which(k)]
    if not which("iqtree3", "iqtree", "iqtree2"):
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
    if not str(cfg.get("lpsn_url") or "").strip() or str(cfg.get("lpsn_url")).strip().lower() == "auto":
        cfg["lpsn_url"] = resolve_lpsn_auto(cfg)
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
    try:
        fetch_user_accession_strains(ctx)
    except Exception as e:
        log.warning(f"[Mes génomes] numéros d'accession : {e}")
    sigf = ctx.p("infos", ".signature_mes_genomes")
    sig = user_signature(ctx)
    if sig != (sigf.read_text() if sigf.exists() else ""):
        if sig:
            log.info(f"[Mes génomes] {len(user_genome_files(ctx))} génome(s) personnel(s) dans {user_genome_dir(ctx)}")
            for f_ in user_outgroup_files(ctx):
                log.info(f"[Mes génomes] Groupe externe reconnu : {f_.name}")
        if ctx.is_done("genomes"):
            log.info("[Mes génomes] Changement détecté : les analyses vont être refaites avec ces génomes")
            for st_ in ("qc", "rrna16s", "ani", "pocp", "trees16s", "coretree"):
                ctx.done_flag(st_).unlink(missing_ok=True)
            if a.steps != "all":
                steps = list(dict.fromkeys(["qc", "ani", "pocp", "rrna16s", "trees16s", "coretree"] + steps))
                steps = [x for x in STEPS if x in steps]
        sigf.write_text(sig)
    sigchf = ctx.p("infos", ".signature_chemotax")
    sigch = json.dumps([str(ctx.cfg.get("chemotax_genera", "")), str(ctx.cfg.get("chemotax_variance", 0.8)),
                        sorted(f"{f.name}:{f.stat().st_size}" for f in user_annotation_files(ctx)),
                        sorted(f"{f.name}:{f.stat().st_size}" for _, _, f in chemo_ref_annotation_files(ctx)), user_signature(ctx),
                        "ec:" + str(ctx.cfg.get("chemotax_extra_ec", False)).lower(),
                        (lambda mf: f"{mf.name}:{mf.stat().st_size}" if mf else "")(chemo_ref_matrix_file(ctx))])
    if sigch != (sigchf.read_text() if sigchf.exists() else sigch) and ctx.is_done("chemotax"):
        log.info("[Chimio] Genres voisins ou annotations modifiés : chimiotaxonomie refaite")
        ctx.done_flag("chemotax").unlink(missing_ok=True)
        if a.steps != "all":
            steps = [x for x in STEPS if x in set(steps) | {"chemotax"}]
    sigchf.write_text(sigch)
    siggf = ctx.p("infos", ".signature_genomes")
    sigg = json.dumps({"outgroup": ctx.cfg.get("outgroup", "auto"), "source": ctx.cfg.get("assembly_source", "genbank"),
                       **({"exclude": user_exclusion_list(ctx)} if user_exclusion_list(ctx) else {}),
                       **({"extra": extra_lpsn_urls(ctx)} if extra_lpsn_urls(ctx) else {})},
                      sort_keys=True, default=str)
    if siggf.exists() and sigg != siggf.read_text() and ctx.is_done("genomes"):
        log.info("[Génomes] Liens LPSN, groupe externe ou source des assemblages modifiés : liste et analyses refaites")
        try:
            extra_changed = json.loads(siggf.read_text()).get("extra") != json.loads(sigg).get("extra")
        except Exception:
            extra_changed = True
        for st_ in (STEPS if extra_changed else STEPS[1:]):
            ctx.done_flag(st_).unlink(missing_ok=True)
        if a.steps != "all":
            steps = [x for x in STEPS if x in set(steps) | set(STEPS if extra_changed else STEPS[1:])]
    siggf.write_text(sigg)
    sigcf = ctx.p("infos", ".signature_core")
    sigc = json.dumps(core_settings(ctx), sort_keys=True)
    if sigc != (sigcf.read_text() if sigcf.exists() else sigc):
        if ctx.is_done("coretree"):
            log.info("[Core] Réglages de l'arbre du core génome modifiés : arbre refait")
            ctx.done_flag("coretree").unlink(missing_ok=True)
            if a.steps != "all":
                steps = [x for x in STEPS if x in set(steps) | {"coretree"}]
    sigcf.write_text(sigc)
    if a.steps != "all" and set(steps) & GENOME_STEPS and ctx.p("infos", "genomes_selectionnes.tsv").exists():
        ensure_genomes(ctx)
    if "antismash" in force and antismash_jobs_file(ctx).exists():
        antismash_jobs_file(ctx).unlink()  # relance demandée : nouvelles soumissions au serveur antiSMASH
    sigaf = ctx.p("infos", ".signature_aai")
    siga = str(ctx.cfg.get("aai_tool", "fastaai") or "fastaai").lower()
    if sigaf.exists() and siga != sigaf.read_text() and ctx.is_done("ani"):
        log.info("[AAI] Méthode de calcul de l'AAI modifiée : ANI/AAI refaites")
        ctx.done_flag("ani").unlink(missing_ok=True)
        if a.steps != "all":
            steps = [x for x in STEPS if x in set(steps) | {"ani"}]
    sigaf.write_text(siga)
    sigtf = ctx.p("infos", ".signature_trees16S")
    sigt = json.dumps({k: v for k, v in tree16_settings(ctx).items()}, sort_keys=True)
    if sigtf.exists() and sigt != sigtf.read_text() and ctx.is_done("trees16s"):
        log.info("[16S] Méthodes ou modèles des arbres 16S modifiés : arbres refaits")
        ctx.done_flag("trees16s").unlink(missing_ok=True)
        if a.steps != "all":
            steps = [x for x in STEPS if x in set(steps) | {"trees16s"}]
    sigtf.write_text(sigt)
    sigxf = ctx.p("infos", ".signature_exclusion16S")
    sigx = json.dumps(exclude_16S_settings(ctx))
    if sigxf.exists() and sigx != sigxf.read_text() and ctx.is_done("rrna16s"):
        log.info("[Génomes écartés] Réglage du contrôle 16S modifié : 16S et analyses génomiques refaites")
        for st_ in ("rrna16s", "ani", "pocp", "trees16s", "coretree", "chemotax"):
            ctx.done_flag(st_).unlink(missing_ok=True)
        if a.steps != "all":
            steps = [x for x in STEPS if x in set(steps) | {"rrna16s", "ani", "pocp", "trees16s", "coretree", "chemotax"}]
    sigxf.write_text(sigx)
    _h, _p = wanted_metrics(ctx)
    if ("POCP" in _h or "POCP" in _p) and not ctx.p("ogri", "POCPu_matrice.tsv").exists() and ctx.is_done("pocp"):
        log.info("[POCPu] Histogramme ou heatmap avec POCPu demandé : POCPu calculé entre toutes les paires")
        ctx.done_flag("pocp").unlink(missing_ok=True)
        if a.steps != "all":
            steps = [x for x in STEPS if x in set(steps) | {"pocp"}]
    for _opt, _st in (("antismash", "antismash"), ("osmoadaptation", "osmo")):
        if str(ctx.cfg.get(_opt, False)).lower() in ("true", "1", "yes", "oui") and a.steps != "all" and \
                ({"tables", "article"} & set(steps)) and not ctx.is_done(_st):
            steps = [x for x in STEPS if x in set(steps) | {_st}]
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
            if s in ("articles", "qc", "pocp", "coretree", "gtdbtk", "chemotax", "antismash", "osmo", "cazy", "tygs", "coherence", "figures"):
                log.warning(f"On continue sans l'étape {s}.")
                continue
            sys.exit(1)
        if status != "pending":
            ctx.mark_done(s)
        log.info(f"    ({time.time() - t0:.0f} s)")
    try:
        tool_versions(ctx)
        write_manifest(ctx)
    except Exception as e:
        log.warning(f"Fiche de version non écrite : {e}")
    try:
        build_explanations(ctx)
    except Exception as e:
        log.warning(f"[Explications] {e}")
    log.info(f"=== Terminé. Résultats dans : {ctx.base}")


if __name__ == "__main__":
    main()
