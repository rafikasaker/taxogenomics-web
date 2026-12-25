#!/usr/bin/env python3
"""
Moteur de calcul TAXOGENOMICS (exécuté par GitHub Actions).

1. Prend une analyse en attente dans Supabase (fonction taxo_claim).
2. Télécharge les génomes déposés par l'utilisatrice, écrit config.yaml.
3. Lance pipeline/taxogenomics.py et publie l'avancement en direct.
4. Envoie les résultats (figures, tableaux, manuscrit…) dans le stockage Supabase.

Confidentialité : rien n'est écrit dans le journal GitHub (public) sauf l'identifiant
de la tâche ; le journal détaillé ne va que dans Supabase.
"""
import io
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import requests
import yaml

SB_URL = os.environ["SUPABASE_URL"].rstrip("/")
SB_KEY = os.environ["SUPABASE_KEY"]
# Nouvelles clés Supabase (sb_secret_…) : en-tête apikey seul ; anciennes clés JWT : apikey + Bearer
H = {"apikey": SB_KEY}
if SB_KEY.startswith("eyJ"):
    H["Authorization"] = f"Bearer {SB_KEY}"
BUCKET = "taxo"
ROOT = Path(__file__).resolve().parent.parent
PIPE = ROOT / "pipeline" / "taxogenomics.py"
WORK = Path(os.environ.get("TAXO_WORK", "/tmp/taxo_work"))
RUN_URL = os.environ.get("RUN_URL", "")
STEP_RE = re.compile(r"--- (?:Étape )?(\w+)")
MAX_PDF_BYTES = 120 * 1024 * 1024


def now():
    return datetime.now(timezone.utc).isoformat()


def rest(method, path, **kw):
    r = requests.request(method, f"{SB_URL}/rest/v1/{path}", headers={**H, **kw.pop("headers", {})},
                         timeout=60, **kw)
    r.raise_for_status()
    return r.json() if r.text else None


def update(aid, **fields):
    rest("PATCH", f"taxo_analyses?id=eq.{aid}", json=fields, headers={"Prefer": "return=minimal"})


def storage_download(path):
    r = requests.get(f"{SB_URL}/storage/v1/object/{BUCKET}/{path}", headers=H, timeout=600)
    r.raise_for_status()
    return r.content


def storage_upload(path, data, ctype="application/octet-stream"):
    r = requests.post(f"{SB_URL}/storage/v1/object/{BUCKET}/{path}",
                      headers={**H, "Content-Type": ctype, "x-upsert": "true"}, data=data, timeout=600)
    if r.status_code >= 300:
        print(f"  upload refusé ({r.status_code}) pour un fichier", flush=True)
        return False
    return True


CTYPES = {".png": "image/png", ".pdf": "application/pdf", ".svg": "image/svg+xml",
          ".xlsx": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
          ".docx": "application/vnd.openxmlformats-officedocument.wordprocessingml.document",
          ".tsv": "text/tab-separated-values", ".txt": "text/plain", ".nwk": "text/plain",
          ".fasta": "text/plain", ".bib": "text/plain", ".zip": "application/zip", ".log": "text/plain",
          ".json": "application/json", ".html": "text/html"}


def claim():
    rows = rest("POST", "rpc/taxo_claim", json={"p_run_url": RUN_URL})
    return rows[0] if rows else None


def write_config(job, workdir):
    o = job.get("options") or {}
    cfg = {
        "lpsn_url": (job.get("lpsn_url") or "").strip() or "auto",
        "email": o.get("email") or "taxogenomics.pipeline@gmail.com",
        "output_root": str(workdir),
        "threads": int(o.get("threads") or os.cpu_count() or 4),
        "focal_species": o.get("focal_species") or [],
        "n_closest": int(o.get("n_closest") or 20),
        "include_lpsn_synonyms": bool(o.get("include_lpsn_synonyms", False)),
        "outgroup": o.get("outgroup") or "auto",
        "assembly_source": o.get("assembly_source") or "genbank",
        "study_type": o.get("study_type") or "auto",
        "journal": o.get("journal") or "IJSEM",
        "journal_custom": o.get("journal_custom") or None,
        "user_accessions": {str(k): v for k, v in (o.get("user_accessions") or {}).items() if isinstance(v, dict)},
        "user_accession_strains": [x for x in (o.get("user_accession_strains") or []) if isinstance(x, dict)],
        "model_articles_dir": o.get("_model_dir") or "",
        "structure_model": o.get("_structure_model") or "",
        "extra_lpsn_urls": [u for u in (o.get("extra_lpsn_urls") or []) if isinstance(u, str)],
        "thresholds": {"ani_species": 95.0, "aai_species": 95.0, "dddh_species": 70.0,
                       "dddh_subspecies": 79.0, "rrna16s_species": 98.65},
        "bootstrap": 1000, "show_support_min": 70,
        "max_articles": int(o.get("max_articles") or 300),
        "download_open_access_pdf": bool(o.get("download_pdf", True)),
        "easycgtree_dir": str(ROOT / "tools" / "EasyCGTree"),
        "core_hmm": o.get("core_hmm") or "bac120",
        "core_tree": o.get("core_tree") or "sm",
        "core_tree_app": o.get("core_tree_app") or "fasttree",
        "core_trim": o.get("core_trim") or "strict",
        "heatmap_decimals": int(o.get("heatmap_decimals") or 0),
        "chemotax_genera": o.get("chemotax_genera") or "",
        "ani_tool": o.get("ani_tool") or "fastani",
        "pocp_n": int(o.get("pocp_n") or 5),
        "chemotax_max_per_genus": int(o.get("chemotax_max_per_genus") or 40),
        "user_genomes_dir": str(workdir / "mes_genomes"),
        "user_genomes_closest_only": bool(o.get("user_genomes_closest_only", False)),
        "authors": o.get("authors") or "",
        "affiliations": [a for a in (o.get("affiliations") or "").splitlines() if a.strip()],
        "corresponding_author": o.get("corresponding_author") or "",
        "corresponding_email": o.get("corresponding_email") or "",
        "new_species_epithet": o.get("new_species_epithet") or "",
        "table_max_rows": 30,
    }
    f = workdir / "config.yaml"
    f.write_text(yaml.safe_dump(cfg, allow_unicode=True, sort_keys=False))
    return f


TYGS = "https://tygs.dsmz.de"
GUID_RX = re.compile(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", re.I)


class TygsNotReady(Exception):
    pass


def tygs_status(guid):
    """API TYGS : la tâche est terminée quand finalization_date est renseigné."""
    r = requests.get(f"{TYGS}/user_requests/show/status/{guid}", timeout=60, headers={"User-Agent": "taxogenomics"})
    r.raise_for_status()
    js = r.json()
    js = js[0] if isinstance(js, list) and js else js
    return js if isinstance(js, dict) else {}


def fetch_tygs(job, base):
    """Place les résultats TYGS dans 04_TYGS/resultats : fichier déposé, ou API TYGS à partir du lien (GUID)."""
    dest = base / "04_TYGS" / "resultats"
    dest.mkdir(parents=True, exist_ok=True)
    if job.get("tygs_file"):
        name = Path(job["tygs_file"]).name
        (dest / name).write_bytes(storage_download(job["tygs_file"]))
    url = (job.get("tygs_url") or "").strip()
    if not url:
        return
    m = GUID_RX.search(url)
    if m:
        guid = m.group(0).lower()
        st = tygs_status(guid)
        if not st.get("finalization_date"):
            raise TygsNotReady(guid)
        get = lambda path: requests.get(f"{TYGS}{path}{guid}", timeout=180, headers={"User-Agent": "taxogenomics"})
        got = []
        for path, name, kind in [("/user_results/show/digital_ddh_tsv/", "tygs_api_dDDH.tsv", "text"),
                                 ("/user_results/show/digital_ddh_json/", "tygs_api_dDDH.json", "json"),
                                 ("/user_results/show/strain_table_json/", "tygs_api_strains.json", "text"),
                                 ("/user_results/show/identification_table/", "tygs_api_identification.txt", "text"),
                                 ("/user_phylogenies/genome/newick_by_guid/", "tygs_api_genome_tree.nwk", "text"),
                                 ("/user_phylogenies/16S/newick_by_guid/", "tygs_api_16S_tree.nwk16", "text"),
                                 ("/user_results/show/bibtex/", "tygs_api_references.bib", "text")]:
            try:
                r = get(path)
                if not (r.ok and r.content.strip()):
                    continue
                if kind == "json":  # copie tabulaire du dDDH, lue par le pipeline comme les autres tableaux
                    js = r.json()
                    rows = js if isinstance(js, list) else js.get("data") or js.get("rows") or []
                    if rows and isinstance(rows[0], dict):
                        import pandas as pd
                        pd.DataFrame(rows).to_csv(dest / "tygs_api_dDDH_from_json.tsv", sep="\t", index=False)
                (dest / name).write_bytes(r.content)
                got.append(name)
            except Exception:
                pass
        print(f"  TYGS (API) : {len(got)} fichier(s) récupéré(s)", flush=True)
        return
    # ancien lien sans identifiant : lecture de la page de résultats
    r = requests.get(url, timeout=120, headers={"User-Agent": "Mozilla/5.0 taxogenomics"})
    r.raise_for_status()
    (dest / "tygs_resultats.html").write_bytes(r.content)
    for href in set(re.findall(r'href="([^"]+\.(?:csv|xlsx|tsv|nwk|newick|tree|txt))"', r.text, flags=re.I)):
        u = requests.compat.urljoin(url, href)
        try:
            rr = requests.get(u, timeout=60)
            if rr.ok and len(rr.content) < 20_000_000:
                (dest / Path(href).name).write_bytes(rr.content)
        except Exception:
            pass


def clean_json(x):
    """NaN/Infinity -> None (JSON strict pour Supabase et le navigateur)."""
    import math
    if isinstance(x, dict):
        return {k: clean_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean_json(v) for v in x]
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return None
    return x


def summarise(base):
    """Résumé JSON des résultats pour l'affichage sur le site."""
    import pandas as pd
    out = {}

    def tsv(p, limit=500):
        try:
            df = pd.read_csv(p, sep="\t", dtype=str).fillna("")
            return df.head(limit).to_dict(orient="records")
        except Exception:
            return []

    def xlsx(p):
        try:
            return pd.read_excel(p, dtype=str).fillna("").to_dict(orient="records")
        except Exception:
            return []

    out["interpretation"] = xlsx(base / "07_Tableaux" / "Taxonomic_interpretation.xlsx") or \
        xlsx(base / "07_Tableaux" / "Interpretation_taxonomique.xlsx")
    out["paires"] = tsv(base / "05_ANI_AAI" / "paires_candidates_ANI_AAI.tsv")
    gt = base / "00_Infos" / "jeu_analyse.tsv"
    if not gt.exists():
        gt = base / "00_Infos" / "genomes_selectionnes.tsv"
    keep = ["species", "strain", "assembly", "role", "level", "size_bp", "gc", "contigs", "checkm_completeness", "focal"]
    out["genomes"] = [{k: r.get(k, "") for k in keep} for r in tsv(gt, 2000)]
    try:
        f = base / "07_Tableaux" / "OGRI_tables.xlsx"
        x = pd.read_excel(f, sheet_name=None, dtype=str, header=[0, 1], index_col=0) if f.exists() else \
            pd.read_excel(base / "07_Tableaux" / "Tableaux_OGRI.xlsx", sheet_name=None, dtype=str)
        tabs = {}
        for k, v in x.items():
            if isinstance(v.columns, pd.MultiIndex):  # en-tête sur deux lignes (souche | dDDH/ANI/AAI)
                v = v.reset_index()
                v.columns = [(a if not str(b) or str(b).startswith("Unnamed") else b) if (str(a).startswith("Unnamed") or a == b or not str(b) or str(b).startswith("Unnamed")) else f"{a} | {b}"
                             for a, b in [c if isinstance(c, tuple) else (c, c) for c in v.columns]]
            tabs[k] = v.fillna("").to_dict(orient="records")
        out["ogri_tables"] = tabs
    except Exception:
        out["ogri_tables"] = {}
    try:
        bf = base / "03_Articles" / "bibliography.tsv"
        out["n_articles"] = len(pd.read_csv(bf if bf.exists() else base / "03_Articles" / "bibliographie.tsv", sep="\t"))
        out["n_pdf"] = len(list((base / "03_Articles" / "PDF").glob("*.pdf")))
    except Exception:
        pass
    try:  # articles (descriptions d'espèces) pour l'onglet Articles
        bf = base / "03_Articles" / "bibliography.tsv"
        if bf.exists():
            bdf = pd.read_csv(bf, sep="\t", dtype=str).fillna("")
            out["articles"] = bdf[[c for c in ("reference", "year", "doi", "reason", "pdf") if c in bdf.columns]].head(500).to_dict(orient="records")
    except Exception:
        pass
    out["sources16S"] = tsv(base / "02_Sequences_16S_rRNA" / "16S_sequence_sources.tsv")
    instr = base / "04_TYGS" / "INSTRUCTIONS_TYGS.txt"
    if instr.exists():
        out["tygs_links"] = re.findall(r"https://tygs\.dsmz\.de/user_requests/new\?homotypic_id=[\d,]+", instr.read_text())
    out["tygs_ok"] = (base / "04_TYGS" / "dDDH_TYGS_extrait.tsv").exists()
    qd = base / "10_Quality_and_Consistency"
    try:
        out["coherence"] = json.loads((qd / "coherence.json").read_text()) if (qd / "coherence.json").exists() else []
    except Exception:
        out["coherence"] = []
    try:
        q = json.loads((qd / "qc_genomes.json").read_text()) if (qd / "qc_genomes.json").exists() else []
        out["qc"] = [{k: r.get(k) for k in ("id", "label", "role", "size_bp", "gc", "contigs", "n50", "completeness",
                                            "contamination", "qc_method", "status", "issues", "warnings")} for r in q]
    except Exception:
        out["qc"] = []
    return clean_json(out)


def upload_results(aid, base):
    files = []
    prefix = f"results/{aid}"
    wanted = []
    for sub in ("06_Figures", "07_Tableaux", "08_Article_IJSEM", "09_Chemotaxonomy", "10_Quality_and_Consistency"):
        wanted += [p for p in (base / sub).glob("*") if p.is_file() and not p.name.endswith(".log")]
    wanted += [p for p in (base / "08_Article_IJSEM" / "Figures_and_files_for_submission").glob("*") if p.is_file()]
    wanted += [p for p in (base / "05_ANI_AAI").glob("*") if p.suffix in (".tsv", ".xlsx", ".png")]
    wanted += [p for p in (base / "03_Articles").glob("*") if p.is_file()]
    wanted += [p for p in (base / "02_Sequences_16S_rRNA").glob("*") if p.is_file()]
    wanted += [base / "04_TYGS" / "INSTRUCTIONS_TYGS.txt", base / "00_Infos" / "journal.log",
               base / "00_Infos" / "Run_manifest.json"]
    for p in wanted:
        if p.exists() and p.stat().st_size < 45_000_000:
            rel = p.relative_to(base).as_posix()
            if storage_upload(f"{prefix}/{rel}", p.read_bytes(), CTYPES.get(p.suffix.lower(), "application/octet-stream")):
                files.append({"path": f"{prefix}/{rel}", "name": p.name, "folder": rel.split("/")[0], "size": p.stat().st_size})
    # PDF des articles (plafonnés)
    tot = 0
    for p in sorted((base / "03_Articles" / "PDF").glob("*.pdf")):
        tot += p.stat().st_size
        if tot > MAX_PDF_BYTES:
            break
        rel = p.relative_to(base).as_posix()
        if storage_upload(f"{prefix}/{rel}", p.read_bytes(), "application/pdf"):
            files.append({"path": f"{prefix}/{rel}", "name": p.name, "folder": "03_Articles/PDF", "size": p.stat().st_size})
    # génomes à téléverser sur TYGS (ceux de l'utilisatrice et du groupe candidat)
    for p in (base / "04_TYGS" / "a_soumettre").rglob("*.fasta"):
        rel = p.relative_to(base).as_posix()
        if p.stat().st_size < 45_000_000 and storage_upload(f"{prefix}/{rel}", p.read_bytes(), "text/plain"):
            files.append({"path": f"{prefix}/{rel}", "name": p.name, "folder": "04_TYGS/a_soumettre", "size": p.stat().st_size})
    # état complet (sans les génomes) pour reprendre après TYGS
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for p in base.rglob("*"):
            rel = p.relative_to(base).as_posix()
            if not p.is_file() or rel.startswith(("01_Genomes/", "03_Articles/PDF/", "04_TYGS/a_soumettre/",
                                                     "05_ANI_AAI/fastaai", "05_ANI_AAI/aai_exacte",
                                                     "10_Quality_and_Consistency/proteins", "10_Quality_and_Consistency/pocp/")):
                continue
            z.write(p, rel)
    storage_upload(f"{prefix}/state.zip", buf.getvalue(), "application/zip")
    # archive de tout le dossier de résultats pour téléchargement
    buf2 = io.BytesIO()
    with zipfile.ZipFile(buf2, "w", zipfile.ZIP_DEFLATED) as z:
        for p in base.rglob("*"):
            rel = p.relative_to(base).as_posix()
            if p.is_file() and not rel.startswith(("01_Genomes/", "05_ANI_AAI/fastaai", "05_ANI_AAI/aai_exacte",
                                                   "10_Quality_and_Consistency/proteins", "10_Quality_and_Consistency/pocp/",
                                                   "10_Quality_and_Consistency/markers")):
                z.write(p, f"{base.name}/{rel}")
    if len(buf2.getvalue()) < 45_000_000:
        if storage_upload(f"{prefix}/{base.name}_resultats.zip", buf2.getvalue(), "application/zip"):
            files.append({"path": f"{prefix}/{base.name}_resultats.zip", "name": f"{base.name}_resultats.zip",
                          "folder": "archive", "size": len(buf2.getvalue())})
    return files


def run_job(job):
    aid = job["id"]
    mode = (job.get("options") or {}).get("mode", "full")
    print(f"Tâche {aid[:8]} — mode {mode}", flush=True)
    work = WORK / aid
    if work.exists():
        shutil.rmtree(work)
    (work / "mes_genomes").mkdir(parents=True)
    for g in job.get("user_genomes") or []:
        nm = re.sub(r"[^A-Za-z0-9._-]+", "_", Path(str(g["name"])).name) or "genome.fasta"
        (work / "mes_genomes" / nm).write_bytes(storage_download(g["path"]))
    # articles modèles de l'utilisateur : structure du manuscrit + contrôle de similarité
    mdir = work / "modeles_articles"
    mdir.mkdir()
    chosen = None
    if job.get("user_id"):
        try:
            rows = rest("GET", f"taxo_model_articles?user_id=eq.{job['user_id']}&select=id,file_path,title") or []
        except Exception as e:
            rows = []
            print(f"  articles modèles indisponibles ({e.__class__.__name__})", flush=True)
        o_ = job.get("options") or {}
        want = list(o_.get("model_ids") or ([o_["structure_model_id"]] if o_.get("structure_model_id") else []))
        got = []
        for m in rows:
            if want and m["id"] not in want:
                continue
            try:
                (mdir / f"{m['id']}.pdf").write_bytes(storage_download(m["file_path"]))
                got.append(m["id"])
            except Exception:
                print("  un article modèle n'a pas pu être téléchargé", flush=True)
        chosen = ",".join(f"{i}.pdf" for i in want if i in got) or None
        if got:
            print(f"  {len(got)} article(s) modèle(s) utilisé(s) pour la rédaction", flush=True)
    job.setdefault("options", {})
    job["options"]["_model_dir"] = str(mdir)
    job["options"]["_structure_model"] = chosen or ""
    cfgf = write_config(job, work)
    m_ = re.search(r"lpsn\.dsmz\.de/\w+/([^/?#]+)", job.get("lpsn_url") or "")
    base = work / m_.group(1).replace("-", " ").capitalize().replace(" ", "_") if m_ else None  # sans lien : connu après le calcul
    steps = "all"
    if mode == "tygs":
        state = storage_download(f"results/{aid}/state.zip")
        base.mkdir(parents=True, exist_ok=True)
        zipfile.ZipFile(io.BytesIO(state)).extractall(base)
        try:
            fetch_tygs(job, base)
        except TygsNotReady:
            update(aid, status="waiting_tygs", step=None, heartbeat_at=now(), finished_at=now(),
                   error="TYGS n'a pas encore terminé ce calcul. Le lien est enregistré : l'avancement est vérifié "
                         "automatiquement toutes les heures et l'analyse reprendra seule dès que TYGS aura fini.")
            print(f"Tâche {aid[:8]} : TYGS pas encore terminé, vérification automatique", flush=True)
            return
        steps = "tygs,coherence,figures,tables,article"
    cmd = [sys.executable, str(PIPE), "--config", str(cfgf), "--steps", steps]
    log_lines, done = [], list(job.get("steps_done") or []) if mode == "tygs" else []
    state = {"step": None, "dirty": True}
    proc = subprocess.Popen(cmd, cwd=str(work), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)

    def pusher():
        while proc.poll() is None:
            time.sleep(20)
            if state["dirty"]:
                state["dirty"] = False
                try:
                    update(aid, log="\n".join(log_lines[-400:]), step=state["step"], steps_done=done,
                           heartbeat_at=now())
                except Exception:
                    pass
            else:
                try:
                    update(aid, heartbeat_at=now())
                except Exception:
                    pass

    th = threading.Thread(target=pusher, daemon=True)
    th.start()
    for line in proc.stdout:
        line = line.rstrip()
        if "Warning" in line or "warnings.warn" in line:
            continue
        log_lines.append(line)
        m = re.search(r"--- (?:Étape )?(\w+)", line)
        if m:
            if state["step"] and state["step"] not in done:
                done.append(state["step"])
            state["step"] = m.group(1)
            if "déjà fait" in line and m.group(1) not in done:
                done.append(m.group(1))
        state["dirty"] = True
    rc = proc.wait()
    if state["step"] and rc == 0 and state["step"] not in done:
        done.append(state["step"])
    update(aid, log="\n".join(log_lines[-400:]), steps_done=done, step="upload")
    if base is None:  # pas de lien LPSN : genre déduit des génomes par le pipeline
        rf = work / "RESOLVED_LPSN.txt"
        url = rf.read_text().strip() if rf.exists() else ""
        m_ = re.search(r"lpsn\.dsmz\.de/\w+/([^/?#]+)", url)
        if not m_:
            update(aid, status="error", error="Genre impossible à déduire de vos génomes : indiquez un lien LPSN.")
            return
        base = work / m_.group(1).replace("-", " ").capitalize().replace(" ", "_")
        try:
            update(aid, lpsn_url=url)  # les étapes suivantes (TYGS) repartent de ce lien
        except Exception:
            pass
    if not base.exists():
        update(aid, status="error", error="Le pipeline n'a produit aucun dossier de résultats (lien LPSN invalide ?)")
        return
    files = upload_results(aid, base)
    summary = summarise(base)
    if mode == "tygs":  # garder les fichiers de la 1re phase non régénérés (PDF, génomes pour TYGS…)
        seen = {f["path"] for f in files}
        files += [f for f in ((job.get("results") or {}).get("files") or []) if f["path"] not in seen]
    summary["files"] = files
    tygs_pending = not summary.get("tygs_ok")
    status = "error" if rc != 0 else ("waiting_tygs" if tygs_pending else "done")
    update(aid, status=status, results=summary, finished_at=now(), step=None,
           error=None if rc == 0 else "Une étape a échoué : voir le journal ci-dessous.")
    print(f"Tâche {aid[:8]} terminée : {status}", flush=True)


def main():
    deadline = time.time() + float(os.environ.get("MAX_SECONDS", 5.3 * 3600))
    n = 0
    while time.time() < deadline - 1800:
        job = claim()
        if not job:
            break
        n += 1
        try:
            run_job(job)
        except Exception as e:
            print(f"Tâche {job['id'][:8]} en échec ({type(e).__name__})", flush=True)
            try:
                update(job["id"], status="error", error=f"{type(e).__name__}: {e}"[:1000], finished_at=now())
            except Exception:
                pass
    print(f"{n} tâche(s) traitée(s)", flush=True)


if __name__ == "__main__":
    main()
