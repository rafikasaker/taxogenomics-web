"use client";
import { useEffect, useMemo, useState } from "react";
import { useRouter } from "next/navigation";
import StatusBadge from "@/components/StatusBadge";
import { STEPS, parseLpsn, type Analysis, type FileRef } from "@/lib/steps";
import { uploadFile } from "@/lib/upload";
import EvidencePanel, { QcSummary } from "@/components/Evidence";
import ExplainModal, { ExplainButton, type Explanation } from "@/components/Explain";
import PartialRerun from "@/components/PartialRerun";
import GenomeDownloads from "@/components/GenomeDownloads";

const fileUrl = (f: FileRef, dl = false) => `/api/file?path=${encodeURIComponent(f.path)}${dl ? "&dl=1" : ""}`;

const FIG_TITLES: Record<string, string> = {
  Fig1_GBDP_TYGS: "Fig. 1 — Arbre GBDP (TYGS)",
  Fig2_Heatmap_ANI_AAI: "Fig. 2 — Heatmap ANI (haut) / AAI (bas)",
  Fig3_16S_ML: "Fig. 3 — Arbre 16S ML (IQ-TREE)",
  Fig4_core_genome_bac120: "Fig. 4 — Arbre core génome (bac120)",
  FigS1_16S_NJ: "Fig. S1 — Arbre 16S NJ (RapidNJ)",
  FigS2_16S_MP: "Fig. S2 — Arbre 16S MP (MPBoot)",
  Fig_chemotaxonomy: "Chimiotaxonomie — PCA, PCoA, distances, Ward",
  FigS_chemotax_dotplot: "Chimiotaxonomie — marqueurs diagnostiques",
};

const FOLDERS: Record<string, string> = {
  "08_Article_IJSEM": "Manuscrit",
  "09_Chemotaxonomy": "Chimiotaxonomie",
  "07_Tableaux": "Tableaux",
  "06_Figures": "Figures",
  "05_ANI_AAI": "ANI / AAI",
  "03_Articles": "Bibliographie",
  "03_Articles/PDF": "Articles (PDF en accès libre)",
  "02_Sequences_16S_rRNA": "Séquences 16S",
  "04_TYGS": "TYGS",
  "10_Quality_and_Consistency": "Qualité et cohérence",
  "04_TYGS/a_soumettre": "Génomes à téléverser sur TYGS",
  "00_Infos": "Journal",
  archive: "Archive complète",
};

function Sp({ text }: { text: string }) {
  // met en italique les binômes « Genre espèce »
  const parts = text.split(/([A-Z][a-z]+ (?:sp\. )?[a-z][a-z-]+)/g);
  return <>{parts.map((p, i) => (i % 2 ? <i key={i}>{p}</i> : <span key={i}>{p}</span>))}</>;
}

function Table({ rows, max = 200 }: { rows: Record<string, string>[]; max?: number }) {
  if (!rows?.length) return <p className="text-sm text-slate-500">Aucune donnée.</p>;
  const cols = Object.keys(rows[0]);
  return (
    <div className="overflow-x-auto rounded-xl ring-1 ring-slate-200">
      <table className="min-w-full text-xs">
        <thead className="bg-slate-50">
          <tr>{cols.map((c) => <th key={c} className="whitespace-nowrap px-3 py-2 text-left font-semibold text-slate-600">{c.replace(/_/g, " ")}</th>)}</tr>
        </thead>
        <tbody className="divide-y divide-slate-100 bg-white">
          {rows.slice(0, max).map((r, i) => (
            <tr key={i} className="hover:bg-slate-50">
              {cols.map((c) => <td key={c} className="whitespace-nowrap px-3 py-1.5"><Sp text={String(r[c] ?? "")} /></td>)}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function Verdict({ r }: { r: Record<string, string> }) {
  const code = (r["Code"] || "").toLowerCase();
  const t = (r["Interpretation"] || r.interpretation || "").toLowerCase();
  const tone = code === "synonym" || code === "member" || t.includes("synonyme") || t.includes("appartient")
    ? "border-l-emerald-500" : code === "subspecies" || t.includes("sous-esp") ? "border-l-sky-500"
    : code === "novel" || t.includes("nouvelle") ? "border-l-violet-500" : "border-l-amber-500";
  const alias: Record<string, string[]> = {
    later: ["Genome (later name)", "espece_posterieure"],
    earlier: ["Compared with (earlier name, priority)", "espece_anterieure (priorite)"],
    ddh: ["dDDH d4 (%)", "dDDH_d4"], ani: ["ANI (%)", "ANI"], aai: ["AAI (%)", "AAI"], r16: ["16S rRNA (%)", "16S (%)"],
    interp: ["Interpretation", "interpretation"],
  };
  const f = (k: string) => { for (const c of alias[k] ?? [k]) { if (r[c]) return r[c]; } return ""; };
  return (
    <div className={`card border-l-4 ${tone} p-5`}>
      <div className="text-sm font-semibold text-slate-900">
        <Sp text={f("later")} /> <span className="text-slate-400">→</span> <Sp text={f("earlier")} />
      </div>
      <p className="mt-1.5 text-sm text-slate-700"><Sp text={f("interp")} /></p>
      <div className="mt-3 grid grid-cols-2 gap-2 text-center sm:grid-cols-4">
        {[["dDDH d4", f("ddh")], ["ANI", f("ani")], ["AAI", f("aai")], ["16S", f("r16")]].map(([k, v]) => (
          <div key={k} className="rounded-lg bg-slate-50 px-2 py-2">
            <div className="text-[11px] uppercase tracking-wide text-slate-500">{k}</div>
            <div className="font-mono text-sm font-semibold text-slate-900">{v || "—"}{v && v !== "n.d." && !v.includes("%") && !v.includes("[") && /^[\d.,]+$/.test(v.trim()) ? " %" : ""}</div>
          </div>
        ))}
      </div>
    </div>
  );
}

function when(d: string) {
  return new Date(d).toLocaleString("fr-FR", { day: "numeric", month: "short", year: "numeric", hour: "2-digit", minute: "2-digit", timeZone: "Europe/Paris" });
}

export default function AnalysisView({ initial }: { initial: Analysis }) {
  const router = useRouter();
  const [a, setA] = useState<Analysis>(initial);
  const [tab, setTab] = useState("resume");
  const [tygsUrl, setTygsUrl] = useState("");
  const [tygsBusy, setTygsBusy] = useState(false);
  const [msg, setMsg] = useState("");
  const [expl, setExpl] = useState<Record<string, Explanation>>({});
  const [open, setOpen] = useState<Explanation | null>(null);
  const live = ["queued", "running", "tygs_queued"].includes(a.status);

  useEffect(() => {
    if (!live) return;
    const t = setInterval(async () => {
      const r = await fetch(`/api/analyses/${a.id}`, { cache: "no-store" });
      if (r.ok) setA(await r.json());
    }, 8000);
    return () => clearInterval(t);
  }, [a.id, live]);

  const p = parseLpsn(a.lpsn_url);
  const files = a.results?.files ?? [];
  const figs = files.filter((f) => (f.folder === "06_Figures" || f.folder === "09_Chemotaxonomy") && f.name.endsWith(".png"))
    .sort((x, y) => x.name.localeCompare(y.name));
  const explFile = files.find((f) => f.folder === "06_Figures" && f.name === "Explanations.json");
  useEffect(() => {
    if (!explFile) return;
    fetch(fileUrl(explFile), { cache: "no-store" }).then((r) => (r.ok ? r.json() : {})).then(setExpl).catch(() => {});
  }, [explFile?.path]); // eslint-disable-line react-hooks/exhaustive-deps
  const manuscript = files.find((f) => f.folder === "08_Article_IJSEM" && /^Manuscri/.test(f.name) && f.name.endsWith(".docx"));
  const pick = (folder: string, re: RegExp) => files.find((f) => f.folder === folder && re.test(f.name));
  const docs: [string, string, FileRef | undefined][] = [
    ["Guide de lecture (Word)", "Pour chaque figure : ce qu'elle montre, comment elle est calculée, comment la lire et ce qu'elle dit pour cette analyse", pick("06_Figures", /^Guide_de_lecture\.docx$/)],
    ["Manuscrit (Word)", "Article complet en anglais, adapté à la revue choisie ; figures et tableaux numérotés dans l'ordre de citation ; passages jaunes à compléter", manuscript],
    ["Matériel supplémentaire (Word)", "Figures S, tableaux S (dont Table S1 : 16S déposé / génome) et légendes des datasets, au format du modèle", pick("08_Article_IJSEM", /^Supplementary_material\.docx$/)],
    ["Méthodologie et références (Word)", "Chaque analyse : logiciel, version, paramètres, date, référence", pick("08_Article_IJSEM", /^Methodology.*\.docx$/)],
    ["Tables 1 à 4 (Word)", "Tableaux au format IJSEM", pick("07_Tableaux", /^Tables\.docx$/)],
    ["Alignement 16S — Dataset S2 (PDF)", "Alignement lisible des séquences utilisées pour les arbres 16S", pick("02_Sequences_16S_rRNA", /^Dataset_S2_16S_alignment\.pdf$/)],
    ["Alignement 16S (FASTA)", "Même alignement, à ouvrir dans MEGA / Jalview", pick("02_Sequences_16S_rRNA", /^Dataset_S2_16S_alignment\.fasta$/)],
    ["Origine des séquences 16S", "Sanger / GenBank / extraite du génome, pour chaque souche", pick("02_Sequences_16S_rRNA", /^16S_sequence_sources\.tsv$/)],
    ["Vérification 16S déposé / génome (Table S1)", "Identité entre le 16S déposé et les copies du génome ; génomes écartés (explication dans l'onglet 16S et le Guide de lecture)", pick("02_Sequences_16S_rRNA", /^Table_S1_16S_deposit_vs_genome\.tsv$/)],
    ["Caractères des espèces (Excel)", "Extraits des descriptions originales — à vérifier", pick("03_Articles", /^Literature_traits\.xlsx$/)],
    ["Interprétation taxonomique (Excel)", "Verdict pour chaque paire / chaque souche", pick("07_Tableaux", /^Taxonomic_interpretation\.xlsx$/)],
    ["Rapport de cohérence (Word)", "Matrice des preuves, conflits et seuils", pick("10_Quality_and_Consistency", /^Consistency_report\.docx$/)],
    ["Qualité des génomes (Excel)", "Complétude, contamination, doublons", pick("10_Quality_and_Consistency", /^Genome_quality\.xlsx$/)],
    ["POCPu (Excel)", "Rang du genre", pick("10_Quality_and_Consistency", /^POCPu\.xlsx$/)],
    ["Matrices ANI / AAI / dDDH (Excel)", "Toutes les valeurs", pick("07_Tableaux", /^Full_matrices.*\.xlsx$/)],
    ["Chimiotaxonomie — sections Méthodes/Résultats (Word)", "Texte prêt à insérer, avec références", pick("09_Chemotaxonomy", /^Chemotaxonomy_sections\.docx$/)],
    ["Chimiotaxonomie — Table S1 marqueurs (Excel)", "Présence des enzymes diagnostiques par genre", pick("09_Chemotaxonomy", /^TableS1.*\.xlsx$/)],
    ["Chimiotaxonomie — enzymes discriminantes (Excel)", "Enzymes qui séparent le mieux les genres", pick("09_Chemotaxonomy", /^TableS2.*\.xlsx$/)],
    ["Chimiotaxonomie — Dataset S1 matrice (Excel)", "Comptes EC par souche et par voie KEGG", pick("09_Chemotaxonomy", /^DatasetS1.*\.xlsx$/)],
  ];
  const archive = files.find((f) => f.folder === "archive");
  const grouped = useMemo(() => {
    const g: Record<string, FileRef[]> = {};
    for (const f of files) (g[f.folder] ??= []).push(f);
    return g;
  }, [files]);
  const tygsUploads = files.filter((f) => f.folder === "04_TYGS/a_soumettre");
  const tygsNeeded = a.results && !a.results.tygs_ok && a.status !== "running";

  async function action(path: string, method = "POST", body?: unknown) {
    const r = await fetch(path, { method, headers: { "Content-Type": "application/json" }, body: body ? JSON.stringify(body) : undefined });
    const js = await r.json().catch(() => ({}));
    if (!r.ok) throw new Error(js.error ?? "Erreur");
    return js;
  }

  async function sendTygs(file?: File) {
    setTygsBusy(true);
    setMsg("");
    try {
      let up: { path: string } | undefined;
      if (file) up = await uploadFile(file, "tygs");
      await action(`/api/analyses/${a.id}/tygs`, "POST", { url: tygsUrl || undefined, file: up?.path });
      setA({ ...a, status: "tygs_queued" });
      setMsg("Résultats TYGS envoyés : les tableaux et le manuscrit vont être complétés (10 à 30 min).");
    } catch (e) {
      setMsg((e as Error).message);
    }
    setTygsBusy(false);
  }

  const stepState = (k: string) =>
    a.steps_done?.includes(k) ? "done" : a.step === k && a.status === "running" ? "current" : "todo";

  return (
    <div className="space-y-6">
      {/* En-tête */}
      <div className="flex flex-wrap items-start justify-between gap-4">
        <div>
          <div className="text-sm text-slate-500">{p?.rank}</div>
          <h1 className="font-serif text-3xl font-semibold text-slate-900"><i>{p?.name ?? a.title}</i></h1>
          <div className="mt-2 flex flex-wrap items-center gap-3 text-sm text-slate-500">
            <StatusBadge status={a.status} />
            <a href={a.lpsn_url} target="_blank" className="underline decoration-dotted hover:text-teal-700">page LPSN</a>
            {a.user_genomes?.length > 0 && <span>+ {a.user_genomes.length} génome(s) personnel(s)</span>}
          </div>
          <div className="mt-1 text-xs text-slate-500">
            Créée le {when(a.created_at)}
            {a.started_at && new Date(a.started_at).getTime() - new Date(a.created_at).getTime() > 5 * 60 * 1000 &&
              <> · relancée le {when(a.started_at)}</>}
            {a.finished_at && a.started_at && a.finished_at > a.started_at && <> · terminée le {when(a.finished_at)}</>}
          </div>
        </div>
        <div className="flex gap-2">
          {manuscript && <a className="btn-primary" href={fileUrl(manuscript, true)}>⬇ Manuscrit .docx</a>}
          {archive && <a className="btn-ghost" href={fileUrl(archive, true)}>⬇ Tout (.zip)</a>}
          {!live && (
            <button className="btn-ghost" title="Refait toute l'analyse avec la dernière version du programme"
              onClick={async () => {
                if (a.status !== "error" && !confirm("Relancer toute l'analyse avec la dernière version du programme ? (30 min à quelques heures)")) return;
                await action(`/api/analyses/${a.id}/retry`); window.location.reload();
              }}>↻ Relancer</button>
          )}
          {!live && a.results && ["done", "waiting_tygs", "error"].includes(a.status) && (
            <PartialRerun id={a.id} options={(a as any).options ?? {}} onDone={() => window.location.reload()} />
          )}
          {!live && (
            <button className="btn-ghost text-rose-700" onClick={async () => {
              if (!confirm("Supprimer définitivement cette analyse et ses fichiers ?")) return;
              await action(`/api/analyses/${a.id}`, "DELETE");
              router.push("/");
            }}>Supprimer</button>
          )}
        </div>
      </div>

      {/* Frise des étapes */}
      <div className="card p-5">
        <ol className="grid grid-cols-2 gap-3 sm:grid-cols-5">
          {STEPS.map((s) => {
            const st = stepState(s.key);
            return (
              <li key={s.key} className={`rounded-xl px-3 py-2.5 ring-1 ${st === "done" ? "bg-emerald-50 ring-emerald-200" : st === "current" ? "bg-sky-50 ring-sky-300" : "bg-slate-50 ring-slate-200"}`}>
                <div className="flex items-center gap-1.5 text-sm font-semibold">
                  <span>{st === "done" ? "✓" : st === "current" ? <span className="inline-block h-3 w-3 animate-spin rounded-full border-2 border-sky-600 border-t-transparent" /> : "○"}</span>
                  {s.label}
                </div>
                <div className="mt-0.5 text-[11px] leading-tight text-slate-500">{s.detail}</div>
              </li>
            );
          })}
        </ol>
        {a.status === "queued" && <p className="mt-4 text-sm text-amber-800">⏳ En file d&apos;attente : le moteur de calcul vérifie toutes les 10 minutes et démarrera bientôt. Vous pouvez fermer cette page.</p>}
        {a.status === "running" && <p className="mt-4 text-sm text-sky-800">Calcul en cours… cette page se met à jour toute seule. Vous pouvez la fermer et revenir plus tard.</p>}
        {a.status === "tygs_queued" && <p className="mt-4 text-sm text-amber-800">⏳ {((a as any).options?.rerun_steps?.length)
          ? "Relance partielle en attente de démarrage." : "Intégration des résultats TYGS en attente de démarrage."}</p>}
        {a.status === "error" && <p className="mt-4 rounded-lg bg-rose-50 px-3 py-2 text-sm text-rose-800">{a.error ?? "Erreur."} Cliquez sur « Relancer » ; si l&apos;erreur se répète, envoyez le journal (onglet Journal).</p>}
      </div>

      {/* TYGS */}
      {tygsNeeded && (
        <div className="card border-l-4 border-l-violet-500 p-6">
          <h2 className="text-lg font-semibold">Étape TYGS (dDDH) — à faire une fois</h2>
          <p className="mt-1 text-sm text-slate-600">TYGS n&apos;accepte pas les demandes automatiques : quelques clics suffisent.</p>
          <ol className="mt-4 space-y-3 text-sm">
            <li><b>1.</b> Ouvrez le lien TYGS pré-rempli par le LPSN (souches types déjà sélectionnées), saisissez votre e-mail et validez :
              <div className="mt-1.5 flex flex-wrap gap-2">
                {(a.results?.tygs_links ?? []).map((l, i) => (
                  <a key={i} href={l} target="_blank" className="btn-ghost text-xs">Ouvrir TYGS{(a.results?.tygs_links?.length ?? 0) > 1 ? ` (${i + 1})` : ""} ↗</a>
                ))}
                {!(a.results?.tygs_links ?? []).length && <a href="https://tygs.dsmz.de/user_requests/new" target="_blank" className="btn-ghost text-xs">Ouvrir TYGS ↗</a>}
              </div>
            </li>
            {tygsUploads.length > 0 && (
              <li><b>2.</b> Sur la même page, téléversez aussi ces génomes (<b>obligatoire pour vos propres génomes</b>, 20 max par demande) :
                <div className="mt-1.5 flex flex-wrap gap-1.5">
                  {tygsUploads.map((f) => <a key={f.path} href={fileUrl(f, true)} className="rounded-md bg-slate-100 px-2 py-1 font-mono text-xs hover:bg-slate-200">{f.name}</a>)}
                </div>
              </li>
            )}
            {(a.results?.genomes ?? []).some((g) => g.role !== "user") && (
              <li><b>{tygsUploads.length ? "2 bis" : "2"}.</b> Si vous préférez téléverser vous-même les génomes de référence téléchargés via LPSN/NCBI :
                <div className="mt-1.5"><GenomeDownloads genomes={a.results?.genomes} compact /></div>
              </li>
            )}
            <li><b>{tygsUploads.length ? 3 : 2}.</b> Quand TYGS envoie l&apos;e-mail « results », collez ici le lien de la page de résultats :
              <div className="mt-2 flex flex-col gap-2 sm:flex-row">
                <input className="input font-mono" placeholder="https://tygs.dsmz.de/user_requests/…" value={tygsUrl} onChange={(e) => setTygsUrl(e.target.value)} />
                <button className="btn-primary whitespace-nowrap" disabled={tygsBusy || !tygsUrl} onClick={() => sendTygs()}>Intégrer</button>
              </div>
              <label className="mt-2 block text-xs text-slate-500">…ou, si le lien ne fonctionne pas, enregistrez la page de résultats (Ctrl+S) et déposez le fichier :
                <input type="file" accept=".html,.htm,.csv,.xlsx,.zip" className="ml-2 text-xs" disabled={tygsBusy}
                  onChange={(e) => e.target.files?.[0] && sendTygs(e.target.files[0])} />
              </label>
            </li>
          </ol>
          {msg && <p className="mt-3 text-sm text-violet-800">{msg}</p>}
        </div>
      )}

      {/* Onglets de résultats */}
      {a.results && (
        <div>
          <div className="mb-4 flex flex-wrap gap-1 rounded-xl bg-slate-100 p-1 text-sm font-medium">
            {[["resume", "Résumé"], ["documents", "Documents"], ["figures", "Figures"], ["tableaux", "Tableaux"], ["genomes", "Génomes"], ["s16", "16S"], ["articles", "Articles"], ["fichiers", "Tous les fichiers"], ["journal", "Journal"]].map(([k, l]) => (
              <button key={k} onClick={() => setTab(k)} className={`rounded-lg px-4 py-2 ${tab === k ? "bg-white text-teal-800 shadow-sm" : "text-slate-600 hover:text-slate-900"}`}>{l}</button>
            ))}
          </div>

          {tab === "resume" && (
            <div className="space-y-4">
              <div className="grid grid-cols-2 gap-3 sm:grid-cols-4">
                {[
                  ["Génomes analysés", a.results.genomes?.length ?? 0],
                  ["Paires candidates", a.results.paires?.length ?? 0],
                  ["Références", a.results.n_articles ?? 0],
                  ["dDDH TYGS", a.results.tygs_ok ? "intégrée" : "en attente"],
                ].map(([k, v]) => (
                  <div key={String(k)} className="card px-4 py-4">
                    <div className="text-xs uppercase tracking-wide text-slate-500">{k}</div>
                    <div className="mt-1 text-2xl font-bold text-slate-900">{v}</div>
                  </div>
                ))}
              </div>
              {(a.results.coherence ?? []).length > 0 && <EvidencePanel items={a.results.coherence!} qc={a.results.qc} />}
              {(a.results.qc ?? []).length > 0 && <QcSummary qc={a.results.qc!} />}
              {(a.results.interpretation ?? []).length > 0 ? (
                <div className="grid gap-3 md:grid-cols-2">
                  {a.results.interpretation!.map((r, i) => <Verdict key={i} r={r} />)}
                </div>
              ) : (
                <div className="card p-6 text-sm text-slate-600">Aucune paire d&apos;espèces ne dépasse les seuils de délimitation (ANI/AAI ≥ 95 %).</div>
              )}
              {figs.find((f) => f.name.startsWith("Fig2")) && (
                <div className="card p-4">
                  {expl["Fig2_Heatmap_ANI_AAI"] && (
                    <div className="mb-2 flex justify-end"><ExplainButton onClick={() => setOpen(expl["Fig2_Heatmap_ANI_AAI"])} /></div>
                  )}
                  {/* eslint-disable-next-line @next/next/no-img-element */}
                  <img src={fileUrl(figs.find((f) => f.name.startsWith("Fig2"))!)} alt="Heatmap ANI/AAI" className="mx-auto max-h-[720px]" />
                </div>
              )}
            </div>
          )}

          {tab === "figures" && (
            <div className="grid gap-5">
              {figs.map((f) => {
                const key = f.name.replace(/\.png$/, "");
                const pdf = files.find((x) => x.name === `${key}.pdf`);
                const itol = files.find((x) => x.name === `${key}_pour_iTOL.nwk`);
                const svg = files.find((x) => x.name === `${key}.svg`);
                return (
                  <figure key={f.path} className="card overflow-hidden">
                    <figcaption className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-100 px-5 py-3">
                      <span className="font-semibold">{FIG_TITLES[key] ?? key}</span>
                      <span className="flex flex-wrap items-center gap-2 text-xs">
                        {expl[key] && <ExplainButton onClick={() => setOpen(expl[key])} />}
                        <a className="btn-ghost px-2.5 py-1.5 text-xs" href={fileUrl(f, true)}>PNG</a>
                        {pdf && <a className="btn-ghost px-2.5 py-1.5 text-xs" href={fileUrl(pdf, true)}>PDF</a>}
                        {svg && <a className="btn-ghost px-2.5 py-1.5 text-xs" href={fileUrl(svg, true)} title="Modifiable dans Inkscape">SVG (Inkscape)</a>}
                        {itol && <a className="btn-ghost px-2.5 py-1.5 text-xs" href={fileUrl(itol, true)}>Newick (iTOL)</a>}
                      </span>
                    </figcaption>
                    {/* eslint-disable-next-line @next/next/no-img-element */}
                    <img src={fileUrl(f)} alt={key} loading="lazy" className="mx-auto max-h-[900px] p-3" />
                  </figure>
                );
              })}
              {!figs.length && <p className="text-sm text-slate-500">Pas encore de figures.</p>}
            </div>
          )}

          {tab === "tableaux" && (
            <div className="space-y-6">
              {Object.entries(a.results.ogri_tables ?? {}).map(([k, rows]) => (
                <div key={k}>
                  <h3 className="mb-2 font-semibold">{k.replace("_", " ")} — dDDH, ANI et AAI (%)</h3>
                  <Table rows={rows} />
                </div>
              ))}
              <div>
                <h3 className="mb-2 font-semibold">Paires candidates (ANI ou AAI ≥ 95 %)</h3>
                <Table rows={a.results.paires ?? []} />
              </div>
            </div>
          )}

          {tab === "genomes" && <Table rows={a.results.genomes ?? []} max={1000} />}

          {tab === "documents" && (
            <div className="grid gap-3 md:grid-cols-2">
              {docs.map(([title, sub, f]) => (
                <div key={title} className={`card flex items-center justify-between gap-4 p-4 ${f ? "" : "opacity-50"}`}>
                  <div>
                    <div className="font-semibold text-slate-900">{title}</div>
                    <div className="text-xs text-slate-500">{sub}</div>
                  </div>
                  {f ? <a className="btn-primary whitespace-nowrap px-3 py-1.5 text-sm" href={fileUrl(f, true)}>⬇ Télécharger</a>
                    : <span className="text-xs text-slate-400">pas encore</span>}
                </div>
              ))}
            </div>
          )}

          {tab === "s16" && (
            <div className="space-y-4">
              <p className="text-sm text-slate-600">Séquence 16S utilisée pour chaque souche dans les arbres : Sanger (vos souches) en priorité,
                puis séquence déposée dans GenBank ; à défaut, copie extraite du génome (signalée ci-dessous).</p>
              <Table rows={a.results.sources16S ?? []} />
              {(expl["Table_S1_16S"] || pick("02_Sequences_16S_rRNA", /^Table_S1_16S_deposit_vs_genome\.tsv$/)) && (
                <div className="card flex flex-wrap items-center justify-between gap-3 p-4">
                  <div>
                    <div className="font-semibold text-slate-900">Vérification du 16S : séquence déposée contre génome (Table S1)</div>
                    <div className="text-xs text-slate-500">Contrôle que chaque génome appartient bien à la souche annoncée ; les génomes discordants sont écartés.</div>
                  </div>
                  <div className="flex gap-2">
                    {expl["Table_S1_16S"] && <ExplainButton label="Comprendre ce tableau" onClick={() => setOpen(expl["Table_S1_16S"])} />}
                    {pick("02_Sequences_16S_rRNA", /^Table_S1_16S_deposit_vs_genome\.tsv$/) &&
                      <a className="btn-ghost px-3 py-1.5 text-sm" href={fileUrl(pick("02_Sequences_16S_rRNA", /^Table_S1_16S_deposit_vs_genome\.tsv$/)!, true)}>⬇ Tableau</a>}
                  </div>
                </div>
              )}
            </div>
          )}

          {tab === "articles" && (
            <div className="card divide-y divide-slate-100">
              {(a.results.articles ?? []).map((r, i) => {
                const pdf = r.pdf ? files.find((f) => f.folder.startsWith("03_Articles") && f.name === r.pdf) : undefined;
                return (
                  <div key={i} className="flex items-start justify-between gap-4 px-5 py-3 text-sm">
                    <div>
                      <div className="text-slate-800"><Sp text={r.reference} /></div>
                      <div className="mt-0.5 text-xs text-slate-500">{r.reason}</div>
                    </div>
                    <div className="flex shrink-0 gap-2">
                      {pdf && <a className="btn-ghost px-2.5 py-1 text-xs" href={fileUrl(pdf, true)}>PDF</a>}
                      {r.doi && <a className="btn-ghost px-2.5 py-1 text-xs" href={`https://doi.org/${r.doi}`} target="_blank">DOI ↗</a>}
                    </div>
                  </div>
                );
              })}
              {!(a.results.articles ?? []).length && <p className="p-5 text-sm text-slate-500">Aucun article.</p>}
            </div>
          )}

          {tab === "fichiers" && (
            <div className="grid gap-4 md:grid-cols-2">
              <GenomeDownloads genomes={a.results.genomes} />
              {Object.entries(grouped).sort().map(([folder, fs]) => (
                <div key={folder} className="card p-5">
                  <h3 className="mb-2 font-semibold">{FOLDERS[folder] ?? folder}</h3>
                  <ul className="max-h-72 space-y-1 overflow-y-auto text-sm">
                    {fs.map((f) => (
                      <li key={f.path} className="flex items-center justify-between gap-2">
                        <a href={fileUrl(f, true)} className="truncate text-teal-800 hover:underline">{f.name}</a>
                        <span className="shrink-0 text-xs text-slate-400">{f.size > 1e6 ? `${(f.size / 1e6).toFixed(1)} Mo` : `${Math.max(1, Math.round(f.size / 1e3))} ko`}</span>
                      </li>
                    ))}
                  </ul>
                </div>
              ))}
            </div>
          )}

          {tab === "journal" && (
            <pre className="card max-h-[600px] overflow-auto whitespace-pre-wrap p-5 font-mono text-xs text-slate-700">{a.log || "—"}</pre>
          )}
        </div>
      )}

      {!a.results && a.log && (
        <details className="card p-5" open={a.status === "running"}>
          <summary className="cursor-pointer text-sm font-semibold">Journal en direct</summary>
          <pre className="mt-3 max-h-96 overflow-auto whitespace-pre-wrap font-mono text-xs text-slate-600">{a.log.split("\n").slice(-60).join("\n")}</pre>
        </details>
      )}
      <ExplainModal e={open} onClose={() => setOpen(null)} />
    </div>
  );
}
