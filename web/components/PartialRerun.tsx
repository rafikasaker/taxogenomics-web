"use client";
import { useState } from "react";

// Relance partielle : refaire seulement certaines analyses d'une analyse terminée, avec des réglages modifiés si besoin.
const CHOICES: { key: string; label: string; hint: string }[] = [
  { key: "rrna16s", label: "Vérification du 16S (Table S1)", hint: "16S déposé contre génome, génomes écartés" },
  { key: "trees16s", label: "Arbres 16S (ML, NJ, MP)", hint: "avec les programmes et modèles choisis ci-dessous" },
  { key: "ani", label: "ANI / AAI", hint: "matrices, paires candidates" },
  { key: "pocp", label: "POCPu", hint: "" },
  { key: "coretree", label: "Arbre core génome (EasyCGTree) et cAAI", hint: "" },
  { key: "gtdbtk", label: "Arbre phylogénomique GTDB-Tk", hint: "" },
  { key: "chemotax", label: "Chimiotaxonomie in silico", hint: "" },
  { key: "antismash", label: "antiSMASH", hint: "nouvelle soumission au serveur" },
  { key: "osmo", label: "Osmoadaptation", hint: "" },
  { key: "cazy", label: "CAZymes (run_dbcan)", hint: "" },
  { key: "figures", label: "Seulement figures, tableaux et manuscrit", hint: "heatmap, histogramme, rédaction" },
];

export default function PartialRerun({ id, options, onDone }: { id: string; options: Record<string, any>; onDone: () => void }) {
  const [open, setOpen] = useState(false);
  const [steps, setSteps] = useState<string[]>([]);
  const [o, setO] = useState<Record<string, any>>({
    tree16_ml_app: options.tree16_ml_app ?? "iqtree", tree16_ml_model: options.tree16_ml_model ?? "auto",
    tree16_support: options.tree16_support ?? "ufboot", tree16_nj_app: options.tree16_nj_app ?? "rapidnj",
    tree16_nj_method: options.tree16_nj_method ?? "nj", tree16_nj_model: options.tree16_nj_model ?? "kimura",
    tree16_mp_app: options.tree16_mp_app ?? "mpboot",
    heatmap_pair: options.heatmap_pair ?? ["ANI", "AAI"], distribution_metrics: options.distribution_metrics ?? [],
    aai_tool: options.aai_tool ?? "fastaai", caai: options.caai ?? true,
    exclude_genomes: (options.exclude_genomes ?? []).join("\n"),
  });
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState("");
  const set = (k: string, v: any) => setO((x) => ({ ...x, [k]: v }));
  const toggle = (k: string) => setSteps((s) => (s.includes(k) ? s.filter((x) => x !== k) : [...s, k]));
  const sel = (k: string, opts: [string, string][], label: string) => (
    <label className="text-xs text-slate-600">{label}
      <select className="input mt-1" value={o[k]} onChange={(e) => set(k, e.target.value)}>
        {opts.map(([v, t]) => <option key={v} value={v}>{t}</option>)}
      </select>
    </label>
  );

  async function submit() {
    setBusy(true); setErr("");
    try {
      const options = { ...o, exclude_genomes: String(o.exclude_genomes).split(/[\n;,]+/).map((s) => s.trim()).filter(Boolean) };
      const r = await fetch(`/api/analyses/${id}/rerun`, { method: "POST", headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ steps, options }) });
      const js = await r.json().catch(() => ({}));
      if (!r.ok) throw new Error(js.error ?? "Erreur");
      onDone();
    } catch (e: any) { setErr(e.message); } finally { setBusy(false); }
  }

  if (!open) return <button className="btn-ghost" title="Refaire seulement une ou plusieurs analyses" onClick={() => setOpen(true)}>↻ Relancer une partie</button>;
  const has = (k: string) => steps.includes(k);
  return (
    <div className="fixed inset-0 z-50 flex items-start justify-center overflow-y-auto bg-slate-900/40 p-4" onClick={() => setOpen(false)}>
      <div className="card mt-10 w-full max-w-3xl space-y-4 p-6" onClick={(e) => e.stopPropagation()}>
        <div className="flex items-start justify-between gap-4">
          <div>
            <h2 className="text-lg font-semibold">Relancer une partie de l&apos;analyse</h2>
            <p className="text-sm text-slate-500">Seules les analyses cochées sont refaites, à partir des résultats déjà calculés ; les figures,
              les tableaux et le manuscrit sont ensuite mis à jour. Les génomes sont retéléchargés si besoin (quelques minutes).</p>
          </div>
          <button className="text-slate-400 hover:text-slate-700" onClick={() => setOpen(false)}>✕</button>
        </div>
        <div className="grid gap-2 sm:grid-cols-2">
          {CHOICES.map((c) => (
            <label key={c.key} className="flex items-start gap-2 rounded-lg p-2 text-sm ring-1 ring-slate-200">
              <input type="checkbox" className="mt-0.5" checked={has(c.key)} onChange={() => toggle(c.key)} />
              <span><b>{c.label}</b>{c.hint && <span className="block text-xs text-slate-500">{c.hint}</span>}</span>
            </label>
          ))}
        </div>
        {has("trees16s") && (
          <div className="rounded-xl bg-slate-50 p-3 ring-1 ring-slate-200">
            <div className="mb-2 text-sm font-semibold">Arbres 16S</div>
            <div className="grid gap-2 sm:grid-cols-4">
              {sel("tree16_ml_app", [["iqtree", "IQ-TREE"], ["raxml", "RAxML-NG"], ["fasttree", "FastTree"]], "Programme ML")}
              {sel("tree16_ml_model", [["auto", "Automatique (ModelFinder)"], ["GTR+F+I+G4", "GTR+I+G"], ["GTR+F+G4", "GTR+G"], ["TN93+F+G4", "TN93+G"], ["HKY+F+G4", "HKY+G"], ["K2P+G4", "K2P+G"], ["JC", "Jukes–Cantor"]], "Modèle ML")}
              {sel("tree16_support", [["ufboot", "UFBoot2 + SH-aLRT"], ["bootstrap", "Bootstrap standard"]], "Supports ML (IQ-TREE)")}
              {sel("tree16_mp_app", [["mpboot", "MPBoot"], ["phylip", "PHYLIP DNAPARS"]], "Programme MP")}
              {sel("tree16_nj_app", [["rapidnj", "RapidNJ"], ["fastme", "FastME"]], "Programme NJ")}
              {sel("tree16_nj_method", [["nj", "Neighbour-joining"], ["bionj", "BIONJ (FastME)"]], "Algorithme NJ")}
              {sel("tree16_nj_model", [["kimura", "Kimura 2-P"], ["jc", "Jukes–Cantor"], ["tn93", "Tamura–Nei"], ["f84", "F84"], ["logdet", "LogDet"], ["p", "distance p"]], "Distance NJ")}
            </div>
          </div>
        )}
        {has("rrna16s") && (
          <div className="rounded-xl bg-slate-50 p-3 ring-1 ring-slate-200">
            <div className="mb-1 text-sm font-semibold">Génomes à écarter</div>
            <textarea className="input min-h-[60px]" placeholder="Un par ligne : nom d'espèce ou numéro GCA" value={o.exclude_genomes}
              onChange={(e) => set("exclude_genomes", e.target.value)} />
            <p className="hint mt-1">Les génomes écartés à la main ne sont retirés que si « ANI / AAI » est aussi refait.</p>
          </div>
        )}
        {(has("ani") || has("figures") || has("coretree")) && (
          <div className="rounded-xl bg-slate-50 p-3 ring-1 ring-slate-200">
            <div className="mb-2 text-sm font-semibold">Indices et figures</div>
            <div className="grid gap-2 sm:grid-cols-3">
              {has("ani") && sel("aai_tool", [["fastaai", "AAI : FastAAI"], ["exact", "AAI exacte (toutes les paires)"]], "Calcul de l'AAI")}
              <label className="text-xs text-slate-600">Heatmap, triangle supérieur
                <select className="input mt-1" value={o.heatmap_pair[0]} onChange={(e) => set("heatmap_pair", [e.target.value, o.heatmap_pair[1]])}>
                  {["ANI", "AAI", "cAAI", "POCP"].map((m) => <option key={m} value={m}>{m === "POCP" ? "POCPu" : m}</option>)}
                </select>
              </label>
              <label className="text-xs text-slate-600">Heatmap, triangle inférieur
                <select className="input mt-1" value={o.heatmap_pair[1]} onChange={(e) => set("heatmap_pair", [o.heatmap_pair[0], e.target.value])}>
                  {["ANI", "AAI", "cAAI", "POCP"].map((m) => <option key={m} value={m}>{m === "POCP" ? "POCPu" : m}</option>)}
                </select>
              </label>
            </div>
            <div className="mt-2 flex flex-wrap gap-4 text-sm">
              <span className="text-xs text-slate-600">Histogramme :</span>
              {["ANI", "AAI", "cAAI", "POCP"].map((m) => (
                <label key={m} className="flex items-center gap-1.5">
                  <input type="checkbox" checked={o.distribution_metrics.includes(m)}
                    onChange={(e) => set("distribution_metrics", e.target.checked ? [...o.distribution_metrics, m] : o.distribution_metrics.filter((x: string) => x !== m))} />
                  {m === "POCP" ? "POCPu" : m}
                </label>
              ))}
              <label className="flex items-center gap-1.5"><input type="checkbox" checked={o.caai} onChange={(e) => set("caai", e.target.checked)} /> cAAI</label>
            </div>
            <p className="hint mt-1">POCPu dans la heatmap ou l&apos;histogramme : cochez aussi « POCPu ».</p>
          </div>
        )}
        {err && <p className="rounded-lg bg-rose-50 px-3 py-2 text-sm text-rose-800">{err}</p>}
        <div className="flex justify-end gap-2">
          <button className="btn-ghost" onClick={() => setOpen(false)}>Annuler</button>
          <button className="btn-primary" disabled={busy || !steps.length} onClick={submit}>{busy ? "Envoi…" : `Relancer ${steps.length || ""} analyse(s)`}</button>
        </div>
      </div>
    </div>
  );
}
