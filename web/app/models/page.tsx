"use client";
import { useEffect, useState } from "react";
import { uploadFile } from "@/lib/upload";

type Model = { id: string; title: string; kind: string; file_name: string; size: number | null; created_at: string };

const KINDS: [string, string][] = [
  ["any", "Tout type d'étude"],
  ["novel", "Nouveau taxon (sp. nov., gen. nov.)"],
  ["reclassification", "Reclassification"],
  ["comparative", "Étude comparative"],
];

export default function ModelsPage() {
  const [models, setModels] = useState<Model[]>([]);
  const [setup, setSetup] = useState(false);
  const [loading, setLoading] = useState(true);
  const [file, setFile] = useState<File | null>(null);
  const [title, setTitle] = useState("");
  const [kind, setKind] = useState("any");
  const [busy, setBusy] = useState(false);
  const [progress, setProgress] = useState(0);
  const [err, setErr] = useState("");

  async function load() {
    setLoading(true);
    const r = await fetch("/api/models", { cache: "no-store" });
    const j = await r.json();
    setModels(j.models ?? []);
    setSetup(!!j.setup);
    setLoading(false);
  }
  useEffect(() => { load(); }, []);

  async function add(e: React.FormEvent) {
    e.preventDefault();
    if (!file) return;
    setBusy(true);
    setErr("");
    try {
      const up = await uploadFile(file, "model", setProgress);
      const r = await fetch("/api/models", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ path: up.path, name: up.name, size: up.size, title: title.trim() || file.name.replace(/\.pdf$/i, ""), kind }),
      });
      if (!r.ok) throw new Error((await r.json()).error ?? "Ajout impossible");
      setFile(null);
      setTitle("");
      setKind("any");
      setProgress(0);
      await load();
    } catch (e2) {
      setErr(e2 instanceof Error ? e2.message : String(e2));
    } finally {
      setBusy(false);
    }
  }

  async function patch(id: string, body: Partial<Model>) {
    await fetch(`/api/models/${id}`, { method: "PATCH", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
    await load();
  }

  async function remove(m: Model) {
    if (!confirm(`Retirer « ${m.title} » de vos articles modèles ?`)) return;
    await fetch(`/api/models/${m.id}`, { method: "DELETE" });
    await load();
  }

  return (
    <div className="space-y-6">
      <div>
        <h1 className="font-serif text-3xl font-semibold text-slate-900">Articles modèles</h1>
        <p className="mt-2 max-w-3xl text-sm text-slate-600">
          Déposez ici les articles (PDF) qui vous servent de modèle de rédaction. Lors d&apos;une nouvelle analyse, vous choisissez
          l&apos;un d&apos;eux : le manuscrit reprend <b>ses titres de sections et leur présentation</b> (par exemple « METHODS »,
          « Taxonomic conclusions », « Funding information »). Tous vos articles modèles servent aussi au <b>contrôle de similarité</b> :
          le manuscrit généré est comparé à eux, et les passages trop proches sont signalés. Ces articles ne sont visibles que par vous.
        </p>
      </div>

      {setup && (
        <div className="rounded-xl bg-amber-50 px-4 py-3 text-sm text-amber-900 ring-1 ring-amber-200">
          Cet onglet doit d&apos;abord être activé : exécuter le fichier <code>supabase/migration_articles_modeles.sql</code> dans
          Supabase (SQL Editor &gt; New query &gt; coller &gt; Run), une seule fois.
        </div>
      )}

      <form onSubmit={add} className="card grid gap-4 p-6 sm:grid-cols-2">
        <div className="sm:col-span-2">
          <label className="label">Article (PDF)</label>
          <input type="file" accept=".pdf,application/pdf" className="input" disabled={busy}
            onChange={(e) => { const f = e.target.files?.[0] ?? null; setFile(f); if (f && !title) setTitle(f.name.replace(/\.pdf$/i, "").replace(/[_-]+/g, " ")); }} />
        </div>
        <div>
          <label className="label">Titre affiché</label>
          <input className="input" value={title} onChange={(e) => setTitle(e.target.value)} placeholder="ex. Arthrobacter — IJSEM 2026 (reclassification)" />
        </div>
        <div>
          <label className="label">Type d&apos;étude</label>
          <select className="input" value={kind} onChange={(e) => setKind(e.target.value)}>
            {KINDS.map(([v, l]) => <option key={v} value={v}>{l}</option>)}
          </select>
        </div>
        <div className="flex items-center gap-3 sm:col-span-2">
          <button className="btn-primary" disabled={!file || busy || setup}>{busy ? "Envoi…" : "Ajouter cet article"}</button>
          {busy && progress > 0 && (
            <span className="w-40 overflow-hidden rounded-full bg-slate-100"><span className="block h-1.5 bg-teal-600" style={{ width: `${Math.round(progress * 100)}%` }} /></span>
          )}
          {err && <span className="text-sm text-rose-600">{err}</span>}
        </div>
      </form>

      <section className="card p-6">
        <h2 className="text-lg font-semibold">Mes articles modèles {models.length > 0 && <span className="text-sm font-normal text-slate-400">({models.length})</span>}</h2>
        {loading ? (
          <p className="mt-3 text-sm text-slate-400">Chargement…</p>
        ) : models.length === 0 ? (
          <p className="mt-3 text-sm text-slate-500">Aucun article pour l&apos;instant. Sans modèle, le manuscrit suit la structure IJSEM par défaut.</p>
        ) : (
          <ul className="mt-3 divide-y divide-slate-100">
            {models.map((m) => (
              <li key={m.id} className="flex flex-wrap items-center gap-3 py-3 text-sm">
                <span className="text-xl">📄</span>
                <input className="input min-w-64 flex-1" defaultValue={m.title}
                  onBlur={(e) => e.target.value.trim() && e.target.value !== m.title && patch(m.id, { title: e.target.value })} />
                <select className="input w-auto" value={m.kind} onChange={(e) => patch(m.id, { kind: e.target.value })}>
                  {KINDS.map(([v, l]) => <option key={v} value={v}>{l}</option>)}
                </select>
                <span className="text-xs text-slate-400">{m.size ? `${(m.size / 1e6).toFixed(1)} Mo · ` : ""}{new Date(m.created_at).toLocaleDateString("fr-FR")}</span>
                <button type="button" className="text-slate-400 hover:text-rose-600" title="Retirer" onClick={() => remove(m)}>✕</button>
              </li>
            ))}
          </ul>
        )}
      </section>
    </div>
  );
}
