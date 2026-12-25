import type { Coherence, QcRow } from "@/lib/steps";

const VERDICT: Record<string, [string, string]> = {
  member: ["Même espèce qu'une espèce décrite", "bg-sky-900"],
  novel_species: ["Espèce nouvelle", "bg-teal-900"],
  novel_genus: ["Genre nouveau probable", "bg-teal-950"],
  inconclusive: ["Indices contradictoires", "bg-amber-900"],
};

const READ: Record<string, [string, string]> = {
  same: ["même espèce", "bg-sky-50 text-sky-800 ring-sky-200"],
  "same?": ["même espèce possible", "bg-sky-50 text-sky-800 ring-sky-200"],
  grey: ["zone grise", "bg-amber-50 text-amber-800 ring-amber-200"],
  distinct: ["espèce distincte", "bg-emerald-50 text-emerald-800 ring-emerald-200"],
  "distinct?": ["genre distinct suggéré", "bg-indigo-50 text-indigo-800 ring-indigo-200"],
  pending: ["en attente", "bg-slate-100 text-slate-600 ring-slate-200"],
};

function Chip({ k, level }: { k: string; level: "species" | "genus" }) {
  if (!k) return null;
  const [label, tone] = k === "same" && level === "genus" ? ["même genre", "bg-sky-50 text-sky-800 ring-sky-200"] : READ[k] ?? [k, "bg-slate-100 text-slate-600 ring-slate-200"];
  return <span className={`inline-block rounded-full px-2.5 py-0.5 text-xs font-semibold ring-1 ${tone}`}>{label}</span>;
}

export default function EvidencePanel({ items, qc }: { items: Coherence[]; qc?: QcRow[] }) {
  return (
    <div className="space-y-5">
      {items.map((E) => {
        const [title, bg] = VERDICT[E.verdict.code] ?? [E.verdict.text, "bg-slate-800"];
        const q = (qc ?? []).find((r) => r.id === E.id);
        return (
          <div key={E.id} className="space-y-3">
            <div className={`rounded-2xl ${bg} px-6 py-5 text-white`}>
              <div className="text-xs uppercase tracking-wider text-teal-100/80">Verdict provisoire · {E.label}</div>
              <div className="mt-1 font-serif text-2xl font-semibold">{title}</div>
              <div className="mt-1 text-sm text-white/80">
                Espèce décrite la plus proche : {E.closest_label}. {E.verdict.agree} indice(s) concordant(s) sur {E.verdict.total}
                {E.verdict.pending.length ? ` · en attente : ${E.verdict.pending.join(", ")}` : ""}
              </div>
            </div>
            {E.verdict.conflicts.length > 0 && (
              <div className="rounded-xl bg-rose-50 px-4 py-3 text-sm text-rose-800 ring-1 ring-rose-200">
                {E.verdict.conflicts.map((c, i) => <div key={i}>⚠ {c}</div>)}
              </div>
            )}
            <div className="card overflow-x-auto">
              <table className="w-full min-w-[640px] text-sm">
                <thead className="bg-slate-50 text-left text-xs uppercase tracking-wide text-slate-500">
                  <tr><th className="px-4 py-2.5">Indice</th><th className="px-4 py-2.5">Valeur</th><th className="px-4 py-2.5">Seuil</th><th className="px-4 py-2.5">Lecture</th></tr>
                </thead>
                <tbody className="divide-y divide-slate-100">
                  {E.evidence.map((e) => (
                    <tr key={e.key} className="align-top">
                      <td className="px-4 py-2.5 font-medium text-slate-900">{e.indicator}</td>
                      <td className="px-4 py-2.5 tabular-nums">{e.shown}</td>
                      <td className="px-4 py-2.5 text-slate-500">{e.threshold}</td>
                      <td className="px-4 py-2.5">
                        <div className="flex flex-wrap gap-1.5"><Chip k={e.species} level="species" /><Chip k={e.genus} level="genus" /></div>
                        {e.note && <div className="mt-1 text-xs text-slate-500">{e.note}</div>}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
            {q && (
              <div className="flex flex-wrap gap-2 text-xs">
                <span className="rounded-full bg-slate-100 px-2.5 py-1">{(q.size_bp / 1e6).toFixed(2)} Mb</span>
                <span className="rounded-full bg-slate-100 px-2.5 py-1">{q.contigs} contigs</span>
                <span className="rounded-full bg-slate-100 px-2.5 py-1">N50 {Math.round(q.n50 / 1000)} kb</span>
                <span className="rounded-full bg-slate-100 px-2.5 py-1">G+C {q.gc} %</span>
                {q.completeness != null && <span className="rounded-full bg-slate-100 px-2.5 py-1">complétude {q.completeness} % · contamination {q.contamination} % ({q.qc_method})</span>}
              </div>
            )}
          </div>
        );
      })}
    </div>
  );
}

export function QcSummary({ qc }: { qc: QcRow[] }) {
  const bad = qc.filter((r) => r.status === "problem");
  const warn = qc.filter((r) => r.status === "warning");
  if (!bad.length && !warn.length) return null;
  return (
    <div className="card p-4 text-sm">
      <div className="font-semibold text-slate-900">Qualité des génomes : {bad.length} problème(s), {warn.length} à surveiller</div>
      <ul className="mt-2 space-y-1 text-slate-600">
        {bad.map((r) => <li key={r.id}><b className="text-rose-700">{r.label}</b> : {r.issues}</li>)}
        {warn.map((r) => <li key={r.id}><b className="text-amber-700">{r.label}</b> : {r.warnings}</li>)}
      </ul>
    </div>
  );
}
