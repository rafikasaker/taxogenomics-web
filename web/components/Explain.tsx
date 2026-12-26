"use client";
import { useEffect } from "react";

export type Explanation = { title: string; what?: string[]; how?: string[]; read?: string[]; result?: string[]; check?: string[] };

const SECTIONS: [keyof Explanation, string, string][] = [
  ["what", "Ce que montre la figure", "bg-slate-50 ring-slate-200"],
  ["how", "Comment elle a été obtenue", "bg-slate-50 ring-slate-200"],
  ["read", "Comment la lire", "bg-slate-50 ring-slate-200"],
  ["result", "Ce qu'elle dit pour votre analyse", "bg-teal-50 ring-teal-200"],
  ["check", "Points de vigilance", "bg-amber-50 ring-amber-200"],
];

export function ExplainButton({ onClick, label = "Comprendre cette figure" }: { onClick: () => void; label?: string }) {
  return (
    <button type="button" onClick={onClick}
      className="inline-flex items-center gap-1.5 rounded-lg bg-teal-50 px-2.5 py-1.5 text-xs font-semibold text-teal-800 ring-1 ring-teal-200 hover:bg-teal-100">
      <span className="flex h-4 w-4 items-center justify-center rounded-full bg-teal-700 text-[10px] font-bold text-white">?</span>
      {label}
    </button>
  );
}

export default function ExplainModal({ e, onClose }: { e: Explanation | null; onClose: () => void }) {
  useEffect(() => {
    if (!e) return;
    const k = (ev: KeyboardEvent) => { if (ev.key === "Escape") onClose(); };
    window.addEventListener("keydown", k);
    return () => window.removeEventListener("keydown", k);
  }, [e, onClose]);
  if (!e) return null;
  return (
    <div className="fixed inset-0 z-50 flex items-start justify-center overflow-y-auto bg-slate-900/40 p-4 sm:p-10" onClick={onClose}>
      <div className="w-full max-w-3xl rounded-2xl bg-white shadow-xl" onClick={(ev) => ev.stopPropagation()} role="dialog" aria-modal="true">
        <div className="flex items-start justify-between gap-4 border-b border-slate-100 px-6 py-4">
          <div>
            <div className="text-xs font-semibold uppercase tracking-wide text-teal-700">{/Table|tableau/i.test(e.title) ? "Comprendre ce tableau" : "Comprendre cette figure"}</div>
            <h2 className="mt-0.5 text-lg font-semibold text-slate-900">{e.title}</h2>
          </div>
          <button type="button" onClick={onClose} className="rounded-lg px-2 py-1 text-slate-400 hover:bg-slate-100 hover:text-slate-700" aria-label="Fermer">✕</button>
        </div>
        <div className="space-y-3 px-6 py-5">
          {SECTIONS.map(([k, label, cls]) => {
            const lines = (e[k] as string[] | undefined) ?? [];
            if (!lines.length) return null;
            return (
              <section key={k} className={`rounded-xl p-4 ring-1 ${cls}`}>
                <h3 className="text-sm font-semibold text-slate-800">{label}</h3>
                {lines.length === 1 ? (
                  <p className="mt-1.5 text-sm leading-relaxed text-slate-700">{lines[0]}</p>
                ) : (
                  <ul className="mt-1.5 list-disc space-y-1 pl-5 text-sm leading-relaxed text-slate-700">
                    {lines.map((l, i) => <li key={i}>{l}</li>)}
                  </ul>
                )}
              </section>
            );
          })}
          <p className="text-xs text-slate-400">Texte produit automatiquement à partir des résultats de cette analyse, avec des règles fixes (pas d&apos;IA). Les mêmes explications sont dans « Guide de lecture (Word) ».</p>
        </div>
      </div>
    </div>
  );
}
