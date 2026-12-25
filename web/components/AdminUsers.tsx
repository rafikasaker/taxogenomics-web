"use client";
import { useCallback, useEffect, useState } from "react";

type U = {
  id: string; email: string; created_at: string; last_sign_in_at: string | null;
  isAdmin: boolean; access: boolean; status: "active" | "invited" | "disabled"; analyses: number;
};

const STATUS: Record<U["status"], [string, string]> = {
  active: ["Actif", "bg-emerald-100 text-emerald-800"],
  invited: ["Invitation envoyée", "bg-amber-100 text-amber-800"],
  disabled: ["Désactivé", "bg-slate-200 text-slate-600"],
};

function fmt(d: string | null) {
  return d ? new Date(d).toLocaleDateString("fr-FR", { day: "numeric", month: "short", year: "numeric", timeZone: "Europe/Paris" }) : "—";
}

function LinkBox({ title, link, onClose }: { title: string; link: string; onClose: () => void }) {
  const [copied, setCopied] = useState(false);
  return (
    <div className="card mt-4 border-l-4 border-l-teal-600 p-5">
      <div className="flex items-start justify-between gap-3">
        <h3 className="font-semibold text-slate-900">{title}</h3>
        <button className="text-xs text-slate-500 hover:underline" onClick={onClose}>Fermer</button>
      </div>
      <p className="mt-1 text-sm text-slate-600">
        Copiez ce lien et envoyez-le à la personne (e-mail, WhatsApp…). Il ne sert qu&apos;une fois et expire après
        le délai réglé dans Supabase (1 h par défaut).
      </p>
      <div className="mt-3 flex flex-col gap-2 sm:flex-row">
        <input readOnly className="input font-mono text-xs" value={link} onFocus={(e) => e.target.select()} />
        <button className="btn-primary whitespace-nowrap" onClick={async () => { await navigator.clipboard.writeText(link); setCopied(true); }}>
          {copied ? "Copié ✓" : "Copier"}
        </button>
      </div>
    </div>
  );
}

export default function AdminUsers({ me }: { me: string }) {
  const [users, setUsers] = useState<U[] | null>(null);
  const [email, setEmail] = useState("");
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState("");
  const [box, setBox] = useState<{ title: string; link: string } | null>(null);

  const load = useCallback(async () => {
    const r = await fetch("/api/admin/users", { cache: "no-store" });
    const j = await r.json();
    if (r.ok) setUsers(j.users);
    else setErr(j.error ?? "Chargement impossible");
  }, []);
  useEffect(() => { load(); }, [load]);

  async function invite(e: React.FormEvent) {
    e.preventDefault();
    setBusy(true); setErr(""); setBox(null);
    const r = await fetch("/api/admin/invite", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ email }) });
    const j = await r.json();
    setBusy(false);
    if (!r.ok) return setErr(j.error ?? "Invitation impossible");
    setBox({ title: `Lien d'invitation pour ${email}`, link: j.link });
    setEmail("");
    load();
  }

  async function act(u: U, action: "reset" | "disable" | "enable") {
    setErr(""); setBox(null);
    const r = await fetch(`/api/admin/users/${u.id}`, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ action }) });
    const j = await r.json();
    if (!r.ok) return setErr(j.error ?? "Action impossible");
    if (action === "reset") setBox({ title: `Lien de mot de passe pour ${u.email}`, link: j.link });
    load();
  }

  return (
    <div>
      <h1 className="font-serif text-3xl font-semibold text-slate-900">Utilisateurs</h1>
      <p className="mt-1 text-sm text-slate-500">Chaque utilisateur ne voit que ses propres analyses. Vous seule voyez celles de tout le monde.</p>

      <form onSubmit={invite} className="card mt-6 p-6">
        <h2 className="text-lg font-semibold">Inviter quelqu&apos;un</h2>
        <div className="mt-3 flex flex-col gap-2 sm:flex-row">
          <input type="email" className="input" placeholder="prenom.nom@universite.fr" value={email} onChange={(e) => setEmail(e.target.value)} />
          <button className="btn-primary whitespace-nowrap" disabled={busy || !email}>{busy ? "…" : "Créer le lien d'invitation"}</button>
        </div>
        <p className="hint">La personne ouvre le lien, clique sur « Activer mon compte » et choisit son mot de passe.</p>
      </form>

      {err && <p className="mt-4 text-sm text-rose-600">{err}</p>}
      {box && <LinkBox title={box.title} link={box.link} onClose={() => setBox(null)} />}

      <div className="card mt-6 overflow-x-auto">
        <table className="w-full text-sm">
          <thead className="bg-slate-50 text-left text-xs uppercase tracking-wide text-slate-500">
            <tr>
              <th className="px-4 py-3">E-mail</th><th className="px-4 py-3">Statut</th><th className="px-4 py-3">Analyses</th>
              <th className="px-4 py-3">Créé le</th><th className="px-4 py-3">Dernière connexion</th><th className="px-4 py-3"></th>
            </tr>
          </thead>
          <tbody className="divide-y divide-slate-100">
            {users === null && <tr><td className="px-4 py-6 text-slate-500" colSpan={6}>Chargement…</td></tr>}
            {users?.map((u) => {
              const [label, tone] = STATUS[u.status];
              return (
                <tr key={u.id} className={u.status === "disabled" ? "opacity-60" : ""}>
                  <td className="px-4 py-3 font-medium text-slate-900">
                    {u.email}
                    {u.isAdmin && <span className="ml-2 rounded bg-teal-100 px-1.5 py-0.5 text-[10px] font-semibold text-teal-800">ADMIN</span>}
                    {!u.access && <span className="ml-2 rounded bg-rose-100 px-1.5 py-0.5 text-[10px] font-semibold text-rose-700">SANS ACCÈS</span>}
                  </td>
                  <td className="px-4 py-3"><span className={`rounded-full px-2 py-0.5 text-xs font-medium ${tone}`}>{label}</span></td>
                  <td className="px-4 py-3">{u.analyses}</td>
                  <td className="px-4 py-3 text-slate-500">{fmt(u.created_at)}</td>
                  <td className="px-4 py-3 text-slate-500">{fmt(u.last_sign_in_at)}</td>
                  <td className="px-4 py-3 text-right whitespace-nowrap">
                    <button className="btn-ghost px-2.5 py-1.5 text-xs" onClick={() => act(u, "reset")}>Lien de mot de passe</button>
                    {u.id !== me && (u.status === "disabled"
                      ? <button className="btn-ghost ml-2 px-2.5 py-1.5 text-xs" onClick={() => act(u, "enable")}>Réactiver</button>
                      : <button className="btn-ghost ml-2 px-2.5 py-1.5 text-xs text-rose-700" onClick={() => act(u, "disable")}>Désactiver</button>)}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
    </div>
  );
}
