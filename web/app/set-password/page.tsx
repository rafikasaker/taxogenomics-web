"use client";
import { useState } from "react";

export default function SetPassword() {
  const [pw, setPw] = useState("");
  const [pw2, setPw2] = useState("");
  const [err, setErr] = useState("");
  const [busy, setBusy] = useState(false);
  async function submit(e: React.FormEvent) {
    e.preventDefault();
    if (pw !== pw2) return setErr("Les deux mots de passe ne sont pas identiques.");
    setBusy(true);
    setErr("");
    const r = await fetch("/api/auth/password", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ password: pw }) });
    setBusy(false);
    if (r.ok) window.location.href = "/";
    else setErr((await r.json().catch(() => ({}))).error ?? "Enregistrement impossible.");
  }
  return (
    <div className="mx-auto mt-16 max-w-sm">
      <div className="card p-8">
        <h1 className="font-serif text-2xl font-semibold text-slate-900">Choisir votre mot de passe</h1>
        <p className="mt-1 text-sm text-slate-500">8 caractères minimum. Vous vous connecterez ensuite avec votre e-mail et ce mot de passe.</p>
        <form onSubmit={submit} className="mt-6 space-y-4">
          <div>
            <label className="label" htmlFor="pw">Mot de passe</label>
            <input id="pw" type="password" autoComplete="new-password" className="input" value={pw} onChange={(e) => setPw(e.target.value)} autoFocus />
          </div>
          <div>
            <label className="label" htmlFor="pw2">Confirmer</label>
            <input id="pw2" type="password" autoComplete="new-password" className="input" value={pw2} onChange={(e) => setPw2(e.target.value)} />
          </div>
          {err && <p className="text-sm text-rose-600">{err}</p>}
          <button className="btn-primary w-full" disabled={busy || pw.length < 8 || !pw2}>{busy ? "…" : "Enregistrer"}</button>
        </form>
      </div>
    </div>
  );
}
