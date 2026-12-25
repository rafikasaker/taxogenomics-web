"use client";
import { useState } from "react";

export default function Login() {
  const [email, setEmail] = useState("");
  const [pw, setPw] = useState("");
  const [err, setErr] = useState("");
  const [busy, setBusy] = useState(false);
  async function submit(e: React.FormEvent) {
    e.preventDefault();
    setBusy(true);
    setErr("");
    const r = await fetch("/api/login", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ email, password: pw }) });
    setBusy(false);
    if (r.ok) window.location.href = "/";
    else setErr((await r.json().catch(() => ({}))).error ?? "Connexion impossible.");
  }
  return (
    <div className="mx-auto mt-16 max-w-sm">
      <div className="card p-8">
        <h1 className="font-serif text-2xl font-semibold text-slate-900">Connexion</h1>
        <p className="mt-1 text-sm text-slate-500">Espace de réévaluation taxogénomique.</p>
        <form onSubmit={submit} className="mt-6 space-y-4">
          <div>
            <label className="label" htmlFor="email">E-mail</label>
            <input id="email" type="email" autoComplete="username" className="input" value={email} onChange={(e) => setEmail(e.target.value)} autoFocus />
          </div>
          <div>
            <label className="label" htmlFor="pw">Mot de passe</label>
            <input id="pw" type="password" autoComplete="current-password" className="input" value={pw} onChange={(e) => setPw(e.target.value)} />
          </div>
          {err && <p className="text-sm text-rose-600">{err}</p>}
          <button className="btn-primary w-full" disabled={busy || !email || !pw}>{busy ? "…" : "Se connecter"}</button>
        </form>
        <p className="mt-5 text-xs text-slate-500">
          Pas de compte, ou mot de passe oublié ? L&apos;accès se fait sur invitation : demandez un lien à l&apos;administratrice du site.
        </p>
      </div>
    </div>
  );
}
