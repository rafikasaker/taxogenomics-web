"use client";
import { Suspense, useState } from "react";
import { useSearchParams } from "next/navigation";

function Confirm() {
  const sp = useSearchParams();
  const token_hash = sp.get("token_hash") ?? "";
  const type = sp.get("type") === "recovery" ? "recovery" : "invite";
  const [err, setErr] = useState("");
  const [busy, setBusy] = useState(false);
  async function go() {
    setBusy(true);
    setErr("");
    const r = await fetch("/api/auth/confirm", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ token_hash, type }) });
    if (r.ok) window.location.href = "/set-password";
    else {
      setErr((await r.json().catch(() => ({}))).error ?? "Lien invalide.");
      setBusy(false);
    }
  }
  return (
    <div className="mx-auto mt-16 max-w-sm">
      <div className="card p-8">
        <h1 className="font-serif text-2xl font-semibold text-slate-900">
          {type === "invite" ? "Bienvenue sur TAXOGENOMICS" : "Nouveau mot de passe"}
        </h1>
        <p className="mt-2 text-sm text-slate-600">
          {type === "invite"
            ? "Vous avez été invité(e) à utiliser le site. Cliquez ci-dessous pour activer votre compte et choisir votre mot de passe."
            : "Cliquez ci-dessous pour choisir un nouveau mot de passe."}
        </p>
        {!token_hash && <p className="mt-4 text-sm text-rose-600">Lien incomplet : recopiez le lien reçu en entier.</p>}
        {err && <p className="mt-4 text-sm text-rose-600">{err}</p>}
        <button className="btn-primary mt-6 w-full" disabled={busy || !token_hash} onClick={go}>
          {busy ? "…" : type === "invite" ? "Activer mon compte" : "Continuer"}
        </button>
      </div>
    </div>
  );
}

export default function Page() {
  return <Suspense><Confirm /></Suspense>;
}
