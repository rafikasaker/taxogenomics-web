import Link from "next/link";
import { db } from "@/lib/supabase";
import StatusBadge from "@/components/StatusBadge";
import { parseLpsn, type Analysis } from "@/lib/steps";
import { currentUser } from "@/lib/auth";
import { redirect } from "next/navigation";

export const dynamic = "force-dynamic";

function fmt(d: string) {
  return new Date(d).toLocaleString("fr-FR", { day: "numeric", month: "short", year: "numeric", hour: "2-digit", minute: "2-digit", timeZone: "Europe/Paris" });
}

export default async function Home({ searchParams }: { searchParams: Promise<{ tout?: string }> }) {
  const user = await currentUser();
  if (!user) redirect("/login");
  const showAll = user.isAdmin && (await searchParams).tout === "1";
  let q = db()
    .from("taxo_analyses")
    .select("id,created_at,started_at,finished_at,title,lpsn_url,status,step,results->paires,results->interpretation,user_genomes,user_email")
    .order("created_at", { ascending: false })
    .limit(200);
  if (!showAll) q = q.eq("user_id", user.id);
  const { data, error } = await q;
  const last = (r: { created_at: string; started_at?: string | null }) =>
    r.started_at && r.started_at > r.created_at ? r.started_at : r.created_at;
  // tri par dernière exécution : une analyse relancée remonte en tête de liste
  const rows = ((data ?? []) as unknown as (Analysis & { paires?: unknown[]; interpretation?: unknown[]; user_email?: string | null })[])
    .sort((x, y) => (last(x) < last(y) ? 1 : -1));
  const relaunched = (r: { created_at: string; started_at?: string | null }) =>
    !!r.started_at && new Date(r.started_at).getTime() - new Date(r.created_at).getTime() > 5 * 60 * 1000;
  return (
    <div>
      <section className="mb-8 overflow-hidden rounded-3xl bg-gradient-to-br from-teal-800 via-teal-700 to-cyan-700 px-8 py-10 text-white shadow-lg">
        <h1 className="font-serif text-3xl font-semibold sm:text-4xl">Du lien LPSN au manuscrit IJSEM</h1>
        <p className="mt-3 max-w-2xl text-teal-50">
          Génomes des souches types, 16S, ANI/AAI, dDDH (TYGS), arbres ML/NJ/MP et core génome, tableaux et brouillon
          d&apos;article : collez un lien, ajoutez vos génomes si besoin, et suivez l&apos;analyse ici.
        </p>
        <Link href="/new" className="mt-6 inline-flex rounded-xl bg-white px-5 py-3 text-sm font-semibold text-teal-800 shadow hover:bg-teal-50">
          Lancer une nouvelle analyse →
        </Link>
      </section>

      <div className="mb-3 flex items-center justify-between">
        <h2 className="text-sm font-semibold uppercase tracking-wide text-slate-500">{showAll ? "Toutes les analyses" : "Mes analyses"}</h2>
        {user.isAdmin && (
          <Link href={showAll ? "/" : "/?tout=1"} className="text-xs font-medium text-teal-700 hover:underline">
            {showAll ? "Voir seulement les miennes" : "Voir les analyses de tous les utilisateurs"}
          </Link>
        )}
      </div>
      {error && <p className="card p-5 text-sm text-rose-700">Base de données inaccessible : {error.message}</p>}
      {!error && rows.length === 0 && (
        <div className="card p-10 text-center text-slate-500">Aucune analyse pour l&apos;instant.</div>
      )}
      <ul className="grid gap-3">
        {rows.map((r) => {
          const p = parseLpsn(r.lpsn_url);
          const n = (r.paires as unknown[] | undefined)?.length ?? 0;
          return (
            <li key={r.id}>
              <Link href={`/a/${r.id}`} className="card flex flex-wrap items-center justify-between gap-3 p-5 transition hover:ring-teal-400">
                <div className="min-w-0">
                  <div className="flex items-center gap-2">
                    <span className="rounded-md bg-slate-100 px-2 py-0.5 text-xs font-medium text-slate-600">{p?.rank}</span>
                    <span className="truncate font-semibold text-slate-900"><i>{p?.name ?? r.title}</i></span>
                    {r.user_genomes?.length > 0 && (
                      <span className="text-xs text-slate-500">+ {r.user_genomes.length} génome(s) personnel(s)</span>
                    )}
                  </div>
                  <div className="mt-1 text-xs text-slate-500">
                    {relaunched(r) ? <>Relancée le {fmt(r.started_at!)} <span className="text-slate-400">· créée le {fmt(r.created_at)}</span></> : fmt(r.created_at)}
                    {showAll && <span className="ml-2 text-slate-400">· {r.user_email ?? "ancienne analyse (sans propriétaire)"}</span>}
                  </div>
                </div>
                <div className="flex items-center gap-3">
                  {r.status !== "queued" && r.status !== "running" && n > 0 && (
                    <span className="text-xs font-medium text-teal-700">{n} paire(s) candidate(s)</span>
                  )}
                  <StatusBadge status={r.status} />
                </div>
              </Link>
            </li>
          );
        })}
      </ul>
    </div>
  );
}
