import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { currentUser, ownedAnalysis, unauthorized } from "@/lib/auth";

// Relance partielle : seulement les analyses choisies, à partir des résultats déjà calculés.
const STEPS = ["rrna16s", "ani", "pocp", "trees16s", "coretree", "gtdbtk", "chemotax", "antismash", "osmo", "cazy", "figures"];
// réglages qui peuvent être changés pour la relance
const OPTION_KEYS = [
  "tree16_ml_app", "tree16_ml_model", "tree16_support", "tree16_nj_app", "tree16_nj_method", "tree16_nj_model", "tree16_mp_app",
  "heatmap_pair", "distribution_metrics", "heatmap_decimals", "aai_tool", "caai", "exclude_genomes", "exclude_16S_mismatch",
  "exclude_16S_identity_min", "antismash", "osmoadaptation", "gtdbtk", "cazymes", "journal", "study_type",
];

export async function POST(req: Request, { params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { id } = await params;
  const a = (await ownedAnalysis(id, user, "status,options,results,user_genomes")) as
    | { status: string; options?: Record<string, unknown>; results?: unknown; user_genomes?: { path: string; name: string }[] }
    | null;
  if (!a) return NextResponse.json({ error: "introuvable" }, { status: 404 });
  if (!a.results || !["done", "waiting_tygs", "error"].includes(a.status))
    return NextResponse.json({ error: "Relance partielle possible seulement sur une analyse terminée (ou en attente de TYGS)." }, { status: 400 });
  const body = await req.json().catch(() => ({}));
  const steps = (Array.isArray(body.steps) ? body.steps : []).filter((s: unknown) => typeof s === "string" && STEPS.includes(s));
  if (!steps.length) return NextResponse.json({ error: "Choisissez au moins une analyse à refaire." }, { status: 400 });
  const patch: Record<string, unknown> = {};
  for (const k of OPTION_KEYS) if (body.options && k in body.options) patch[k] = body.options[k];
  // une analyse complémentaire cochée pour la relance est activée
  if (steps.includes("gtdbtk")) patch.gtdbtk = true;
  if (steps.includes("cazy")) patch.cazymes = true;
  if (steps.includes("antismash")) patch.antismash = true;
  if (steps.includes("osmo")) patch.osmoadaptation = true;
  const options = { ...(a.options ?? {}), ...patch, rerun_steps: steps };
  // fichiers ajoutés à la relance : matrice de référence et annotations de souches de référence (chimiotaxonomie)
  const prefix = `uploads/genomes/${user.id}/`;
  const add = (Array.isArray(body.add_files) ? body.add_files : []).filter((f: { path?: unknown; name?: unknown }) =>
    typeof f?.path === "string" && f.path.startsWith(prefix) && typeof f?.name === "string" && /^REF(MATRIX|ANNOT)__[A-Za-z0-9_]+\.[a-z0-9]+$/.test(f.name));
  let ug = a.user_genomes ?? [];
  if (add.some((f: { name: string }) => f.name.startsWith("REFMATRIX__"))) ug = ug.filter((g) => !g.name.startsWith("REFMATRIX__"));
  ug = [...ug.filter((g) => !add.some((f: { name: string }) => f.name === g.name)), ...add.map((f: { path: string; name: string }) => ({ path: f.path, name: f.name }))];
  if (body.remove_matrix) ug = ug.filter((g) => !g.name.startsWith("REFMATRIX__"));
  const { error } = await db().from("taxo_analyses")
    .update({ status: "tygs_queued", started_at: new Date().toISOString(), finished_at: null, options, error: null, step: null, log: "", user_genomes: ug })
    .eq("id", id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
