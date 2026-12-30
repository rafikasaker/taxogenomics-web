import { NextResponse } from "next/server";
import { db, BUCKET } from "@/lib/supabase";
import { currentUser, ownedAnalysis, unauthorized } from "@/lib/auth";

export async function POST(_: Request, { params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { id } = await params;
  const data = (await ownedAnalysis(id, user, "tygs_url,tygs_file,results,options")) as
    | { tygs_url?: string; tygs_file?: string; results?: unknown; options?: Record<string, unknown> }
    | null;
  if (!data) return NextResponse.json({ error: "introuvable" }, { status: 404 });
  // l'état enregistré de l'analyse (state.zip) est indispensable pour ne refaire qu'une partie ; s'il manque
  // (analyses lancées avant la v1.18.1), « Relancer » refait toute l'analyse (D-88)
  const { data: files } = await db().storage.from(BUCKET).list(`results/${id}`, { search: "state.zip" });
  const hasState = (files ?? []).some((f) => f.name === "state.zip");
  const status = (data.tygs_url || data.tygs_file) && data.results && hasState ? "tygs_queued" : "queued";
  // une relance complète oublie les choix d'une relance partielle précédente
  const { rerun_steps: _r, mode: _m, ...options } = (data.options ?? {}) as Record<string, unknown>;
  void _r; void _m;
  const { error } = await db().from("taxo_analyses")
    .update({ status, options, started_at: new Date().toISOString(), finished_at: null, error: null, step: null,
              steps_done: status === "queued" ? [] : undefined, log: "" })
    .eq("id", id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
