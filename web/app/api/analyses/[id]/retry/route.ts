import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { currentUser, ownedAnalysis, unauthorized } from "@/lib/auth";

export async function POST(_: Request, { params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { id } = await params;
  const data = (await ownedAnalysis(id, user, "tygs_url,tygs_file,results")) as
    | { tygs_url?: string; tygs_file?: string; results?: unknown }
    | null;
  if (!data) return NextResponse.json({ error: "introuvable" }, { status: 404 });
  // si l'échec a eu lieu pendant l'intégration TYGS, on ne refait que cette partie
  const status = (data.tygs_url || data.tygs_file) && data.results ? "tygs_queued" : "queued";
  const { error } = await db().from("taxo_analyses")
    .update({ status, started_at: new Date().toISOString(), finished_at: null, error: null, step: null, steps_done: status === "queued" ? [] : undefined, log: "" })
    .eq("id", id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
