import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";

export async function POST(_: Request, { params }: { params: Promise<{ id: string }> }) {
  const { id } = await params;
  const s = db();
  const { data } = await s.from("taxo_analyses").select("tygs_url,tygs_file,results").eq("id", id).single();
  // si l'échec a eu lieu pendant l'intégration TYGS, on ne refait que cette partie
  const status = (data?.tygs_url || data?.tygs_file) && data?.results ? "tygs_queued" : "queued";
  const { error } = await s.from("taxo_analyses")
    .update({ status, error: null, step: null, steps_done: status === "queued" ? [] : undefined, log: "" })
    .eq("id", id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
