import { NextResponse } from "next/server";
import { db, BUCKET } from "@/lib/supabase";
import { currentUser, ownedAnalysis, unauthorized } from "@/lib/auth";

export async function GET(_: Request, { params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { id } = await params;
  const row = await ownedAnalysis(id, user);
  if (!row) return NextResponse.json({ error: "introuvable" }, { status: 404 });
  return NextResponse.json(row);
}

export async function DELETE(_: Request, { params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { id } = await params;
  const row = (await ownedAnalysis(id, user, "results,user_genomes")) as
    | { results?: { files?: { path: string }[] }; user_genomes?: { path: string }[] }
    | null;
  if (!row) return NextResponse.json({ error: "introuvable" }, { status: 404 });
  const s = db();
  const paths: string[] = [
    ...(row.results?.files ?? []).map((f) => f.path),
    ...(row.user_genomes ?? []).map((g) => g.path),
    `results/${id}/state.zip`,
  ];
  for (let i = 0; i < paths.length; i += 100) await s.storage.from(BUCKET).remove(paths.slice(i, i + 100));
  const { error } = await s.from("taxo_analyses").delete().eq("id", id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
