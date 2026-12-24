import { NextResponse } from "next/server";
import { db, BUCKET } from "@/lib/supabase";

export async function GET(_: Request, { params }: { params: Promise<{ id: string }> }) {
  const { id } = await params;
  const { data, error } = await db().from("taxo_analyses").select("*").eq("id", id).single();
  if (error) return NextResponse.json({ error: error.message }, { status: 404 });
  return NextResponse.json(data);
}

export async function DELETE(_: Request, { params }: { params: Promise<{ id: string }> }) {
  const { id } = await params;
  const s = db();
  const { data: row } = await s.from("taxo_analyses").select("results,user_genomes").eq("id", id).single();
  const paths: string[] = [
    ...((row?.results?.files ?? []) as { path: string }[]).map((f) => f.path),
    ...((row?.user_genomes ?? []) as { path: string }[]).map((g) => g.path),
    `results/${id}/state.zip`,
  ];
  for (let i = 0; i < paths.length; i += 100) await s.storage.from(BUCKET).remove(paths.slice(i, i + 100));
  const { error } = await s.from("taxo_analyses").delete().eq("id", id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
