import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { parseLpsn } from "@/lib/steps";

export async function POST(req: Request) {
  const body = await req.json();
  const p = parseLpsn(body.lpsn_url ?? "");
  if (!p) return NextResponse.json({ error: "Lien LPSN non reconnu" }, { status: 400 });
  const genomes = (body.user_genomes ?? []).filter((g: { path?: string }) => g?.path?.startsWith("uploads/genomes/"));
  const title = (body.title || `${p.rank} ${p.name}`).slice(0, 140);
  const { data, error } = await db()
    .from("taxo_analyses")
    .insert({ title, lpsn_url: body.lpsn_url.trim(), options: body.options ?? {}, user_genomes: genomes })
    .select("id")
    .single();
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ id: data.id });
}
