import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { parseLpsn } from "@/lib/steps";
import { currentUser, unauthorized } from "@/lib/auth";

export async function POST(req: Request) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const body = await req.json();
  const p = parseLpsn(body.lpsn_url ?? "");
  if (!p) return NextResponse.json({ error: "Lien LPSN non reconnu" }, { status: 400 });
  // seuls les génomes envoyés par cet utilisateur sont acceptés
  const prefix = `uploads/genomes/${user.id}/`;
  const genomes = (body.user_genomes ?? []).filter((g: { path?: string }) => typeof g?.path === "string" && g.path.startsWith(prefix));
  const title = (body.title || `${p.rank} ${p.name}`).slice(0, 140);
  const { data, error } = await db()
    .from("taxo_analyses")
    .insert({ title, lpsn_url: body.lpsn_url.trim(), options: body.options ?? {}, user_genomes: genomes, user_id: user.id, user_email: user.email })
    .select("id")
    .single();
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ id: data.id });
}
