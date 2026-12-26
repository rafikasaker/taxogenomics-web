import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { parseLpsn } from "@/lib/steps";
import { currentUser, unauthorized } from "@/lib/auth";

export async function POST(req: Request) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const body = await req.json();
  const raw = String(body.lpsn_url ?? "").trim();
  const p = raw ? parseLpsn(raw) : null;
  if (raw && !p) return NextResponse.json({ error: "Lien LPSN non reconnu" }, { status: 400 });
  // seuls les génomes envoyés par cet utilisateur sont acceptés
  const prefix = `uploads/genomes/${user.id}/`;
  const genomes = (body.user_genomes ?? []).filter((g: { path?: string }) => typeof g?.path === "string" && g.path.startsWith(prefix));
  const accStrains = (body.options?.user_accession_strains ?? []) as unknown[];
  const ownGenomes = genomes.filter((g: { name?: string }) => /\.(fasta|fa|fna|fas)(\.gz)?$/i.test(String(g.name ?? "")) &&
    !/^OUTGROUP_/i.test(String(g.name ?? "")) && !/_16S\./i.test(String(g.name ?? "")));
  if (!p && ownGenomes.length === 0 && accStrains.length === 0)
    return NextResponse.json({ error: "Indiquez un lien LPSN, ou au moins un de vos génomes." }, { status: 400 });
  const title = (body.title || (p ? `${p.rank} ${p.name}` : "Mes génomes (genre déduit automatiquement)")).slice(0, 140);
  const { data, error } = await db()
    .from("taxo_analyses")
    .insert({ title, lpsn_url: raw, options: body.options ?? {}, user_genomes: genomes, user_id: user.id, user_email: user.email })
    .select("id")
    .single();
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ id: data.id });
}
