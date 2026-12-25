import { NextResponse } from "next/server";
import { db, BUCKET } from "@/lib/supabase";
import { currentUser, unauthorized } from "@/lib/auth";

// Renvoie une URL d'envoi signée : le fichier va directement du navigateur au stockage
// (les génomes dépassent la limite de taille des fonctions Vercel).
export async function POST(req: Request) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { name, kind } = await req.json();
  if (!name || typeof name !== "string") return NextResponse.json({ error: "nom manquant" }, { status: 400 });
  const safe = name.replace(/[^A-Za-z0-9._-]+/g, "_").slice(0, 120);
  const folder = kind === "tygs" ? "tygs" : kind === "model" ? "models" : "genomes";
  if (kind === "model" && !/\.pdf$/i.test(name)) return NextResponse.json({ error: "Seuls les PDF sont acceptés" }, { status: 400 });
  const path = `uploads/${folder}/${user.id}/${crypto.randomUUID()}/${safe}`;
  const { data, error } = await db().storage.from(BUCKET).createSignedUploadUrl(path);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ path, signedUrl: data.signedUrl, token: data.token, name: safe });
}
