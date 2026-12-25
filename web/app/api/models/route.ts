import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { currentUser, unauthorized } from "@/lib/auth";

const KINDS = ["novel", "reclassification", "comparative", "any"];

function tableMissing(msg: string) {
  return /taxo_model_articles|relation .* does not exist|schema cache/i.test(msg);
}

// Liste des articles modèles de l'utilisateur connecté
export async function GET() {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { data, error } = await db()
    .from("taxo_model_articles")
    .select("id,title,kind,file_name,size,created_at")
    .eq("user_id", user.id)
    .order("created_at", { ascending: false });
  if (error) {
    if (tableMissing(error.message)) return NextResponse.json({ models: [], setup: true });
    return NextResponse.json({ error: error.message }, { status: 500 });
  }
  return NextResponse.json({ models: data ?? [] });
}

// Ajout d'un article modèle (le PDF a déjà été envoyé au stockage via /api/upload, kind "model")
export async function POST(req: Request) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const b = await req.json();
  const prefix = `uploads/models/${user.id}/`;
  if (typeof b.path !== "string" || !b.path.startsWith(prefix)) return NextResponse.json({ error: "fichier invalide" }, { status: 400 });
  const title = String(b.title || b.name || "Article modèle").slice(0, 200);
  const kind = KINDS.includes(b.kind) ? b.kind : "any";
  const { data, error } = await db()
    .from("taxo_model_articles")
    .insert({ user_id: user.id, title, kind, file_path: b.path, file_name: String(b.name || "").slice(0, 200), size: Number(b.size) || null })
    .select("id")
    .single();
  if (error) {
    if (tableMissing(error.message))
      return NextResponse.json({ error: "La table des articles modèles n'existe pas encore : exécuter supabase/migration_articles_modeles.sql dans Supabase." }, { status: 503 });
    return NextResponse.json({ error: error.message }, { status: 500 });
  }
  return NextResponse.json({ id: data.id });
}
