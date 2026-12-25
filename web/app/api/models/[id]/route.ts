import { NextResponse } from "next/server";
import { db, BUCKET } from "@/lib/supabase";
import { currentUser, unauthorized } from "@/lib/auth";

// Modifier le titre ou le type d'un article modèle (le sien uniquement)
export async function PATCH(req: Request, { params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { id } = await params;
  const b = await req.json();
  const patch: Record<string, string> = {};
  if (typeof b.title === "string" && b.title.trim()) patch.title = b.title.trim().slice(0, 200);
  if (["novel", "reclassification", "comparative", "any"].includes(b.kind)) patch.kind = b.kind;
  const { error } = await db().from("taxo_model_articles").update(patch).eq("id", id).eq("user_id", user.id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}

// Retirer un article modèle (ligne + PDF)
export async function DELETE(_req: Request, { params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { id } = await params;
  const sb = db();
  const { data } = await sb.from("taxo_model_articles").select("file_path").eq("id", id).eq("user_id", user.id).single();
  if (!data) return NextResponse.json({ error: "introuvable" }, { status: 404 });
  await sb.storage.from(BUCKET).remove([data.file_path]);
  const { error } = await sb.from("taxo_model_articles").delete().eq("id", id).eq("user_id", user.id);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
