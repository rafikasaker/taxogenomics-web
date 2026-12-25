import { NextResponse } from "next/server";
import { db, BUCKET } from "@/lib/supabase";
import { currentUser, ownedAnalysis, unauthorized } from "@/lib/auth";

export async function GET(req: Request) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const u = new URL(req.url);
  const path = u.searchParams.get("path") ?? "";
  const dl = u.searchParams.get("dl");
  // results/<id de l'analyse>/… : on vérifie que l'analyse appartient à l'utilisateur
  const m = path.match(/^results\/([0-9a-f-]{36})\//i);
  if (!m || path.includes("..")) return NextResponse.json({ error: "chemin invalide" }, { status: 400 });
  if (!(await ownedAnalysis(m[1], user, "id"))) return NextResponse.json({ error: "introuvable" }, { status: 404 });
  const { data, error } = await db().storage.from(BUCKET).createSignedUrl(path, 3600, dl ? { download: path.split("/").pop() } : undefined);
  if (error || !data) return NextResponse.json({ error: error?.message ?? "introuvable" }, { status: 404 });
  return NextResponse.redirect(data.signedUrl);
}
