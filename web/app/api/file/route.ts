import { NextResponse } from "next/server";
import { db, BUCKET } from "@/lib/supabase";

export async function GET(req: Request) {
  const u = new URL(req.url);
  const path = u.searchParams.get("path");
  const dl = u.searchParams.get("dl");
  if (!path || !path.startsWith("results/")) return NextResponse.json({ error: "chemin invalide" }, { status: 400 });
  const { data, error } = await db().storage.from(BUCKET).createSignedUrl(path, 3600, dl ? { download: path.split("/").pop() } : undefined);
  if (error || !data) return NextResponse.json({ error: error?.message ?? "introuvable" }, { status: 404 });
  return NextResponse.redirect(data.signedUrl);
}
