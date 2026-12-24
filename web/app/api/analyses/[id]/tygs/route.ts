import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";

export async function POST(req: Request, { params }: { params: Promise<{ id: string }> }) {
  const { id } = await params;
  const { url, file } = await req.json();
  const tygs_url = typeof url === "string" && /^https:\/\/tygs\.dsmz\.de\//.test(url.trim()) ? url.trim() : null;
  const tygs_file = typeof file === "string" && file.startsWith("uploads/tygs/") ? file : null;
  if (!tygs_url && !tygs_file) return NextResponse.json({ error: "Lien TYGS (https://tygs.dsmz.de/…) ou fichier requis" }, { status: 400 });
  const { error } = await db().from("taxo_analyses")
    .update({ tygs_url, tygs_file, status: "tygs_queued", error: null })
    .eq("id", id).in("status", ["waiting_tygs", "done", "error"]);
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  return NextResponse.json({ ok: true });
}
