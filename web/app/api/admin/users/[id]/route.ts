import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { requireAdmin, siteOrigin, confirmLink } from "@/lib/admin";
import { forbidden } from "@/lib/auth";

export async function POST(req: Request, { params }: { params: Promise<{ id: string }> }) {
  const admin = await requireAdmin();
  if (!admin) return forbidden();
  const { id } = await params;
  const { action } = await req.json().catch(() => ({ action: "" }));
  const s = db();
  const { data: got, error: e1 } = await s.auth.admin.getUserById(id);
  if (e1 || !got?.user) return NextResponse.json({ error: "Utilisateur introuvable" }, { status: 404 });
  const u = got.user;

  if (action === "reset") {
    const { data, error } = await s.auth.admin.generateLink({ type: "recovery", email: u.email! });
    if (error || !data) return NextResponse.json({ error: error?.message ?? "Lien impossible" }, { status: 400 });
    if (u.app_metadata?.taxo_access !== true) {
      await s.auth.admin.updateUserById(id, { app_metadata: { ...(u.app_metadata ?? {}), taxo_access: true } });
    }
    return NextResponse.json({ link: confirmLink(siteOrigin(req), data.properties.hashed_token, "recovery") });
  }
  if (action === "disable" || action === "enable") {
    if (id === admin.id) return NextResponse.json({ error: "Vous ne pouvez pas désactiver votre propre compte." }, { status: 400 });
    const { error } = await s.auth.admin.updateUserById(id, { ban_duration: action === "disable" ? "876000h" : "none" });
    if (error) return NextResponse.json({ error: error.message }, { status: 400 });
    return NextResponse.json({ ok: true });
  }
  return NextResponse.json({ error: "Action inconnue" }, { status: 400 });
}
