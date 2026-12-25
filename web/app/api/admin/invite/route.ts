import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { requireAdmin, siteOrigin, confirmLink } from "@/lib/admin";
import { forbidden } from "@/lib/auth";

export async function POST(req: Request) {
  if (!(await requireAdmin())) return forbidden();
  const { email } = await req.json().catch(() => ({ email: "" }));
  const e = String(email ?? "").trim().toLowerCase();
  if (!/^[^@\s]+@[^@\s]+\.[^@\s]+$/.test(e)) return NextResponse.json({ error: "Adresse e-mail invalide" }, { status: 400 });
  const s = db();
  const { data, error } = await s.auth.admin.generateLink({ type: "invite", email: e });
  if (error || !data?.user) {
    const exists = /already|registered|exists/i.test(error?.message ?? "");
    return NextResponse.json(
      { error: exists ? "Ce compte existe déjà : utilisez « Lien de mot de passe » dans la liste." : (error?.message ?? "Invitation impossible") },
      { status: 400 },
    );
  }
  // marque le compte comme autorisé (app_metadata n'est modifiable que côté serveur)
  await s.auth.admin.updateUserById(data.user.id, { app_metadata: { ...(data.user.app_metadata ?? {}), taxo_access: true } });
  return NextResponse.json({ link: confirmLink(siteOrigin(req), data.properties.hashed_token, "invite") });
}
