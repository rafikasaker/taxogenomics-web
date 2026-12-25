import { NextResponse } from "next/server";
import { sessionClient, hasAccess } from "@/lib/auth";

export async function POST(req: Request) {
  const { email, password } = await req.json().catch(() => ({ email: "", password: "" }));
  if (!email || !password) return NextResponse.json({ error: "E-mail et mot de passe requis" }, { status: 400 });
  const s = await sessionClient();
  const { data, error } = await s.auth.signInWithPassword({ email: String(email).trim(), password: String(password) });
  if (error || !data.user) {
    await new Promise((r) => setTimeout(r, 600));
    return NextResponse.json({ error: "E-mail ou mot de passe incorrect." }, { status: 401 });
  }
  if (!hasAccess(data.user)) {
    await s.auth.signOut();
    return NextResponse.json({ error: "Ce compte n'a pas accès au site. Demandez une invitation à l'administratrice." }, { status: 403 });
  }
  return NextResponse.json({ ok: true });
}
