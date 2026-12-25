import { NextResponse } from "next/server";
import { sessionClient, currentUser, unauthorized } from "@/lib/auth";

export async function POST(req: Request) {
  const user = await currentUser();
  if (!user) return unauthorized();
  const { password } = await req.json().catch(() => ({ password: "" }));
  if (typeof password !== "string" || password.length < 8) {
    return NextResponse.json({ error: "Le mot de passe doit faire au moins 8 caractères." }, { status: 400 });
  }
  const s = await sessionClient();
  const { error } = await s.auth.updateUser({ password });
  if (error) return NextResponse.json({ error: error.message }, { status: 400 });
  return NextResponse.json({ ok: true });
}
