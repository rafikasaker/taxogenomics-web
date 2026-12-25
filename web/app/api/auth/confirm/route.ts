import { NextResponse } from "next/server";
import { sessionClient } from "@/lib/auth";

// Active un lien d'invitation ou de réinitialisation (appelé par un clic, pas à l'ouverture du lien :
// les aperçus de liens de WhatsApp ou des messageries ne consomment donc pas le jeton).
export async function POST(req: Request) {
  const { token_hash, type } = await req.json().catch(() => ({}));
  if (typeof token_hash !== "string" || !["invite", "recovery"].includes(type)) {
    return NextResponse.json({ error: "Lien incomplet" }, { status: 400 });
  }
  const s = await sessionClient();
  const { error } = await s.auth.verifyOtp({ token_hash, type });
  if (error) {
    return NextResponse.json({ error: "Ce lien a expiré ou a déjà été utilisé. Demandez-en un nouveau à l'administratrice." }, { status: 400 });
  }
  return NextResponse.json({ ok: true });
}
