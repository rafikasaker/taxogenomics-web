import { NextResponse } from "next/server";
import { sessionClient } from "@/lib/auth";

export async function POST() {
  const s = await sessionClient();
  await s.auth.signOut();
  return NextResponse.json({ ok: true });
}
