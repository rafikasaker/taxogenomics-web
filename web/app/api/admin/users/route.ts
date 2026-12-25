import { NextResponse } from "next/server";
import { db } from "@/lib/supabase";
import { requireAdmin } from "@/lib/admin";
import { adminEmails, forbidden } from "@/lib/auth";

export async function GET() {
  if (!(await requireAdmin())) return forbidden();
  const s = db();
  const { data, error } = await s.auth.admin.listUsers({ page: 1, perPage: 1000 });
  if (error) return NextResponse.json({ error: error.message }, { status: 500 });
  const { data: rows } = await s.from("taxo_analyses").select("user_id");
  const count: Record<string, number> = {};
  for (const r of rows ?? []) if (r.user_id) count[r.user_id] = (count[r.user_id] ?? 0) + 1;
  const admins = adminEmails();
  const users = data.users
    .map((u) => {
      const email = (u.email ?? "").toLowerCase();
      const isAdmin = admins.includes(email);
      const banned = !!u.banned_until && new Date(u.banned_until) > new Date();
      return {
        id: u.id,
        email,
        created_at: u.created_at,
        last_sign_in_at: u.last_sign_in_at ?? null,
        isAdmin,
        access: isAdmin || u.app_metadata?.taxo_access === true,
        status: banned ? "disabled" : u.last_sign_in_at ? "active" : "invited",
        analyses: count[u.id] ?? 0,
      };
    })
    .sort((a, b) => (a.created_at < b.created_at ? 1 : -1));
  return NextResponse.json({ users });
}
