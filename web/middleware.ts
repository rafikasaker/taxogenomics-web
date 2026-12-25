import { NextRequest, NextResponse } from "next/server";
import { createServerClient } from "@supabase/ssr";

const PUBLIC = ["/login", "/auth/confirm", "/api/login", "/api/auth/confirm", "/icon.svg"];

function key() {
  return process.env.SUPABASE_PUBLISHABLE_KEY || process.env.SUPABASE_ANON_KEY || process.env.SUPABASE_KEY || "";
}

function access(u: { email?: string | null; app_metadata?: Record<string, unknown> | null; banned_until?: string | null }) {
  if (u.banned_until && new Date(u.banned_until) > new Date()) return false;
  const admins = (process.env.ADMIN_EMAILS ?? "").split(/[,;\s]+/).map((e) => e.trim().toLowerCase()).filter(Boolean);
  return admins.includes((u.email ?? "").toLowerCase()) || u.app_metadata?.taxo_access === true;
}

export async function middleware(req: NextRequest) {
  const { pathname } = req.nextUrl;
  if (!process.env.SUPABASE_URL || !key()) {
    return new NextResponse("SUPABASE_URL / SUPABASE_KEY ne sont pas définis dans Vercel.", { status: 500 });
  }
  let res = NextResponse.next({ request: req });
  const supabase = createServerClient(process.env.SUPABASE_URL, key(), {
    cookies: {
      getAll: () => req.cookies.getAll(),
      setAll: (list) => {
        list.forEach(({ name, value }) => req.cookies.set(name, value));
        res = NextResponse.next({ request: req });
        list.forEach(({ name, value, options }) => res.cookies.set(name, value, options));
      },
    },
  });
  // getUser() vérifie la session auprès de Supabase et la rafraîchit si besoin
  const { data } = await supabase.auth.getUser();
  const user = data.user;
  if (PUBLIC.some((p) => pathname === p || pathname.startsWith(p + "/"))) return res;
  if (user && access(user)) return res;
  if (pathname.startsWith("/api/")) return NextResponse.json({ error: "non connecté" }, { status: 401 });
  const url = req.nextUrl.clone();
  url.pathname = "/login";
  url.search = "";
  return NextResponse.redirect(url);
}

export const config = { matcher: ["/((?!_next/static|_next/image|favicon.ico|icon.svg).*)"] };
