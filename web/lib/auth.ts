import "server-only";
import { createServerClient } from "@supabase/ssr";
import { cookies } from "next/headers";
import { db } from "@/lib/supabase";

// Clé utilisée pour la session : la clé publique (publishable / anon) si elle est fournie,
// sinon la clé secrète. Dans les deux cas, ce client ne tourne que côté serveur.
export function authKey() {
  return process.env.SUPABASE_PUBLISHABLE_KEY || process.env.SUPABASE_ANON_KEY || process.env.SUPABASE_KEY || "";
}

export function adminEmails() {
  return (process.env.ADMIN_EMAILS ?? "")
    .split(/[,;\s]+/)
    .map((e) => e.trim().toLowerCase())
    .filter(Boolean);
}

export type CurrentUser = { id: string; email: string; isAdmin: boolean };

type MinimalUser = { id: string; email?: string | null; app_metadata?: Record<string, unknown> | null; banned_until?: string | null };

// Accès autorisé : administratrice (ADMIN_EMAILS) ou compte créé par invitation depuis la page Admin.
export function hasAccess(u: MinimalUser) {
  if (u.banned_until && new Date(u.banned_until) > new Date()) return false; // compte désactivé
  const email = (u.email ?? "").toLowerCase();
  return adminEmails().includes(email) || u.app_metadata?.taxo_access === true;
}

export async function sessionClient() {
  const store = await cookies();
  return createServerClient(process.env.SUPABASE_URL!, authKey(), {
    cookies: {
      getAll: () => store.getAll(),
      setAll: (list) => {
        try {
          list.forEach(({ name, value, options }) => store.set(name, value, options));
        } catch {
          // appelé depuis un composant serveur : le middleware se charge de rafraîchir les cookies
        }
      },
    },
  });
}

export async function currentUser(): Promise<CurrentUser | null> {
  const s = await sessionClient();
  const { data } = await s.auth.getUser();
  const u = data.user;
  if (!u || !hasAccess(u)) return null;
  const email = (u.email ?? "").toLowerCase();
  return { id: u.id, email, isAdmin: adminEmails().includes(email) };
}

// Récupère une analyse si l'utilisateur y a droit (la sienne, ou toutes pour l'admin).
export async function ownedAnalysis(id: string, user: CurrentUser, columns = "*") {
  if (!/^[0-9a-f-]{36}$/i.test(id)) return null;
  let q = db().from("taxo_analyses").select(columns).eq("id", id);
  if (!user.isAdmin) q = q.eq("user_id", user.id);
  const { data } = await q.maybeSingle();
  return (data as Record<string, unknown> | null) ?? null;
}

export function unauthorized() {
  return Response.json({ error: "non connecté" }, { status: 401 });
}

export function forbidden() {
  return Response.json({ error: "accès refusé" }, { status: 403 });
}
