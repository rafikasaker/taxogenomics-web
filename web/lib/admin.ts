import "server-only";
import { currentUser, type CurrentUser } from "@/lib/auth";

export async function requireAdmin(): Promise<CurrentUser | null> {
  const u = await currentUser();
  return u?.isAdmin ? u : null;
}

// Adresse publique du site, pour construire les liens d'invitation
export function siteOrigin(req: Request) {
  return (process.env.SITE_URL || new URL(req.url).origin).replace(/\/$/, "");
}

export function confirmLink(origin: string, hashedToken: string, type: "invite" | "recovery") {
  return `${origin}/auth/confirm?token_hash=${encodeURIComponent(hashedToken)}&type=${type}`;
}
