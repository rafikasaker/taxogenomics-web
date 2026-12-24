import "server-only";
import { createClient } from "@supabase/supabase-js";

// Clé utilisée uniquement côté serveur : jamais envoyée au navigateur.
export function db() {
  const url = process.env.SUPABASE_URL;
  const key = process.env.SUPABASE_KEY;
  if (!url || !key) throw new Error("SUPABASE_URL / SUPABASE_KEY manquants");
  return createClient(url, key, { auth: { persistSession: false } });
}

export const BUCKET = "taxo";
