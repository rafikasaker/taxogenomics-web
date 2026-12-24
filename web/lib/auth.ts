export const COOKIE = "taxo_session";

async function sha256(s: string) {
  const buf = await crypto.subtle.digest("SHA-256", new TextEncoder().encode(s));
  return Array.from(new Uint8Array(buf)).map((b) => b.toString(16).padStart(2, "0")).join("");
}

// Jeton de session dérivé du mot de passe : changer APP_PASSWORD déconnecte tout le monde.
export async function sessionToken() {
  return sha256(`taxogenomics:${process.env.APP_PASSWORD ?? ""}`);
}
