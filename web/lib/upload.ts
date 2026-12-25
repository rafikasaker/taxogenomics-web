// Envoi direct navigateur -> stockage Supabase via une URL signée.
export async function uploadFile(file: File, kind: "genome" | "tygs" | "model", onProgress?: (p: number) => void) {
  const r = await fetch("/api/upload", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ name: file.name, kind }),
  });
  if (!r.ok) throw new Error((await r.json()).error ?? "Préparation de l'envoi impossible");
  const { path, signedUrl, name } = await r.json();
  await new Promise<void>((resolve, reject) => {
    const xhr = new XMLHttpRequest();
    xhr.open("PUT", signedUrl);
    xhr.setRequestHeader("x-upsert", "false");
    xhr.setRequestHeader("Content-Type", file.type || "application/octet-stream");
    xhr.upload.onprogress = (e) => e.lengthComputable && onProgress?.(e.loaded / e.total);
    xhr.onload = () => (xhr.status < 300 ? resolve() : reject(new Error(`Envoi refusé (${xhr.status})`)));
    xhr.onerror = () => reject(new Error("Connexion interrompue pendant l'envoi"));
    xhr.send(file);
  });
  return { path: path as string, name: name as string, size: file.size };
}
