"use client";
// Téléchargement des génomes de l'analyse directement depuis NCBI (ils ne sont pas stockés sur le site), par lots de 20
// (limite TYGS). Les FASTA sont renommés dans le navigateur : « Genre espèce SOUCHET (GCA_xxx).fasta ».
import { useState } from "react";
import { gunzipSync, unzipSync, Zip, ZipPassThrough } from "fflate";

type G = Record<string, string>;
type Item = { acc: string; name: string };

function cleanStrain(s: string) {
  return String(s ?? "").replace(/^\s*type strain:\s*/i, "").split(/[;,]/)[0].trim();
}

export function fastaName(g: G) {
  const strain = cleanStrain(g.strain);
  const t = g.role !== "user" && strain ? "T" : "";   // génomes de référence = souches types
  const base = `${String(g.species ?? "").trim()}${strain ? " " + strain + t : ""} (${String(g.assembly).trim()})`;
  return base.replace(/[\\/:*?"<>|]+/g, "-").replace(/\s+/g, " ") + ".fasta";
}

export function genomeLots(genomes: G[] | undefined, size = 20) {
  const seen = new Set<string>();
  const items: Item[] = [];
  for (const g of genomes ?? []) {
    const acc = String(g.assembly ?? "").trim();
    if (g.role === "user" || !/^GC[AF]_\d+\.\d+$/.test(acc) || seen.has(acc)) continue;
    seen.add(acc);
    items.push({ acc, name: fastaName(g) });
  }
  const lots: Item[][] = [];
  for (let i = 0; i < items.length; i += size) lots.push(items.slice(i, i + size));
  return lots;
}

export function ncbiZip(accs: string[], name: string) {
  return `https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/${accs.join(",")}/download?include_annotation_type=GENOME_FASTA&filename=${encodeURIComponent(name)}.zip`;
}

const pause = (ms: number) => new Promise((res) => setTimeout(res, ms));

// 1) site FTP de NCBI (HTTPS, pas de limite de débit stricte) : .fna.gz ; 2) à défaut, API NCBI Datasets (.zip)
async function fetchFasta(acc: string): Promise<Uint8Array> {
  const m = acc.match(/^(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$/);
  const errs: string[] = [];
  if (m) {
    try {
      const dir = `https://ftp.ncbi.nlm.nih.gov/genomes/all/${m[1]}/${m[2]}/${m[3]}/${m[4]}/`;
      const lst = await fetch(dir);
      if (!lst.ok) throw new Error(`FTP ${lst.status}`);
      const sub = (await lst.text()).match(new RegExp(`${acc.replace(".", "\\.")}_[^/"<>]+(?=/)`))?.[0];
      if (!sub) throw new Error("FTP : dossier introuvable");
      const r = await fetch(`${dir}${sub}/${sub}_genomic.fna.gz`);
      if (!r.ok) throw new Error(`FTP ${r.status}`);
      return gunzipSync(new Uint8Array(await r.arrayBuffer()));
    } catch (e: any) {
      errs.push(e.message);
    }
  }
  for (let essai = 0; essai < 3; essai++) {
    try {
      const r = await fetch(ncbiZip([acc], acc));
      if (r.status === 429) throw new Error("API 429");
      if (!r.ok) throw new Error(`API ${r.status}`);
      const files = unzipSync(new Uint8Array(await r.arrayBuffer()), { filter: (f) => /\.(fna|fa|fasta)$/i.test(f.name) });
      const path = Object.keys(files)[0];
      if (path) return files[path];
      throw new Error("API : pas de FASTA");
    } catch (e: any) {
      errs.push(e.message);
      await pause(1500 * (essai + 1));
    }
  }
  throw new Error(errs.join(" ; "));
}

function save(parts: Uint8Array[], name: string, type: string) {
  const url = URL.createObjectURL(new Blob(parts as BlobPart[], { type }));
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 5000);
}

export default function GenomeDownloads({ genomes, compact = false }: { genomes?: G[]; compact?: boolean }) {
  const lots = genomeLots(genomes);
  const [busy, setBusy] = useState<number | null>(null);
  const [msg, setMsg] = useState("");
  const [retry, setRetry] = useState<{ k: number; items: Item[] } | null>(null);
  if (!lots.length) return null;
  const n = lots.reduce((s, l) => s + l.length, 0);

  // Un génome à la fois (petites archives NCBI), écrit au fur et à mesure dans un .zip sans compression :
  // jamais tout le lot en mémoire d'un bloc (un lot de 20 génomes dépassait la mémoire du navigateur).
  async function download(k: number, only?: Item[]) {
    setBusy(k);
    const lot = only ?? lots[k];
    const chunks: Uint8Array[] = [];
    const missing: string[] = [];
    const reasons: Record<string, string> = {};
    let single: [string, Uint8Array] | null = null;
    let zipErr: Error | null = null;
    const zip = new Zip((err, data) => { if (err) zipErr = err; else chunks.push(data); });
    try {
      for (let i = 0; i < lot.length; i++) {
        const it = lot[i];
        setMsg(`Génome ${i + 1}/${lot.length} : ${it.name}`);
        let fna: Uint8Array | null = null;
        try {
          fna = await fetchFasta(it.acc);
        } catch (e: any) {
          reasons[it.acc] = e.message;
        }
        await pause(250);
        if (!fna) { missing.push(it.acc); continue; }
        if (lot.length === 1) { single = [it.name, fna]; break; }
        const f = new ZipPassThrough(it.name);
        zip.add(f);
        f.push(fna, true);
      }
      if (single) {
        save([single[1]], single[0], "text/plain");
      } else {
        zip.end();
        if (zipErr) throw zipErr;
        if (missing.length === lot.length) throw new Error("aucun génome reçu de NCBI");
        save(chunks, `Genomes_FASTA_lot_${k + 1}${only ? "_complement" : ""}.zip`, "application/zip");
      }
      setRetry(missing.length ? { k, items: lot.filter((x) => missing.includes(x.acc)) } : null);
      setMsg(missing.length ? `${lot.length - missing.length}/${lot.length} génomes reçus. Non reçus : `
        + missing.map((a) => `${a} (${reasons[a] ?? "?"})`).join(", ") : `${lot.length} génomes téléchargés.`);
    } catch (e: any) {
      setMsg(`Échec (${e.message}) : utilisez le lien NCBI brut.`);
    } finally {
      setBusy(null);
    }
  }

  return (
    <div className={compact ? "" : "card p-5"}>
      {!compact && <h3 className="mb-1 font-semibold">Génomes de l&apos;analyse ({n}, depuis NCBI)</h3>}
      <p className="text-xs text-slate-500">Fichiers FASTA nommés « Espèce SoucheT (GCA_…).fasta », téléchargés directement depuis NCBI
        {lots.length > 1 ? ", par lots de 20 (une demande TYGS accepte 20 génomes au maximum)" : ""}. Décompressez le .zip et
        téléversez les fichiers .fasta.</p>
      <div className="mt-2 flex flex-wrap items-center gap-2">
        {lots.map((l, i) => (
          <span key={i} className="inline-flex items-center gap-1">
            <button className="btn-ghost text-xs" disabled={busy !== null} title={l.map((x) => x.name).join("\n")} onClick={() => download(i)}>
              {busy === i ? "⏳" : "⬇"} {lots.length > 1 ? `Lot ${i + 1} (${l.length} génomes)` : `${l.length} génomes`} (FASTA)
            </button>
            <a href={ncbiZip(l.map((x) => x.acc), `genomes_lot_${i + 1}`)} className="text-[11px] text-slate-400 underline"
              title="Archive NCBI telle quelle (noms de fichiers NCBI)">brut</a>
          </span>
        ))}
      </div>
      {msg && <p className="mt-1.5 text-xs text-slate-600">{msg}</p>}
      {retry && busy === null && (
        <button className="btn-ghost mt-1 text-xs" onClick={() => download(retry.k, retry.items)}>
          ↻ Réessayer les {retry.items.length} génome(s) manquant(s) (.zip complémentaire)
        </button>
      )}
    </div>
  );
}
