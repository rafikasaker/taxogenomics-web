"use client";
// Téléchargement des génomes de l'analyse directement depuis NCBI (ils ne sont pas stockés sur le site), par lots de 20
// (limite TYGS). Les FASTA sont renommés dans le navigateur : « Genre espèce SOUCHET (GCA_xxx).fasta ».
import { useState } from "react";
import { unzipSync, zipSync } from "fflate";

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

function save(data: Uint8Array, name: string, type: string) {
  const url = URL.createObjectURL(new Blob([data as BlobPart], { type }));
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
  if (!lots.length) return null;
  const n = lots.reduce((s, l) => s + l.length, 0);

  async function download(k: number) {
    setBusy(k); setMsg("Téléchargement depuis NCBI…");
    try {
      const lot = lots[k];
      const r = await fetch(ncbiZip(lot.map((x) => x.acc), `genomes_lot_${k + 1}`));
      if (!r.ok) throw new Error(`NCBI a répondu ${r.status}`);
      const files = unzipSync(new Uint8Array(await r.arrayBuffer()));
      setMsg("Renommage des fichiers…");
      const out: Record<string, Uint8Array> = {};
      const missing: string[] = [];
      for (const it of lot) {
        const path = Object.keys(files).find((p) => p.includes(`/${it.acc}/`) && /\.(fna|fa|fasta)$/i.test(p));
        if (path) out[it.name] = files[path];
        else missing.push(it.acc);
      }
      if (!Object.keys(out).length) throw new Error("aucun FASTA dans la réponse de NCBI");
      if (lot.length === 1 || Object.keys(out).length === 1) {
        const [nm, data] = Object.entries(out)[0];
        save(data, nm, "text/plain");
      } else {
        save(zipSync(out, { level: 1 }), `Genomes_FASTA_lot_${k + 1}.zip`, "application/zip");
      }
      setMsg(missing.length ? `Absents chez NCBI : ${missing.join(", ")}` : "");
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
    </div>
  );
}
