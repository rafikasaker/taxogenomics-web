// Téléchargement des génomes de l'analyse directement depuis NCBI (ils ne sont pas stockés sur le site), par lots de 20 (limite TYGS).
type G = Record<string, string>;

export function genomeLots(genomes: G[] | undefined, size = 20) {
  const accs = Array.from(new Set((genomes ?? [])
    .filter((g) => g.role !== "user" && /^GC[AF]_\d+\.\d+$/.test(String(g.assembly ?? "").trim()))
    .map((g) => String(g.assembly).trim())));
  const lots: string[][] = [];
  for (let i = 0; i < accs.length; i += size) lots.push(accs.slice(i, i + size));
  return lots;
}

export function ncbiZip(accs: string[], name: string) {
  return `https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/${accs.join(",")}/download?include_annotation_type=GENOME_FASTA&filename=${encodeURIComponent(name)}.zip`;
}

export default function GenomeDownloads({ genomes, compact = false }: { genomes?: G[]; compact?: boolean }) {
  const lots = genomeLots(genomes);
  if (!lots.length) return null;
  const n = lots.reduce((s, l) => s + l.length, 0);
  return (
    <div className={compact ? "" : "card p-5"}>
      {!compact && <h3 className="mb-1 font-semibold">Génomes de l&apos;analyse ({n}, depuis NCBI)</h3>}
      <p className="text-xs text-slate-500">Fichiers FASTA des assemblages téléchargés directement depuis NCBI, en .zip
        {lots.length > 1 ? " par lots de 20 (une demande TYGS accepte 20 génomes au maximum)" : ""}. Décompressez puis téléversez
        les fichiers .fna (dossier ncbi_dataset/data).</p>
      <div className="mt-2 flex flex-wrap gap-2">
        {lots.map((l, i) => (
          <a key={i} href={ncbiZip(l, `genomes_lot_${i + 1}`)} className="btn-ghost text-xs" title={l.join(", ")}>
            ⬇ {lots.length > 1 ? `Lot ${i + 1} (${l.length} génomes)` : `${l.length} génomes`} (.zip)
          </a>
        ))}
      </div>
    </div>
  );
}
