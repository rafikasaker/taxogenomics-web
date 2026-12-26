export const STEPS: { key: string; label: string; detail: string }[] = [
  { key: "lpsn", label: "LPSN", detail: "Espèces, souches types, 16S et publications" },
  { key: "genomes", label: "Génomes", detail: "Téléchargement NCBI (souches types)" },
  { key: "qc", label: "Qualité", detail: "Complétude, contamination, doublons" },
  { key: "rrna16s", label: "16S rRNA", detail: "Séquences déposées et extraites des génomes" },
  { key: "articles", label: "Articles", detail: "Descriptions d'espèces (sp. nov.) et PDF libres" },
  { key: "ani", label: "ANI / AAI", detail: "FastANI ou skani, FastAAI, heatmap" },
  { key: "pocp", label: "POCPu", detail: "Rang du genre (protéines conservées)" },
  { key: "trees16s", label: "Arbres 16S", detail: "ML, NJ et MP, 1000 bootstraps" },
  { key: "coretree", label: "Core génome", detail: "EasyCGTree (programme au choix)" },
  { key: "chemotax", label: "Chimiotaxonomie", detail: "Voies KEGG (BV-BRC), PCA, Ward" },
  { key: "tygs", label: "TYGS", detail: "dDDH et arbre GBDP" },
  { key: "coherence", label: "Cohérence", detail: "Matrice des preuves et conflits" },
  { key: "figures", label: "Figures", detail: "PNG, PDF et SVG (Inkscape)" },
  { key: "tables", label: "Tableaux", detail: "Tables 1–4 au format IJSEM" },
  { key: "article", label: "Manuscrit", detail: "Manuscrit IJSEM + méthodologie (.docx)" },
];

export const STATUS: Record<string, { label: string; tone: string }> = {
  queued: { label: "En file d'attente", tone: "bg-amber-100 text-amber-800 ring-amber-200" },
  running: { label: "Calcul en cours", tone: "bg-sky-100 text-sky-800 ring-sky-200" },
  waiting_tygs: { label: "En attente de TYGS", tone: "bg-violet-100 text-violet-800 ring-violet-200" },
  tygs_queued: { label: "Intégration TYGS en attente", tone: "bg-amber-100 text-amber-800 ring-amber-200" },
  done: { label: "Terminée", tone: "bg-emerald-100 text-emerald-800 ring-emerald-200" },
  error: { label: "Erreur", tone: "bg-rose-100 text-rose-800 ring-rose-200" },
};

export type FileRef = { path: string; name: string; folder: string; size: number };

export type Analysis = {
  id: string;
  created_at: string;
  title: string;
  lpsn_url: string;
  options: Record<string, unknown>;
  user_genomes: { name: string; path: string; size: number }[];
  status: string;
  step: string | null;
  steps_done: string[];
  log: string;
  error: string | null;
  results: {
    interpretation?: Record<string, string>[];
    paires?: Record<string, string>[];
    genomes?: Record<string, string>[];
    ogri_tables?: Record<string, Record<string, string>[]>;
    files?: FileRef[];
    n_articles?: number;
    articles?: { reference: string; year?: string; doi?: string; reason?: string; pdf?: string }[];
    sources16S?: Record<string, string>[];
    n_pdf?: number;
    tygs_links?: string[];
    tygs_ok?: boolean;
    coherence?: Coherence[];
    qc?: QcRow[];
  } | null;
  tygs_url: string | null;
  started_at: string | null;
  finished_at: string | null;
};

export function parseLpsn(url: string) {
  // le lien entier doit être un lien LPSN (pas de texte collé avant/après, pas d'espace dans le nom)
  const m = url.trim().match(/^(?:https?:\/\/)?(?:www\.)?lpsn\.dsmz\.de\/(genus|family|species|order|class)\/([a-z0-9]+(?:-[a-z0-9]+)*)\/?(?:[?#].*)?$/i);
  if (!m) return null;
  const rank = { genus: "Genre", family: "Famille", species: "Espèce", order: "Ordre", class: "Classe" }[m[1].toLowerCase()]!;
  const name = m[2].replace(/-/g, " ");
  return { rank, kind: m[1].toLowerCase(), name: name.charAt(0).toUpperCase() + name.slice(1) };
}

export type Evidence = { key: string; indicator: string; value: number | null; shown: string; threshold: string; species: string; genus: string; note: string };
export type Coherence = {
  id: string; label: string; closest: string; closest_label: string; evidence: Evidence[];
  verdict: { code: string; text: string; agree: number; total: number; pending: string[]; conflicts: string[]; notes: string[] };
};
export type QcRow = {
  id: string; label: string; role: string; size_bp: number; gc: number; contigs: number; n50: number;
  completeness: number | null; contamination: number | null; qc_method: string; status: string; issues: string; warnings: string;
};
