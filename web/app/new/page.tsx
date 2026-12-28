"use client";
import { useEffect, useMemo, useState } from "react";
import { useRouter } from "next/navigation";
import { parseLpsn } from "@/lib/steps";
import { uploadFile } from "@/lib/upload";

type Up = { path: string; name: string; size: number };
type G = { file: File; progress: number; done?: Up; error?: string; role: "strain" | "outgroup"; sanger?: File; sangerDone?: Up; bvbrc?: File; bvbrcDone?: Up; acc16?: string; accG?: string };

const stem = (n: string) => n.replace(/\.(fasta|fa|fna|fas)(\.gz)?$/i, "").replace(/^(outgroup|og)[_\-\s]+/i, "").replace(/[^A-Za-z0-9._-]+/g, "_");

const EXAMPLES = [
  { label: "Genre Deinococcus", url: "https://lpsn.dsmz.de/genus/deinococcus" },
  { label: "Espèce Arthrobacter parietis", url: "https://lpsn.dsmz.de/species/arthrobacter-parietis" },
  { label: "Petit genre (test) Glutamicibacter", url: "https://lpsn.dsmz.de/genus/glutamicibacter" },
];

export default function NewAnalysis() {
  const router = useRouter();
  const [url, setUrl] = useState("");
  const [genomes, setGenomes] = useState<G[]>([]);
  const [accStrains, setAccStrains] = useState<{ name: string; accG: string; acc16: string; source: string }[]>([]);
  const [newAcc, setNewAcc] = useState({ name: "", accG: "", acc16: "", source: "" });
  const [nClosest, setNClosest] = useState(20);
  const [closestOnly, setClosestOnly] = useState(false);
  const [userOnly, setUserOnly] = useState(false);
  const [smash, setSmash] = useState(true);
  const [osmo, setOsmo] = useState(true);
  const [synonyms, setSynonyms] = useState(false);
  const [pdf, setPdf] = useState(true);
  const [email, setEmail] = useState("");
  const [authors, setAuthors] = useState("");
  const [affil, setAffil] = useState("");
  const [corr, setCorr] = useState("");
  const [corrName, setCorrName] = useState("");
  // auteurs, affiliations et auteur correspondant mémorisés dans ce navigateur d'une analyse à l'autre
  const [authorsLoaded, setAuthorsLoaded] = useState(false);
  useEffect(() => {
    try {
      const v = JSON.parse(localStorage.getItem("taxo_manuscript_people") || "{}");
      if (v.authors) setAuthors(v.authors);
      if (v.affil) setAffil(v.affil);
      if (v.corr) setCorr(v.corr);
      if (v.corrName) setCorrName(v.corrName);
    } catch { /* stockage indisponible */ }
    setAuthorsLoaded(true);
  }, []);
  useEffect(() => {
    if (!authorsLoaded) return;
    try { localStorage.setItem("taxo_manuscript_people", JSON.stringify({ authors, affil, corr, corrName })); } catch { /* ignore */ }
  }, [authors, affil, corr, corrName, authorsLoaded]);
  const [epithet, setEpithet] = useState("");
  const [decimals, setDecimals] = useState(0);
  const [heatA, setHeatA] = useState("ANI");
  const [heatB, setHeatB] = useState("AAI");
  const [distM, setDistM] = useState<string[]>([]);
  const [coreTree, setCoreTree] = useState("sm");
  const [t16App, setT16App] = useState("iqtree");
  const [t16Model, setT16Model] = useState("auto");
  const [t16Support, setT16Support] = useState("ufboot");
  const [t16Nj, setT16Nj] = useState("kimura");
  const [t16NjApp, setT16NjApp] = useState("rapidnj");
  const [t16NjMethod, setT16NjMethod] = useState("nj");
  const [t16MpApp, setT16MpApp] = useState("mpboot");
  const [aaiTool, setAaiTool] = useState("fastaai");
  const [caai, setCaai] = useState(true);
  const [gtdbtk, setGtdbtk] = useState(true);
  const [cazy, setCazy] = useState(true);
  const [coreApp, setCoreApp] = useState("fasttree");
  const [coreHmm, setCoreHmm] = useState("bac120");
  const [coreTrim, setCoreTrim] = useState("strict");
  const [chemoRows, setChemoRows] = useState<{ genus: string; n: string }[]>([{ genus: "", n: "" }]);
  const [chemoAuto, setChemoAuto] = useState(false);
  const [chemoAutoN, setChemoAutoN] = useState("20");
  const [refAnnots, setRefAnnots] = useState<{ species: string; file: File }[]>([]);
  const [refMatrix, setRefMatrix] = useState<File | null>(null);
  const [newRefSp, setNewRefSp] = useState("");
  const manualGenera = chemoRows.filter((r) => r.genus.trim())
    .map((r) => `${r.genus.trim()}${/^\d+$/.test(r.n.trim()) && Number(r.n) > 0 ? ` (n=${Number(r.n)})` : ""}`).join(", ");
  const chemoGenera = chemoAuto
    ? `auto (n=${/^\d+$/.test(chemoAutoN) && Number(chemoAutoN) > 0 ? Number(chemoAutoN) : 20})${manualGenera ? ", " + manualGenera : ""}`
    : manualGenera;
  const [aniTool, setAniTool] = useState("fastani");
  const [pocpN, setPocpN] = useState(5);
  const [studyType, setStudyType] = useState("auto");
  const [journal, setJournal] = useState("IJSEM");
  const [outgroupUrl, setOutgroupUrl] = useState("");
  const [asmSource, setAsmSource] = useState("genbank");
  const [excludeList, setExcludeList] = useState("");
  const [exclude16S, setExclude16S] = useState(true);
  const [exclude16SMin, setExclude16SMin] = useState(98.65);
  const [extraUrls, setExtraUrls] = useState("");
  const [models, setModels] = useState<{ id: string; title: string; kind: string }[]>([]);
  const [modelIds, setModelIds] = useState<string[]>([]);
  const [jName, setJName] = useState("");
  const [jCite, setJCite] = useState("numbered");
  const [jAbs, setJAbs] = useState(250);
  const [jKw, setJKw] = useState(6);
  const [jUrl, setJUrl] = useState("");
  useEffect(() => {
    fetch("/api/models", { cache: "no-store" }).then((r) => r.json()).then((j) => {
      const ms = j.models ?? [];
      setModels(ms);
      setModelIds(ms.map((m: { id: string }) => m.id));
    }).catch(() => {});
  }, []);
  const shownModels = models.filter((m) => m.kind === "any" || studyType === "auto" || m.kind === studyType);
  const usedModels = shownModels.filter((m) => modelIds.includes(m.id)).map((m) => m.id);
  const [busy, setBusy] = useState(false);
  const [err, setErr] = useState("");
  const parsed = useMemo(() => parseLpsn(url), [url]);

  function addFiles(list: FileList | null) {
    if (!list) return;
    const ok = Array.from(list).filter((f) => /\.(fasta|fa|fna|fas)(\.gz)?$/i.test(f.name));
    setGenomes((g) => [...g, ...ok.map((file) => ({ file, progress: 0, role: (/^(outgroup|og)[_\-\s]/i.test(file.name) ? "outgroup" : "strain") as G["role"] }))]);
    if (ok.length < list.length) setErr("Certains fichiers ont été ignorés : seuls les FASTA (.fasta, .fa, .fna) sont acceptés.");
  }

  async function submit(e: React.FormEvent) {
    e.preventDefault();
    const ownCount = genomes.filter((g) => g.role === "strain").length + accStrains.length;
    if (!parsed && (url.trim() || ownCount === 0)) {
      setErr(url.trim() ? "Ce lien LPSN n'est pas reconnu." : "Indiquez un lien LPSN, ou ajoutez au moins un de vos génomes (le genre sera alors déduit automatiquement).");
      return;
    }
    if (journal === "OTHER" && !jName.trim()) {
      setErr("Indiquez le nom de la revue (choix « Autre revue »).");
      return;
    }
    setBusy(true);
    setErr("");
    try {
      const uploaded = [];
      if (genomes.filter((g) => g.role === "outgroup").length > 1) throw new Error("Un seul groupe externe (outgroup) possible.");
      if (refMatrix) {
        const ext = (refMatrix.name.match(/\.(xlsx|xls|csv|tsv|txt)$/i)?.[1] ?? "xlsx").toLowerCase();
        const up = await uploadFile(refMatrix, "genome", () => {});
        uploaded.push({ ...up, name: `REFMATRIX__${refMatrix.name.replace(/\.[^.]+$/, "").replace(/[^A-Za-z0-9]+/g, "_")}.${ext}` });
      }
      for (const ra of refAnnots) {
        const ext = (ra.file.name.match(/\.(tsv|csv|txt|xlsx|xls|gff|gff3)$/i)?.[1] ?? "tsv").toLowerCase();
        const up = await uploadFile(ra.file, "genome", () => {});
        uploaded.push({ ...up, name: `REFANNOT__${ra.species.trim().replace(/[^A-Za-z0-9]+/g, "_")}.${ext}` });
      }
      for (let i = 0; i < genomes.length; i++) {
        const g = genomes[i];
        const base = stem(g.file.name);
        let res = g.done;
        if (!res) {
          res = await uploadFile(g.file, "genome", (p) =>
            setGenomes((all) => all.map((x, j) => (j === i ? { ...x, progress: p } : x))));
          const r0 = res;
          setGenomes((all) => all.map((x, j) => (j === i ? { ...x, progress: 1, done: r0 } : x)));
        }
        // le rôle est porté par le nom du fichier lu par le moteur de calcul
        uploaded.push({ ...res, name: g.role === "outgroup" ? `OUTGROUP_${base}.fasta` : `${base}.fasta` });
        if (g.sanger && g.role === "strain") {
          let s16 = g.sangerDone;
          if (!s16) {
            s16 = await uploadFile(g.sanger, "genome");
            const r1 = s16;
            setGenomes((all) => all.map((x, j) => (j === i ? { ...x, sangerDone: r1 } : x)));
          }
          uploaded.push({ ...s16, name: `${base}_16S.fasta` });
        }
        if (g.bvbrc && g.role === "strain") {
          let bv = g.bvbrcDone;
          if (!bv) {
            bv = await uploadFile(g.bvbrc, "genome");
            const r2 = bv;
            setGenomes((all) => all.map((x, j) => (j === i ? { ...x, bvbrcDone: r2 } : x)));
          }
          const ext = (g.bvbrc.name.match(/\.(tsv|csv|txt|xlsx|xls)$/i)?.[1] ?? "tsv").toLowerCase();
          uploaded.push({ ...bv, name: `${base}_BVBRC.${ext}` });
        }
      }
      const r = await fetch("/api/analyses", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          lpsn_url: url,
          user_genomes: uploaded,
          options: {
            n_closest: nClosest,
            user_genomes_closest_only: closestOnly,
            user_genomes_only: userOnly,
            antismash: smash, osmoadaptation: osmo,
            user_accessions: Object.fromEntries(genomes.filter((g) => g.role === "strain" && (g.acc16?.trim() || g.accG?.trim()))
              .map((g) => [`${stem(g.file.name)}.fasta`, { acc_16S: g.acc16?.trim() || "", assembly: g.accG?.trim() || "" }])),
            user_accession_strains: accStrains.map((a) => ({ name: a.name.trim(), assembly: a.accG.trim(), acc_16S: a.acc16.trim(), source: a.source || asmSource })),
            include_lpsn_synonyms: synonyms,
            download_pdf: pdf,
            email: email || undefined,
            authors: authors || undefined,
            affiliations: affil || undefined,
            corresponding_email: corr || undefined,
            corresponding_author: corrName || undefined,
            new_species_epithet: epithet || undefined,
            heatmap_decimals: decimals,
            heatmap_pair: [heatA, heatB], distribution_metrics: distM,
            core_tree: coreTree, core_tree_app: coreApp, core_hmm: coreHmm, core_trim: coreTrim,
            tree16_ml_app: t16App, tree16_ml_model: t16Model, tree16_support: t16Support, tree16_nj_model: t16Nj,
            tree16_nj_app: t16NjApp, tree16_nj_method: t16NjMethod, tree16_mp_app: t16MpApp,
            aai_tool: aaiTool, caai, gtdbtk, cazymes: cazy,
            chemotax_genera: chemoGenera || undefined,
            ani_tool: aniTool, pocp_n: pocpN,
            study_type: studyType, journal, outgroup: outgroupUrl.trim() || "auto", assembly_source: asmSource,
            exclude_genomes: excludeList.split(/[\n;,]+/).map((s) => s.trim()).filter(Boolean),
            exclude_16S_mismatch: exclude16S, exclude_16S_identity_min: exclude16SMin,
            model_ids: usedModels,
            structure_model_id: usedModels[0] || undefined,
            journal_custom: journal === "OTHER" ? { name: jName.trim(), cite: jCite, abstract_max: jAbs, keywords_max: jKw, url: jUrl.trim() } : undefined,
            extra_lpsn_urls: extraUrls.split(/\s+/).map((s) => s.trim()).filter((s) => /lpsn\.dsmz\.de\/(genus|family|species|order|class)\//.test(s)),
          },
        }),
      });
      const js = await r.json();
      if (!r.ok) throw new Error(js.error ?? "Création impossible");
      router.push(`/a/${js.id}`);
    } catch (e2) {
      setErr((e2 as Error).message);
      setBusy(false);
    }
  }

  return (
    <form onSubmit={submit} className="mx-auto max-w-3xl space-y-6">
      <div>
        <h1 className="font-serif text-3xl font-semibold text-slate-900">Nouvelle analyse</h1>
        <p className="mt-1 text-slate-500">Indiquez un lien LPSN, ou seulement vos génomes : le genre est alors déduit automatiquement. Le reste est facultatif.</p>
      </div>

      <section className="card p-6">
        <div className="flex items-center gap-3">
          <span className="flex h-7 w-7 items-center justify-center rounded-full bg-teal-700 text-sm font-bold text-white">1</span>
          <h2 className="text-lg font-semibold">Le rang taxonomique à étudier</h2>
        </div>
        <label className="label mt-5" htmlFor="url">Lien LPSN <span className="font-normal text-slate-400">(facultatif si vous ajoutez vos génomes)</span></label>
        <input id="url" className="input font-mono" placeholder="https://lpsn.dsmz.de/genus/deinococcus"
          value={url} onChange={(e) => setUrl(e.target.value)} />
        {url && !parsed && <p className="mt-2 text-sm text-rose-600">Ce n&apos;est pas un lien LPSN de genre, famille ou espèce.</p>}
        {!url.trim() && (
          <p className="mt-2 text-sm text-slate-500">Sans lien, le genre est déduit de vos génomes : nom du fichier (ex. « Actinopolyspora_sp_H148.fasta »),
            organisme NCBI des souches déposées, sinon comparaison de leur 16S aux souches types (BLAST). Le genre retenu est indiqué dans le journal.</p>
        )}
        {parsed && (
          <div className="mt-3 rounded-xl bg-teal-50 px-4 py-3 text-sm text-teal-900 ring-1 ring-teal-200">
            <b>{parsed.rank}</b> <i>{parsed.name}</i> —{" "}
            {parsed.kind === "species"
              ? `l'espèce et ses ${nClosest} plus proches voisines (ANI) seront analysées.`
              : parsed.kind === "genus"
                ? "toutes les espèces du genre seront analysées."
                : "tous les genres de ce rang seront analysés."}
          </div>
        )}
        <div className="mt-3 flex flex-wrap gap-2">
          {EXAMPLES.map((x) => (
            <button type="button" key={x.url} onClick={() => setUrl(x.url)}
              className="rounded-lg bg-slate-100 px-2.5 py-1 text-xs text-slate-600 hover:bg-slate-200">
              {x.label}
            </button>
          ))}
        </div>
        <p className="hint mt-3">Sur lpsn.dsmz.de, ouvrez la page du genre ou de l&apos;espèce et copiez l&apos;adresse du navigateur.</p>
        <div className="mt-4">
          <label className="label">Autres liens LPSN à analyser ensemble <span className="font-normal text-slate-400">(facultatif, un par ligne)</span></label>
          <textarea className="input min-h-16 font-mono text-xs" value={extraUrls} onChange={(e) => setExtraUrls(e.target.value)}
            placeholder={"https://lpsn.dsmz.de/genus/paeniglutamicibacter\nhttps://lpsn.dsmz.de/species/arthrobacter-vasquezii"} />
          <p className="hint mt-1">Pour comparer plusieurs genres (reclassification, transfert de genre) ou plusieurs espèces focales dans une même analyse.</p>
        </div>
        <div className="mt-5 grid gap-5 sm:grid-cols-2">
          <div className="sm:col-span-2">
            <label className="label">Nature du travail</label>
            <div className="mt-1 grid gap-2 sm:grid-cols-4">
              {([
                ["novel", "Description de nouveau(x) taxon(s)", "souche(s) à décrire : sp. nov., gen. nov."],
                ["reclassification", "Reclassification", "synonymie, sous-espèces, transfert de genre"],
                ["comparative", "Étude comparative", "analyse génomique d'un genre, sans proposition"],
                ["auto", "Détection automatique", "selon les résultats ANI / dDDH"],
              ] as const).map(([v, lab, hint]) => (
                <button type="button" key={v} onClick={() => setStudyType(v)}
                  className={`rounded-xl px-3 py-2.5 text-left text-sm ring-1 ${studyType === v ? "bg-teal-700 text-white ring-teal-700" : "bg-white text-slate-700 ring-slate-200 hover:bg-slate-50"}`}>
                  <div className="font-medium">{lab}</div>
                  <div className={`text-xs ${studyType === v ? "text-teal-100" : "text-slate-400"}`}>{hint}</div>
                </button>
              ))}
            </div>
          </div>
          <div>
            <label className="label">Revue visée</label>
            <select className="input" value={journal} onChange={(e) => setJournal(e.target.value)}>
              <option value="IJSEM">IJSEM (références numérotées)</option>
              <option value="CURRMICROBIOL">Current Microbiology (références numérotées)</option>
              <option value="ARCHMICROBIOL">Archives of Microbiology (auteur–année)</option>
              <option value="ANTONIE">Antonie van Leeuwenhoek (auteur–année)</option>
              <option value="BIOLOGIA">Biologia (auteur–année)</option>
              <option value="OTHER">Autre revue…</option>
            </select>
            {journal === "OTHER" && (
              <div className="mt-3 grid gap-3 rounded-xl bg-slate-50 p-3 ring-1 ring-slate-200 sm:grid-cols-2">
                <div className="sm:col-span-2">
                  <label className="label">Nom de la revue</label>
                  <input className="input" value={jName} onChange={(e) => setJName(e.target.value)} placeholder="ex. Systematic and Applied Microbiology" />
                </div>
                <div>
                  <label className="label">Style des citations</label>
                  <select className="input" value={jCite} onChange={(e) => setJCite(e.target.value)}>
                    <option value="numbered">Numérotées [1], par ordre de citation</option>
                    <option value="authoryear">Auteur–année (Nom et al. 2020), liste alphabétique</option>
                  </select>
                </div>
                <div className="grid grid-cols-2 gap-2">
                  <div>
                    <label className="label">Résumé (mots max)</label>
                    <input type="number" min={50} max={1000} className="input" value={jAbs} onChange={(e) => setJAbs(Number(e.target.value) || 250)} />
                  </div>
                  <div>
                    <label className="label">Mots-clés max</label>
                    <input type="number" min={1} max={20} className="input" value={jKw} onChange={(e) => setJKw(Number(e.target.value) || 6)} />
                  </div>
                </div>
                <div className="sm:col-span-2">
                  <label className="label">Lien des instructions aux auteurs <span className="font-normal text-slate-400">(facultatif)</span></label>
                  <input className="input" value={jUrl} onChange={(e) => setJUrl(e.target.value)} placeholder="https://…" />
                  <p className="hint mt-1">Le lien est recopié dans le README et la liste de vérification du manuscrit ; les règles particulières de la revue restent à vérifier à la main.</p>
                </div>
              </div>
            )}
            <p className="hint mt-1">Style des citations et de la bibliographie, limites du résumé, rappels des instructions aux auteurs.</p>
          </div>
          <div>
            <label className="label">Articles modèles pour la rédaction</label>
            {shownModels.length === 0 ? (
              <p className="hint">Aucun article modèle : la structure IJSEM par défaut est utilisée. Ajoutez-en dans l&apos;onglet{" "}
                <a href="/models" className="text-teal-700 underline">Articles modèles</a>.</p>
            ) : (
              <div className="space-y-1.5 rounded-xl bg-slate-50 p-3 ring-1 ring-slate-200">
                {shownModels.map((m) => (
                  <label key={m.id} className="flex items-center gap-2 text-sm text-slate-700">
                    <input type="checkbox" checked={modelIds.includes(m.id)}
                      onChange={(e) => setModelIds((ids) => e.target.checked ? [...ids, m.id] : ids.filter((x) => x !== m.id))} />
                    {m.title}
                  </label>
                ))}
              </div>
            )}
            <p className="hint mt-1">
              {usedModels.length} article(s) coché(s). Les titres et la présentation des sections suivent la forme la plus fréquente
              dans les articles cochés, et le manuscrit est comparé à chacun d&apos;eux pour éviter les phrases reprises.
              Gérez vos modèles dans l&apos;onglet <a href="/models" className="text-teal-700 underline">Articles modèles</a>.
            </p>
          </div>
          <div>
            <label className="label">Groupe externe (outgroup)</label>
            <input className="input" placeholder="auto  —  ou lien LPSN, ex. https://lpsn.dsmz.de/species/micrococcus-luteus"
              value={outgroupUrl} onChange={(e) => setOutgroupUrl(e.target.value)} />
            <p className="hint mt-1">Lien LPSN d&apos;une espèce (ou de l&apos;espèce type d&apos;un genre). Vide = choix automatique (genre voisin, jamais un endosymbionte).</p>
          </div>
          <div>
            <label className="label">Assemblages téléchargés</label>
            <select className="input" value={asmSource} onChange={(e) => setAsmSource(e.target.value)}>
              <option value="genbank">GenBank (GCA_…)</option>
              <option value="refseq">RefSeq (GCF_…) si disponible</option>
            </select>
          </div>
          <div className="sm:col-span-2">
            <label className="label">Génomes à écarter <span className="font-normal text-slate-400">(facultatif)</span></label>
            <textarea className="input min-h-[60px]" placeholder={"Un par ligne : nom d'espèce ou numéro GCA, ex.\nStreptomonospora algeriensis\nGCA_042676715.1"}
              value={excludeList} onChange={(e) => setExcludeList(e.target.value)} />
            <label className="mt-2 flex items-start gap-2 text-sm">
              <input type="checkbox" className="mt-1" checked={exclude16S} onChange={(e) => setExclude16S(e.target.checked)} />
              <span>Écarter automatiquement les génomes dont le 16S extrait ne correspond pas au 16S déposé de la souche type
                (identité inférieure à{" "}
                <input type="number" step="0.05" min="95" max="100" className="input inline w-24 px-2 py-0.5"
                  value={exclude16SMin} onChange={(e) => setExclude16SMin(Number(e.target.value) || 98.65)} /> %).</span>
            </label>
            <p className="hint mt-1">Les espèces écartées restent dans les arbres 16S avec leur séquence déposée. Le manuscrit et un tableau
              supplémentaire expliquent pourquoi chaque espèce manque (pas de génome dans NCBI, ou génome écarté).</p>
          </div>
        </div>
      </section>

      <section className="card p-6">
        <div className="flex items-center gap-3">
          <span className="flex h-7 w-7 items-center justify-center rounded-full bg-teal-700 text-sm font-bold text-white">2</span>
          <h2 className="text-lg font-semibold">Vos propres génomes <span className="text-sm font-normal text-slate-400">(facultatif)</span></h2>
        </div>
        <p className="mt-2 text-sm text-slate-500">
          Vos souches (génomes FASTA), nommées <code className="rounded bg-slate-100 px-1">Genre_sp_SOUCHE.fasta</code> : ce nom apparaît
          dans les figures. Pour chaque souche, ajoutez si possible son <b>16S Sanger</b> (bouton « + 16S Sanger ») : il sera utilisé
          en priorité pour les arbres 16S. Vous pouvez aussi déposer le génome du <b>groupe externe</b> et le marquer « Outgroup »
          (nom : <code className="rounded bg-slate-100 px-1">Genre_espece_SOUCHE_GCA_xxxxxxxxx.x.fasta</code>) : il remplacera celui
          choisi automatiquement. Les souches types du genre sont ajoutées automatiquement depuis le lien LPSN ;
          tous ces génomes sont inclus dans toutes les analyses.
        </p>
        <label className="mt-4 flex cursor-pointer flex-col items-center justify-center rounded-2xl border-2 border-dashed border-slate-300 bg-slate-50 px-6 py-8 text-center hover:border-teal-500 hover:bg-teal-50/40"
          onDragOver={(e) => e.preventDefault()}
          onDrop={(e) => { e.preventDefault(); addFiles(e.dataTransfer.files); }}>
          <span className="text-3xl">🧬</span>
          <span className="mt-2 text-sm font-medium text-slate-700">Glissez vos fichiers ici ou cliquez pour choisir</span>
          <span className="text-xs text-slate-400">.fasta · .fa · .fna (éventuellement .gz)</span>
          <input type="file" multiple className="hidden" accept=".fasta,.fa,.fna,.fas,.gz" onChange={(e) => addFiles(e.target.files)} />
        </label>
        {genomes.length > 0 && (
          <ul className="mt-4 divide-y divide-slate-100 rounded-xl ring-1 ring-slate-200">
            {genomes.map((g, i) => (
              <li key={i} className="flex flex-wrap items-center gap-3 px-4 py-2.5 text-sm">
                <span className="min-w-40 flex-1 truncate font-mono">{g.file.name}</span>
                <span className="flex overflow-hidden rounded-lg text-xs ring-1 ring-slate-200">
                  {(["strain", "outgroup"] as const).map((r) => (
                    <button type="button" key={r} disabled={busy}
                      onClick={() => setGenomes((all) => all.map((x, j) => (j === i ? { ...x, role: r } : r === "outgroup" && x.role === "outgroup" ? { ...x, role: "strain" } : x)))}
                      className={`px-2.5 py-1 ${g.role === r ? (r === "outgroup" ? "bg-violet-600 text-white" : "bg-teal-700 text-white") : "bg-white text-slate-600 hover:bg-slate-50"}`}>
                      {r === "strain" ? "Ma souche" : "Outgroup"}
                    </button>
                  ))}
                </span>
                {g.role === "strain" && (
                  <label className={`cursor-pointer rounded-lg px-2.5 py-1 text-xs ring-1 ${g.sanger ? "bg-emerald-50 text-emerald-800 ring-emerald-200" : "bg-white text-slate-600 ring-slate-200 hover:bg-slate-50"}`}
                    title="Séquence 16S obtenue par Sanger : utilisée en priorité pour les arbres 16S">
                    {g.sanger ? `16S Sanger : ${g.sanger.name}` : "+ 16S Sanger"}
                    <input type="file" className="hidden" accept=".fasta,.fa,.fas,.seq,.txt" disabled={busy}
                      onChange={(e) => { const f = e.target.files?.[0]; if (f) setGenomes((all) => all.map((x, j) => (j === i ? { ...x, sanger: f, sangerDone: undefined } : x))); }} />
                  </label>
                )}
                {g.role === "strain" && (
                  <label className={`cursor-pointer rounded-lg px-2.5 py-1 text-xs ring-1 ${g.bvbrc ? "bg-emerald-50 text-emerald-800 ring-emerald-200" : "bg-white text-slate-600 ring-slate-200 hover:bg-slate-50"}`}
                    title="Export de l'annotation BV-BRC (onglet Features, .tsv/.csv/.xlsx) : nécessaire pour la chimiotaxonomie">
                    {g.bvbrc ? `BV-BRC : ${g.bvbrc.name}` : "+ Annotation BV-BRC"}
                    <input type="file" className="hidden" accept=".tsv,.csv,.txt,.xlsx,.xls" disabled={busy}
                      onChange={(e) => { const f = e.target.files?.[0]; if (f) setGenomes((all) => all.map((x, j) => (j === i ? { ...x, bvbrc: f, bvbrcDone: undefined } : x))); }} />
                  </label>
                )}
                {g.role === "strain" && (
                  <span className="flex gap-1.5">
                    <input className="input w-36 py-1 text-xs" placeholder="N° 16S (ex. OR123456)" value={g.acc16 ?? ""} disabled={busy}
                      title="Numéro d'accession GenBank de la séquence 16S de cette souche"
                      onChange={(e) => setGenomes((all) => all.map((x, j) => (j === i ? { ...x, acc16: e.target.value } : x)))} />
                    <input className="input w-40 py-1 text-xs" placeholder="N° génome (GCA_…)" value={g.accG ?? ""} disabled={busy}
                      title="Numéro d'accession GenBank de l'assemblage du génome de cette souche"
                      onChange={(e) => setGenomes((all) => all.map((x, j) => (j === i ? { ...x, accG: e.target.value } : x)))} />
                  </span>
                )}
                <span className="text-xs text-slate-400">{(g.file.size / 1e6).toFixed(1)} Mo</span>
                {g.progress > 0 && (
                  <span className="w-24 overflow-hidden rounded-full bg-slate-100">
                    <span className="block h-1.5 bg-teal-600" style={{ width: `${Math.round(g.progress * 100)}%` }} />
                  </span>
                )}
                {!busy && (
                  <button type="button" className="text-slate-400 hover:text-rose-600" onClick={() => setGenomes((all) => all.filter((_, j) => j !== i))}>✕</button>
                )}
              </li>
            ))}
          </ul>
        )}
        <div className="mt-5 rounded-xl bg-slate-50 p-4 ring-1 ring-slate-200">
          <div className="text-sm font-medium text-slate-700">Souche déjà déposée sur NCBI <span className="font-normal text-slate-400">(sans fichier)</span></div>
          <p className="hint mt-0.5">Le génome est téléchargé depuis GenBank (GCA_) ou RefSeq (GCF_) selon votre choix : un numéro GCA_ est converti en son équivalent GCF_ (et inversement) quand il existe, et c&apos;est ce numéro qui est cité. La 16S déposée sert aux arbres 16S. Les numéros sont recopiés dans le manuscrit (Table 1, description, disponibilité des données).</p>
          <div className="mt-2 flex flex-wrap gap-2">
            <input className="input min-w-56 flex-1" placeholder="Nom, ex. Streptomonospora sp. ABC12" value={newAcc.name}
              onChange={(e) => setNewAcc({ ...newAcc, name: e.target.value })} />
            <input className="input w-44" placeholder="N° génome (GCA_ ou GCF_)" value={newAcc.accG}
              onChange={(e) => setNewAcc({ ...newAcc, accG: e.target.value })} />
            <select className="input w-auto" value={newAcc.source || asmSource} title="Base dont le génome est téléchargé"
              onChange={(e) => setNewAcc({ ...newAcc, source: e.target.value })}>
              <option value="genbank">GenBank (GCA_)</option>
              <option value="refseq">RefSeq (GCF_)</option>
            </select>
            <input className="input w-40" placeholder="N° 16S (facultatif)" value={newAcc.acc16}
              onChange={(e) => setNewAcc({ ...newAcc, acc16: e.target.value })} />
            <button type="button" className="btn-secondary" disabled={busy || !newAcc.name.trim() || !/^GC[AF]_\d{9}(\.\d+)?$/i.test(newAcc.accG.trim())}
              onClick={() => { setAccStrains((l) => [...l, { ...newAcc, source: newAcc.source || asmSource }]); setNewAcc({ name: "", accG: "", acc16: "", source: "" }); }}>Ajouter</button>
          </div>
          {newAcc.accG.trim() !== "" && !/^GC[AF]_\d{9}(\.\d+)?$/i.test(newAcc.accG.trim()) && (
            <p className="mt-1 text-xs text-rose-600">Format attendu : GCA_000000000.1 (ou GCF_…)</p>
          )}
          {accStrains.length > 0 && (
            <ul className="mt-3 divide-y divide-slate-200 text-sm">
              {accStrains.map((a, i) => (
                <li key={i} className="flex items-center gap-3 py-1.5">
                  <span className="flex-1">{a.name}</span>
                  <span className="font-mono text-xs text-slate-500">{a.accG} · {a.source === "refseq" ? "RefSeq" : "GenBank"}{a.acc16 ? ` · 16S ${a.acc16}` : ""}</span>
                  {!busy && <button type="button" className="text-slate-400 hover:text-rose-600" onClick={() => setAccStrains((l) => l.filter((_, j) => j !== i))}>✕</button>}
                </li>
              ))}
            </ul>
          )}
        </div>
        {(genomes.length > 0 || accStrains.length > 0) && (
          <label className="mt-4 flex items-start gap-2 text-sm">
            <input type="checkbox" className="mt-0.5" checked={closestOnly} onChange={(e) => setClosestOnly(e.target.checked)} />
            <span>Ne garder que les <b>{nClosest}</b> espèces les plus proches de mes génomes <span className="text-slate-400">(utile pour un grand genre)</span></span>
          </label>
        )}
        {genomes.some((g) => g.role === "strain") && (
          <label className="mt-2 flex items-start gap-2 text-sm">
            <input type="checkbox" className="mt-0.5" checked={userOnly} onChange={(e) => setUserOnly(e.target.checked)} />
            <span>Utiliser <b>seulement mes génomes</b> (et mon groupe externe) : les souches types du genre ne sont pas comparées
              <span className="text-slate-400"> (le lien LPSN sert alors seulement au nom du genre et à la bibliographie)</span></span>
          </label>
        )}
      </section>

      <details className="card p-6 group">
        <summary className="flex cursor-pointer list-none items-center gap-3">
          <span className="flex h-7 w-7 items-center justify-center rounded-full bg-slate-200 text-sm font-bold text-slate-600">3</span>
          <h2 className="text-lg font-semibold">Options et auteurs <span className="text-sm font-normal text-slate-400">(facultatif)</span></h2>
          <span className="ml-auto text-slate-400 group-open:rotate-180 transition">▾</span>
        </summary>
        <div className="mt-5 grid gap-5 sm:grid-cols-2">
          <div>
            <label className="label">Nombre d&apos;espèces voisines</label>
            <input type="number" min={5} max={60} className="input" value={nClosest} onChange={(e) => setNClosest(Number(e.target.value))} />
            <p className="hint">Pour un lien d&apos;espèce ou vos génomes (20 comme dans l&apos;article <i>Arthrobacter</i>).</p>
          </div>
          <div>
            <label className="label">E-mail (pour NCBI)</label>
            <input type="email" className="input" placeholder="vous@universite.dz" value={email} onChange={(e) => setEmail(e.target.value)} />
          </div>
          <label className="flex items-start gap-2 text-sm sm:col-span-2">
            <input type="checkbox" className="mt-0.5" checked={synonyms} onChange={(e) => setSynonyms(e.target.checked)} />
            Inclure les espèces que le LPSN classe déjà comme synonymes
          </label>
          <label className="flex items-start gap-2 text-sm sm:col-span-2">
            <input type="checkbox" className="mt-0.5" checked={pdf} onChange={(e) => setPdf(e.target.checked)} />
            Télécharger les PDF des articles en accès libre
          </label>
          <div className="sm:col-span-2">
            <label className="label">Auteurs du manuscrit <span className="font-normal text-slate-400">(ces quatre champs sont gardés sur cet ordinateur pour les prochaines analyses)</span></label>
            <input className="input" placeholder="Nom A1, Nom B2, Nom C1,*" value={authors} onChange={(e) => setAuthors(e.target.value)} />
          </div>
          <div className="sm:col-span-2">
            <label className="label">Affiliations (une par ligne)</label>
            <textarea className="input min-h-20" placeholder={"1 Laboratoire …, Université …, Ville, Pays"} value={affil} onChange={(e) => setAffil(e.target.value)} />
          </div>
          <div>
            <label className="label">Nom de l&apos;auteur correspondant</label>
            <input className="input" placeholder="Prénom Nom" value={corrName} onChange={(e) => setCorrName(e.target.value)} />
          </div>
          <div>
            <label className="label">E-mail de l&apos;auteur correspondant</label>
            <input type="email" className="input" value={corr} onChange={(e) => setCorr(e.target.value)} />
          </div>
          <div className="sm:col-span-2">
            <label className="label">Épithète de la nouvelle espèce (si l&apos;un de vos génomes est une espèce nouvelle)</label>
            <input className="input" placeholder="ex. sabaoui  →  Genre sabaoui sp. nov." value={epithet} onChange={(e) => setEpithet(e.target.value.trim())} />
          </div>
          <div>
            <label className="label">Valeurs de la heatmap ANI/AAI</label>
            <select className="input" value={decimals} onChange={(e) => setDecimals(Number(e.target.value))}>
              <option value={0}>Sans décimale (95)</option>
              <option value={1}>1 décimale (95.3)</option>
              <option value={2}>2 décimales (95.32)</option>
            </select>
          </div>
          <div>
            <label className="label">Heatmap : paire d&apos;indices affichée</label>
            <div className="grid grid-cols-2 gap-2">
              {[{ v: heatA, set: setHeatA, t: "Triangle supérieur" }, { v: heatB, set: setHeatB, t: "Triangle inférieur" }].map((x) => (
                <label key={x.t} className="text-xs text-slate-500">{x.t}
                  <select className="input mt-1" value={x.v} onChange={(e) => x.set(e.target.value)}>
                    <option value="ANI">ANI</option>
                    <option value="AAI">AAI</option>
                    <option value="cAAI">cAAI (AAI du protéome core)</option>
                    <option value="POCP">POCPu</option>
                  </select>
                </label>
              ))}
            </div>
            {heatA === heatB && <p className="mt-1 text-xs text-amber-700">Choisissez deux indices différents.</p>}
          </div>
          <div>
            <label className="label">Distribution des fréquences (histogramme, méthode de Du et al. 2023)</label>
            <div className="mt-1 flex flex-wrap gap-4 text-sm">
              {["ANI", "AAI", "cAAI", "POCP"].map((m) => (
                <label key={m} className="flex items-center gap-1.5">
                  <input type="checkbox" checked={distM.includes(m)}
                    onChange={(e) => setDistM((all) => (e.target.checked ? [...all, m] : all.filter((x) => x !== m)))} />
                  {m === "POCP" ? "POCPu" : m}
                </label>
              ))}
            </div>
            <p className="hint mt-1">Aucune case cochée = pas d&apos;histogramme. POCPu (heatmap ou histogramme) est alors calculé
              entre toutes les paires de souches types, ce qui allonge l&apos;analyse.</p>
          </div>
          <div className="sm:col-span-2 rounded-xl bg-slate-50 p-4 ring-1 ring-slate-200">
            <div className="mb-2 text-sm font-semibold">Analyses complémentaires</div>
            <label className="flex items-start gap-2 text-sm">
              <input type="checkbox" className="mt-0.5" checked={smash} onChange={(e) => setSmash(e.target.checked)} />
              <span><b>antiSMASH</b> (gènes de métabolites secondaires) : génomes envoyés au serveur officiel, qui a toujours la
                dernière version ; tableau comparatif et figure des régions par type, avec les clusters connus les plus proches (MIBiG).</span>
            </label>
            <label className="mt-2 flex items-start gap-2 text-sm">
              <input type="checkbox" className="mt-0.5" checked={gtdbtk} onChange={(e) => setGtdbtk(e.target.checked)} />
              <span><b>Arbre phylogénomique GTDB-Tk</b> (120 marqueurs bac120, alignement masqué GTDB, FastTree WAG+Gamma), en plus de
                l&apos;arbre EasyCGTree.</span>
            </label>
            <label className="mt-2 flex items-start gap-2 text-sm">
              <input type="checkbox" className="mt-0.5" checked={cazy} onChange={(e) => setCazy(e.target.checked)} />
              <span><b>CAZymes</b> (run_dbcan, dbCAN) : enzymes actives sur les glucides (GH, GT, PL, CE, AA, CBM) de vos souches ou de la
                paire à reclasser et des souches types les plus proches ; tableau et figure.</span>
            </label>
            <label className="mt-2 flex items-start gap-2 text-sm">
              <input type="checkbox" className="mt-0.5" checked={osmo} onChange={(e) => setOsmo(e.target.checked)} />
              <span><b>Osmoadaptation</b> : présence et nombre de copies des gènes de l&apos;ectoïne, du tréhalose, de la glycine
                bétaïne/proline et des transports K⁺/Na⁺ (Empadinhas &amp; Costa 2008), comparés entre vos souches ou la paire à reclasser
                et les souches types les plus proches.</span>
            </label>
          </div>
          <div>
            <label className="label">Calcul de l&apos;AAI</label>
            <select className="input" value={aaiTool} onChange={(e) => setAaiTool(e.target.value)}>
              <option value="fastaai">FastAAI, valeurs &gt; 90 % recalculées exactement (défaut, rapide)</option>
              <option value="exact">AAI exacte pour toutes les paires (meilleurs hits réciproques, DIAMOND ; plus long)</option>
            </select>
            <label className="mt-2 flex items-start gap-2 text-sm">
              <input type="checkbox" className="mt-0.5" checked={caai} onChange={(e) => setCaai(e.target.checked)} />
              <span>Calculer aussi le <b>core AAI (cAAI)</b> : AAI sur les protéines core de l&apos;arbre core génome, ajoutée au tableau ANI/AAI</span>
            </label>
          </div>
          <div>
            <label className="label">Calcul de l&apos;ANI</label>
            <select className="input" value={aniTool} onChange={(e) => setAniTool(e.target.value)}>
              <option value="fastani">FastANI (défaut, le plus cité)</option>
              <option value="skani">skani (plus rapide, robuste sur les génomes fragmentés)</option>
            </select>
          </div>
          <div>
            <label className="label">POCPu (rang du genre) : espèces voisines comparées</label>
            <input type="number" min={2} max={15} className="input" value={pocpN} onChange={(e) => setPocpN(Number(e.target.value) || 5)} />
            <p className="hint mt-1">Calculé pour vos souches contre les N souches types les plus proches, et entre ces souches types.</p>
          </div>
          <div className="sm:col-span-2 rounded-xl bg-slate-50 p-4 ring-1 ring-slate-200">
            <div className="mb-2 text-sm font-semibold">Arbres du 16S (méthodes et modèles, comme EasyCGTree)</div>
            <div className="grid gap-3 sm:grid-cols-4">
              <label className="text-xs text-slate-600">Programme ML
                <select className="input mt-1" value={t16App} onChange={(e) => setT16App(e.target.value)}>
                  <option value="iqtree">IQ-TREE (défaut)</option>
                  <option value="raxml">RAxML-NG</option>
                  <option value="fasttree">FastTree (approché, rapide)</option>
                </select>
              </label>
              <label className="text-xs text-slate-600">Modèle ML
                <select className="input mt-1" value={t16Model} onChange={(e) => setT16Model(e.target.value)}>
                  <option value="auto">Automatique (ModelFinder, BIC)</option>
                  <option value="GTR+F+I+G4">GTR+I+G</option>
                  <option value="GTR+F+G4">GTR+G</option>
                  <option value="TN93+F+G4">TN93+G (Tamura–Nei)</option>
                  <option value="HKY+F+G4">HKY+G</option>
                  <option value="K2P+G4">K2P+G (Kimura 2-paramètres)</option>
                  <option value="JC">Jukes–Cantor</option>
                </select>
              </label>
              <label className="text-xs text-slate-600">Supports ML
                <select className="input mt-1" value={t16Support} onChange={(e) => setT16Support(e.target.value)} disabled={t16App !== "iqtree"}>
                  <option value="ufboot">UFBoot2 + SH-aLRT (défaut)</option>
                  <option value="bootstrap">Bootstrap standard (plus long)</option>
                </select>
              </label>
              <div />
            </div>
            <div className="mt-3 text-xs font-semibold text-slate-700">Arbre de distances (NJ)</div>
            <div className="grid gap-3 sm:grid-cols-3">
              <label className="text-xs text-slate-600">Programme
                <select className="input mt-1" value={t16NjApp} onChange={(e) => setT16NjApp(e.target.value)}>
                  <option value="rapidnj">RapidNJ (défaut)</option>
                  <option value="fastme">FastME</option>
                </select>
              </label>
              <label className="text-xs text-slate-600">Algorithme
                <select className="input mt-1" value={t16NjMethod} onChange={(e) => setT16NjMethod(e.target.value)}>
                  <option value="nj">Neighbour-joining (défaut)</option>
                  <option value="bionj">BIONJ (FastME)</option>
                </select>
              </label>
              <label className="text-xs text-slate-600">Modèle de distance
                <select className="input mt-1" value={t16Nj} onChange={(e) => setT16Nj(e.target.value)}>
                  <option value="kimura">Kimura 2-paramètres (défaut)</option>
                  <option value="jc">Jukes–Cantor</option>
                  <option value="tn93">Tamura–Nei (FastME)</option>
                  <option value="f84">F84 (FastME)</option>
                  <option value="logdet">LogDet (FastME)</option>
                  <option value="p">Distance p non corrigée (FastME)</option>
                </select>
              </label>
            </div>
            <div className="mt-3 text-xs font-semibold text-slate-700">Arbre de parcimonie (MP)</div>
            <div className="grid gap-3 sm:grid-cols-3">
              <label className="text-xs text-slate-600">Programme
                <select className="input mt-1" value={t16MpApp} onChange={(e) => setT16MpApp(e.target.value)}>
                  <option value="mpboot">MPBoot (défaut, bootstrap rapide)</option>
                  <option value="phylip">PHYLIP DNAPARS (bootstrap standard + consensus)</option>
                </select>
              </label>
            </div>
            <p className="hint mt-2">RAxML-NG fait toujours un bootstrap standard ; FastTree donne des supports SH-like. BIONJ et les modèles
              Tamura–Nei, F84, LogDet et p passent par FastME. La parcimonie ne dépend pas d&apos;un modèle. Les méthodes et légendes du
              manuscrit suivent ces choix.</p>
          </div>
          <div className="sm:col-span-2 rounded-xl bg-slate-50 p-4 ring-1 ring-slate-200">
            <div className="mb-2 text-sm font-semibold">Arbre du core génome (EasyCGTree)</div>
            <div className="grid gap-3 sm:grid-cols-4">
              <label className="text-xs text-slate-600">Méthode
                <select className="input mt-1" value={coreTree} onChange={(e) => setCoreTree(e.target.value)}>
                  <option value="sm">Supermatrice (défaut)</option>
                  <option value="st">Supertree (ASTRAL)</option>
                  <option value="cs">Arbre consensus</option>
                </select>
              </label>
              <label className="text-xs text-slate-600">Programme
                <select className="input mt-1" value={coreApp} onChange={(e) => setCoreApp(e.target.value)}>
                  <option value="fasttree">FastTree (défaut, rapide)</option>
                  <option value="iqtree">IQ-TREE (plus long)</option>
                </select>
              </label>
              <label className="text-xs text-slate-600">Jeu de gènes
                <select className="input mt-1" value={coreHmm} onChange={(e) => setCoreHmm(e.target.value)}>
                  {["bac120", "ubcg2", "ubcg1", "bac52", "rp1", "rp2", "essential", "uacg"].map((h) => <option key={h} value={h}>{h}{h === "bac120" ? " (défaut)" : ""}</option>)}
                </select>
              </label>
              <label className="text-xs text-slate-600">Nettoyage trimAl
                <select className="input mt-1" value={coreTrim} onChange={(e) => setCoreTrim(e.target.value)}>
                  <option value="strict">strict (défaut)</option>
                  <option value="gappyout">gappyout</option>
                  <option value="strictplus">strictplus</option>
                </select>
              </label>
            </div>
          </div>
          <div className="sm:col-span-2">
            <label className="label">Chimiotaxonomie : genres à comparer (facultatif)</label>
            <div className="space-y-2">
              {chemoRows.map((r, i) => (
                <div key={i} className="flex flex-wrap items-center gap-2">
                  <input className="input min-w-48 flex-1" placeholder={["ex. Saccharopolyspora", "ex. Lentzea", "ex. Saccharothrix", "ex. Nocardiopsis"][i % 4]}
                    value={r.genus} onChange={(e) => setChemoRows((l) => l.map((x, j) => (j === i ? { ...x, genus: e.target.value } : x)))} />
                  <label className="flex items-center gap-1.5 text-sm text-slate-600">
                    n =
                    <input type="number" min={2} max={200} className="input w-24" placeholder="toutes" value={r.n}
                      onChange={(e) => setChemoRows((l) => l.map((x, j) => (j === i ? { ...x, n: e.target.value } : x)))} />
                  </label>
                  {chemoRows.length > 1 && (
                    <button type="button" className="text-slate-400 hover:text-rose-600" onClick={() => setChemoRows((l) => l.filter((_, j) => j !== i))}>✕</button>
                  )}
                </div>
              ))}
              <button type="button" className="text-sm font-medium text-teal-700 hover:underline" onClick={() => setChemoRows((l) => [...l, { genus: "", n: "" }])}>+ Ajouter un genre</button>
            </div>
            <label className="mt-3 flex items-start gap-2 text-sm">
              <input type="checkbox" className="mt-0.5" checked={chemoAuto} onChange={(e) => setChemoAuto(e.target.checked)} />
              <span>
                <b>Détecter automatiquement les genres voisins les plus proches</b> (16S de votre souche comparée aux souches types, BLAST) :
                les 4 genres les plus proches sont ajoutés, avec au plus{" "}
                <input type="number" min={2} max={200} className="input inline-block w-20 py-1" value={chemoAutoN} onChange={(e) => setChemoAutoN(e.target.value)} disabled={!chemoAuto} />{" "}
                espèces chacun. Les genres saisis ci-dessus s&apos;y ajoutent.
              </span>
            </label>
            <div className="mt-4 rounded-xl bg-slate-50 p-3 ring-1 ring-slate-200">
              <div className="text-sm font-medium text-slate-700">Annotations de souches de référence absentes de BV-BRC</div>
              <p className="hint mt-0.5">Pour une souche type dont le génome n&apos;est pas annoté dans BV-BRC : nom de l&apos;espèce + fichier d&apos;annotation
                (export BV-BRC, RAST, Prokka ou Bakta : TSV, CSV ou Excel avec les numéros EC). Elle est ajoutée à son genre dans la chimiotaxonomie.</p>
              <div className="mt-2 flex flex-wrap items-center gap-2">
                <input className="input min-w-56 flex-1" placeholder="Espèce, ex. Lentzea albida" value={newRefSp} onChange={(e) => setNewRefSp(e.target.value)} />
                <label className={`btn-secondary cursor-pointer ${/^[A-Z][a-z]+ [a-z]/.test(newRefSp.trim()) ? "" : "pointer-events-none opacity-50"}`}>
                  Choisir le fichier…
                  <input type="file" className="hidden" accept=".tsv,.csv,.txt,.xlsx,.xls,.gff,.gff3"
                    onChange={(e) => { const f = e.target.files?.[0]; if (f) { setRefAnnots((l) => [...l, { species: newRefSp.trim(), file: f }]); setNewRefSp(""); } e.target.value = ""; }} />
                </label>
              </div>
              {refAnnots.length > 0 && (
                <ul className="mt-2 divide-y divide-slate-200 text-sm">
                  {refAnnots.map((r, i) => (
                    <li key={i} className="flex items-center gap-3 py-1.5">
                      <i className="flex-1">{r.species}</i>
                      <span className="text-xs text-slate-500">{r.file.name}</span>
                      {!busy && <button type="button" className="text-slate-400 hover:text-rose-600" onClick={() => setRefAnnots((l) => l.filter((_, j) => j !== i))}>✕</button>}
                    </li>
                  ))}
                </ul>
              )}
            </div>
            <div className="mt-3 rounded-xl bg-slate-50 p-3 ring-1 ring-slate-200">
              <div className="text-sm font-medium text-slate-700">Matrice de référence (facultatif)</div>
              <p className="hint mt-0.5">Pour refaire exactement une étude précédente : déposez sa matrice (format du Dataset S1 : colonnes
                « Pathway name », « Pathway ID », « EC number », puis une colonne par souche). Ses souches nommées « Genre espèce » deviennent
                le jeu de référence, à la place de la sélection automatique dans BV-BRC (les genres voisins ci-dessus ne sont alors pas
                utilisés). Votre souche vient de son annotation BV-BRC ; sans annotation, les autres colonnes de la matrice (par ex. « H148 ») sont utilisées.</p>
              <div className="mt-2 flex flex-wrap items-center gap-2">
                <label className="btn-secondary cursor-pointer">
                  {refMatrix ? "Changer de fichier…" : "Choisir la matrice…"}
                  <input type="file" className="hidden" accept=".xlsx,.xls,.csv,.tsv,.txt"
                    onChange={(e) => { const f = e.target.files?.[0]; if (f) setRefMatrix(f); e.target.value = ""; }} />
                </label>
                {refMatrix && <span className="text-xs text-slate-600">{refMatrix.name}
                  {!busy && <button type="button" className="ml-2 text-slate-400 hover:text-rose-600" onClick={() => setRefMatrix(null)}>✕</button>}</span>}
              </div>
            </div>
            <p className="hint mt-1">n = nombre maximal d&apos;espèces (souches types) du genre à inclure ; vide = toutes celles qui ont un génome annoté (40 au plus). Si le genre en a plus, on garde les génomes de meilleure qualité (CheckM). Vous pouvez aussi indiquer ici le genre de votre souche pour limiter son nombre d&apos;espèces.</p>
            <p className="hint mt-1">Le genre étudié est ajouté automatiquement. Pour vos souches, joignez leur annotation BV-BRC (bouton « + Annotation BV-BRC »). Laisser vide pour ne pas faire cette analyse.</p>
          </div>
        </div>
      </details>

      {err && <p className="rounded-xl bg-rose-50 px-4 py-3 text-sm text-rose-700 ring-1 ring-rose-200">{err}</p>}
      <div className="flex items-center justify-between gap-4">
        <p className="text-xs text-slate-500">Le calcul démarre en général dans les 10 à 20 minutes, puis dure de 30 min à quelques heures.</p>
        <button className="btn-primary px-6 py-3 text-base" disabled={busy || (!parsed && (url.trim() !== "" || genomes.filter((g) => g.role === "strain").length + accStrains.length === 0))}>
          {busy ? "Envoi en cours…" : "Lancer l'analyse"}
        </button>
      </div>
    </form>
  );
}
