# TAXOGENOMICS — site web

Réévaluation taxogénomique des procaryotes, du lien LPSN au brouillon de manuscrit IJSEM
(méthodologie de Bouznada et al. 2026, *IJSEM* 76:007329 et *Biologia* 81:137).

## Architecture

| Dossier | Rôle | Hébergement |
|---|---|---|
| `web/` | Site (formulaire, suivi, résultats) — Next.js | Vercel |
| `supabase/schema.sql` | Base de données et stockage des fichiers | Supabase |
| `worker/` + `.github/workflows/worker.yml` | Moteur de calcul : vérifie toutes les 10 min s'il y a une analyse en attente | GitHub Actions |
| `pipeline/` | Le pipeline scientifique (`taxogenomics.py`) et ses logiciels (`environment.yml`) | — |

Les génomes et résultats ne sont jamais stockés dans ce dépôt ni affichés dans les journaux
GitHub : ils restent dans Supabase (privé). La clé Supabase n'est présente que dans les
secrets GitHub et les variables d'environnement Vercel.

## Variables à configurer

- **GitHub** (Settings → Secrets and variables → Actions) : `SUPABASE_URL`, `SUPABASE_KEY` (clé secrète)
- **Vercel** (Settings → Environment Variables) : `SUPABASE_URL`, `SUPABASE_KEY`, `ADMIN_EMAILS` (adresse(s) e-mail de l’administratrice ; facultatif : `SUPABASE_PUBLISHABLE_KEY`, `SITE_URL`)

Voir le guide d'installation pas à pas (PDF) pour le détail.
