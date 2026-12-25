-- Migration « Articles modèles » (à exécuter une seule fois)
-- Supabase > SQL Editor > New query > coller tout > Run.
-- Chaque utilisateur garde ses propres articles modèles (PDF) pour la rédaction.

create table if not exists public.taxo_model_articles (
  id uuid primary key default gen_random_uuid(),
  user_id uuid not null references auth.users(id) on delete cascade,
  title text not null,
  kind text not null default 'any',          -- novel | reclassification | comparative | any
  file_path text not null,
  file_name text,
  size bigint,
  created_at timestamptz not null default now()
);
create index if not exists taxo_model_articles_user_idx on public.taxo_model_articles (user_id, created_at desc);
-- accès uniquement par le serveur (clé secrète) : aucune lecture directe depuis le navigateur
alter table public.taxo_model_articles enable row level security;
grant all on public.taxo_model_articles to service_role;
