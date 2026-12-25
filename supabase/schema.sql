-- Schéma Supabase du site TAXOGENOMICS
-- À coller une seule fois dans Supabase > SQL Editor > New query > Run.
-- Seule la clé secrète (secret / service_role) donne accès aux données : elle n'est stockée
-- que dans Vercel et dans les secrets GitHub, jamais dans le navigateur ni dans le code.

create table if not exists public.taxo_analyses (
  id uuid primary key default gen_random_uuid(),
  created_at timestamptz not null default now(),
  title text not null,
  lpsn_url text not null,
  options jsonb not null default '{}'::jsonb,
  user_genomes jsonb not null default '[]'::jsonb,   -- [{name, path, size}]
  status text not null default 'queued',
    -- queued | running | waiting_tygs | tygs_queued | done | error
  step text,
  steps_done text[] not null default '{}',
  log text not null default '',
  error text,
  results jsonb,
  tygs_url text,
  tygs_file text,
  started_at timestamptz,
  finished_at timestamptz,
  heartbeat_at timestamptz,
  run_url text,
  user_id uuid references auth.users(id) on delete set null,   -- propriétaire de l'analyse
  user_email text
);

create index if not exists taxo_analyses_status_idx on public.taxo_analyses (status, created_at);
create index if not exists taxo_analyses_user_idx on public.taxo_analyses (user_id, created_at desc);

alter table public.taxo_analyses enable row level security;

-- Les nouveaux projets Supabase n'accordent plus de droits par défaut sur les tables :
-- on les donne explicitement à la seule clé secrète (service_role).
grant usage on schema public to service_role;
grant select, insert, update, delete on public.taxo_analyses to service_role;
revoke all on public.taxo_analyses from anon, authenticated;

-- Aucune politique pour anon/authenticated : la table est fermée à tout le monde
-- sauf à la clé secrète (service_role), qui contourne ces règles.

-- Prise d'une tâche par le moteur de calcul (atomique)
create or replace function public.taxo_claim(p_run_url text)
returns setof public.taxo_analyses
language plpgsql
security definer
set search_path = public
as $$
declare r public.taxo_analyses;
begin
  -- tâches bloquées (moteur coupé) : remises en erreur après 6 h sans signe de vie
  update taxo_analyses set status = 'error',
         error = 'Le calcul a été interrompu (limite de 6 h ou coupure). Cliquez sur Relancer.'
   where status = 'running' and coalesce(heartbeat_at, started_at) < now() - interval '40 minutes';

  select * into r from taxo_analyses
   where status in ('queued', 'tygs_queued')
   order by created_at
   for update skip locked
   limit 1;
  if not found then
    return;
  end if;
  update taxo_analyses
     set status = 'running', started_at = now(), heartbeat_at = now(), run_url = p_run_url,
         error = null,
         options = options || jsonb_build_object('mode', case when r.status = 'tygs_queued' then 'tygs' else 'full' end)
   where id = r.id
   returning * into r;
  return next r;
end;
$$;

revoke execute on function public.taxo_claim(text) from public, anon, authenticated;
grant execute on function public.taxo_claim(text) to service_role;

-- Stockage des fichiers (génomes déposés, résultats)
insert into storage.buckets (id, name, public)
values ('taxo', 'taxo', false)
on conflict (id) do nothing;

-- Le stockage « taxo » est privé : aucune politique publique, seule la clé secrète y accède.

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
