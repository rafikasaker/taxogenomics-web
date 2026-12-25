-- Migration « plusieurs utilisateurs » (à exécuter une seule fois)
-- Supabase > SQL Editor > New query > coller tout > Run.

-- 1. Chaque analyse appartient à un utilisateur
alter table public.taxo_analyses add column if not exists user_id uuid references auth.users(id) on delete set null;
alter table public.taxo_analyses add column if not exists user_email text;
create index if not exists taxo_analyses_user_idx on public.taxo_analyses (user_id, created_at desc);

-- 2. (Facultatif) rattacher les analyses déjà faites au compte de l'administratrice.
--    Remplacer l'adresse ci-dessous, retirer les deux tirets en début de ligne, puis Run.
-- update public.taxo_analyses a set user_id = u.id, user_email = u.email
--   from auth.users u where u.email = 'adresse.admin@exemple.fr' and a.user_id is null;
