import type { Metadata } from "next";
import { Inter, Source_Serif_4 } from "next/font/google";
import Link from "next/link";
import "./globals.css";
import { currentUser } from "@/lib/auth";
import LogoutButton from "@/components/LogoutButton";

const inter = Inter({ subsets: ["latin"], variable: "--font-inter" });
const serif = Source_Serif_4({ subsets: ["latin"], variable: "--font-serif" });

export const metadata: Metadata = {
  title: "TAXOGENOMICS",
  description: "Réévaluation taxogénomique des procaryotes : du lien LPSN au manuscrit IJSEM",
  icons: { icon: "/icon.svg" },
};

export default async function RootLayout({ children }: { children: React.ReactNode }) {
  const user = await currentUser();
  return (
    <html lang="fr" className={`${inter.variable} ${serif.variable}`}>
      <body className="min-h-screen font-sans">
        <header className="border-b border-slate-200 bg-white/80 backdrop-blur sticky top-0 z-20">
          <div className="mx-auto flex max-w-6xl items-center justify-between px-5 py-3.5">
            <Link href="/" className="flex items-center gap-2.5">
              {/* eslint-disable-next-line @next/next/no-img-element */}
              <img src="/icon.svg" alt="" className="h-8 w-8" />
              <span className="text-lg font-bold tracking-tight text-slate-900">TAXOGENOMICS</span>
            </Link>
            {user && (
              <nav className="flex items-center gap-2">
                <Link href="/" className="rounded-lg px-3 py-2 text-sm font-medium text-slate-600 hover:bg-slate-100">Mes analyses</Link>
                <Link href="/models" className="rounded-lg px-3 py-2 text-sm font-medium text-slate-600 hover:bg-slate-100">Articles modèles</Link>
                {user.isAdmin && <Link href="/admin" className="rounded-lg px-3 py-2 text-sm font-medium text-slate-600 hover:bg-slate-100">Utilisateurs</Link>}
                <Link href="/new" className="btn-primary">+ Nouvelle analyse</Link>
                <span className="ml-2 hidden text-xs text-slate-500 md:inline">{user.email}</span>
                <LogoutButton />
              </nav>
            )}
          </div>
        </header>
        <main className="mx-auto max-w-6xl px-5 py-8">{children}</main>
        <footer className="mx-auto max-w-6xl px-5 pb-10 text-xs text-slate-400">
          Méthodologie : Bouznada et al. 2026 (IJSEM 76:007329 ; Biologia 81:137). Les résultats et le manuscrit sont des
          brouillons à vérifier par les auteurs.
        </footer>
      </body>
    </html>
  );
}
