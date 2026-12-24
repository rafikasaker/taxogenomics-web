import { notFound } from "next/navigation";
import { db } from "@/lib/supabase";
import AnalysisView from "@/components/AnalysisView";
import type { Analysis } from "@/lib/steps";

export const dynamic = "force-dynamic";

export default async function Page({ params }: { params: Promise<{ id: string }> }) {
  const { id } = await params;
  const { data } = await db().from("taxo_analyses").select("*").eq("id", id).single();
  if (!data) notFound();
  return <AnalysisView initial={data as Analysis} />;
}
