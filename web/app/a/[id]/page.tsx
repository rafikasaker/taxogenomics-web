import { notFound, redirect } from "next/navigation";
import AnalysisView from "@/components/AnalysisView";
import type { Analysis } from "@/lib/steps";
import { currentUser, ownedAnalysis } from "@/lib/auth";

export const dynamic = "force-dynamic";

export default async function Page({ params }: { params: Promise<{ id: string }> }) {
  const user = await currentUser();
  if (!user) redirect("/login");
  const { id } = await params;
  const data = await ownedAnalysis(id, user);
  if (!data) notFound();
  return <AnalysisView initial={data as unknown as Analysis} />;
}
