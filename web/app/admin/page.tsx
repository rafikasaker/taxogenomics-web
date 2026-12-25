import { redirect } from "next/navigation";
import { requireAdmin } from "@/lib/admin";
import AdminUsers from "@/components/AdminUsers";

export const dynamic = "force-dynamic";

export default async function AdminPage() {
  const admin = await requireAdmin();
  if (!admin) redirect("/");
  return <AdminUsers me={admin.id} />;
}
