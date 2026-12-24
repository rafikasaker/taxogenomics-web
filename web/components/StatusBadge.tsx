import { STATUS } from "@/lib/steps";

export default function StatusBadge({ status }: { status: string }) {
  const s = STATUS[status] ?? { label: status, tone: "bg-slate-100 text-slate-700 ring-slate-200" };
  const pulse = status === "running";
  return (
    <span className={`inline-flex items-center gap-1.5 rounded-full px-2.5 py-1 text-xs font-semibold ring-1 ${s.tone}`}>
      {pulse && <span className="h-1.5 w-1.5 animate-pulse rounded-full bg-sky-600" />}
      {s.label}
    </span>
  );
}
