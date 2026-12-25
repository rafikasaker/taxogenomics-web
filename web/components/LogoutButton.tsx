"use client";

export default function LogoutButton() {
  return (
    <button
      className="rounded-lg px-2.5 py-2 text-xs font-medium text-slate-500 hover:bg-slate-100"
      onClick={async () => {
        await fetch("/api/logout", { method: "POST" });
        window.location.href = "/login";
      }}
    >
      Déconnexion
    </button>
  );
}
