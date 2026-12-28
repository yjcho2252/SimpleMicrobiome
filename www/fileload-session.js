(() => {
  const storeName = "sessions";
  const appPath = location.pathname.replace(/\/+$/, "") || "/";

  function openStore() {
    return new Promise((resolve, reject) => {
      const request = indexedDB.open("SimpleMicrobiome", 1);
      request.onupgradeneeded = () => request.result.createObjectStore(storeName);
      request.onsuccess = () => resolve(request.result);
      request.onerror = () => reject(request.error);
    });
  }

  async function useStore(mode, operation) {
    const database = await openStore();
    try {
      return await new Promise((resolve, reject) => {
        const transaction = database.transaction(storeName, mode);
        const request = operation(transaction.objectStore(storeName));
        transaction.oncomplete = () => resolve(request.result);
        transaction.onabort = () => reject(transaction.error);
      });
    } finally {
      database.close();
    }
  }

  document.addEventListener("click", async (event) => {
    const button = event.target.closest(".fileload-session-save, .fileload-session-load");
    if (!button || button.matches(":disabled")) return;

    const actions = button.closest(".fileload-session-actions");
    if (actions.getAttribute("aria-busy") === "true") return;

    // Preserve the existing Amplicon key and isolate the Shotgun snapshot.
    const sessionKey = actions.dataset.mode === "shotgun" ? [appPath, "shotgun"] : appPath;
    const status = actions.querySelector(".fileload-session-status");
    const saving = button.classList.contains("fileload-session-save");
    actions.setAttribute("aria-busy", "true");
    status.textContent = saving ? "Saving session…" : "Reading saved session…";

    try {
      if (saving) {
        const link = actions.querySelector(".fileload-session-data");
        if (!link.getAttribute("href")) throw new Error("Session data is unavailable.");

        const response = await fetch(link.href, { cache: "no-store" });
        if (!response.ok || !response.headers.get("Content-Type")?.includes("application/json")) {
          throw new Error("Session data is unavailable.");
        }
        const data = await response.blob();
        if (data.size > Number(actions.dataset.maxBytes)) {
          status.textContent = "Session exceeds the upload limit. The previous save was kept.";
          return;
        }
        await useStore("readwrite", (store) => store.put(data, sessionKey));
        status.textContent = "Session saved in this browser.";
      } else {
        const data = await useStore("readonly", (store) => store.get(sessionKey));
        if (!data) {
          status.textContent = "No saved session in this browser.";
          return;
        }

        const input = actions.querySelector('input[type="file"]');
        const transfer = new DataTransfer();
        transfer.items.add(new File([data], "session.json", { type: "application/json" }));
        input.files = transfer.files;
        input.dispatchEvent(new Event("change", { bubbles: true }));
        status.textContent = "";
      }
    } catch {
      status.textContent = saving ? "Could not save the session in this browser." :
        "Could not read the saved session.";
    } finally {
      actions.removeAttribute("aria-busy");
    }
  });
})();
