// Service worker of the AtomEye application (wasm/app): keeps a copy of
// its own files, so that it starts without a network once it has been
// opened with one. Each file is answered from the copy straight away and
// fetched again in the background, so a new version shows on the start
// after next. Configurations opened from other sites are not kept.
const CACHE = "atomeye-app-2";
const SHELL = [
  "./", "atomeye.js", "atomeye-core.mjs", "demo.xyz", "manifest.webmanifest",
  "icon-192.png", "icon-512.png", "icon-maskable-512.png", "apple-touch-icon.png",
];

self.addEventListener("install", (event) => {
  event.waitUntil(
    caches.open(CACHE)
      .then((cache) => cache.addAll(SHELL.map((url) => new Request(url, { cache: "reload" }))))
      .then(() => self.skipWaiting()));
});

self.addEventListener("activate", (event) => {
  event.waitUntil(
    caches.keys()
      .then((names) => Promise.all(names
        .filter((name) => name.startsWith("atomeye-app-") && name !== CACHE)
        .map((name) => caches.delete(name))))
      .then(() => self.clients.claim()));
});

self.addEventListener("fetch", (event) => {
  const request = event.request;
  const url = new URL(request.url);
  const scope = new URL(self.registration.scope);
  // A file shared to the application from another one (the share_target
  // of the manifest): put it by for the page, and open the page.
  if (request.method === "POST" && url.origin === scope.origin &&
      url.pathname === scope.pathname + "share") {
    event.respondWith((async () => {
      try {
        const file = (await request.formData()).get("file");
        if (file && file.arrayBuffer) {
          const cache = await caches.open("atomeye-shared");
          await cache.put("file", new Response(await file.arrayBuffer(), {
            headers: { "X-Name": encodeURIComponent(file.name || "shared.xyz") },
          }));
        }
      } catch (e) {
        // nothing usable was shared: the page opens with the demo
      }
      return Response.redirect(scope.href + "?shared", 303);
    })());
    return;
  }
  if (request.method !== "GET" || url.origin !== scope.origin ||
      !url.pathname.startsWith(scope.pathname)) return;
  // only the application's own files: configurations served from the
  // same place (atomeye-serve) are always fetched, and never kept
  const name = url.pathname.slice(scope.pathname.length);
  if (!SHELL.includes(name === "" ? "./" : name)) return;
  // the page is the same whatever follows the "?"
  const key = name === "" ? scope.href : url.origin + url.pathname;
  event.respondWith(caches.open(CACHE).then(async (cache) => {
    const cached = await cache.match(key);
    const fresh = fetch(name === "" ? key : request)
      .then((response) => {
        if (response.ok) cache.put(key, response.clone());
        return response;
      });
    if (!cached) return fresh;
    event.waitUntil(fresh.catch(() => undefined));
    return cached;
  }));
});
