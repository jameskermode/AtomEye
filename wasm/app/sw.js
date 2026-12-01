// Service worker of the AtomEye application (wasm/app): keeps a copy of
// its own files, so that it starts without a network once it has been
// opened with one. Each file is answered from the copy straight away and
// fetched again in the background, so a new version shows on the start
// after next. Configurations opened from other sites are not kept.
const CACHE = "atomeye-app-1";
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
  if (request.method !== "GET" || url.origin !== scope.origin ||
      !url.pathname.startsWith(scope.pathname)) return;
  // the page is the same whatever follows the "?"
  const key = request.mode === "navigate" ? scope.href : url.origin + url.pathname;
  event.respondWith(caches.open(CACHE).then(async (cache) => {
    const cached = await cache.match(key);
    const fresh = fetch(request.mode === "navigate" ? key : request)
      .then((response) => {
        if (response.ok) cache.put(key, response.clone());
        return response;
      });
    if (!cached) return fresh;
    event.waitUntil(fresh.catch(() => undefined));
    return cached;
  }));
});
