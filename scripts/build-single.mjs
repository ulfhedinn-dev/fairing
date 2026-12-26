// Packs the built page and the solver into one HTML file that opens from disk.
import { readFileSync, readdirSync, writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";

const dist = fileURLToPath(new URL("../dist/", import.meta.url));
const asset = (end) => {
  const name = readdirSync(`${dist}assets`).find((f) => f.endsWith(end));
  if (!name) throw new Error(`no ${end} file in dist/assets; run the build first`);
  return readFileSync(`${dist}assets/${name}`, "utf8");
};

const wasm = readFileSync(`${dist}fairing.wasm`).toString("base64");
// Inside a script element, only a closing tag could end the script early.
const script = asset(".js").replaceAll("</script", "<\\/script");

const page = readFileSync(`${dist}index.html`, "utf8")
  .replace(/\s*<script type="module"[^>]*><\/script>/, "")
  .replace(/\s*<link rel="stylesheet"[^>]*>/, () => `\n    <style>${asset(".css")}</style>`)
  .replace(
    "</body>",
    () =>
      `  <script>globalThis.fairingWasm = "data:application/wasm;base64,${wasm}";</script>\n` +
      `    <script type="module">${script}</script>\n  </body>`,
  );

const out = `${dist}fairing-single.html`;
writeFileSync(out, page);
console.log(`dist/fairing-single.html: ${(page.length / 1024).toFixed(0)} kB`);
