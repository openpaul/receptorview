// Copy pinned third-party browser libraries into web/vendor (generated, gitignored).
// Run from tools/ after `npm ci`, or via `pixi run vendor`.
import { build } from "esbuild";
import { copyFileSync, mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const nm = join(here, "node_modules");
const out = process.env.VENDOR_OUT ?? join(here, "..", "web", "vendor");
mkdirSync(join(out, "ort"), { recursive: true });

const version = (p) => JSON.parse(readFileSync(join(nm, p, "package.json"), "utf8")).version;
const licence = (p, fallback) => {
  let text = fallback;
  try {
    text = readFileSync(join(nm, p, "LICENSE"), "utf8");
  } catch {}
  return `=== ${p} ${version(p)} ===\n${text}\n`;
};

// hyparquet + compressors as one ES module
await build({
  entryPoints: [join(here, "hyparquet-entry.js")],
  bundle: true,
  format: "esm",
  minify: true,
  outfile: join(out, "hyparquet.js"),
  logLevel: "warning",
});

// onnxruntime-web: WASM-only build (no WebGPU), single-threaded on Pages (no COOP/COEP)
for (const f of ["ort.wasm.min.mjs", "ort-wasm-simd-threaded.mjs", "ort-wasm-simd-threaded.wasm"]) {
  const from = join(nm, "onnxruntime-web", "dist", f);
  // the .mjs files may point at a source map we don't ship; DevTools then reports a 404
  if (f.endsWith(".mjs")) writeFileSync(join(out, "ort", f), readFileSync(from, "utf8").replace(/\n?\/\/# sourceMappingURL=\S+\s*$/, "\n"));
  else copyFileSync(from, join(out, "ort", f));
}

// 3Dmol.js viewer
copyFileSync(join(nm, "3dmol", "build", "3Dmol-min.js"), join(out, "3Dmol-min.js"));

writeFileSync(
  join(out, "LICENSES.txt"),
  [licence("hyparquet"), licence("hyparquet-compressors"), licence("onnxruntime-web", "MIT License. Copyright (c) Microsoft Corporation. https://github.com/microsoft/onnxruntime/blob/main/LICENSE"), licence("3dmol")].join("\n"),
);
console.log(`vendored into ${out}`);
