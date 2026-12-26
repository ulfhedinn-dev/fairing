// Compiles the solver and puts it where the web app expects it.
import { execFileSync } from "node:child_process";
import { copyFileSync, mkdirSync, statSync } from "node:fs";
import { fileURLToPath } from "node:url";

const root = fileURLToPath(new URL("..", import.meta.url));
const target = "wasm32-unknown-unknown";

execFileSync("cargo", ["build", "--release", "--locked", "-p", "fairing-wasm", "--target", target], {
  cwd: root,
  stdio: "inherit",
  env: { ...process.env, RUSTFLAGS: `${process.env.RUSTFLAGS ?? ""} -C target-feature=+simd128` },
});

mkdirSync(`${root}web/public`, { recursive: true });
const out = `${root}web/public/fairing.wasm`;
copyFileSync(`${root}target/${target}/release/fairing_wasm.wasm`, out);
console.log(`fairing.wasm: ${(statSync(out).size / 1024).toFixed(0)} kB`);
