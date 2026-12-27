// Automated Node.js verification checking exact parity between embedded JS 4-node 6-species
// E-7 iterative solver in Schottky_v21_Viton75_Vacuum_Profile.html and Python JSON outputs.
const fs = require("fs");
const path = require("path");
const vm = require("vm");

const root = path.resolve(__dirname, "..");
const html = fs.readFileSync(path.join(root, "results", "Schottky_v21_Viton75_Vacuum_Profile.html"), "utf8");
const m = html.match(/<script>([\s\S]*?)<\/script>/);
if (!m) throw new Error("No <script> block found");

const scriptBody = m[1].replace(/\ninit\(\);\s*$/, "\nmodule.exports = { DATA, solve4NodeJS };");
const sandbox = { module: { exports: {} }, Math, console, Number, Array, Object };
vm.runInNewContext(scriptBody, sandbox);
const { DATA, solve4NodeJS } = sandbox.module.exports;

let ok = true;
console.log("=== Viton 75 Bottom-Seal 4-Node 6-Species JS vs Python Parity ===");

const checks = [
  ["Ambient 1 atm, Viton 75, ESD ON",  "ambient_1atm", "viton75", true,  0.80, 50, DATA.cases.ambient_esd_on],
  ["Ambient 1 atm, Viton 75, ESD OFF", "ambient_1atm", "viton75", false, 0.80, 50, DATA.cases.ambient_esd_off],
  ["Guard Vac 1e-7, Viton 75, ESD ON", "guard_vacuum", "viton75", true,  0.80, 50, DATA.cases.guard_vac_esd_on],
  ["Guard Vac 1e-7, Viton 75, ESD OFF","guard_vacuum", "viton75", false, 0.80, 50, DATA.cases.guard_vac_esd_off],
  ["Metal Seal Ref, ESD ON",           "ambient_1atm", "metal",   true,  0.80, 50, DATA.cases.metal_ref_esd_on],
];

for (const [label, env, seal, esd, ap, rh, ref] of checks) {
  const js = solve4NodeJS(env, seal, esd, ap, rh);
  const dTip = Math.abs(js.P_tip - ref.P_tip_torr) / ref.P_tip_torr;
  const dUp = Math.abs(js.P_upper - ref.P_upper_torr) / ref.P_upper_torr;
  const dLo = Math.abs(js.P_lower - ref.P_lower_torr) / ref.P_lower_torr;
  const dBore = Math.abs(js.P_bore - ref.P_bottom_bore_torr) / ref.P_bottom_bore_torr;
  const maxErr = Math.max(dTip, dUp, dLo, dBore);
  const pass = maxErr < 1e-6;
  if (!pass) ok = false;
  console.log(
    `  ${label.padEnd(36)} | P_tip=${js.P_tip.toExponential(3)} P_lo=${js.P_lower.toExponential(3)} P_bore=${js.P_bore.toExponential(3)} | maxRelErr=${maxErr.toExponential(2)} | ${pass ? "PASS" : "FAIL"}`
  );
}

// Check aperture extremes & RH sweep
for (const sw of DATA.sweeps.aperture_mm) {
  if (![0.3, 0.8, 2.0].includes(sw.ap_d_mm)) continue;
  const js = solve4NodeJS("ambient_1atm", "viton75", true, sw.ap_d_mm, 50);
  const err = Math.max(
    Math.abs(js.P_tip - sw.ambient_P_tip) / sw.ambient_P_tip,
    Math.abs(js.P_lower - sw.ambient_P_lower) / sw.ambient_P_lower
  );
  const pass = err < 1e-6;
  if (!pass) ok = false;
  console.log(`  Aperture D=${sw.ap_d_mm.toFixed(2)} mm | maxRelErr=${err.toExponential(2)} | ${pass ? "PASS" : "FAIL"}`);
}

for (const rhRow of DATA.sweeps.ambient_rh_pct) {
  if (![0, 50, 95].includes(rhRow.rh_pct)) continue;
  const js = solve4NodeJS("ambient_1atm", "viton75", true, 0.80, rhRow.rh_pct);
  const err = Math.max(
    Math.abs(js.P_lower - rhRow.P_lower_torr) / rhRow.P_lower_torr,
    Math.abs(js.P_bore - rhRow.P_bore_torr) / rhRow.P_bore_torr
  );
  const pass = err < 1e-6;
  if (!pass) ok = false;
  console.log(`  Ambient RH=${String(rhRow.rh_pct).padStart(2)}% | maxRelErr=${err.toExponential(2)} | ${pass ? "PASS" : "FAIL"}`);
}

if (!ok) {
  console.error("JS-PYTHON PARITY FAILED");
  process.exit(1);
}
console.log("=== ALL VITON 75 JS-PYTHON PARITY CHECKS PASSED (< 1e-6) ===");
