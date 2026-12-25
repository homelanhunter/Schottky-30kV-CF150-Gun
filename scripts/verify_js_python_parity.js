// Automated Node.js verification checking exact parity between embedded JS solvers
// in Schottky_30kV_CF150_Gun_Simulator.html and Python JSON outputs (EO + UHV).
const fs = require("fs");
const path = require("path");
const vm = require("vm");

const root = path.resolve(__dirname, "..");
const html = fs.readFileSync(path.join(root, "results", "Schottky_30kV_CF150_Gun_Simulator.html"), "utf8");
const m = html.match(/<script>([\s\S]*?)<\/script>/);
if (!m) throw new Error("No <script> block found");

// Strip DOM init() call so we can evaluate pure physics functions in Node vm
const scriptBody = m[1].replace(/\ninit\(\);\s*$/, "\nmodule.exports = { DATA, solveEoPointJS, solveUhvJS };");
const sandbox = { module: { exports: {} }, Math, console, Number, Array, Object };
vm.runInNewContext(scriptBody, sandbox);
const { DATA, solveEoPointJS, solveUhvJS } = sandbox.module.exports;

let ok = true;

console.log("=== 1. EO Relativistic Symplectic Paraxial JS vs Python Parity ===");
for (const ref of DATA.eo.sweep_results) {
  if (![1.0, 4.2, 10.0].includes(ref.V_aic_rel_kV)) continue;
  const js = solveEoPointJS(ref.V_cath_kV, ref.V_aic_rel_kV, 0.80);
  const diffM = Math.abs(js.M_alpha - ref.M_alpha);
  const diffIp = Math.abs(js.Ip_eff - ref.I_prime_eff_mA_sr) / Math.max(ref.I_prime_eff_mA_sr, 1e-9);
  const pass = diffM <= 1.5e-4 && diffIp < 2e-3 && js.Werr < 1e-12;
  if (!pass) ok = false;
  console.log(
    `  Vc=${ref.V_cath_kV}kV AIC=+${ref.V_aic_rel_kV}kV | M_alpha JS=${js.M_alpha.toFixed(5)} Py=${ref.M_alpha.toFixed(4)} (abs=${diffM.toExponential(1)}) | Ip rel=${diffIp.toExponential(1)} | W_err=${js.Werr.toExponential(1)} | ${pass ? "PASS" : "FAIL"}`
  );
}

console.log("=== 2. UHV 3-Node 6-Species JS vs Python Parity ===");
for (const [label, key, closed, ref] of [
  ["StarCell 20L (Louver)", "lower_starcell_20", false, DATA.uhv.baseline_starcell_20L],
  ["NEXTorr HV200 (Louver)", "lower_nextorr_hv200", false, DATA.uhv.baseline_nextorr_hv200],
  ["Closed-Cup Baseline", "lower_nextorr_hv200", true, DATA.uhv.closed_cup_comparison],
]) {
  const js = solveUhvJS(key, 0.80, 3.0e-5, closed);
  const dTip = Math.abs(js.P_tip - ref.P_tip_cavity_torr) / ref.P_tip_cavity_torr;
  const dLo = Math.abs(js.P_lower - ref.P_lower_chamber_torr) / ref.P_lower_chamber_torr;
  const pass = dTip < 5e-3 && dLo < 5e-3;
  if (!pass) ok = false;
  console.log(
    `  ${label} | P_tip JS=${js.P_tip.toExponential(3)} Py=${ref.P_tip_cavity_torr.toExponential(3)} (rel=${dTip.toExponential(1)}) | P_lo rel=${dLo.toExponential(1)} | ${pass ? "PASS" : "FAIL"}`
  );
}

if (!ok) {
  console.error("PARITY CHECK FAILED");
  process.exit(1);
}
console.log("=== ALL JS-PYTHON PARITY CHECKS PASSED ===");
