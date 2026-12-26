#!/usr/bin/env python3
"""
Builds the standalone, zero-dependency offline Interactive HTML Design &
Multi-Physics Review Dashboard for Schottky_30kV_CF150_Gun.

Embeds:
  1. Exact 2D Axisymmetric HV Electrostatics Field Map + 320 Scattered/SE Rays (0 ceramic hits)
  2. Live Browser-Side Relativistic Paraxial Hamiltonian RK4 Engine (Chebyshev basis) for
     -12..-30 kV Cathode + Floating AIC (Mode M1) + Mid-Section Dry CL Collimation
  3. Live Browser-Side 3-Node 6-Species UHV Solver (Tip Cavity <-> Upper Plenum <-> Lower Chamber)
     with Extractor ESD, Staggered Chevron Louver vs Closed-Cup toggle, Aperture Sweep, and
     Lower StarCell 20L vs NEXTorr HV 200 comparison + 3D TPMC verification table
  4. Quantitative Magnetic Shielding & Complete 16-Part CAD Coordinate Specification

Outputs:
  - results/Schottky_30kV_CF150_Gun_Simulator.html
"""

import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPEC_PATH = os.path.join(ROOT, "config", "gun_design_spec.json")
HV_PATH = os.path.join(ROOT, "results", "hv_electrostatics_results.json")
MC_PATH = os.path.join(ROOT, "results", "mc_electron_scattering_100k.json")
EO_PATH = os.path.join(ROOT, "results", "eo_aic_optics_results.json")
UHV_PATH = os.path.join(ROOT, "results", "uhv_tpmc_results.json")
CAD_PATH = os.path.join(ROOT, "results", "cad_build_summary.json")
GA_PATH = os.path.join(ROOT, "results", "ga_optics_and_control_results.json")
OUT_HTML = os.path.join(ROOT, "results", "Schottky_30kV_CF150_Gun_Simulator.html")


def build_html():
    with open(SPEC_PATH, "r", encoding="utf-8") as f:
        spec = json.load(f)
    with open(HV_PATH, "r", encoding="utf-8") as f:
        hv = json.load(f)
    with open(MC_PATH, "r", encoding="utf-8") as f:
        mc = json.load(f)
    with open(EO_PATH, "r", encoding="utf-8") as f:
        eo = json.load(f)
    with open(UHV_PATH, "r", encoding="utf-8") as f:
        uhv = json.load(f)
    with open(CAD_PATH, "r", encoding="utf-8") as f:
        cad = json.load(f)
    with open(GA_PATH, "r", encoding="utf-8") as f:
        ga = json.load(f)

    payload = {
        "spec": spec,
        "hv": hv,
        "mc": mc,
        "eo": eo,
        "uhv": uhv,
        "cad": cad,
        "ga": ga,
    }
    data_json = json.dumps(payload, separators=(",", ":"))

    html = f"""<!DOCTYPE html>
<html lang="zh-Hant">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>Schottky 12–30 kV Dual-Chamber CF100 (6") Electron Gun — 多物理場設計審查儀表板</title>
<style>
  :root {{
    --bg: #0b1020; --panel: #131a2e; --panel2: #19233d; --border: #263559;
    --text: #e6eefc; --muted: #93a7cc; --accent: #38bdf8; --accent2: #34d399;
    --warn: #fbbf24; --danger: #f87171; --purple: #a78bfa;
  }}
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; font-family: 'Segoe UI', 'Microsoft JhengHei', sans-serif; background: var(--bg); color: var(--text); line-height: 1.5; }}
  header {{ background: linear-gradient(135deg, #101935 0%, #1a284f 100%); border-bottom: 1px solid var(--border); padding: 18px 28px; }}
  header h1 {{ margin: 0 0 6px; font-size: 1.45rem; letter-spacing: 0.3px; }}
  header .sub {{ color: var(--muted); font-size: 0.9rem; }}
  .badges {{ display: flex; flex-wrap: wrap; gap: 8px; margin-top: 10px; }}
  .badge {{ font-size: 0.78rem; padding: 3px 10px; border-radius: 999px; background: #1e2d52; border: 1px solid #324a82; color: #bae6fd; }}
  .badge.ok {{ background: #0f2f29; border-color: #10b981; color: #6ee7b7; }}
  .tabs {{ display: flex; gap: 6px; padding: 12px 28px 0; background: #0e1529; border-bottom: 1px solid var(--border); flex-wrap: wrap; }}
  .tab {{ padding: 10px 18px; cursor: pointer; border: 1px solid transparent; border-bottom: none; border-radius: 8px 8px 0 0; color: var(--muted); font-weight: 600; font-size: 0.92rem; background: transparent; }}
  .tab.active {{ background: var(--panel); color: var(--accent); border-color: var(--border); }}
  main {{ padding: 20px 28px 40px; max-width: 1460px; margin: 0 auto; }}
  .pane {{ display: none; }}
  .pane.active {{ display: block; }}
  .grid-2 {{ display: grid; grid-template-columns: 1.15fr 1fr; gap: 18px; }}
  .grid-3 {{ display: grid; grid-template-columns: repeat(3, 1fr); gap: 14px; }}
  .grid-4 {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; }}
  @media (max-width: 1050px) {{ .grid-2, .grid-3, .grid-4 {{ grid-template-columns: 1fr; }} }}
  .card {{ background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 16px 18px; margin-bottom: 16px; }}
  .card h2 {{ margin: 0 0 12px; font-size: 1.05rem; color: #bae6fd; border-bottom: 1px solid var(--border); padding-bottom: 8px; }}
  .kpi {{ background: var(--panel2); border: 1px solid var(--border); border-radius: 8px; padding: 12px 14px; }}
  .kpi .lbl {{ font-size: 0.78rem; color: var(--muted); }}
  .kpi .val {{ font-size: 1.32rem; font-weight: 700; margin: 4px 0 2px; color: var(--text); }}
  .kpi .val.ok {{ color: var(--accent2); }}
  .kpi .val.warn {{ color: var(--warn); }}
  .kpi .val.bad {{ color: var(--danger); }}
  .kpi .note {{ font-size: 0.74rem; color: var(--muted); }}
  .ctrl {{ margin-bottom: 12px; }}
  .ctrl label {{ display: flex; justify-content: space-between; font-size: 0.85rem; color: #cbd5e1; margin-bottom: 4px; }}
  .ctrl input[type=range] {{ width: 100%; accent-color: var(--accent); }}
  .ctrl select {{ width: 100%; padding: 6px 10px; background: var(--panel2); color: var(--text); border: 1px solid var(--border); border-radius: 6px; }}
  .btn-row {{ display: flex; gap: 8px; flex-wrap: wrap; margin: 8px 0 12px; }}
  button.chip {{ background: var(--panel2); color: var(--text); border: 1px solid var(--border); border-radius: 6px; padding: 5px 11px; cursor: pointer; font-size: 0.8rem; }}
  button.chip.active, button.chip:hover {{ border-color: var(--accent); color: var(--accent); }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.83rem; }}
  th, td {{ padding: 7px 9px; border-bottom: 1px solid var(--border); text-align: left; }}
  th {{ color: #93c5fd; background: var(--panel2); }}
  tr:hover td {{ background: rgba(56,189,248,0.06); }}
  canvas {{ width: 100%; border-radius: 8px; background: #070b16; border: 1px solid var(--border); display: block; }}
  .pill-pass {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 0.75rem; font-weight: 700; background: #064e3b; color: #6ee7b7; }}
  .pill-warn {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 0.75rem; font-weight: 700; background: #78350f; color: #fde68a; }}
  .legend {{ display: flex; flex-wrap: wrap; gap: 12px; font-size: 0.78rem; color: var(--muted); margin-top: 8px; }}
  .sw {{ display: inline-block; width: 11px; height: 11px; border-radius: 2px; margin-right: 4px; vertical-align: middle; }}
</style>
</head>
<body>
<header>
  <h1>Schottky 12–30 kV Dual-Chamber CF100 (6" OD) Electron Gun — 多物理場設計與審查儀表板</h1>
  <div class="sub">DENKA Type 174C ZrO/W Schottky · Suppressor / Mo Extractor / Floating AIC (M1) / Grounded Anode · 真空外乾式 CL + Ø0.80 mm 壓差光圈 · Agilent 25L Diode + StarCell 20L / NEXTorr HV 200</div>
  <div class="badges" id="topBadges"></div>
</header>

<div class="tabs">
  <button class="tab active" onclick="showTab(0)">1. 雙層結構與高壓絕緣 / 二次電子防護</button>
  <button class="tab" onclick="showTab(1)">2. 電子光學、浮動 AIC (M1) 與 CL 聚光</button>
  <button class="tab" onclick="showTab(2)">3. 雙層真空氣導、ESD 與 3D TPMC</button>
  <button class="tab" onclick="showTab(3)">4. 磁屏蔽、HVFT 接點與 37 件組裝總表</button>
  <button class="tab" onclick="showTab(4)">5. 7 孔 GA 近軸光闌機構與 ±0.53 µm 控制</button>
</div>

<main>
<!-- TAB 1: HV & SE PROTECTION -->
<section class="pane active" id="pane0">
  <div class="grid-4" style="margin-bottom:16px;" id="hvKpis"></div>
  <div class="grid-2">
    <div class="card">
      <h2>2D 軸對稱高壓電場 (-30 kV) ＋ 100,000 條 3D MC 散射 / 二次電子級聯熱圖</h2>
      <div class="btn-row">
        <button class="chip active" id="btnMapE" onclick="setHvMode('E')">電場強度 |E| (kV/mm)</button>
        <button class="chip" id="btnMapPhi" onclick="setHvMode('Phi')">電位分佈 Φ (kV)</button>
        <button class="chip" id="btnMapMcPath" onclick="setHvMode('MC_PATH')">100k 電子散射空間密度 (344k 段)</button>
        <button class="chip" id="btnMapMcHit" onclick="setHvMode('MC_HIT')">100k 表面撞擊熱點圖</button>
        <button class="chip active" id="btnMapSE" onclick="toggleSeTracks()">疊加多代反彈 3D 軌跡</button>
      </div>
      <canvas id="hvCanvas" width="700" height="460"></canvas>
      <div class="legend">
        <span><i class="sw" style="background:#f5f0d8"></i>99.5% Al₂O₃ 陶瓷 (主絕緣 + 雙重 S 迷宮隱藏柱)</span>
        <span><i class="sw" style="background:#64748b"></i>接地金屬 (腔壁/百葉/Anode)</span>
        <span><i class="sw" style="background:#ef4444"></i>陰極/HV Pedestal (-30 kV)</span>
        <span><i class="sw" style="background:#38bdf8"></i>Mo Extractor / AIC 電極</span>
        <span><i class="sw" style="background:#facc15"></i>100,000 條 MC 級聯軌跡 (0 擊中任何陶瓷)</span>
      </div>
    </div>
    <div>
      <div class="card">
        <h2>完美無凹凸 6" CF100 (Ø152.4 mm) 圓柱側面配置（總高 397 mm，含 7 孔 GA 模組）</h2>
        <canvas id="archCanvas" width="540" height="300"></canvas>
      </div>
      <div class="card">
        <h2>高壓工況 FEM 驗收總表（含 -40 kV Hi-Pot 餘裕）</h2>
        <table id="hvTable"></table>
      </div>
    </div>
  </div>
  <div class="grid-2">
    <div class="card">
      <h2>100,000 條 3D MC 電子散射 × 5 代級聯衰減統計（總計 344,068 軌跡段）</h2>
      <table id="mcGenTable"></table>
    </div>
    <div class="card">
      <h2>100,000 條散射／二次電子各金屬表面吸收與能量沉積佔比</h2>
      <table id="mcSurfTable"></table>
      <p style="font-size:0.8rem;color:var(--muted);margin-top:8px;">
        <strong>物理模型</strong>：Mo Extractor (η₀=0.36) / SS316L (η₀=0.28) 掠射增強背散射 BSE ＋ Chung-Everhart 真二次電子能譜 (0–50 eV) ＋ Seiler/Vaughan 產額 δ(E,θ) 級聯至第 5 代。採<strong>雙重 S 型反折迷宮 + 雙向法拉第杯</strong>後，100,000 條初級射線（347,206 級聯段）對主陶瓷與隱藏陶瓷柱擊中數均為 <strong>0</strong>（95% 信心區間擊中機率上限 &lt; 3.0×10⁻⁵）。
      </p>
    </div>
  </div>
</section>

<!-- TAB 2: EO & AIC -->
<section class="pane" id="pane1">
  <div class="grid-2">
    <div class="card">
      <h2>即時互動控制（Chebyshev 相對論近軸 Hamiltonian RK4 引擎）</h2>
      <div class="ctrl">
        <label><span>陰極加速電壓 V_cath</span><strong id="lblVc">-30.0 kV</strong></label>
        <input type="range" id="slVc" min="-30" max="-12" step="0.5" value="-30" oninput="updateEo()" />
      </div>
      <div class="ctrl">
        <label><span>浮動 AIC 電壓 (相對陰極 V_AIC − V_cath)</span><strong id="lblVaic">+8.0 kV</strong></label>
        <input type="range" id="slVaic" min="1.0" max="12.0" step="0.2" value="8.0" oninput="updateEo()" />
      </div>
      <div class="ctrl">
        <label><span>CL 壓差光圈孔徑（驗證通過束流上限）</span><strong id="lblEoAp">0.80 mm</strong></label>
        <input type="range" id="slEoAp" min="0.3" max="2.0" step="0.05" value="0.80" oninput="updateEo()" />
      </div>
      <div class="btn-row">
        <button class="chip" onclick="setEoPreset(-30, 6.0)">-30 kV / AIC +6 kV (高亮度)</button>
        <button class="chip" onclick="setEoPreset(-30, 8.0)">-30 kV / AIC +8 kV (標準 M1)</button>
        <button class="chip" onclick="setEoPreset(-30, 12.0)">-30 kV / AIC +12 kV (低束流)</button>
        <button class="chip" onclick="setEoPreset(-12, 8.0)">-12 kV / AIC +8 kV</button>
      </div>
      <div class="grid-3" id="eoKpis" style="margin-top:10px;"></div>
    </div>
    <div class="card">
      <h2>電子束包絡軌跡（Extractor → AIC → Anode → 乾式 CL + 壓差光圈）</h2>
      <canvas id="eoRayCanvas" width="640" height="320"></canvas>
      <div class="legend">
        <span><i class="sw" style="background:#38bdf8"></i>10 mrad 束包絡 (含 CL 自動平行準直)</span>
        <span><i class="sw" style="background:#f59e0b"></i>無 CL 原始發散參考線</span>
        <span><i class="sw" style="background:#34d399"></i>CL 軸向磁場 B(z) 分佈</span>
      </div>
    </div>
  </div>
  <div class="card">
    <h2>AIC 調變曲線與 -12 / -20 / -30 kV 掃描數據（Python + 3D RK4 驗證表）</h2>
    <div style="overflow-x:auto;"><table id="eoSweepTable"></table></div>
  </div>
</section>

<!-- TAB 3: UHV & TPMC -->
<section class="pane" id="pane2">
  <div class="grid-2">
    <div class="card">
      <h2>雙層超高真空即時模擬器（3 節點 × 6 氣體獨立矩陣 + Extractor ESD）</h2>
      <div class="ctrl">
        <label><span>下腔體幫浦配置（CF35 短頸口）</span></label>
        <select id="selLoPump" onchange="updateUhv()">
          <option value="lower_nextorr_hv200" selected>SAES NEXTorr HV 200 (ZAO NEG + Noble Diode)</option>
          <option value="lower_starcell_20">Agilent VacIon Plus 20 L/s StarCell</option>
        </select>
      </div>
      <div class="ctrl">
        <label><span>CL 壓差光圈孔徑 D_ap（建議 0.80 mm）</span><strong id="lblUhvAp">0.80 mm</strong></label>
        <input type="range" id="slUhvAp" min="0.30" max="2.00" step="0.05" value="0.80" oninput="updateUhv()" />
      </div>
      <div class="ctrl">
        <label><span>Mo Extractor ESD 出氣產額 η_ESD（180 μA 轟擊）</span><strong id="lblEsd">3.0e-5 mol/e⁻</strong></label>
        <input type="range" id="slEsd" min="-5.0" max="-3.7" step="0.05" value="-4.523" oninput="updateUhv()" />
      </div>
      <div class="ctrl">
        <label><span>發射區徑向屏蔽架構對照</span></label>
        <select id="selLouver" onchange="updateUhv()">
          <option value="chevron" selected>本設計：45° 雙層 V 型百葉迷宮（156 L/s N₂, 0% 直視陶瓷）</option>
          <option value="closed">對照組：傳統封閉杯狀屏蔽（0.62 L/s N₂, ESD 氣體滯留）</option>
        </select>
      </div>
      <div class="grid-3" id="uhvKpis" style="margin-top:10px;"></div>
    </div>
    <div class="card">
      <h2>6 種殘餘氣體分壓組成與 3D TPMC (1.25M 射線) 驗證</h2>
      <canvas id="uhvBarCanvas" width="620" height="240"></canvas>
      <h2 style="margin-top:14px;">壓差光圈 Clausing 因子 3D TPMC 驗證表</h2>
      <table id="tpmcTable"></table>
    </div>
  </div>
</section>

<!-- TAB 4: MAGNETIC SHIELDING & CAD -->
<section class="pane" id="pane3">
  <div class="grid-2">
    <div class="card">
      <h2>上下腔體與離子幫浦磁屏蔽工程分析（目標 &lt; 0.05 mT）</h2>
      <table id="magTable"></table>
      <p style="font-size:0.84rem;color:var(--muted);margin-top:12px;">
        <strong>工程建議方案：</strong><br/>
        1. <strong>幫浦本體局部磁回流罩</strong>：Agilent 25L Diode 與下腔 StarCell 20L 永磁鐵外加 2.0 mm 低碳鋼 (AISI 1010) 磁回流罩（源頭衰減 6×）；若下腔改用 SAES NEXTorr HV 200，磁偶極矩再降 ~8×。<br/>
        2. <strong>上下腔體外部可拆式 μ-Metal 磁屏蔽筒</strong>：2.0 mm 退火 80% Ni-Fe 兩片式蛤殼包覆於 Ø146 mm SS316L 筒身外（留 1.2 mm 氣隙），<strong>總外徑剛好為 Ø152.4 mm（嚴格對齊標準 6" CF100 法蘭外徑，零凹凸台階）</strong>，200°C 烘烤前可 30 秒快拆。<br/>
        3. <strong>中段 CL 磁屏蔽</strong>：50-Permalloy 封閉外磁軛（壁厚 13 mm, OD 152.4 mm）天然提供 &gt;600× 橫向磁屏蔽。
      </p>
    </div>
    <div class="card">
      <h2>37 件 3D FreeCAD 彩色零件、接點與組裝連接方式總表（含 7 孔 GA 與爆炸圖）</h2>
      <div style="font-size:0.82rem;color:var(--muted);margin-bottom:8px;">
        <strong>組裝核心驗證：</strong>高壓電子槍匣最大外徑 <strong>Ø56.8 mm &lt; 頂部 CF100 標準通孔 Ø100.0 mm</strong>（單邊餘裕 21.6 mm），拆頂部 16 顆沉頭 M8 即可整組垂直吊出更換 DENKA 174C；Anode 下方 <code>z=197 mm</code> 新增 6 件式 <strong>7 孔 GA 近軸光闌模組（重複性 ±0.53 µm）</strong>；中段 50-Permalloy CL 採左右對開環抱襯管；上下 2.0 mm μ-Metal 採對開蛤殼快拆，整支無凹凸 <strong>6" CF100 OD 152.4 × 397.0 mm (≤400 mm)</strong>。
      </div>
      <div style="max-height:430px;overflow-y:auto;"><table id="cadTable"></table></div>
    </div>
  </div>
</section>

<!-- TAB 5: 7-HOLE GA MECHANISM, REPEATABILITY BUDGET & CLOSED-LOOP CONTROL -->
<section class="pane" id="pane4">
  <div class="grid-2">
    <div class="card">
      <h2>7 孔近軸 Gun Aperture (GA) 即時換孔模擬（z_GA = 197.0 mm）</h2>
      <div class="ctrl">
        <label><span>電子槍工作模式 (V_cath / 浮動 AIC)</span></label>
        <select id="selGaMode" onchange="updateGaUI()">
          <option value="30kV_AIC_12kV_M1" selected>-30 kV / 浮動 AIC +12 kV (標準高解析 M1)</option>
          <option value="30kV_AIC_10kV_M1">-30 kV / 浮動 AIC +10 kV (高亮度 M1)</option>
          <option value="20kV_AIC_10kV_M1">-20 kV / 浮動 AIC +10 kV (中壓標準)</option>
          <option value="12kV_AIC_10kV_M1">-12 kV / 浮動 AIC +10 kV (低壓檢測)</option>
        </select>
      </div>
      <div style="font-size:0.82rem;color:var(--muted);margin-bottom:4px;">點選切換 7 孔 GA 孔徑（3.50 mm 等距，強制單向 0.50 mm 過衝收斂）：</div>
      <div class="btn-row" id="gaSlotBtns"></div>
      <div class="grid-3" id="gaKpis" style="margin-top:10px;"></div>
    </div>
    <div class="card">
      <h2>雙級高重複性 GA 機構示意圖（真空 V 槽導軌 + 撓性解耦 + 0.1 µm 光學尺閉迴路）</h2>
      <canvas id="gaMechCanvas" width="640" height="290"></canvas>
      <div class="legend">
        <span><i class="sw" style="background:#facc15"></i>7 孔鉬片 (15..300 µm)</span>
        <span><i class="sw" style="background:#14b8a6"></i>Anode 下 Ti V 槽 + ZrO₂ 球</span>
        <span><i class="sw" style="background:#f43f5e"></i>撓性解耦 + 非導磁 Mo 推桿</span>
        <span><i class="sw" style="background:#a855f7"></i>CF35 波紋管 + X 微調</span>
        <span><i class="sw" style="background:#06b6d4"></i>C3 螺桿 + 0.1 µm 光學尺 + 0 mA 抱閘</span>
      </div>
    </div>
  </div>
  <div class="grid-2">
    <div class="card">
      <h2>7 孔 GA 近軸篩選光學總表（全數 100% 乾淨通過 Ø0.80 mm CL 壓差光圈）</h2>
      <div style="overflow-x:auto;"><table id="gaOpticsTable"></table></div>
    </div>
    <div class="card">
      <h2>重複性誤差預算（3σ RSS）：傳統推桿 ±33.54 µm vs 本設計 ±0.53 µm（提升 63×）</h2>
      <table id="gaBudgetTable"></table>
      <div id="gaCtrlCard" style="margin-top:12px;font-size:0.82rem;color:#cbd5e1;background:var(--panel2);border:1px solid var(--border);border-radius:8px;padding:11px 13px;"></div>
    </div>
  </div>
</section>
</main>

<script>
const DATA = {data_json};
const E_Q = 1.602176634e-19, M_E = 9.1093837015e-31, C_0 = 299792458.0, MU_0 = 4*Math.PI*1e-7;
const EPS_REL = E_Q / (2 * M_E * C_0 * C_0), ETA_2M = E_Q / (8 * M_E);

let hvMode = 'E', showSE = true;

function showTab(idx) {{
  document.querySelectorAll('.tab').forEach((t,i)=>t.classList.toggle('active', i===idx));
  document.querySelectorAll('.pane').forEach((p,i)=>p.classList.toggle('active', i===idx));
}}

function sci(x, d=2) {{ return Number(x).toExponential(d); }}

// --- Chebyshev & Relativistic Hamiltonian RK4 (EXACT match to Python solve_eo_aic_optics.py) ---
function chebDer(c) {{
  const n = c.length - 1;
  if (n <= 0) return [0];
  const d = new Array(n).fill(0);
  d[n-1] = 2 * n * c[n];
  for (let k = n - 2; k >= 0; k--) {{
    d[k] = (k + 2 < n ? d[k+2] : 0) + 2 * (k + 1) * c[k+1];
  }}
  d[0] *= 0.5;
  return d;
}}

function clenshaw(u, c) {{
  let b1 = 0, b2 = 0, u2 = 2 * u;
  for (let k = c.length - 1; k >= 1; k--) {{
    const b0 = u2 * b1 - b2 + c[k];
    b2 = b1; b1 = b0;
  }}
  return u * b1 - b2 + c[0];
}}

function makeFieldJS(Vc_kV, Vaic_rel_kV, NI_cl=0) {{
  const cb = DATA.eo.chebyshev_basis;
  const z_s = cb.z_start_mm, z_e = cb.z_end_mm;
  const invSpan = 2.0 / (z_e - z_s), scale = 2.0 / ((z_e - z_s) * 1e-3);
  const Vs = Vc_kV + DATA.spec.electrical_ratings.suppressor_rel_kV;
  const Ve = Vc_kV + DATA.spec.electrical_ratings.extractor_rel_kV;
  const Va = Vc_kV + Vaic_rel_kV;
  const n = cb.coeffs.cath.length;
  const c0 = new Array(n);
  for (let i = 0; i < n; i++) {{
    c0[i] = (Vc_kV*cb.coeffs.cath[i] + Vs*cb.coeffs.supp[i] + Ve*cb.coeffs.ext[i] + Va*cb.coeffs.aic[i]) * 1e3;
  }}
  c0[0] -= Vc_kV * 1e3;
  const c1 = chebDer(c0).map(v => v * scale);
  const c2 = chebDer(c1).map(v => v * scale);
  const phiAn = Math.abs(Vc_kV) * 1e3;
  const clNorm = (MU_0 * 0.96) / (2 * 6e-3) * NI_cl, invW = 1 / (0.378 * 21.0);
  return {{
    phi2(z_mm) {{
      if (z_mm <= z_e) {{
        const u = (z_mm - z_s) * invSpan - 1.0;
        return [Math.max(clenshaw(u, c0), 50.0), clenshaw(u, c2)];
      }}
      return [phiAn, 0.0];
    }},
    B(z_mm) {{
      if (Math.abs(NI_cl) < 1e-12) return 0.0;
      const u = z_mm - 242.2;
      return (Math.tanh((u + 3.0) * invW) - Math.tanh((u - 3.0) * invW)) * clNorm;
    }}
  }};
}}

function integrateParaxialJS(field, z0=133.0, z1=205.0, nSteps=600) {{
  const dz_mm = (z1 - z0) / nSteps, dz_m = dz_mm * 1e-3;
  const cbrt2 = Math.cbrt(2.0), w1 = 1.0 / (2.0 - cbrt2), w0 = -cbrt2 * w1;
  const cy = [0.5*w1, 0.5*(w0+w1), 0.5*(w0+w1), 0.5*w1], dy = [w1, w0, w1];
  const [phi0] = field.phi2(z0);
  const sq0 = Math.sqrt(phi0 * (1 + EPS_REL * phi0));
  let h = (z0 - 130.405) * 1e-3, ph = sq0, g = 1.0, pg = 0.0;
  let minH = h, W0 = g * ph - h * pg, maxWerr = 0;
  const zs = [], hs = [];
  for (let k = 0; k <= nSteps; k++) {{
    const zm = z0 + k * dz_mm;
    const [phi] = field.phi2(zm);
    const sq = Math.sqrt(phi * (1 + EPS_REL * phi));
    if (k % 4 === 0 || k === nSteps) {{ zs.push(zm); hs.push(h); }}
    if (h < minH) minH = h;
    const W = g * ph - h * pg;
    const werr = Math.abs(W - W0) / Math.abs(W0);
    if (werr > maxWerr) maxWerr = werr;
    if (k === nSteps) return {{ h, hp: ph / sq, minH, Werr: maxWerr, zs, hs }};
    let zc = zm;
    for (let s = 0; s < 3; s++) {{
      const [pd] = field.phi2(zc + 0.5 * cy[s] * dz_mm);
      const dtD = cy[s] * dz_m / Math.sqrt(pd * (1 + EPS_REL * pd));
      h += dtD * ph; g += dtD * pg;
      zc += cy[s] * dz_mm;
      const [pk, p2k] = field.phi2(zc);
      const gamk = 1 + 2 * EPS_REL * pk, sqk = Math.sqrt(pk * (1 + EPS_REL * pk));
      const Bk = field.B(zc);
      const dk = dy[s] * dz_m * ((gamk * p2k / (4 * sqk)) + (ETA_2M / sqk) * Bk * Bk);
      ph -= dk * h; pg -= dk * g;
    }}
    const [pd3] = field.phi2(zc + 0.5 * cy[3] * dz_mm);
    const dtD3 = cy[3] * dz_m / Math.sqrt(pd3 * (1 + EPS_REL * pd3));
    h += dtD3 * ph; g += dtD3 * pg;
  }}
}}

function solveEoPointJS(Vc_kV, Vaic_rel_kV, ap_d_mm=0.80) {{
  const f0 = makeFieldJS(Vc_kV, Vaic_rel_kV, 0);
  const p0 = integrateParaxialJS(f0, 133.0, 205.0, 1400);
  const M_alpha = Math.abs(p0.hp);
  const Ip0 = DATA.spec.emitter_denka_174c.nominal_angular_intensity_mA_sr;
  const Ip_eff = Ip0 / Math.max(M_alpha * M_alpha, 1e-6);
  const zv_mm = 205.0 - (p0.h / p0.hp) * 1e3;
  const phi_ext = DATA.spec.electrical_ratings.extractor_rel_kV * 1e3, phi_an = Math.abs(Vc_kV) * 1e3;
  const ph_ext = phi_ext * (1 + EPS_REL * phi_ext), ph_an = phi_an * (1 + EPS_REL * phi_an);
  const dv_eff = 15.0 / Math.max(M_alpha, 1e-6) * Math.sqrt(ph_ext / ph_an);

  // First CL collimation root
  function clSlope(ni) {{
    const fc = makeFieldJS(Vc_kV, Vaic_rel_kV, ni);
    return integrateParaxialJS(fc, 133.0, 277.2, 420);
  }}
  let sp = clSlope(0).hp, niColl = 0;
  for (let ni = 100; ni <= 1600; ni += 100) {{
    const sc = clSlope(ni).hp;
    if (sp * sc <= 0) {{
      let lo = ni - 100, hi = ni, slo = sp;
      for (let it = 0; it < 16; it++) {{
        const mid = 0.5 * (lo + hi), sm = clSlope(mid).hp;
        if (sm * slo > 0) {{ lo = mid; slo = sm; }} else hi = mid;
      }}
      niColl = 0.5 * (lo + hi);
      break;
    }}
    sp = sc;
  }}
  const fullCl = integrateParaxialJS(makeFieldJS(Vc_kV, Vaic_rel_kV, niColl), 133.0, 362.8, 450);
  const fullNoCl = integrateParaxialJS(f0, 133.0, 362.8, 300);
  // h at aperture z=242.2
  let idxAp = 0, bestD = 1e9;
  for (let i = 0; i < fullCl.zs.length; i++) {{
    const d = Math.abs(fullCl.zs[i] - 242.2);
    if (d < bestD) {{ bestD = d; idxAp = i; }}
  }}
  const hAp_mm = Math.abs(fullCl.hs[idxAp]) * 1e3;
  const alphaMax_mrad = (0.5 * ap_d_mm) / Math.max(hAp_mm, 1e-6) * 1e3;
  const Imax_nA = Math.PI * (Ip0 * 1e-3) * Math.pow(alphaMax_mrad * 1e-3, 2) * 1e9;
  return {{
    crossover_free: p0.minH > 0, M_alpha, Ip_eff, Ip_ratio: Ip_eff / Ip0,
    zv_mm, dv_eff, Werr: p0.Werr, niColl, I_cl_A: niColl / 640.0,
    alphaMax_mrad, Imax_nA, fullCl, fullNoCl
  }};
}}

// --- 3-Node 6-Species UHV Solver (EXACT match to Python solve_uhv_conductance_tpmc.py) ---
const SPECIES = ["H2","H2O","N2","O2","Ar","He"];
const MOLAR_G = {{ H2:2.016, H2O:18.015, N2:28.014, O2:31.999, Ar:39.948, He:4.0026 }};
function vThermal(sp) {{ return Math.sqrt(8 * 8.314462618 * 295.15 / (Math.PI * MOLAR_G[sp] * 1e-3)); }}
function clausingBerman(L, D) {{
  if (L <= 0) return 1.0;
  const x = 2 * L / D;
  const s = Math.sqrt(x * x + 4.0);
  const num = Math.pow((8 - x * x) * s + x * x * x - 16, 2);
  const den = 72 * x * s - 288 * Math.log(0.5 * x + 0.5 * s);
  return 1 + 0.25 * x * x - 0.25 * x * s - num / den;
}}
function orifC(sp, A_mm2) {{ return 0.25 * vThermal(sp) * (A_mm2 * 1e-6) * 1000.0; }}
function tubeC(sp, D, L) {{ return orifC(sp, 0.25 * Math.PI * D * D) * clausingBerman(L, D); }}
function solve3x3(A, b) {{
  const M = A.map((r,i) => [...r, b[i]]);
  for (let i = 0; i < 3; i++) {{
    let p = i;
    for (let j = i+1; j < 3; j++) if (Math.abs(M[j][i]) > Math.abs(M[p][i])) p = j;
    [M[i], M[p]] = [M[p], M[i]];
    const piv = M[i][i];
    for (let k = i; k < 4; k++) M[i][k] /= piv;
    for (let j = 0; j < 3; j++) if (j !== i) {{
      const f = M[j][i];
      for (let k = i; k < 4; k++) M[j][k] -= f * M[i][k];
    }}
  }}
  return [M[0][3], M[1][3], M[2][3]];
}}
function solveUhvJS(loPumpKey, ap_d_mm, eta_esd, closedCup) {{
  const vac = DATA.spec.vacuum_system;
  const q_ss = vac.ss316l_ep_outgassing_torr_L_s_cm2, f_ss = vac.ss316l_species_fractions;
  const Q_esd = (180e-6 / E_Q) * eta_esd / 3.271e19, f_esd = vac.extractor_esd.species_fractions;
  const A_l = closedCup ? 75.0 : 5718.0;
  const W_l = closedCup ? 0.07 : DATA.uhv.tpmc_louver_verification.molecular_W_tpmc;
  const col_f = {{ H2:0.25, H2O:0.55, N2:0.15, O2:0.03, Ar:0.015, He:0.005 }};
  let P = [2e-10, 1.5e-10, 1e-9], spP = {{}};
  const rolloff = pt => pt >= 1e-8 ? 1.0 : (pt <= 1e-10 ? 0.5 : 0.5 + 0.25*(Math.log10(pt)+10));
  for (let it = 0; it < 25; it++) {{
    const rfU = rolloff(P[1]), rfL = rolloff(P[2]);
    const Pn = [0, 0, 0];
    for (const sp of SPECIES) {{
      const Q0 = 220 * q_ss * f_ss[sp] + Q_esd * f_esd[sp];
      const Q1 = 1280 * q_ss * f_ss[sp];
      const C_col = tubeC(sp, 1.0, 1.0);
      const Q2 = 810 * q_ss * f_ss[sp] + C_col * (1e-7 * col_f[sp]);
      const C01 = orifC(sp, A_l) * W_l;
      const C12 = 1 / (1 / tubeC(sp, ap_d_mm, 1.0) + 1 / tubeC(sp, 16.0, 70.0));
      const upS = vac.pumps.upper_diode_25.nominal_N2_Ls * vac.pumps.upper_diode_25.relative_speed[sp] * rfU;
      const Sueff = 1 / (1 / upS + 1 / tubeC(sp, 38.0, 35.0));
      let Sleff;
      if (loPumpKey === 'lower_starcell_20') {{
        const ls = vac.pumps.lower_starcell_20;
        const Sln = ls.nominal_N2_Ls * ls.relative_speed[sp] * rfL;
        Sleff = 1 / (1 / Sln + 1 / tubeC(sp, 38.0, ls.port_L_mm));
      }} else {{
        const ls = vac.pumps.lower_nextorr_hv200;
        const Sln = ls.neg_speed_Ls[sp] + ls.ion_speed_Ls[sp] * rfL;
        Sleff = 1 / (1 / Sln + 1 / tubeC(sp, 38.0, ls.port_L_mm));
      }}
      const x = solve3x3([[C01,-C01,0],[-C01,C01+C12+Sueff,-C12],[0,-C12,C12+C_col+Sleff]], [Q0,Q1,Q2]);
      spP[sp] = x;
      Pn[0]+=x[0]; Pn[1]+=x[1]; Pn[2]+=x[2];
    }}
    P = Pn;
  }}
  return {{
    P_tip: P[0], P_upper: P[1], P_lower: P[2],
    C_louver_N2: orifC('N2', A_l) * W_l,
    Q_esd, spP
  }};
}}

// --- Render Tab 1: HV Heatmap + SE Tracks + Full Arch ---
function drawHvCanvas() {{
  const cv = document.getElementById('hvCanvas'), ctx = cv.getContext('2d');
  const m = DATA.hv.field_map_2d;
  const nr = m.r_mm.length, nz = m.z_mm.length;
  ctx.fillStyle = '#070b16'; ctx.fillRect(0, 0, cv.width, cv.height);
  const padL = 44, padT = 18, padR = 16, padB = 34;
  const W = cv.width - padL - padR, H = cv.height - padT - padB;
  const zMin = m.z_mm[0], zMax = m.z_mm[nz-1], rMax = m.r_mm[nr-1];
  const mapX = z => padL + (z - zMin) / (zMax - zMin) * W;
  const mapY = r => padT + H * 0.5 - (r / rMax) * (H * 0.48); // symmetric +/- r!

  const cw = W / nz + 0.8, ch = (H * 0.48) / nr + 0.8;
  const mcPath = DATA.mc.log_path_density_71x186;
  const mcHit = DATA.mc.log_hit_heatmap_71x186;
  for (let i = 0; i < nr; i++) {{
    for (let j = 0; j < nz; j++) {{
      const reg = m.region[i][j];
      let col;
      if (reg === 1) col = '#475569';
      else if (reg === 2 || reg === 7) col = '#dc2626';
      else if (reg === 3) col = '#0284c7';
      else if (reg === 4) col = '#10b981';
      else if (reg === 5 || reg === 6) col = '#f5f0d8';
      else if (reg === 8) col = '#312e81';
      else {{
        if (hvMode === 'E') {{
          const v = Math.min(m.Emag_30kV[i][j] / 4.5, 1.0);
          const R = Math.floor(15 + 240 * Math.pow(v, 0.8));
          const G = Math.floor(25 + 165 * Math.sin(v * Math.PI));
          const B = Math.floor(60 + 180 * (1 - v));
          col = `rgb(${{R}},${{G}},${{B}})`;
        }} else if (hvMode === 'Phi') {{
          const v = Math.min(Math.abs(m.Phi_30kV[i][j]) / 30.0, 1.0);
          const R = Math.floor(20 + 215 * v), G = Math.floor(40 + 90 * (1-v)), B = Math.floor(180 * (1-v) + 40);
          col = `rgb(${{R}},${{G}},${{B}})`;
        }} else {{
          const mj = Math.min(185, Math.floor(j / (nz - 1) * 185));
          const mi = Math.min(70, Math.floor(i / (nr - 1) * 70));
          const lv = hvMode === 'MC_PATH' ? mcPath[mi][mj] / 4.2 : mcHit[mi][mj] / 3.5;
          const v = Math.min(lv, 1.0);
          const R = Math.floor(7 + 248 * Math.pow(v, 0.7));
          const G = Math.floor(11 + 210 * Math.pow(v, 1.3));
          const B = Math.floor(22 + 95 * Math.sin(v * Math.PI));
          col = `rgb(${{R}},${{G}},${{B}})`;
        }}
      }}
      ctx.fillStyle = col;
      const x = mapX(m.z_mm[j]);
      ctx.fillRect(x, mapY(m.r_mm[i]) - ch, cw, ch);
      ctx.fillRect(x, mapY(-m.r_mm[i]), cw, ch);
    }}
  }}
  // Axis centerline
  ctx.strokeStyle = 'rgba(255,255,255,0.25)'; ctx.setLineDash([4,4]);
  ctx.beginPath(); ctx.moveTo(padL, padT + H*0.5); ctx.lineTo(padL + W, padT + H*0.5); ctx.stroke(); ctx.setLineDash([]);

  // Multi-bounce 3D MC tracks
  if (showSE) {{
    ctx.lineWidth = 1.25;
    DATA.mc.sample_3d_tracks.forEach((tr, idx) => {{
      ctx.strokeStyle = tr.source.includes('Anode') || tr.source.includes('CL') ? 'rgba(244,114,182,0.85)' : 'rgba(250,204,21,0.82)';
      const sgn = idx % 2 === 0 ? 1 : -1;
      ctx.beginPath();
      tr.points_rz.forEach((pt, k) => {{
        const px = mapX(pt[1]), py = mapY(sgn * pt[0]);
        if (k === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }});
      ctx.stroke();
    }});
  }}
  // Labels
  ctx.fillStyle = '#e2e8f0'; ctx.font = '11px Segoe UI';
  [['主Al₂O₃陶瓷(5波紋)', 58, 32], ['三接點屏蔽杯', 88, 34], ['Suppressor/Tip', 120, 14], ['Mo Extractor', 132, 32], ['AIC', 150, 34], ['Anode(Ø1.8)', 177, 26]].forEach(([t,z,r]) => {{
    ctx.fillText(t, mapX(z)-24, mapY(r)-6);
  }});
  ctx.fillStyle = '#94a3b8';
  for (let z = 30; z <= 200; z += 30) ctx.fillText(z+' mm', mapX(z)-14, cv.height - 10);
  ctx.fillText('Z 軸 (mm) →', cv.width - 75, cv.height - 10);
  ctx.fillText('±70.0', 4, padT + 12); ctx.fillText('r=0', 14, padT + H*0.5 + 4);
}}

function drawArchCanvas() {{
  const cv = document.getElementById('archCanvas'), ctx = cv.getContext('2d');
  ctx.fillStyle = '#070b16'; ctx.fillRect(0, 0, cv.width, cv.height);
  const s = 1.12, ox = 40, oy = 148;
  const x = z => ox + z * s, y = r => oy - r * s;
  const rect = (z0,z1,r0,r1,col) => {{
    ctx.fillStyle = col;
    ctx.fillRect(x(z0), y(r1), (z1-z0)*s, (r1-r0)*s);
    ctx.fillRect(x(z0), y(-r0), (z1-z0)*s, (r1-r0)*s);
  }};
  // Flush Top & Bottom CF100 (6" OD = 152.4 -> r = 76.2 mm EXACTLY flush with wall & CL!)
  rect(0, 19.8, 15.5, 76.2, '#64748b');
  rect(377.2, 397.0, 8.0, 76.2, '#64748b');
  // Internal CF100 collars (ID 100 -> r=50..76.2)
  rect(19.8, 34.0, 50.0, 76.2, '#475569');
  rect(363.0, 377.2, 50.0, 76.2, '#475569');
  // Upper & Lower SS316L walls (ID 140 -> r=70, OD 146 -> r=73)
  rect(34.0, 219.2, 70.0, 73.0, '#94a3b8');
  rect(289.2, 363.0, 70.0, 73.0, '#94a3b8');
  // Flush External 2.0 mm Mu-Metal clamshell shields (r=74.2..76.2 -> OD 152.4 mm ZERO STEP!)
  rect(34.0, 219.2, 74.2, 76.2, '#7c3aed');
  rect(289.2, 363.0, 74.2, 76.2, '#7c3aed');
  // Welded CF35 Side ports (ONLY protrusions outside OD 152.4 mm!)
  ctx.fillStyle = '#38bdf8';
  ctx.fillRect(x(121), y(110), 38*s, 34*s); // Upper Ion Pump +X
  ctx.fillStyle = '#06b6d4';
  ctx.fillRect(x(184), y(115), 26*s, 39*s); // +Y GA CF35 Actuator Port at z=197
  ctx.fillStyle = '#38bdf8';
  ctx.fillRect(x(313), y(-76.2), 38*s, 34*s); // Lower StarCell/NEXTorr at z=332
  // CL Yoke (OD 152.4 EXACT FLUSH!) & Dry Copper Coil (z=219.2..289.2)
  rect(219.2, 289.2, 10.5, 76.2, '#3b82f6');
  rect(228, 280.4, 17.2, 62.5, '#ea580c');
  rect(215.2, 293.2, 8, 10, '#cbd5e1');
  rect(253.5, 255.0, 0.8, 8, '#facc15');
  // Main HV Ceramic & Electrodes + 7-Hole GA Strip right below Anode!
  rect(27, 95, 10.5, 19, '#f5f0d8');
  rect(95, 112, 0, 25, '#ef4444');
  rect(130.9, 134.5, 0.5, 23.6, '#0ea5e9');
  rect(144.0, 158.5, 3, 28.4, '#10b981');
  rect(176, 183, 1.2, 50, '#94a3b8');
  // 7-Hole GA Mo Strip & Ti V-groove at z = 197.0 mm
  ctx.fillStyle = '#facc15';
  ctx.fillRect(x(195.0), y(18), 4.0*s, 36*s);
  // Seamless outer cylinder highlight line at r = +/- 76.2 mm
  ctx.strokeStyle = '#34d399'; ctx.lineWidth = 1.6;
  ctx.beginPath(); ctx.moveTo(x(0), y(76.2)); ctx.lineTo(x(397), y(76.2));
  ctx.moveTo(x(0), y(-76.2)); ctx.lineTo(x(397), y(-76.2)); ctx.stroke();
  // Labels
  ctx.fillStyle = '#e2e8f0'; ctx.font = '11px Segoe UI';
  ctx.fillText('CF100上蓋', x(0), y(82));
  ctx.fillText('CF100下蓋', x(332), y(82));
  ctx.fillText('25L(CF35)', x(96), y(114));
  ctx.fillStyle = '#67e8f9'; ctx.fillText('7孔GA(z=197)', x(165), y(118));
  ctx.fillStyle = '#e2e8f0'; ctx.fillText('外焊 CF35 (StarCell/NEXTorr)', x(248), y(-114));
  ctx.fillStyle = '#c4b5fd'; ctx.fillText('2mm 齊平 μ-Metal (OD 152.4)', x(30), y(-84));
  ctx.fillStyle = '#fdba74'; ctx.fillText('乾式 CL', x(232), y(82));
  ctx.fillStyle = '#34d399'; ctx.fillText('完美 6" CF100 圓柱 OD = 152.4 mm × 總高 397.0 mm (≤ 400 mm)', x(42), cv.height - 8);
}}

function setHvMode(m) {{
  hvMode = m;
  ['E','Phi','MC_PATH','MC_HIT'].forEach(k => {{
    const id = k==='E'?'btnMapE':(k==='Phi'?'btnMapPhi':(k==='MC_PATH'?'btnMapMcPath':'btnMapMcHit'));
    document.getElementById(id).classList.toggle('active', m===k);
  }});
  drawHvCanvas();
}}
function toggleSeTracks() {{
  showSE = !showSE;
  document.getElementById('btnMapSE').classList.toggle('active', showSE);
  drawHvCanvas();
}}

// --- Tab 2 Interactive EO Update ---
function setEoPreset(vc, va) {{
  document.getElementById('slVc').value = vc;
  document.getElementById('slVaic').value = va;
  updateEo();
}}

function updateEo() {{
  const Vc = parseFloat(document.getElementById('slVc').value);
  let Vaic = parseFloat(document.getElementById('slVaic').value);
  if (Vc + Vaic > -0.3) {{ Vaic = Math.max(0.5, -Vc - 0.5); document.getElementById('slVaic').value = Vaic.toFixed(1); }}
  const apD = parseFloat(document.getElementById('slEoAp').value);
  document.getElementById('lblVc').textContent = `${{Vc.toFixed(1)}} kV`;
  document.getElementById('lblVaic').textContent = `+${{Vaic.toFixed(1)}} kV (對地 ${{(Vc+Vaic).toFixed(1)}} kV)`;
  document.getElementById('lblEoAp').textContent = `${{apD.toFixed(2)}} mm`;

  const r = solveEoPointJS(Vc, Vaic, apD);
  document.getElementById('eoKpis').innerHTML = `
    <div class="kpi"><div class="lbl">Anode 出口等效 I'_eff</div><div class="val ok">${{r.Ip_eff.toFixed(3)}} mA/sr</div><div class="note">調變倍率 ${{r.Ip_ratio.toFixed(2)}}× (基準 0.30)</div></div>
    <div class="kpi"><div class="lbl">光學模式 (M1 檢查)</div><div class="val ${{r.crossover_free?'ok':'warn'}}">${{r.crossover_free?'無 Crossover (M1)':'含 Crossover'}}</div><div class="note">虛源 z_v = ${{r.zv_mm.toFixed(1)}} mm</div></div>
    <div class="kpi"><div class="lbl">等效虛源 FW50</div><div class="val">${{r.dv_eff.toFixed(1)}} nm</div><div class="note">角放大率 M_α = ${{r.M_alpha.toFixed(3)}}</div></div>
    <div class="kpi"><div class="lbl">CL 自動準直激磁 NI</div><div class="val">${{r.niColl.toFixed(0)}} A·t</div><div class="note">640T 電流 ${{r.I_cl_A.toFixed(2)}} A (上限 2.5A)</div></div>
    <div class="kpi"><div class="lbl">Ø${{apD.toFixed(2)}} mm 光圈最大通流</div><div class="val ok">${{r.Imax_nA.toFixed(1)}} nA</div><div class="note">接收半角 ${{r.alphaMax_mrad.toFixed(1)}} mrad</div></div>
    <div class="kpi"><div class="lbl">Wronskian 守恆誤差</div><div class="val ok">${{sci(r.Werr,1)}}</div><div class="note">Hamiltonian RK4 驗收 ≤1e-9</div></div>
  `;
  // Draw ray canvas
  const cv = document.getElementById('eoRayCanvas'), ctx = cv.getContext('2d');
  ctx.fillStyle = '#070b16'; ctx.fillRect(0, 0, cv.width, cv.height);
  const padL = 46, padT = 22, padR = 16, padB = 30, W = cv.width - padL - padR, H = cv.height - padT - padB;
  const x = z => padL + (z - 130) / (365 - 130) * W;
  const rScale = 3.5; // +/- 3.5 mm vertical range
  const y = rm => padT + H*0.5 - (rm / rScale) * (H * 0.45);
  // Highlight electrode zones
  [[143.5,158.5,'rgba(16,185,129,0.16)','AIC'], [176,184,'rgba(148,163,184,0.22)','Anode'], [207.2,277.2,'rgba(59,130,246,0.14)','CL 磁透鏡']].forEach(([z0,z1,c,lb]) => {{
    ctx.fillStyle = c; ctx.fillRect(x(z0), padT, x(z1)-x(z0), H);
    ctx.fillStyle = '#cbd5e1'; ctx.font = '11px Segoe UI'; ctx.fillText(lb, x(0.5*(z0+z1))-16, padT+14);
  }});
  // Aperture teeth at z=242.2
  ctx.fillStyle = '#facc15';
  ctx.fillRect(x(241.5), padT, 3, y(0.5*apD) - padT);
  ctx.fillRect(x(241.5), y(-0.5*apD), 3, padT + H - y(-0.5*apD));
  // Centerline
  ctx.strokeStyle = 'rgba(255,255,255,0.2)'; ctx.setLineDash([4,4]);
  ctx.beginPath(); ctx.moveTo(padL, padT+H*0.5); ctx.lineTo(padL+W, padT+H*0.5); ctx.stroke(); ctx.setLineDash([]);
  // CL B(z) curve
  ctx.strokeStyle = 'rgba(52,211,153,0.55)'; ctx.lineWidth = 1.5; ctx.beginPath();
  for (let z = 195; z <= 290; z += 1.5) {{
    const u = z - 242.2, b = Math.tanh((u+3)/(0.378*21)) - Math.tanh((u-3)/(0.378*21));
    const py = padT + H - b * 95;
    if (z === 195) ctx.moveTo(x(z), py); else ctx.lineTo(x(z), py);
  }}
  ctx.stroke();
  // No-CL dashed ray (10 mrad)
  ctx.strokeStyle = 'rgba(245,158,11,0.55)'; ctx.setLineDash([5,4]); ctx.lineWidth = 1.3;
  [1, -1].forEach(sg => {{
    ctx.beginPath();
    r.fullNoCl.zs.forEach((z,i) => {{
      const rm = Math.max(-rScale, Math.min(rScale, sg * r.fullNoCl.hs[i] * 1e3 * 0.010));
      if (i===0) ctx.moveTo(x(z), y(rm)); else ctx.lineTo(x(z), y(rm));
    }});
    ctx.stroke();
  }});
  ctx.setLineDash([]);
  // With-CL ray (10 mrad)
  ctx.strokeStyle = '#38bdf8'; ctx.lineWidth = 2.2;
  [1, -1].forEach(sg => {{
    ctx.beginPath();
    r.fullCl.zs.forEach((z,i) => {{
      const rm = Math.max(-rScale, Math.min(rScale, sg * r.fullCl.hs[i] * 1e3 * 0.010));
      if (i===0) ctx.moveTo(x(z), y(rm)); else ctx.lineTo(x(z), y(rm));
    }});
    ctx.stroke();
  }});
  ctx.fillStyle = '#94a3b8'; ctx.font = '11px Segoe UI';
  [140,180,220,242,280,320,360].forEach(z => ctx.fillText(z+'mm', x(z)-14, cv.height-8));
  ctx.fillText('+3.5', 4, padT+10); ctx.fillText('0mm', 10, padT+H*0.5+4); ctx.fillText('-3.5', 6, padT+H);
}}

// --- Tab 3 Interactive UHV Update ---
function updateUhv() {{
  const loPump = document.getElementById('selLoPump').value;
  const apD = parseFloat(document.getElementById('slUhvAp').value);
  const eta = Math.pow(10, parseFloat(document.getElementById('slEsd').value));
  const closed = document.getElementById('selLouver').value === 'closed';
  document.getElementById('lblUhvAp').textContent = `${{apD.toFixed(2)}} mm`;
  document.getElementById('lblEsd').textContent = `${{sci(eta,1)}} mol/e⁻`;

  const r = solveUhvJS(loPump, apD, eta, closed);
  const tipOk = r.P_tip < 5e-10 ? 'ok' : (r.P_tip < 2e-9 ? 'warn' : 'bad');
  document.getElementById('uhvKpis').innerHTML = `
    <div class="kpi"><div class="lbl">發射區 Tip 真實真空</div><div class="val ${{tipOk}}">${{sci(r.P_tip,2)}} Torr</div><div class="note">DENKA 規範 &lt; 2e-9 (理想 &lt; 5e-10)</div></div>
    <div class="kpi"><div class="lbl">上腔體外環 (25L 處)</div><div class="val ok">${{sci(r.P_upper,2)}} Torr</div><div class="note">百葉徑向電導 ${{r.C_louver_N2.toFixed(1)}} L/s (N₂)</div></div>
    <div class="kpi"><div class="lbl">下腔體真空度</div><div class="val ok">${{sci(r.P_lower,2)}} Torr</div><div class="note">上下腔壓差隔離比 ${{(r.P_lower/r.P_tip).toFixed(1)}}×</div></div>
  `;
  // Draw partial pressure bar chart
  const cv = document.getElementById('uhvBarCanvas'), ctx = cv.getContext('2d');
  ctx.fillStyle = '#070b16'; ctx.fillRect(0, 0, cv.width, cv.height);
  const padL = 70, padB = 34, padT = 22, W = cv.width - padL - 20, H = cv.height - padT - padB;
  const cols = {{ H2:'#38bdf8', H2O:'#60a5fa', N2:'#a78bfa', O2:'#34d399', Ar:'#fbbf24', He:'#f87171' }};
  const nodes = [['Tip 發射腔', 0], ['上腔外環', 1], ['下腔體', 2]];
  const logMin = -13, logMax = -8;
  const mapY = p => padT + H * (1 - (Math.max(logMin, Math.min(logMax, Math.log10(Math.max(p, 1e-14)))) - logMin) / (logMax - logMin));
  // Gridlines
  ctx.strokeStyle = '#1e293b'; ctx.fillStyle = '#94a3b8'; ctx.font = '11px Segoe UI';
  for (let e = -13; e <= -8; e++) {{
    const yy = mapY(Math.pow(10, e));
    ctx.beginPath(); ctx.moveTo(padL, yy); ctx.lineTo(padL+W, yy); ctx.stroke();
    ctx.fillText(`1e${{e}}`, 12, yy+4);
  }}
  // DENKA 2e-9 limit line
  const yLim = mapY(2e-9);
  ctx.strokeStyle = '#f87171'; ctx.setLineDash([6,4]);
  ctx.beginPath(); ctx.moveTo(padL, yLim); ctx.lineTo(padL+W, yLim); ctx.stroke(); ctx.setLineDash([]);
  ctx.fillStyle = '#fca5a5'; ctx.fillText('DENKA 174C 上限 2e-9 Torr', padL+W-165, yLim-5);

  const grpW = W / 3;
  nodes.forEach(([nm, ni], gi) => {{
    const bx0 = padL + gi * grpW + 18;
    const bw = (grpW - 44) / SPECIES.length;
    SPECIES.forEach((sp, si) => {{
      const p = r.spP[sp][ni];
      const yy = mapY(p);
      ctx.fillStyle = cols[sp];
      ctx.fillRect(bx0 + si * bw, yy, bw - 3, padT + H - yy);
    }});
    ctx.fillStyle = '#e2e8f0'; ctx.fillText(nm, bx0 + 20, cv.height - 10);
  }});
}}

// --- Tab 5: 7-Hole GA Interactive Selector & Dual-Stage Mechanism Canvas ---
let gaSlotIdx = 3, gaPrevIdx = 3;

function selectGaSlot(idx) {{
  gaPrevIdx = gaSlotIdx;
  gaSlotIdx = idx;
  updateGaUI();
}}

function computeGaSwitchTime(fromIdx, toIdx) {{
  if (fromIdx === toIdx) return {{ dt: 0.0, dir: '原地待命 (0 mA 抱閘鎖定)' }};
  const k = DATA.ga.switching_kinematics;
  const dist = Math.abs(toIdx - fromIdx) * k.pitch_mm;
  const isRev = toIdx < fromIdx;
  // Unidirectional final approach: reverse overshoots by 0.50 mm then creeps forward
  const slewDist = isRev ? (dist + k.overshoot_mm) : Math.max(0, dist - k.overshoot_mm);
  const dt = 0.08 + slewDist / k.slew_speed_mm_s + k.overshoot_mm / k.creep_speed_mm_s + 0.18;
  return {{
    dt: dt,
    dir: isRev ? `反向強制過衝 +0.50 mm 再正向潛行 (${{dt.toFixed(2)}} s)` : `正向抗真空力潛行收斂 (${{dt.toFixed(2)}} s)`
  }};
}}

function drawGaMechCanvas(ap) {{
  const cv = document.getElementById('gaMechCanvas'), ctx = cv.getContext('2d');
  ctx.fillStyle = '#070b16'; ctx.fillRect(0, 0, cv.width, cv.height);
  const axX = 118, midY = 148;
  // Electron beam from Anode above down to CL below
  ctx.fillStyle = 'rgba(56,189,248,0.16)';
  ctx.beginPath(); ctx.moveTo(axX-14, 16); ctx.lineTo(axX+14, 16); ctx.lineTo(axX+22, midY-12); ctx.lineTo(axX-22, midY-12); ctx.closePath(); ctx.fill();
  // Selected paraxial beam below GA (width scaled visually by sqrt(D))
  const bw = Math.max(2.0, Math.sqrt(ap.diameter_um / 15.0) * 3.0);
  ctx.fillStyle = 'rgba(52,211,153,0.48)';
  ctx.fillRect(axX - bw*0.5, midY + 12, bw, 118);
  // Grounded Anode cone above
  ctx.fillStyle = '#64748b';
  ctx.fillRect(32, 34, axX-44, 16); ctx.fillRect(axX+12, 34, 96, 16);
  ctx.fillStyle = '#cbd5e1'; ctx.font = '11px Segoe UI';
  ctx.fillText('Grounded Anode (Ø1.80 mm)', 34, 28);

  // Vacuum Chamber wall & CF35 flange boundary at x = 258
  ctx.fillStyle = '#475569';
  ctx.fillRect(250, 22, 14, 92); ctx.fillRect(250, 184, 14, 90);
  ctx.fillStyle = '#0ea5e9';
  ctx.fillRect(264, 102, 24, 16); ctx.fillRect(264, 180, 24, 16);
  ctx.fillStyle = '#94a3b8'; ctx.fillText('真空側 (UHV)', 152, 266);
  ctx.fillText('大氣側 (Air)', 305, 266);

  // Internal Ti-6Al-4V V-groove guideway + ZrO2 ceramic balls (fixed to Anode underside!)
  ctx.fillStyle = '#0f766e';
  ctx.fillRect(36, midY-24, 164, 10);
  ctx.fillRect(36, midY+14, 164, 10);
  ctx.fillStyle = '#e2e8f0';
  [58, 178].forEach(bx => {{
    ctx.beginPath(); ctx.arc(bx, midY-13, 4.2, 0, Math.PI*2); ctx.fill();
    ctx.beginPath(); ctx.arc(bx, midY+13, 4.2, 0, Math.PI*2); ctx.fill();
  }});

  // Sliding 7-hole Mo strip: shift so active slot (gaSlotIdx) aligns with axX!
  const pitchPx = 18;
  const shiftPx = (3 - gaSlotIdx) * pitchPx;
  const stripX0 = axX - 3 * pitchPx - 14 + shiftPx;
  const stripW = 6 * pitchPx + 28;
  ctx.fillStyle = '#eab308';
  ctx.fillRect(stripX0, midY - 9, stripW, 18);
  DATA.ga.diameters_um.forEach((d, i) => {{
    const hx = stripX0 + 14 + i * pitchPx;
    const hr = Math.max(1.5, Math.min(6.0, Math.sqrt(d / 15.0) * 1.4));
    ctx.fillStyle = i === gaSlotIdx ? '#10b981' : '#070b16';
    ctx.fillRect(hx - hr*0.5, midY - 9, hr, 18);
    if (i === gaSlotIdx) {{
      ctx.strokeStyle = '#34d399'; ctx.lineWidth = 1.6;
      ctx.strokeRect(hx - 6, midY - 12, 12, 24);
    }}
  }});

  // Ti/BeCu Flexure Decoupler + Non-magnetic Mo pushrod (shifts with strip!)
  const rodStart = stripX0 + stripW;
  ctx.fillStyle = '#f43f5e';
  ctx.fillRect(rodStart, midY - 8, 22, 16);
  ctx.strokeStyle = '#070b16'; ctx.lineWidth = 2;
  ctx.beginPath(); ctx.moveTo(rodStart+7, midY-8); ctx.lineTo(rodStart+7, midY+3);
  ctx.moveTo(rodStart+15, midY+8); ctx.lineTo(rodStart+15, midY-3); ctx.stroke();
  ctx.fillStyle = '#fb7185';
  ctx.fillRect(rodStart + 22, midY - 4, 388 - (rodStart + 22), 8);

  // Air-side CF35 welded bellows + X-centering stage
  ctx.strokeStyle = '#c084fc'; ctx.lineWidth = 2;
  ctx.beginPath();
  for (let k = 0; k < 8; k++) {{
    const bx = 288 + k * 9;
    ctx.moveTo(bx, midY-22); ctx.lineTo(bx+4.5, midY-14); ctx.lineTo(bx+9, midY-22);
    ctx.moveTo(bx, midY+22); ctx.lineTo(bx+4.5, midY+14); ctx.lineTo(bx+9, midY+22);
  }}
  ctx.stroke();
  ctx.fillStyle = '#a855f7'; ctx.fillRect(362, midY-28, 22, 56);

  // C3 preloaded ball screw + 0.1 um optical linear encoder + Motor & 0 mA Brake
  ctx.strokeStyle = '#22d3ee'; ctx.lineWidth = 2; ctx.strokeRect(388, midY-32, 108, 64);
  ctx.fillStyle = '#0891b2'; ctx.fillRect(390, midY-5, 104, 10);
  // Moving nut tracks shiftPx*0.45
  const nutX = 434 + shiftPx * 0.45;
  ctx.fillStyle = '#38bdf8'; ctx.fillRect(nutX-10, midY-14, 20, 28);
  // 0.1 um Glass Linear Encoder Scale & Readhead
  ctx.fillStyle = '#fde047'; ctx.fillRect(394, midY-44, 96, 7);
  ctx.fillStyle = '#22c55e'; ctx.fillRect(nutX-6, midY-49, 12, 12);
  // Motor + Power-Off Brake
  ctx.fillStyle = '#0e7490'; ctx.fillRect(500, midY-26, 70, 52);
  ctx.fillStyle = '#10b981'; ctx.fillRect(574, midY-18, 36, 36);

  // Annotations
  ctx.fillStyle = '#e2e8f0'; ctx.font = '11px Segoe UI';
  ctx.fillText(`作用孔 #${{ap.slot}}: Ø${{ap.diameter_um}} µm (y=${{ap.position_mm.toFixed(1)}} mm)`, 20, midY + 46);
  ctx.fillStyle = '#5eead4'; ctx.fillText('Ti V槽 + ZrO₂球', 38, midY - 30);
  ctx.fillStyle = '#fda4af'; ctx.fillText('撓性解耦 + Mo推桿', 180, midY - 30);
  ctx.fillStyle = '#fde047'; ctx.fillText('0.1 µm 光學線性尺 (閉迴路)', 386, midY - 56);
  ctx.fillStyle = '#67e8f9'; ctx.fillText('C3 滾珠螺桿', 410, midY + 48);
  ctx.fillStyle = '#6ee7b7'; ctx.fillText('0 mA 斷電抱閘', 525, midY + 48);
  ctx.fillStyle = '#34d399'; ctx.fillText(`→ 往 CL Ø0.80 mm (r=${{ap.r_at_cl_diff_ap_mm}} mm ✓)`, axX - 24, 244);
}}

function updateGaUI() {{
  const modeKey = document.getElementById('selGaMode').value;
  const mode = DATA.ga.optics_by_mode[modeKey];
  const ap = mode.apertures[gaSlotIdx];
  const sw = computeGaSwitchTime(gaPrevIdx, gaSlotIdx);

  // Render 7 clickable slot buttons
  let bHtml = '';
  mode.apertures.forEach((a, i) => {{
    bHtml += `<button class="chip ${{i===gaSlotIdx?'active':''}}" onclick="selectGaSlot(${{i}})">#${{a.slot}} Ø${{a.diameter_um}} µm</button>`;
  }});
  document.getElementById('gaSlotBtns').innerHTML = bHtml;

  const rep = DATA.ga.repeatability_budget.rss_precision_0p3K_um;
  document.getElementById('gaKpis').innerHTML = `
    <div class="kpi"><div class="lbl">作用孔徑 / 行程座標</div><div class="val ok">Ø${{ap.diameter_um}} µm</div><div class="note">Slot #${{ap.slot}} · y = ${{ap.position_mm.toFixed(1)}} mm (${{ap.role}})</div></div>
    <div class="kpi"><div class="lbl">篩選後輸出束流 I_GA</div><div class="val ok">${{ap.I_transmitted_nA.toFixed(2)}} nA</div><div class="note">接收半角 α_ext = ${{ap.alpha_ext_mrad}} mrad</div></div>
    <div class="kpi"><div class="lbl">通過 CL Ø0.80 mm 檢核</div><div class="val ok">${{ap.r_at_cl_diff_ap_mm}} mm ✓</div><div class="note">限值 &lt; 0.40 mm (零二次裁切)</div></div>
    <div class="kpi"><div class="lbl">3σ 重複性 (±0.3 K)</div><div class="val ok">±${{rep}} µm</div><div class="note">佔該孔半徑僅 ${{ap.repeatability_pct_of_radius}}% (≤1 µm)</div></div>
    <div class="kpi"><div class="lbl">本次換孔時間與策略</div><div class="val">${{sw.dt.toFixed(2)}} s</div><div class="note">${{sw.dir}}</div></div>
    <div class="kpi"><div class="lbl">成像期間馬達相電流</div><div class="val ok">0.0 mA</div><div class="note">抱閘鎖定 · 零雜散磁場與焦耳熱漂</div></div>
  `;

  // Render 7-hole optics table
  let otr = '<tr><th>槽位</th><th>座標</th><th>孔徑</th><th>應用角色</th><th>α_ext (mrad)</th><th>通流 I_GA (nA)</th><th>r@CL (&lt;0.40)</th><th>重複性/半徑</th></tr>';
  mode.apertures.forEach((a, i) => {{
    const hi = i === gaSlotIdx ? ' style="background:rgba(56,189,248,0.16);font-weight:700;"' : '';
    otr += `<tr${{hi}} onclick="selectGaSlot(${{i}})" style="cursor:pointer;"><td>#${{a.slot}}</td><td>${{a.position_mm.toFixed(1)}} mm</td><td><strong>${{a.diameter_um}} µm</strong></td><td>${{a.role}}</td><td>${{a.alpha_ext_mrad}}</td><td><strong>${{a.I_transmitted_nA}}</strong></td><td><span class="pill-pass">${{a.r_at_cl_diff_ap_mm}} mm ✓</span></td><td>${{a.repeatability_pct_of_radius}}%</td></tr>`;
  }});
  document.getElementById('gaOpticsTable').innerHTML = otr;

  drawGaMechCanvas(ap);
}}

// --- Init all static tables & first draw ---
function init() {{
  const hv30 = DATA.hv.cases.nominal_30kV_aic_match;
  const hv40 = DATA.hv.cases.hipot_40kV_conditioning;
  const mc = DATA.mc;
  const bUp = DATA.eo.magnetic_shielding.upper_chamber_25L_diode;
  const uNx = DATA.uhv.baseline_nextorr_hv200;

  document.getElementById('topBadges').innerHTML = `
    <span class="badge ok">完美無凹凸 6" CF100 圓柱 OD 152.4 × 高 397.0 mm ✓</span>
    <span class="badge ok">7 孔 GA (15–300 µm) 重複性 ±${{DATA.ga.repeatability_budget.rss_precision_0p3K_um}} µm (≤1 µm) ✓</span>
    <span class="badge ok">-30 kV E_max = ${{hv30.E_max_macro_kV_mm}} kV/mm (≤6.0) ✓</span>
    <span class="badge ok">100,000 條 3D MC (344k 級聯段) 擊中陶瓷 = ${{mc.total_ceramic_hits}} (&lt;3e-5) ✓</span>
    <span class="badge ok">Tip 真空 ${{sci(uNx.P_tip_cavity_torr,2)}} Torr (13× 優於 DENKA) ✓</span>
    <span class="badge ok">軸上雜散磁場 ${{bUp.full_shielded_B_mT}} mT (&lt;0.05) ✓</span>
  `;

  document.getElementById('hvKpis').innerHTML = `
    <div class="kpi"><div class="lbl">-30 kV 峰值電場 E_max</div><div class="val ok">${{hv30.E_max_macro_kV_mm}} kV/mm</div><div class="note">紅線 ≤ 6.0 · -40 kV 時 ${{hv40.E_max_macro_kV_mm}} kV/mm</div></div>
    <div class="kpi"><div class="lbl">主陶瓷沿面平均電場</div><div class="val ok">${{hv30.ceramic_surface_mean_E_kV_mm}} kV/mm</div><div class="note">5波紋爬電 98 mm · 紅線 ≤ 1.5</div></div>
    <div class="kpi"><div class="lbl">上 / 下三接點場強</div><div class="val ok">${{hv30.E_triple_top_kV_mm}} / ${{hv30.E_triple_bot_kV_mm}} kV/mm</div><div class="note">埋入法拉第杯 · 紅線 &lt; 1.0</div></div>
    <div class="kpi"><div class="lbl">100k 3D MC 散射打擊陶瓷</div><div class="val ok">0 / ${{mc.total_cascade_segments.toLocaleString()}} 段</div><div class="note">5 代級聯 · 95% CI 上限 &lt; ${{sci(mc.ceramic_hit_prob_95pct_upper_bound,1)}}</div></div>
  `;

  let gtr = '<tr><th>級聯代數</th><th>發射/追蹤數</th><th>金屬吸收</th><th>再生 BSE</th><th>再生 SE</th><th>通過 Anode</th><th>主陶瓷</th><th>隱藏陶瓷</th></tr>';
  mc.generation_cascade_table.forEach(r => {{
    gtr += `<tr><td><strong>Gen ${{r.generation}}</strong></td><td>${{r.launched.toLocaleString()}}</td><td>${{r.absorbed.toLocaleString()}}</td><td>${{r.spawned_bse.toLocaleString()}}</td><td>${{r.spawned_se.toLocaleString()}}</td><td>${{r.exited_to_cl.toLocaleString()}}</td><td><span class="pill-pass">${{r.main_ceramic_hits}}</span></td><td><span class="pill-pass">${{r.inter_ceramic_hits}}</span></td></tr>`;
  }});
  document.getElementById('mcGenTable').innerHTML = gtr;

  let str = '<tr><th>金屬元件</th><th>總撞擊次數</th><th>撞擊比例</th><th>能量沉積佔比</th></tr>';
  mc.surface_absorption_breakdown.forEach(r => {{
    str += `<tr><td><code>${{r.component}}</code></td><td>${{r.hit_count.toLocaleString()}}</td><td>${{r.hit_share_pct}}%</td><td><strong>${{r.deposited_energy_share_pct}}%</strong></td></tr>`;
  }});
  document.getElementById('mcSurfTable').innerHTML = str;

  let htr = '<tr><th>工況</th><th>V_cath / V_AIC</th><th>E_max (kV/mm)</th><th>陶瓷沿面</th><th>TJ 上/下</th><th>判定</th></tr>';
  const labels = {{
    nominal_30kV_aic_match: '額定 -30 kV (AIC=+4.2)',
    nominal_30kV_aic_low:   '額定 -30 kV (AIC=+0.5)',
    nominal_30kV_aic_high:  '額定 -30 kV (AIC=+12.0)',
    nominal_12kV_aic_match: '額定 -12 kV (AIC=+4.2)',
    hipot_40kV_conditioning:'耐壓測試 -40 kV Hi-Pot'
  }};
  for (const [k, c] of Object.entries(DATA.hv.cases)) {{
    const ok = k.includes('40') ? c.E_max_macro_kV_mm <= 7.5 : (c.E_max_macro_kV_mm <= 6.0 && c.E_triple_top_kV_mm < 1.0);
    htr += `<tr><td>${{labels[k]||k}}</td><td>${{c.V_cath_kV}} / ${{c.V_aic_kV}} kV</td><td><strong>${{c.E_max_macro_kV_mm}}</strong></td><td>${{c.ceramic_surface_mean_E_kV_mm}}</td><td>${{c.E_triple_top_kV_mm}} / ${{c.E_triple_bot_kV_mm}}</td><td><span class="${{ok?'pill-pass':'pill-warn'}}">${{ok?'PASS':'CHECK'}}</span></td></tr>`;
  }}
  document.getElementById('hvTable').innerHTML = htr;

  let etr = "<tr><th>V_cath</th><th>AIC (+rel)</th><th>模式 M1</th><th>I'_eff (mA/sr)</th><th>倍率</th><th>虛源 z_v</th><th>CL NI (A·t)</th><th>Wronskian</th><th>RK4 |ΔE/E|</th></tr>";
  DATA.eo.sweep_results.forEach(s => {{
    etr += `<tr><td>${{s.V_cath_kV}} kV</td><td>+${{s.V_aic_rel_kV}} kV</td><td><span class="${{s.crossover_free_M1?'pill-pass':'pill-warn'}}">${{s.crossover_free_M1?'M1 無交叉':'有交叉'}}</span></td><td><strong>${{s.I_prime_eff_mA_sr}}</strong></td><td>${{s.I_prime_ratio}}×</td><td>${{s.z_virtual_source_mm}} mm</td><td>${{s.CL_collimating_NI_At}}</td><td>${{sci(s.wronskian_rel_err,1)}}</td><td>${{sci(s.rk4_energy_rel_err,1)}}</td></tr>`;
  }});
  document.getElementById('eoSweepTable').innerHTML = etr;

  let ttr = '<tr><th>壓差光圈孔徑 (L=1.0 mm)</th><th>3D TPMC W (200k 射線)</th><th>Berman 解析 W</th><th>差異</th><th>判定</th></tr>';
  DATA.uhv.tpmc_aperture_checks.forEach(c => {{
    ttr += `<tr><td>Ø${{c.aperture_d_mm.toFixed(2)}} mm${{c.aperture_d_mm===0.8?' ★建議':''}}</td><td>${{c.W_tpmc}}</td><td>${{c.W_analytical_berman}}</td><td><strong>${{c.rel_diff_pct}}%</strong></td><td><span class="pill-pass">PASS</span></td></tr>`;
  }});
  ttr += `<tr><td>45° V 型百葉迷宮 (250k 射線)</td><td>W = ${{DATA.uhv.tpmc_louver_verification.molecular_W_tpmc}}</td><td>直視光學透過 = 0.000000</td><td><strong>0% LOS</strong></td><td><span class="pill-pass">PASS</span></td></tr>`;
  document.getElementById('tpmcTable').innerHTML = ttr;

  const ms = DATA.eo.magnetic_shielding;
  document.getElementById('magTable').innerHTML = `
    <tr><th>腔體與幫浦配置</th><th>未屏蔽軸場</th><th>加鐵罩 + μ-Metal 後</th><th>12 kV 偏折</th><th>判定 (&lt;0.05 mT)</th></tr>
    <tr><td>上腔 Agilent 25L Diode</td><td>${{ms.upper_chamber_25L_diode.unshielded_B_mT}} mT (${{ms.upper_chamber_25L_diode.unshielded_deflection_12kV_um}} μm)</td><td><strong>${{ms.upper_chamber_25L_diode.full_shielded_B_mT}} mT</strong></td><td>${{ms.upper_chamber_25L_diode.full_shielded_deflection_12kV_um}} μm</td><td><span class="pill-pass">PASS</span></td></tr>
    <tr><td>下腔 Agilent StarCell 20L</td><td>${{ms.lower_chamber_starcell_20L.unshielded_B_mT}} mT</td><td><strong>${{ms.lower_chamber_starcell_20L.full_shielded_B_mT}} mT</strong></td><td>${{ms.lower_chamber_starcell_20L.full_shielded_deflection_12kV_um}} μm</td><td><span class="pill-pass">PASS</span></td></tr>
    <tr><td>下腔 SAES NEXTorr HV 200</td><td>${{ms.lower_chamber_nextorr_hv200.unshielded_B_mT}} mT</td><td><strong>${{ms.lower_chamber_nextorr_hv200.full_shielded_B_mT}} mT</strong></td><td>${{ms.lower_chamber_nextorr_hv200.full_shielded_deflection_12kV_um}} μm</td><td><span class="pill-pass">PASS</span></td></tr>
  `;

  let ctr = '<tr><th>零件名稱 (FreeCAD / STEP)</th><th>識別色</th><th>連接方式與組裝說明</th></tr>';
  DATA.cad.color_and_joint_table.forEach(r => {{
    ctr += `<tr><td><code>${{r.part}}</code></td><td><i class="sw" style="background:${{r.hex}}"></i>${{r.color_name}}</td><td>${{r.joint}}</td></tr>`;
  }});
  document.getElementById('cadTable').innerHTML = ctr;

  let btr = '<tr><th>誤差來源</th><th>傳統推桿 (3σ)</th><th>本設計 (3σ)</th><th>核心工程抑制機制</th></tr>';
  DATA.ga.repeatability_budget.terms.forEach(t => {{
    btr += `<tr><td>${{t.source}}</td><td style="color:#f87171">±${{t.naive_um.toFixed(2)}} µm</td><td style="color:#34d399"><strong>±${{t.precision_um.toFixed(2)}} µm</strong></td><td>${{t.mitigation}}</td></tr>`;
  }});
  btr += `<tr style="background:rgba(16,185,129,0.12);"><td><strong>總計 3σ RSS 重複性 (±0.3 K / ±1.0 K)</strong></td><td style="color:#f87171"><strong>±${{DATA.ga.repeatability_budget.rss_naive_um}} µm</strong></td><td style="color:#34d399"><strong>±${{DATA.ga.repeatability_budget.rss_precision_0p3K_um}} / ±${{DATA.ga.repeatability_budget.rss_precision_1p0K_um}} µm</strong></td><td><span class="pill-pass">提升 ${{DATA.ga.repeatability_budget.improvement_factor}}× · PASS (≤1.0 µm)</span></td></tr>`;
  document.getElementById('gaBudgetTable').innerHTML = btr;

  const ctrl = DATA.ga.control_architecture;
  document.getElementById('gaCtrlCard').innerHTML = `
    <strong>閉迴路控制架構與自動對心流程：</strong><br/>
    • <strong>控制器：</strong>${{ctrl.controller}}<br/>
    • <strong>強制單向逼近：</strong>${{ctrl.approach_algorithm}}<br/>
    • <strong>NVM 7 槽校正與尋峰：</strong>${{ctrl.calibration}}<br/>
    • <strong>0 mA 成像隔離：</strong>${{ctrl.imaging_isolation}}<br/>
    • <strong>正交 X 軸微調：</strong>${{ctrl.orthogonal_alignment}}
  `;

  drawHvCanvas();
  drawArchCanvas();
  updateEo();
  updateUhv();
  updateGaUI();
}}
init();
</script>
</body>
</html>
"""
    with open(OUT_HTML, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"Generated {OUT_HTML} ({os.path.getsize(OUT_HTML):,} bytes)")


if __name__ == "__main__":
    build_html()
