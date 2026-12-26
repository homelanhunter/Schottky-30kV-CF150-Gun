# Schottky 12–30 kV Dual-Chamber CF150 Electron Gun — 工程設計規格書

- **專案目錄**：`C:\Users\User\simulation project\Schottky_30kV_CF150_Gun`
- **參考文獻庫**：`C:\Users\User\Desktop\EO reference`（*DENKA TFE 174C Technical Info*、*Bronsgeest 2014*、*Humphries §9.5 Vacuum Breakdown*、*Liebl*）
- **遵循規範**：`eo-spot-size-simulation.md`、`uhv-vacuum-simulation.md`

---

## 一、總體空間包絡與完美無凹凸 6" CF100 圓柱外型（v2.0 修正版）
| 項目 | 設計規格 | 目標門檻 | 驗證結果 |
|---|---|---|---|
| **整支統一無凹凸圓柱外徑** | **Ø152.4 mm 完美圓柱**（標準 6.00" OD = **DN100CF / CF100**：上蓋 CF100 齊平法蘭 + 上腔 2.0 mm μ-Metal 外套 + 中段 CL 50-Permalloy 外磁軛 + 下腔 2.0 mm μ-Metal 外套 + 下蓋 CF100 齊平法蘭全數齊平於 `r = 76.20 mm`，**0 凹凸台階**） | 僅外焊 CF35 側口凸出，側面完美圓柱 | ✅ FreeCAD 實測 `152.4 × 152.4 mm` |
| **上蓋 / 下蓋法蘭** | **標準 6" CF100 齊平內鎖法蘭**（OD 152.4 mm、厚 19.8 mm、16× M8 沉頭 PCD 130.2 mm、標準市售 **CF100 OFHC 銅墊片 ID 101.6 / OD 119.9 mm**、通孔 **Ø100.0 mm**，可 200°C 烘烤） | 標準 6" CF100 全金屬密封、無外凸台階 | ✅ 槍匣 Ø56.8 < 通孔 Ø100 (餘裕 21.6 mm/邊) |
| **上／下腔壁結構** | 電解拋光 **SS316L**（OD 146.0 mm / 壁厚 3.0 mm / **內徑 ID 140.0 mm**），外部包覆齊平 2.0 mm 退火 μ-Metal 磁屏蔽筒（外徑恰為 Ø152.4 mm） | 承受 1 atm 真空壓差（安全係數 > 15） | ✅ 符合 |
| **雙層腔體總高度** | **`397.0 mm`（39.7 cm）**（上蓋頂面 $z=0$ 至下蓋底面 $z=397.0\text{ mm}$，已含 Anode 下方 26 mm 專屬 7 孔 GA 選束艙） | $\le 400.0\text{ mm}$ | ✅ 符合（餘裕 3.0 mm） |
| **7 孔近軸 Gun Aperture (GA)** | 置於 Anode 正下方 **$z = 197.0\text{ mm}$**，**7 孔 Mo/Pt-Ir 薄箔光闌片（`15, 25, 40, 60, 100, 160, 300 µm` @ 3.5 mm pitch）**，真空 Ti V 槽 + ZrO₂ 球導軌 + 撓性解耦 + 非導磁 Mo 推桿 + 大氣側 0.1 µm 光學尺閉迴路 + 0 mA 斷電抱閘 | 切換重複性 $\le \pm 1.0\ \mu\text{m}$、100% 通過 Ø0.80 mm 壓差光圈 | ✅ 3σ RSS **±0.53 µm**（提升 63×，見 [GA_MECHANISM_AND_CONTROL.md](GA_MECHANISM_AND_CONTROL.md)） |
| **中段聚光透鏡（CL）** | 真空外乾式線圈（640T，加寬窗 $r=17.2\text{–}62.5\text{ mm}$）+ 左右對開式 50-Permalloy 極靴（孔 Ø21 mm、隙縫 6.0 mm）與齊平外磁軛（OD 152.4 mm，$z=219.2\text{–}289.2\text{ mm}$） | 真空外線圈、無需真空饋通 | ✅ 符合 |
| **中段壓差光圈（建議值）** | 置於 CL 磁極靴隙縫中心（$z = 254.2\text{ mm}$），採可旋換 `M14×1` **Ø0.80 mm × 厚 1.0 mm** 光圈匣 | 最佳光學/真空折衷 | ✅ 3D TPMC 驗證 0.04% |

---

## 二、電子光學四電極與高壓絕緣架構（-12 ~ -30 kV，餘裕 -40 kV）
- **發射源**：**DENKA Type 174C** ZrO/W Schottky 模組（Suppressor Ø17.4 × H 18.65 mm、孔 Ø0.40 mm、Tip 突出 0.255 mm、Suppressor–Extractor 間距 0.765 mm、Extractor 孔 Ø0.40 mm）。
- **高壓饋通（方案 2A）**：上蓋中心單一 **R30 等級 5-pin 同軸高壓插座**（`Fil+ / Fil- / Suppressor / Extractor / AIC`），大氣側矽脂灌封，真空側以 **5 波紋 45° 斜面 99.5% $\text{Al}_2\text{O}_3$ 主絕緣陶瓷柱**（軸長 68 mm、**展開爬電距離 98 mm**）倒掛承載發射源總成。
- **電極材質（方案 4B）**：腔體與主電極為 **電解拋光 SS316L**，**Extractor 採用無磁鉬（Mo）**（抗 180 µA × 4.2 keV 熱轟擊、低二次電子產額、低 ESD 出氣），絕緣體為 **99.5% $\text{Al}_2\text{O}_3$**。
- **浮動 AIC（方案 3A / 模式 M1）**：浮動於陰極上（$+0.5 \sim +12.0\text{ kV}$），中央孔 Ø6.0 mm、$z = 143.5\text{–}158.5\text{ mm}$，接地 Anode 採大開孔 **Ø1.80 mm**（$z = 176.0\text{–}184.0\text{ mm}$）。

### 高壓 2D 軸對稱 FEM 與 100,000 條 3D MC 散射級聯驗證結果（CF100 ID 140 mm）
| 驗證指標 | 設計紅線（-30 kV） | 額定 -30 kV 實算 | -40 kV Hi-Pot 測試 | 判定 |
|---|---:|---:|---:|---|
| 金屬對金屬峰值電場 $E_{\max,\text{HV}}$ | $\le 6.0\text{ kV/mm}$ | **3.21 kV/mm**（AIC=+12 kV 時 5.53） | **4.28 kV/mm** | ✅ PASS |
| 主 $\text{Al}_2\text{O}_3$ 陶瓷沿面平均場強 | $\le 1.5\text{ kV/mm}$ | **0.57 kV/mm** | **0.77 kV/mm** | ✅ PASS |
| 上 / 下三接點（Triple Junction）場強 | $< 1.0\text{ kV/mm}$ | **0.25 / 0.23 kV/mm** | **0.34 / 0.30 kV/mm** | ✅ PASS |
| **100,000 條 3D MC 電子散射 × 5 代級聯（344,068 段）** | `0` 顆 | **主陶瓷 0 / 雙重 S 迷宮隱藏柱 0**（95% CI $< 3.0\times 10^{-5}$） | — | ✅ PASS |

> **高計算量 MC 設計閉環價值**：初次運行 100,000 條 5 代 BSE/SE 級聯時，偵測到 150 條多代反彈電子繞過舊版單折迷宮進入電極間陶瓷槽；升級為 **雙重 S 型反折迷宮（Wall A/B/C/D 4.6–6.0 mm 深度重疊）+ 雙向法拉第杯** 後，347,206 條級聯軌跡段全部達成 **0 擊中**，同時 $E_{\max}$ 仍保持在 `3.91–5.53 kV/mm ≤ 6.0`！

---

## 三、雙層超高真空氣導、ESD 與 3D TPMC 驗證
- **上腔體（發射區）**：側向短頸 CF35（ID 38 mm, $L=35\text{ mm}$, $z=140\text{ mm}$）正對發射區接 **Agilent VacIon Plus 25 L/s SEM Diode**；對側 180° 預留 **CF35 全金屬烘烤粗抽角閥口**。
- **45° 雙層 V 型百葉迷宮罩（Zero-LOS + 高氣導）**：3D TPMC（250,000 射線）證實 **直視光學透過率 = `0.000000`（100% 遮蔽電子與紫外線）**，同時分子流傳輸機率 $W = 0.2315$，提供 **$C_{\text{louver}}(\text{N}_2) = 156.3\text{ L/s}$ / $C_{\text{louver}}(\text{H}_2) = 582.4\text{ L/s}$**。
- **平衡真空成果**（200°C × 5 天烘烤 + 180 µA Mo Extractor ESD 負載 $Q_{\text{ESD}} = 1.03\times 10^{-9}\text{ Torr}\cdot\text{L/s}$）：
  - **上腔 25L Diode + 下腔 SAES NEXTorr HV 200（建議最佳）**：Tip 發射區 **`1.41 × 10⁻¹⁰ Torr`**（較 DENKA 規範 `< 2e-9 Torr` 優異 **14×**）、上腔外環 `1.37 × 10⁻¹⁰ Torr`、下腔 **`1.94 × 10⁻¹⁰ Torr`**。
  - **上腔 25L Diode + 下腔 Agilent StarCell 20L**：Tip 發射區 **`1.41 × 10⁻¹⁰ Torr`**、上腔外環 `1.37 × 10⁻¹⁰ Torr`、下腔 `6.06 × 10⁻¹⁰ Torr`。
  - **對照組（傳統封閉杯狀屏蔽，$C=0.62\text{ L/s}$）**：Tip 發射區劣化至 `1.23 × 10⁻⁹ Torr`（惡化 **8.7×**），證實本設計百葉迷宮氣導的關鍵效益。

---

## 四、離子幫浦與上下腔體外部磁屏蔽建議方案
1. **離子幫浦局部回流罩**：於 Agilent 25L Diode（及下腔若用 StarCell 20L）磁鐵外加裝 **2.0 mm 低碳鋼（AISI 1010）磁回流罩**，源頭衰減雜散偶極場 $6\times$；若下腔採 **SAES NEXTorr HV 200**，其內建小磁鐵雜散場更低 ~8×。
2. **上下腔體外部可拆式 $\mu$-Metal 蛤殼磁屏蔽**：於上腔（$z=34\text{–}219.2\text{ mm}$，含 +Y GA 側口避讓孔）與下腔（$z=289.2\text{–}363.0\text{ mm}$）Ø146 mm 筒身外各包覆一組 **2.0 mm 退火 $\mu$-Metal（80% Ni-Fe, $\mu_r \approx 20{,}000$）兩片式可拆磁屏蔽筒**（留 1.2 mm 氣隙 → **總外徑恰好 Ø152.4 mm**，完全齊平 6" CF100 法蘭，且 200°C 烘烤前可 30 秒快拆避免磁衰減）。
3. **中段 CL 磁屏蔽**：50-Permalloy 封閉外磁軛（壁厚 11 mm）天然提供 $> 500\times$ 橫向屏蔽。
4. **最終屏蔽效果**：上腔 25L 幫浦＋地磁在軸上由未屏蔽 `0.119 mT`（12 kV 偏折 `962 µm`）降至 **`0.00035 mT`（0.0035 Gauss，偏折僅 `2.86 µm`）**，遠優於 `< 0.05 mT` 工程目標。
