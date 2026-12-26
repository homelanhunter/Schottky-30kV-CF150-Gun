# Schottky 12–30 kV Dual-Chamber Electron Gun — HVFT 接點與實體組裝指南 (Assembly SOP)

本文件詳述 **37 件彩色 3D CAD 零件** 的實體焊接、釺焊、螺鎖、CF100 無氧銅密封、**7 孔近軸 GA 選束機構**與 5-Pin 同軸高壓饋通（HVFT）電氣接點設計，並對應 3D 爆炸圖 [Schottky_30kV_CF150_Gun_Exploded.FCStd](file:///C:/Users/User/simulation%20project/Schottky_30kV_CF150_Gun/freecad/Schottky_30kV_CF150_Gun_Exploded.FCStd) 與 270° 剖面圖 [Schottky_30kV_CF150_Gun_Cutaway.FCStd](file:///C:/Users/User/simulation%20project/Schottky_30kV_CF150_Gun/freecad/Schottky_30kV_CF150_Gun_Cutaway.FCStd)。

---

## 一、5-Pin R30 同軸高壓饋通（HVFT）電氣接點與走線總表

所有高壓電位（-12 ~ -30 kV 浮動系統）皆由 **上蓋中心單一 R30 5-Pin 同軸高壓插座** 進入，大氣側矽膠插芯（`HVFT_R30_Silicone_HV_Plug_Core`）塗佈高壓矽脂並插入中空 99.5% $\text{Al}_2\text{O}_3$ 波紋陶瓷內孔至 `z = 72 mm`，再經陶瓷底板釺焊引出 5 支真空側接點：

| Pin | 電氣迴路 | 額定電位 | 3D 座標與走線路徑 | 終端連接方式 |
|---|---|---|---|---|
| **Pin 1** | `Filament +` | $V_{\text{cath}}$（-12 ~ -30 kV） | $(x=0, y=+2.8\text{ mm})$ 直下 $z=72\to 113\text{ mm}$ | 鈹銅（BeCu）彈簧插套直插 DENKA 174C 陶瓷座 |
| **Pin 2** | `Filament −` | $V_{\text{cath}} + 2.5\text{ V}$（~2.3 A） | $(x=0, y=-2.8\text{ mm})$ 直下 $z=72\to 113\text{ mm}$ | 鈹銅（BeCu）彈簧插套直插 DENKA 174C 陶瓷座 |
| **Pin 3** | `Suppressor` | $V_{\text{cath}} - 0.3\text{ kV}$（可調 $-0.2\sim -1.0\text{ kV}$） | $(x=+4.5, y=0\text{ mm})$ 直下至 $z=110.5\text{ mm}$ 徑向橋接 | 徑向 M2 止付螺絲 / 彈片壓接 DENKA 174C Suppressor 蓋 |
| **Pin 4** | `Extractor` | $V_{\text{cath}} + 4.2\text{ kV}$（可調 $+2.5\sim +6.0\text{ kV}$） | $60^\circ$ 方位：底座內槽徑向移至 $r=13.8\text{ mm}$ → 套 **$\text{Al}_2\text{O}_3$ 絕緣套管**穿過底座 → 直下至 $z=131\text{ mm}$ | M2.5 螺鎖端子片鎖固於 **鉬（Mo）Extractor** 上法蘭 |
| **Pin 5** | `Floating AIC` | $V_{\text{cath}} + 0.5\sim +12.0\text{ kV}$ | $180^\circ$ 方位：底座內槽徑向移至 $r=17.6\text{ mm}$ → 套 **$\text{Al}_2\text{O}_3$ 絕緣套管** → **貫穿 Mo Extractor Ø5.2 mm 絕緣過孔**（單邊氣隙 > 1.7 mm）→ 直下至 $z=144\text{ mm}$ | M2.5 螺鎖端子片鎖固於 **浮動 AIC** 頂部肩面 |

---

## 二、實體分步組裝流程（Bench Assembly SOP）

### Step 1：全焊接單體雙層真空主體（出廠 TIG 滿焊 + 氦氣測漏 $< 10^{-10}\text{ mbar}\cdot\text{L/s}$）
1. 將 **上腔體 SS316L 筒身**（ID 140 / OD 146，含頂部標準 **CF100** 刀口領口 `ID 100 / OD 152.4` 與內部 Anode 階梯環）、**中段非導磁 SS316L 襯管（`ID 16 / OD 20`）**、**下腔體 SS316L 筒身**（ID 140 / OD 146，含底部標準 **CF100** 刀口領口 `ID 100 / OD 152.4`）以及 **4 組外焊 CF35 側口**（上腔 0°/180°、下腔 90°/270°）一體 TIG 內焊並完成內壁電解拋光（EP）。
2. 優點：中段 CL 區完全為連續無縫焊接管，**無任何中段真空墊片漏氣風險**。

### Step 2：腔體內部接地元件與 7 孔 GA 導軌安裝（Anode + 7 孔 GA 機構 + 45° 百葉迷宮罩）
1. 將 **接地 Anode（`Grounded_Anode_Vented`, `z=176..183 mm`）** 置於上腔內部階梯環（`r=58..70 mm, z=183..191 mm`）頂面，以 **6 顆 M3 中心排氣螺絲** 鎖固。
2. 於同一階梯環正下方基準面 (`z=191.0 mm`) 鎖固 **真空側 Ti-6Al-4V V 槽導軌座（`GA_Internal_Ti_VGroove_GuideBlock`）**，放入 ZrO₂ 陶瓷球與絕緣夾持之 **7 孔鉬光闌滑塊（`GA_Mo_7Hole_Aperture_Strip_Carriage`, `15..300 µm`）**，並由 `+Y (z=197 mm)` 外焊 CF35 口穿入 **非導磁 Mo 推桿 + 撓性聯軸節**對接滑塊；外端以 CF35 無氧銅墊片鎖固 **25 mm 焊接波紋管 + ±1.5 mm X 軸微調對心台**。
3. 將 **45° 雙層百葉迷宮罩（`Outer_Staggered_Louver_Shield`, `r=62.5..65.0 mm`）** 垂直落位嵌入 Anode 定位槽與頂領口底槽，以 4 支定位銷防旋轉。

### Step 3：高壓電子槍匣（Drop-In Gun Cartridge，總外徑 Ø56.8 mm）在無塵工作台預組
本設計最大維修優勢：**整組高壓電極匣皆先在無塵桌上獨立組裝與電性量測，再整體垂直放入上腔！**
1. **HVFT 主體預組**：大氣側 **R30 螺紋座** TIG 焊於 **齊平上蓋 CF63-OD** 中心；**主 5 波紋 $\text{Al}_2\text{O}_3$ 陶瓷** 上下端已銀銅釺焊至 **Kovar 環**，上 Kovar 環 TIG 焊於上蓋內法拉第杯內。
2. **陰極底座安裝**：穿入 Pin 4 / Pin 5 的 **$\text{Al}_2\text{O}_3$ 絕緣套管**，將 **HV 陰極底座（`HV_Cathode_Pedestal_and_Shields`）** 以 **4 顆 M3 中心排氣螺絲** 鎖固於下 Kovar 環法蘭。
3. **DENKA 174C 發射源安裝**：將 DENKA 174C 模組 3-pin 底座直接插入 Pin 1/2/3 BeCu 彈簧插套，套上壓環並以 **3 顆 M2 螺絲** 鎖緊（對心精度由機加工定位止口保證）。
4. **Mo Extractor 懸吊安裝**：在陰極底座下緣放入 **3 支 120° 均布氧化鋁絕緣柱（`r=18.1 mm`，含藍寶石對心珠）**，對準後由下方鎖入 **3 顆 M2.5 排氣螺絲** 固定 **Mo Extractor**，並於 $60^\circ$ 處以 M2.5 螺帽壓緊 **Pin 4 端子**；同時確認 $180^\circ$ 處的 **Pin 5 絕緣套管** 居中穿過 Ø5.2 mm 過孔無碰觸。
5. **浮動 AIC 懸吊安裝**：於 Extractor 下方 60° 錯位放入 **下層 3 支氧化鋁絕緣柱（`r=21.5 mm`）**，對位組入 **浮動 AIC 透鏡（雙重 S 迷宮自動咬合）**，由底部鎖入 **3 顆 M2.5 排氣螺絲** 並於 $180^\circ$ 處壓緊 **Pin 5 端子**。
6. **電氣驗收**：以高阻計量測 5 支接腳彼此間絕緣電阻 $> 10^{12}\ \Omega$、燈絲導通電阻正常。

### Step 4：槍匣整體吊裝與上／下標準 6" CF100 全金屬密封
1. 於上腔頂部 CF100 刀口槽放置 **標準市售 CF100 OFHC 無氧銅墊片（ID 101.6 / OD 119.9 mm）**。
2. 將組裝完成的 **上蓋 + 高壓槍匣總成（最大外徑 Ø56.8 mm < 頂領口標準 CF100 通孔 Ø100.0 mm，單邊餘裕達 `21.6 mm`！）** 垂直緩慢落入上腔，依對角順序鎖緊 **16 顆鍍銀 M8 沉頭內六角螺栓（PCD 130.2 mm）**（完全埋入端面，側面齊平 Ø152.4 mm）。
3. **可換壓差光圈匣安裝**：由腔體最底端伸入一字長套筒板手，將 **Ø0.80 mm 壓差光圈匣（`M14×1` 外螺牙）** 旋入中段 CL 襯管內座（`z = 254.2 mm`）鎖緊。
4. 底部放置第二片 **標準 CF100 無氧銅墊片**，以 **16 顆鍍銀 M8 沉頭螺栓** 鎖固 **齊平下蓋法蘭（`Bottom_Flush_CF100_Flange`）**。

### Step 5：200°C 烘烤後安裝外部乾式 CL 與可拆式 2.0 mm μ-Metal 磁屏蔽
1. **烘烤順序**：先將外部 μ-Metal 與 CL 線圈拆除，連接 CF35 側口之 **Agilent 25L Diode**、**烘烤粗抽閥** 與下腔 **SAES NEXTorr HV 200 / StarCell 20L**，進行 $200^\circ\text{C} \times 5\text{ 天}$ 烘烤並活化離子幫浦／NEG。
2. **外部乾式 CL 裝配**：冷卻後，將 **640T 乾式銅線圈** 套入中段 Ø20 襯管外，以 **左右對開式 50-Permalloy 磁軛（`CL_50Permalloy_SplitYoke_Left/Right`）** 環抱對合並以埋頭 M4 螺絲鎖緊（外徑齊平 Ø152.4 mm）。
3. **可拆式 2.0 mm μ-Metal 蛤殼磁屏蔽**：將 **上腔前後兩片（沿 0°/180° CF35 側口對開）** 與 **下腔左右兩片（沿 90°/270° CF35 側口對開）** 退火 μ-Metal 蛤殼貼合上／下腔壁，整支側面呈 **完美 6" CF100（Ø152.4 mm）無凹凸圓柱**。
4. **掛裝 GA 大氣側閉迴路驅動模組與 X 軸對心**：烘烤降溫後，將快拆式 **C3 預壓滾珠螺桿 + 0.1 µm 光學線性尺 + 閉迴路馬達/0 mA 斷電抱閘模組（`GA_AirSide_BallScrew_Encoder_MotorBrake`）** 裝回波紋管外座，開機執行 Index 歸零，切換至 Ø300 µm / Ø60 µm 孔以 X 軸微調台對齊電子束主軸後鎖緊，寫入 7 孔 NVM 校正查表（詳見 [GA_MECHANISM_AND_CONTROL.md](GA_MECHANISM_AND_CONTROL.md)）。
5. **插入 R30 高壓電纜**：將塗佈高壓矽脂（排除氣泡）之 **R30 5-Pin 高壓電纜插頭** 垂直插入頂部陶瓷孔至底並鎖緊 M42×1.5 鎖環，完成裝機！

---

## 三、日常更換 DENKA 174C 發射源快速維護流程（MTTR < 2 小時）
1. 破真空並拔除頂部 R30 5-Pin 高壓插頭。
2. 鬆開頂部 **16 顆沉頭 M8 螺栓**，直接將整組 **上蓋＋高壓槍匣（OD 56.8 mm）** 由 Ø100 mm 通孔垂直吊出（完全免拆下腔、CL、離子幫浦與磁屏蔽！）。
3. 鬆開底部 3 顆 M2.5 拆下 AIC、再鬆開 3 顆 M2.5 拆下 Mo Extractor，鬆開 3 顆 M2 壓環即可更換全新 DENKA 174C。
4. 換上全新 **CF100 無氧銅墊片** 回裝並抽氣烘烤即可恢復 $1.5\times 10^{-10}\text{ Torr}$ 超高真空。
