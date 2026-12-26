#!/usr/bin/env python3
"""
Complete Manufacturable & Assemblable 3D FreeCAD CAD Builder (28 Colored Parts)
for the Flush-Cylinder OD 114.0 mm Dual-Chamber 12-30 kV Schottky Electron Gun.

Includes FULL mechanical & electrical connection details so every part's
assembly sequence and electrical contact path is unmistakable:
  1. 5-Pin Coaxial R30 HVFT (Air-side threaded boss, silicone-potted well, 5-pin plug,
     vacuum-side Kovar braze rings top & bottom, and 5 routed HV leads/contacts to
     Fil+, Fil-, Suppressor, Mo Extractor, and Floating AIC!)
  2. Standard CF63 OFHC Copper Gaskets (ID 63.5 / OD 82.0 mm) + 8+8 Flush Counterbored
     M8 Socket-Head Cap Screws (PCD 92.1 mm) on Top & Bottom Internal Flange Collars
     -> Drop-in Gun Cartridge (OD 56.8 mm) passes cleanly through Top CF63 bore (ID 64.0 mm)!
  3. All Internal Fasteners: 4x M3 HV pedestal braze screws, 6+6x M2.5 vented electrode
     standoff screws, 3x M2 emitter clamp screws, 6x M3 anode mounting screws,
     threaded M14x1 removable differential aperture cartridge in CL liner.
  4. Split 2-Piece Clamshell Dry CL Yoke (bolted externally around welded vacuum vessel)
     + Split 2-Piece Removable Flush Mu-Metal Clamshell Shields (exact OD 114.0 mm).

Color Coding Scheme:
  - Al2O3 Ceramics & Insulator Sleeves : Ceramic Gray shades
  - Vacuum Chamber Shells & Flanges    : Iron Gray / Gunmetal shades
  - All other sub-assemblies/fasteners : Distinct high-contrast colors

Outputs (ALL with persistent FreeCAD GuiDocument.xml + AP214 COLOUR_RGB STEP):
  - freecad/Schottky_30kV_CF150_Gun_Full.FCStd & .step
  - freecad/Schottky_30kV_CF150_Gun_Cutaway.FCStd & .step   (270-deg section cut)
  - freecad/Schottky_30kV_CF150_Gun_Exploded.FCStd & .step  (step-by-step exploded assembly!)
"""

import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import FreeCAD as App
import FreeCADGui as Gui
import Part

Gui.showMainWindow()
import ImportGui

import json
import math
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAD_DIR = os.path.join(ROOT, "freecad")
os.makedirs(CAD_DIR, exist_ok=True)


def make_revolve_profile(pts_rz, angle_deg=360.0):
    vecs = [App.Vector(r, 0.0, z) for (r, z) in pts_rz]
    if (vecs[0] - vecs[-1]).Length > 1e-6:
        vecs.append(vecs[0])
    wire = Part.makePolygon(vecs)
    face = Part.Face(wire)
    return face.revolve(App.Vector(0, 0, 0), App.Vector(0, 0, 1), angle_deg)


def make_cyl(r_out, r_in, z0, z1):
    h = z1 - z0
    outer = Part.makeCylinder(r_out, h, App.Vector(0, 0, z0))
    if r_in > 1e-6:
        inner = Part.makeCylinder(r_in, h + 0.4, App.Vector(0, 0, z0 - 0.2))
        return outer.cut(inner)
    return outer


def make_cf_flange_counterbored(od_mm, bore_id_mm, thick_mm, z0, n_bolts, pcd_mm, bolt_d_mm, cbore_d_mm, cbore_depth_mm, cbore_from_top=True):
    """Flush CF flange with recessed counterbored bolt pockets so screw heads sit completely inside z0..z0+thick."""
    fl = make_cyl(0.5 * od_mm, 0.5 * bore_id_mm, z0, z0 + thick_mm)
    cuts = []
    for k in range(n_bolts):
        ang = 2.0 * math.pi * k / n_bolts
        bx = 0.5 * pcd_mm * math.cos(ang)
        by = 0.5 * pcd_mm * math.sin(ang)
        cuts.append(Part.makeCylinder(0.5 * bolt_d_mm, thick_mm + 1.0, App.Vector(bx, by, z0 - 0.5)))
        if cbore_depth_mm > 0:
            cz = z0 - 0.2 if cbore_from_top else (z0 + thick_mm - cbore_depth_mm)
            cuts.append(Part.makeCylinder(0.5 * cbore_d_mm, cbore_depth_mm + 0.4, App.Vector(bx, by, cz)))
    return fl.cut(Part.makeCompound(cuts))


def make_bolt_ring(n_bolts, pcd_mm, z_head_top, head_d, head_h, shank_d, shank_len, pointing_down=True):
    """Socket-head cap screws arranged on a bolt circle."""
    bolts = []
    for k in range(n_bolts):
        ang = 2.0 * math.pi * k / n_bolts
        bx = 0.5 * pcd_mm * math.cos(ang)
        by = 0.5 * pcd_mm * math.sin(ang)
        if pointing_down:
            head = Part.makeCylinder(0.5 * head_d, head_h, App.Vector(bx, by, z_head_top))
            hex_rec = Part.makeCylinder(0.28 * head_d, head_h * 0.55, App.Vector(bx, by, z_head_top - 0.1))
            shank = Part.makeCylinder(0.5 * shank_d, shank_len, App.Vector(bx, by, z_head_top + head_h))
        else:
            head = Part.makeCylinder(0.5 * head_d, head_h, App.Vector(bx, by, z_head_top - head_h))
            hex_rec = Part.makeCylinder(0.28 * head_d, head_h * 0.55, App.Vector(bx, by, z_head_top - head_h * 0.55 + 0.1))
            shank = Part.makeCylinder(0.5 * shank_d, shank_len, App.Vector(bx, by, z_head_top - head_h - shank_len))
        bolts.append(head.cut(hex_rec).fuse(shank))
    return Part.makeCompound(bolts)


def make_side_cf35_port(z_center, angle_deg, r_chamber_wall=70.0, neck_len=37.0):
    r_fl_start = r_chamber_wall + 3.0 + neck_len - 12.7
    tube_len = r_fl_start - (r_chamber_wall - 1.0)
    axis_x = App.Vector(1, 0, 0)
    origin = App.Vector(r_chamber_wall - 1.0, 0, z_center)
    tube_out = Part.makeCylinder(20.65, tube_len + 12.7, origin, axis_x)
    tube_in = Part.makeCylinder(19.0, tube_len + 20.0, App.Vector(r_chamber_wall - 4.0, 0, z_center), axis_x)
    flange = Part.makeCylinder(34.925, 12.7, App.Vector(r_fl_start, 0, z_center), axis_x)
    bholes = []
    for k in range(6):
        a = math.radians(k * 60.0 + 30.0)
        by = 29.35 * math.cos(a)
        bz = z_center + 29.35 * math.sin(a)
        bholes.append(Part.makeCylinder(3.3, 15.0, App.Vector(r_fl_start - 1.0, by, bz), axis_x))
    port = tube_out.fuse(flange).cut(tube_in).cut(Part.makeCompound(bholes))
    if abs(angle_deg) > 1e-6:
        port.rotate(App.Vector(0, 0, 0), App.Vector(0, 0, 1), angle_deg)
    return port


def rgb_hex(rgb):
    return "#{:02X}{:02X}{:02X}".format(int(round(rgb[0] * 255)), int(round(rgb[1] * 255)), int(round(rgb[2] * 255)))


def build_assembly():
    t0 = time.time()
    doc = App.newDocument("Schottky_30kV_CF150_Gun_Full")
    parts_meta = []

    def add_part(name, shape, color_rgb, color_label, joint_info, explode_vec=(0, 0, 0), is_port=False, is_air_hvft=False):
        obj = doc.addObject("Part::Feature", name)
        obj.Shape = shape
        if obj.ViewObject is not None:
            obj.ViewObject.ShapeColor = color_rgb
            obj.ViewObject.Transparency = 0
        parts_meta.append({
            "name": name,
            "shape": shape,
            "rgb": color_rgb,
            "color_label": color_label,
            "joint": joint_info,
            "explode": explode_vec,
            "is_port": is_port,
            "is_air_hvft": is_air_hvft,
        })
        return obj

    # =========================================================================
    # GROUP A: HVFT (5-PIN COAXIAL R30 HIGH-VOLTAGE FEEDTHROUGH & 5 HV LEADS)
    # =========================================================================

    # A1. Air-Side R30 HV Receptacle Mounting Boss & Threaded Cable Lock Collar (z = -26..0 mm, welded to Top Lid)
    r30_boss = make_cyl(23.0, 14.0, -24.0, 0.5).fuse(make_cyl(26.0, 14.0, -6.0, 0.5))
    # External knurled/threaded R30 coupling nut representation (z = -24..-14 mm)
    r30_nut = make_cyl(25.5, 22.8, -24.0, -14.0)
    add_part(
        "HVFT_AirSide_R30_MountingBoss_and_Nut",
        r30_boss.fuse(r30_nut),
        (0.18, 0.55, 0.72), "鋼青藍",
        "TIG 滿焊於上蓋中心孔 (Ø31 mm)；大氣側 M42×1.5 螺紋鎖固 R30 5-pin 高壓電纜插頭",
        explode_vec=(0, 0, -155), is_air_hvft=True,
    )

    # A2. Air-Side R30 5-Pin Silicone/PEEK HV Cable Plug Core (inserts into hollow Al2O3 bore z=-42..72 mm!)
    r30_plug_top = make_cyl(13.6, 0.0, -42.0, -24.0)
    r30_plug_stem = make_cyl(10.0, 0.0, -24.0, 72.0)  # potted silicone rubber nose filling ceramic bore!
    add_part(
        "HVFT_R30_Silicone_HV_Plug_Core",
        r30_plug_top.fuse(r30_plug_stem),
        (0.96, 0.62, 0.22), "琥珀橘",
        "插入主陶瓷中空孔 (塗高壓矽脂排氣)，將 -30 kV 5 芯接點深埋至 z=72 mm 遠離接地端",
        explode_vec=(0, 0, -230), is_air_hvft=True,
    )

    # A3. Main Corrugated 99.5% Al2O3 HVFT Ceramic Insulator (5 angled sheds, z=24..95 mm, Ceramic Gray)
    cer_pts = [(10.5, 24.0), (15.5, 24.0)]
    for zc in [43.0, 51.5, 60.0, 68.5, 77.0]:
        cer_pts.extend([(15.5, zc - 3.2), (19.5, zc - 1.2), (19.5, zc + 1.2), (15.5, zc + 3.2)])
    cer_pts.extend([(15.5, 95.0), (10.5, 95.0)])
    # Closed ceramic bottom diaphragm (z=86..95 mm) with 5 brazed feedthrough pin holes
    cer_body = make_revolve_profile(cer_pts)
    cer_bot_plate = make_cyl(10.6, 0.0, 86.0, 95.0)
    add_part(
        "HVFT_Main_Al2O3_Corrugated_Ceramic",
        cer_body.fuse(cer_bot_plate),
        (0.74, 0.75, 0.77), "陶瓷淺灰",
        "真空/大氣隔離主絕緣體 (5波紋爬電 98 mm)；上下端採金屬化銀銅釺焊 (Ag-Cu Braze) 至 Kovar 環",
        explode_vec=(0, 0, -105),
    )

    # A4. Top & Bottom Kovar Ceramic-to-Metal Braze Collars + 4x M3 Pedestal Bolts
    kovar_top = make_cyl(17.2, 10.5, 19.5, 27.5)  # TIG welded to Top Lid, brazed to Ceramic top!
    kovar_bot = make_cyl(17.5, 0.0, 92.5, 97.5).cut(make_cyl(15.5, 0.0, 92.0, 95.0))  # brazed to Ceramic bottom
    # 4x M3 vented bolts fastening HV Pedestal to Kovar bottom braze ring (PCD 21 mm? on flange ring r=16.5..21.5)
    kovar_bot_fl = make_cyl(22.0, 10.0, 95.0, 97.5)
    add_part(
        "HVFT_Kovar_Braze_Collars",
        kovar_top.fuse(kovar_bot).fuse(kovar_bot_fl),
        (0.82, 0.68, 0.32), "釺焊金銅",
        "上 Kovar 環 TIG 焊於上蓋；下 Kovar 環釺焊陶瓷底並以 4×M3 排氣螺絲鎖固陰極底座",
        explode_vec=(0, 0, -105),
    )

    # A5. 5 Internal HV Electrical Contact Pins & Routed Leads (Fil+, Fil-, Supp, Ext, AIC)
    # All 5 start as gold-plated tulip sockets at z=72..95 mm inside HVFT bottom!
    pin_shapes = []
    # Pin 1 & 2: Fil+ (0, +2.8), Fil- (0, -2.8) straight down to DENKA 174C ceramic base (z=72..113 mm)
    for py in (-2.8, 2.8):
        pin_shapes.append(Part.makeCylinder(0.75, 42.0, App.Vector(0.0, py, 72.0)))
        # BeCu spring socket sleeve at emitter base (z=107..113)
        pin_shapes.append(Part.makeCylinder(1.25, 6.0, App.Vector(0.0, py, 107.0)))
    # Pin 3: Suppressor (+4.5, 0) down to Suppressor top contact ring (z=72..112.5) + radial bridge to r=6.5
    pin_shapes.append(Part.makeCylinder(0.75, 40.5, App.Vector(4.5, 0.0, 72.0)))
    pin_shapes.append(Part.makeBox(4.0, 1.8, 2.0, App.Vector(4.0, -0.9, 110.5)))

    # Pin 4: Extractor (+4.2 kV rel. cath) at angle 60 deg:
    # Vertical pin z=72..100 at r=6.5 -> radial busbar r=6.5..13.8 at z=100 -> vertical rod z=100..131.5 -> M2.5 lug on Mo Extractor!
    a4 = math.radians(60.0)
    c4, s4 = math.cos(a4), math.sin(a4)
    p4_top = Part.makeCylinder(0.75, 29.0, App.Vector(6.5 * c4, 6.5 * s4, 72.0))
    p4_rad = Part.makeCylinder(0.8, 8.0, App.Vector(6.2 * c4, 6.2 * s4, 100.0), App.Vector(c4, s4, 0.0))
    p4_dn = Part.makeCylinder(0.8, 32.0, App.Vector(13.8 * c4, 13.8 * s4, 100.0))
    p4_lug = Part.makeCylinder(2.0, 2.2, App.Vector(13.8 * c4, 13.8 * s4, 130.5))
    pin_shapes.extend([p4_top, p4_rad, p4_dn, p4_lug])

    # Pin 5: Floating AIC (+0.5..+12 kV rel. cath) at angle 180 deg (-X):
    # Vertical pin z=72..100 at r=6.5 -> radial busbar r=6.5..17.6 at z=100 -> vertical rod z=100..145 through Extractor clearance bore -> M2.5 lug on AIC!
    a5 = math.radians(180.0)
    c5, s5 = math.cos(a5), math.sin(a5)
    p5_top = Part.makeCylinder(0.75, 29.0, App.Vector(6.5 * c5, 6.5 * s5, 72.0))
    p5_rad = Part.makeCylinder(0.8, 11.8, App.Vector(6.2 * c5, 6.2 * s5, 100.0), App.Vector(c5, s5, 0.0))
    p5_dn = Part.makeCylinder(0.8, 45.5, App.Vector(17.6 * c5, 17.6 * s5, 100.0))
    p5_lug = Part.makeCylinder(2.0, 2.2, App.Vector(17.6 * c5, 17.6 * s5, 143.5))
    pin_shapes.extend([p5_top, p5_rad, p5_dn, p5_lug])

    add_part(
        "HVFT_5Pin_Internal_Leads_and_Contacts",
        Part.makeCompound(pin_shapes),
        (1.00, 0.84, 0.00), "純金黃 (5芯高壓引線)",
        "Pin1-2(燈絲彈簧插座)、Pin3(Suppressor頂針)、Pin4(60° Mo Extractor 螺鎖端子)、Pin5(180° 貫穿絕緣孔至 AIC 螺鎖端子)",
        explode_vec=(0, 0, -90),
    )

    # A6. Al2O3 Ceramic Insulating Sleeves around Pin 4 (Extractor) & Pin 5 (AIC) leads (Ceramic Gray!)
    sl4 = make_cyl(1.8, 0.9, 101.0, 129.0); sl4.translate(App.Vector(13.8 * c4, 13.8 * s4, 0.0))
    sl5 = make_cyl(1.8, 0.9, 101.0, 142.0); sl5.translate(App.Vector(17.6 * c5, 17.6 * s5, 0.0))
    add_part(
        "HVFT_Lead_Al2O3_Insulator_Sleeves",
        sl4.fuse(sl5),
        (0.68, 0.69, 0.72), "陶瓷灰 (引線絕緣套管)",
        "包覆 Extractor 與 AIC 高壓導針穿過陰極底座處，確保高壓隔離與防短路",
        explode_vec=(0, 0, -85),
    )

    # =========================================================================
    # GROUP B: FLUSH OD 152.4 mm (6" CF100) VACUUM CHAMBER, CF100 GASKETS & BOLTS
    # =========================================================================

    # B1. Top Flush CF100 (6" OD = 152.4 mm) Lid (16x M8 counterbored flush bolts on PCD 130.2 mm) + Top TJ Cup
    top_lid = make_cf_flange_counterbored(152.4, 31.0, 19.8, 0.0, 16, 130.2, 8.4, 13.5, 9.5, cbore_from_top=True)
    top_tj_cup = make_cyl(23.0, 18.5, 19.8, 39.5).fuse(make_cyl(23.0, 17.0, 19.8, 27.5))
    add_part(
        "Top_Flush_CF100_Lid_and_TJCup",
        top_lid.fuse(top_tj_cup),
        (0.40, 0.43, 0.48), "淺鐵灰 (CF100齊平上蓋)",
        "標準 6\" CF100 16×M8 沉頭內鎖上蓋 (OD 152.4 mm)；拆此 16 顆螺絲即可垂直吊出整組電子槍匣 (OD 56.8 < 孔徑 100 mm)",
        explode_vec=(0, 0, -135),
    )

    # B2. Top & Bottom Standard CF100 OFHC Copper Gaskets (ID 101.6 / OD 119.9 / t 2.0 mm -> Copper Red!)
    gask_top = make_cyl(59.95, 50.8, 18.8, 20.8)
    gask_bot = make_cyl(59.95, 50.8, 376.2, 378.2)
    add_part(
        "CF100_OFHC_Copper_Gaskets_TopBot",
        gask_top.fuse(gask_bot),
        (0.86, 0.42, 0.24), "無氧銅紅 (CF100墊片)",
        "標準市售 6\" CF100 無氧銅刀口墊片 (ID 101.6 / OD 119.9 mm)，全金屬可 200°C 烘烤",
        explode_vec=(0, 0, -65),
    )

    # B3. Top & Bottom 16+16 Flush Counterbored M8 Socket-Head Cap Screws (PCD 130.2 mm, Silver Steel)
    bolts_top = make_bolt_ring(16, 130.2, 0.8, 13.0, 8.0, 8.0, 22.0, pointing_down=True)
    bolts_bot = make_bolt_ring(16, 130.2, 396.2, 13.0, 8.0, 8.0, 22.0, pointing_down=False)
    add_part(
        "Flange_Flush_M8_SocketHead_Bolts",
        bolts_top.fuse(bolts_bot),
        (0.84, 0.87, 0.90), "銀白不鏽鋼 (32×M8螺栓)",
        "上/下各 16 顆鍍銀 M8 內六角螺栓 (PCD 130.2 mm)，完全沉入法蘭平齊面內，側面零凸出",
        explode_vec=(0, 0, -175),
    )

    # B4. Upper Chamber Monolithic SS316L Shell (z=19.8..219.2 mm, includes 26 mm GA Bay below Anode!)
    up_top_collar = make_cf_flange_counterbored(152.4, 100.0, 14.2, 19.8, 16, 130.2, 6.8, 0.0, 0.0)
    up_wall = make_cyl(73.0, 70.0, 34.0, 219.2)
    # Internal Anode & GA Guideway mounting ring ledge (z=183..191, r=58..70, 6x M3 tapped holes top & bottom)
    up_anode_ledge = make_cyl(70.0, 58.0, 183.0, 191.0)
    up_step = make_cyl(73.0, 8.0, 215.2, 219.2)
    bore_x = Part.makeCylinder(19.0, 180.0, App.Vector(-90.0, 0, 140.0), App.Vector(1, 0, 0))
    # Cut +Y GA CF35 port bore at z = 197.0 mm
    bore_ga_y = Part.makeCylinder(19.0, 90.0, App.Vector(0, 10.0, 197.0), App.Vector(0, 1, 0))
    up_shell = up_top_collar.fuse(up_wall).fuse(up_anode_ledge).fuse(up_step).cut(bore_x).cut(bore_ga_y)
    add_part(
        "Upper_Chamber_SS316L_Shell",
        up_shell,
        (0.34, 0.37, 0.41), "鐵灰色 (上真空腔體 ID140)",
        "一體車削+TIG焊 SS316L 電解拋光腔壁 (z=19.8..219.2)，Anode 正下方預留 26 mm 專屬 GA 選束艙",
        explode_vec=(0, 0, 0),
    )

    # B5. Upper Welded CF35 Side Ports (Sky Blue)
    port_up_ip = make_side_cf35_port(140.0, 0.0)
    port_up_val = make_side_cf35_port(140.0, 180.0)
    add_part(
        "Upper_Welded_CF35_Side_Ports",
        port_up_ip.fuse(port_up_val),
        (0.22, 0.68, 0.94), "天藍色 (上CF35側口)",
        "外焊 CF35 真空側口：+X 接 Agilent 25L Diode 離子幫浦、-X 接全金屬烘烤粗抽角閥",
        explode_vec=(0, 0, 0), is_port=True,
    )

    # B6. Lower Chamber Monolithic SS316L Shell (z=289.2..377.2 mm, ID 140 / OD 146, CF100 collar at bottom)
    lo_wall = make_cyl(73.0, 70.0, 289.2, 363.0)
    lo_step = make_cyl(73.0, 8.0, 289.2, 293.2)
    lo_bot_collar = make_cf_flange_counterbored(152.4, 100.0, 14.2, 363.0, 16, 130.2, 6.8, 0.0, 0.0)
    bore_y = Part.makeCylinder(19.0, 180.0, App.Vector(0, -90.0, 332.0), App.Vector(0, 1, 0))
    lo_shell = lo_wall.fuse(lo_step).fuse(lo_bot_collar).cut(bore_y)
    add_part(
        "Lower_Chamber_SS316L_Shell",
        lo_shell,
        (0.29, 0.32, 0.36), "深鐵灰 (下真空腔體 ID140)",
        "與中段襯管滿焊成一體真空腔 (ID 140 / OD 146)，底部標準 CF100 刀口領口以 16×M8 螺栓封接下蓋",
        explode_vec=(0, 0, 0),
    )

    # B7. Lower Welded CF35 Side Ports (Cyan/Teal, z = 332.0 mm -> 135 mm clear below GA port!)
    port_lo_p = make_side_cf35_port(332.0, 90.0)
    port_lo_aux = make_side_cf35_port(332.0, 270.0)
    add_part(
        "Lower_Welded_CF35_Side_Ports",
        port_lo_p.fuse(port_lo_aux),
        (0.12, 0.78, 0.76), "湖水青 (下CF35側口)",
        "90° 錯開外焊 CF35 側口 (z=332，距 GA 驅動口 135 mm 無干涉)：+Y 接 NEXTorr/StarCell、-Y 接備用口",
        explode_vec=(0, 0, 0), is_port=True,
    )

    # B8. Bottom Flush CF100 (6" OD = 152.4 mm) Flange (z = 377.2..397.0 mm -> Total Height = 397.0 <= 400 mm!)
    bot_flange = make_cf_flange_counterbored(152.4, 16.0, 19.8, 377.2, 16, 130.2, 8.4, 13.5, 9.5, cbore_from_top=False)
    add_part(
        "Bottom_Flush_CF100_Flange",
        bot_flange,
        (0.37, 0.40, 0.45), "鋼鐵灰 (CF100齊平下蓋)",
        "底部標準 6\" CF100 16×M8 沉頭法蘭 (z=377.2..397.0，總高 397 mm ≤ 400 mm)",
        explode_vec=(0, 0, 115),
    )

    # B9. Mid-Section Non-Magnetic SS316L CL Vacuum Liner Tube (z = 215.2..293.2 mm)
    cl_liner = make_cyl(10.0, 8.0, 215.2, 293.2)
    cl_seat = make_cyl(8.0, 6.2, 250.5, 253.7)
    add_part(
        "CL_Vacuum_Liner_Tube",
        cl_liner.fuse(cl_seat),
        (0.25, 0.28, 0.32), "暗鐵灰 (中段真空襯管)",
        "非導磁 SS316L 內襯管 (ID 16 / OD 20)，上下滿焊連結雙腔體（中段無真空接縫，零漏氣風險）",
        explode_vec=(0, 0, 0),
    )

    # B10. Removable Threaded M14x1 Differential Aperture Cartridge (z = 254.2 mm center of CL!)
    ap_holder = make_cyl(7.9, 3.0, 253.7, 261.5)
    ap_disk = make_cyl(7.9, 0.40, 253.7, 254.7)
    slot_cut = Part.makeBox(18.0, 2.2, 3.0, App.Vector(-9.0, -1.1, 259.0))
    add_part(
        "Removable_0p8mm_DiffAperture_Cartridge",
        ap_holder.fuse(ap_disk).cut(slot_cut),
        (0.95, 0.80, 0.35), "香檳金 (可換壓差光圈匣)",
        "M14×1 螺牙光圈座 (位於 CL 中心 z=254.2 mm)，由底部 CF100 孔伸入板手可更換 0.3–2.0 mm 孔徑",
        explode_vec=(0, 0, 65),
    )

    # =========================================================================
    # GROUP C: DROP-IN HV GUN CARTRIDGE (OD 56.8 mm < 64.0 mm TOP BORE!)
    # =========================================================================

    # C1. HV Cathode Pedestal Cup + Labyrinth Skirts (Crimson Red) — with Lead Feedthrough Bores & 4x M3 Mounting Holes
    hv_ped = make_cyl(25.0, 0.0, 97.5, 111.5).fuse(make_cyl(25.0, 19.5, 81.5, 98.5))
    hv_in_sh = make_cyl(12.8, 11.2, 111.5, 128.2)
    hv_out_sk = make_cyl(27.6, 25.4, 102.0, 131.2)
    # Cut clearance bores for Pin 4 & Pin 5 ceramic sleeves + center Fil/Supp cavity
    ped_cuts = [
        Part.makeCylinder(5.8, 16.0, App.Vector(0, 0, 96.5)),
        Part.makeCylinder(2.1, 18.0, App.Vector(13.8 * c4, 13.8 * s4, 96.5)),
        Part.makeCylinder(2.1, 18.0, App.Vector(17.6 * c5, 17.6 * s5, 96.5)),
    ]
    add_part(
        "HV_Cathode_Pedestal_and_Shields",
        hv_ped.fuse(hv_in_sh).fuse(hv_out_sk).cut(Part.makeCompound(ped_cuts)),
        (0.90, 0.22, 0.24), "鮮紅色 (陰極高壓底座)",
        "以 4×M3 排氣螺絲鎖固於下 Kovar 環；內含下三接點法拉第杯與 6 mm 重疊迷宮裙邊",
        explode_vec=(0, 0, -70),
    )

    # C2. DENKA Type 174C Emitter + Suppressor + Retaining Clamp Ring (Golden Yellow)
    supp = make_cyl(8.7, 4.5, 111.5, 129.0).fuse(make_cyl(8.7, 0.20, 129.0, 130.15))
    tip = make_cyl(0.30, 0.0, 111.5, 129.8).fuse(Part.makeCone(0.30, 0.01, 0.605, App.Vector(0, 0, 129.8)))
    # Clamp flange ring with 3x M2 fasteners onto HV Pedestal
    em_clamp = make_cyl(10.5, 8.6, 111.5, 114.5)
    add_part(
        "DENKA_174C_Suppressor_and_Tip",
        supp.fuse(tip).fuse(em_clamp),
        (0.96, 0.78, 0.12), "金黃色 (DENKA 174C)",
        "3-pin 陶瓷座直插燈絲/Suppressor 彈簧座，外圍壓環以 3×M2 螺絲固定於陰極底座，更換極快",
        explode_vec=(0, 0, -55),
    )

    # C3. Molybdenum Extractor + Conical Capture Groove + Double-Turn S-Labyrinth (Magenta)
    ext_main = make_cyl(23.6, 0.20, 130.915, 134.5)
    ext_groove = make_cyl(5.5, 1.5, 130.8, 131.75)
    # Cut Ø5.2 mm clearance bore at 180° (r=17.6) so Pin 5 (AIC lead + ceramic sleeve) passes without shorting!
    aic_pass_bore = Part.makeCylinder(2.6, 16.0, App.Vector(17.6 * c5, 17.6 * s5, 128.0))
    ext_lips = (
        make_cyl(16.5, 14.8, 122.0, 131.5)
        .fuse(make_cyl(21.4, 19.8, 125.5, 134.5))
        .fuse(make_cyl(12.0, 10.6, 134.0, 141.6))
        .fuse(make_cyl(20.4, 18.8, 134.2, 140.8))
        .fuse(make_cyl(23.6, 22.4, 133.5, 141.2))
    )
    add_part(
        "Extractor_Molybdenum_SLabyrinth",
        ext_main.cut(ext_groove).fuse(ext_lips).cut(aic_pass_bore),
        (0.88, 0.25, 0.62), "桃紅色 (鉬 Extractor)",
        "由 3 支 M2.5 排氣螺絲＋陶瓷柱懸吊於陰極底座；60° 接 Pin4 端子、180° 開 Ø5.2 絕緣過孔讓 Pin5 通過",
        explode_vec=(0, 0, -35),
    )

    # C4. Floating AIC Electrode + Double-Turn S-Labyrinth (Emerald Green)
    aic = (
        make_cyl(28.4, 3.0, 144.0, 158.5)
        .fuse(make_cyl(16.4, 14.8, 137.0, 144.5))
        .fuse(make_cyl(20.6, 19.2, 142.8, 144.5))
        .fuse(make_cyl(28.4, 26.2, 135.5, 149.0))
    )
    add_part(
        "AIC_Floating_GunLens",
        aic,
        (0.16, 0.80, 0.44), "翡翠綠 (浮動 AIC)",
        "由 3 支 M2.5 排氣螺絲＋陶瓷柱懸吊於 Extractor 下方；180° 接 Pin5 螺鎖端子 (全組外徑 56.8 mm)",
        explode_vec=(0, 0, -15),
    )

    # C5. Recessed Al2O3 Inter-Electrode Ceramic Standoffs (Medium Ceramic Gray)
    standoffs = []
    for k in range(3):
        ang = math.radians(k * 120.0)
        standoffs.append(Part.makeCylinder(1.1, 19.5, App.Vector(18.1 * math.cos(ang), 18.1 * math.sin(ang), 111.5)))
        ang2 = math.radians(k * 120.0 + 60.0)
        standoffs.append(Part.makeCylinder(0.9, 9.8, App.Vector(21.5 * math.cos(ang2), 21.5 * math.sin(ang2), 134.2)))
    add_part(
        "Recessed_Al2O3_InterElectrode_Standoffs",
        Part.makeCompound(standoffs),
        (0.62, 0.63, 0.66), "陶瓷中灰 (隱藏絕緣柱)",
        "上下各 3 支 120° 均布氧化鋁定位柱 (內含藍寶石對心珠)，完全藏於雙重 S 迷宮內 (0/347k 擊中)",
        explode_vec=(0, 0, -45),
    )

    # C6. Internal Vented Fasteners (4x M3 HV Pedestal + 6x M2.5 Extractor + 6x M2.5 AIC + 6x M3 Anode Screws)
    int_bolts = []
    # 4x M3 holding HV Pedestal to bottom Kovar braze flange
    int_bolts.append(make_bolt_ring(4, 39.0, 111.5, 5.5, 3.0, 3.0, 14.0, pointing_down=False))
    # 3x M2.5 holding Extractor to Standoff #1 (r=18.1 -> PCD 36.2)
    int_bolts.append(make_bolt_ring(3, 36.2, 134.5, 4.5, 2.5, 2.5, 8.0, pointing_down=False))
    # 3x M2.5 holding AIC to Standoff #2 (r=21.5 -> PCD 43.0, rotated 60 deg)
    b_aic = make_bolt_ring(3, 43.0, 158.5, 4.5, 2.5, 2.5, 14.0, pointing_down=False)
    b_aic.rotate(App.Vector(0, 0, 0), App.Vector(0, 0, 1), 60.0)
    int_bolts.append(b_aic)
    # 6x M3 holding Grounded Anode (z=179..183) to Upper Chamber internal ledge (z=183..191, r=64.0 -> PCD 128.0)
    int_bolts.append(make_bolt_ring(6, 128.0, 176.0, 5.5, 3.0, 3.0, 11.0, pointing_down=True))
    add_part(
        "Internal_Vented_Electrode_Fasteners",
        Part.makeCompound(int_bolts),
        (0.92, 0.94, 0.98), "亮銀 (中空排氣螺絲)",
        "全採用 UHV 中心通孔排氣螺絲 (4×M3 底座 + 6×M2.5 電極柱 + 6×M3 Anode)，杜絕盲孔虛漏",
        explode_vec=(0, 0, -25),
    )

    # =========================================================================
    # GROUP D: INTERNAL GROUNDED ANODE & LOUVER SHIELD (CF100 ID 140 mm!)
    # =========================================================================

    # D1. Grounded Anode Vented Cone (Lime Green, outer rim z=179..183 seated on internal ledge z=183..191)
    anode_pts = [
        (0.90, 176.0), (16.0, 176.0), (48.0, 178.5), (69.9, 179.0),
        (69.9, 183.0), (45.0, 183.0), (14.0, 182.0), (0.90, 182.0),
    ]
    anode = make_revolve_profile(anode_pts)
    an_slots = []
    for k in range(8):
        ang = math.radians(k * 45.0)
        an_slots.append(Part.makeCylinder(9.5, 25.0, App.Vector(42.0 * math.cos(ang), 42.0 * math.sin(ang), 172.0)))
    anode = anode.cut(Part.makeCompound(an_slots))
    add_part(
        "Grounded_Anode_Vented",
        anode,
        (0.62, 0.84, 0.18), "萊姆綠 (接地 Anode)",
        "以 6×M3 排氣螺絲鎖固於上腔內階梯環 (z=183..191 mm)，具 8 大徑向抽氣窗與 Ø1.80 mm 主孔",
        explode_vec=(0, 0, 20),
    )

    # D2. Outer Grounded Staggered Louver Shield (Coral, r = 62.5..65.0 mm inside ID 140 mm!)
    louver_top = make_cyl(65.0, 62.5, 34.0, 92.0)
    up_baffle = make_cyl(65.0, 52.0, 86.0, 93.0)
    louver_bot = make_cyl(65.0, 62.5, 102.0, 179.0)
    win_cuts = []
    for k in range(10):
        box = Part.makeBox(18.0, 16.0, 46.0, App.Vector(56.0, -8.0, 117.0))
        box.rotate(App.Vector(0, 0, 0), App.Vector(0, 0, 1), k * 36.0)
        win_cuts.append(box)
    louver_bot = louver_bot.cut(Part.makeCompound(win_cuts))
    add_part(
        "Outer_Staggered_Louver_Shield",
        louver_top.fuse(up_baffle).fuse(louver_bot),
        (0.95, 0.50, 0.38), "珊瑚橘 (百葉迷宮罩)",
        "r=62.5..65.0 mm (距高壓段達 34.1 mm 徑向間隙!)，0% 直視陶瓷且提供 156+ L/s 高氣導",
        explode_vec=(0, 0, 15),
    )

    # =========================================================================
    # GROUP F: 7-HOLE PARAXIAL GUN APERTURE (GA) MECHANISM & CLOSED-LOOP ACTUATOR
    #          (z_GA = 197.0 mm right below Anode, +Y CF35 port, Repeatability <= 0.53 um!)
    # =========================================================================

    # F1. Welded CF35 Side Port for GA Actuator (+Y / 90 deg, z = 197.0 mm)
    port_ga = make_side_cf35_port(197.0, 90.0, r_chamber_wall=70.0, neck_len=37.0)
    add_part(
        "GA_Welded_CF35_Actuator_Port",
        port_ga,
        (0.14, 0.62, 0.78), "海藍 (GA外焊CF35口)",
        "上腔 +Y (90°) z=197 mm 外焊 CF35 接口，供高重複性 7 孔 GA 直線驅動模組對接 (全金屬銅墊片)",
        explode_vec=(0, 0, 0), is_port=True,
    )

    # F2. Internal Vacuum-Side Ti-6Al-4V Precision V-Groove Guideway Block (bolted under Anode ledge!)
    # Two rigid mounting arms spanning X=-64..+64 mm to Anode underside ledge + precision Y-slide channel
    ga_bridge = Part.makeBox(128.0, 26.0, 8.0, App.Vector(-64.0, -13.0, 191.0))
    ga_guide_body = Part.makeBox(28.0, 56.0, 12.0, App.Vector(-14.0, -28.0, 191.0))
    # Cut central beam bore Ø6.0 mm + precision carriage slide channel (X=-8.5..+8.5, Z=194.5..200.5)
    ga_beam_hole = Part.makeCylinder(3.0, 20.0, App.Vector(0, 0, 189.0))
    ga_slide_slot = Part.makeBox(17.0, 62.0, 6.2, App.Vector(-8.5, -31.0, 194.2))
    ga_guide = ga_bridge.fuse(ga_guide_body).cut(ga_beam_hole).cut(ga_slide_slot)
    # Add 4 ZrO2 ceramic guide balls (visual markers in V-groove)
    balls = []
    for bx in (-8.2, 8.2):
        for by in (-16.0, 16.0):
            balls.append(Part.makeSphere(1.5, App.Vector(bx, by, 197.3)))
    add_part(
        "GA_Internal_Ti_VGroove_GuideBlock",
        ga_guide.fuse(Part.makeCompound(balls)),
        (0.18, 0.74, 0.62), "孔雀綠 (Ti無油精密導軌)",
        "鎖固於 Anode 正下方基準面 (共用光軸基準)，內嵌 ZrO₂ 陶瓷球 V 槽 + BeCu 預壓彈片 (側向跳動 <0.35 µm)",
        explode_vec=(0, 25, 0),
    )

    # F3. Molybdenum 7-Hole Paraxial Aperture Strip & Carriage (15, 25, 40, 60, 100, 160, 300 um @ 3.5 mm pitch!)
    # Centered on Slot #4 (60 um) at y = 0.0 mm; slots at y = -10.5, -7.0, -3.5, 0.0, +3.5, +7.0, +10.5 mm
    ga_strip = Part.makeBox(15.6, 36.0, 3.2, App.Vector(-7.8, -18.0, 195.6))
    ga_holes = []
    ga_diams_mm = [0.015, 0.025, 0.040, 0.060, 0.100, 0.160, 0.300]
    for k, d_mm in enumerate(ga_diams_mm):
        yc = (k - 3) * 3.50
        # Conical countersunk foil pocket (Ø1.2 mm top/bottom) + exact thin-foil aperture bore (min 0.12 mm CAD visual floor if needed, keep exact!)
        ga_holes.append(Part.makeCone(0.65, max(0.5 * d_mm, 0.08), 1.4, App.Vector(0.0, yc, 195.4)))
        ga_holes.append(Part.makeCone(max(0.5 * d_mm, 0.08), 0.65, 1.4, App.Vector(0.0, yc, 197.4)))
        ga_holes.append(Part.makeCylinder(max(0.5 * d_mm, 0.08), 4.0, App.Vector(0.0, yc, 195.0)))
    add_part(
        "GA_Mo_7Hole_Aperture_Strip_Carriage",
        ga_strip.cut(Part.makeCompound(ga_holes)),
        (0.98, 0.88, 0.14), "亮檸檬黃 (7孔鉬GA光闌片)",
        "7 孔近軸篩選鉬片 (15/25/40/60/100/160/300 µm, 節距 3.50 mm, 總行程 21 mm)，絕緣安裝可量吸收電流自動對心",
        explode_vec=(0, 55, 0),
    )

    # F4. Non-Magnetic Molybdenum Low-CTE Pushrod + Ti/BeCu Flexure Decoupler (y = +18..+160 mm)
    # Flexure decoupler block (y = 18..36 mm) isolates ~45 N bellows vacuum load from V-groove carriage!
    flex_body = Part.makeBox(10.0, 18.0, 6.0, App.Vector(-5.0, 18.0, 194.2))
    flex_cut1 = Part.makeBox(7.5, 2.0, 8.0, App.Vector(-5.5, 22.0, 193.2))
    flex_cut2 = Part.makeBox(7.5, 2.0, 8.0, App.Vector(-2.0, 29.0, 193.2))
    flex_decoupler = flex_body.cut(flex_cut1).cut(flex_cut2)
    mo_rod = Part.makeCylinder(3.0, 128.0, App.Vector(0.0, 36.0, 197.2), App.Vector(0, 1, 0))
    add_part(
        "GA_Mo_LowCTE_Pushrod_and_Flexure",
        flex_decoupler.fuse(mo_rod),
        (0.96, 0.36, 0.48), "玫瑰紅 (Mo低膨脹推桿+撓性節)",
        "非導磁鉬推桿 (CTE 4.8 ppm/K，熱漂降 3.3×) + Ti/BeCu 撓性聯軸節隔離 45 N 波紋管真空力",
        explode_vec=(0, 85, 0), is_port=True,
    )

    # F5. Air-Side CF35 Edge-Welded UHV Bellows (25 mm stroke) + Orthogonal X-Centering Flexure Stage
    bel_fl = Part.makeCylinder(34.925, 12.7, App.Vector(0, 110.0, 197.2), App.Vector(0, 1, 0))
    bel_parts = [bel_fl]
    for k in range(10):
        yb = 122.7 + k * 3.8
        bel_parts.append(Part.makeCylinder(15.5, 1.9, App.Vector(0, yb, 197.2), App.Vector(0, 1, 0)))
        bel_parts.append(Part.makeCylinder(11.5, 1.9, App.Vector(0, yb + 1.9, 197.2), App.Vector(0, 1, 0)))
    # Orthogonal ±1.5 mm X-centering micrometer stage collar (y = 160.7..174 mm)
    x_stage = Part.makeBox(44.0, 14.0, 44.0, App.Vector(-22.0, 160.7, 175.2))
    x_mic = Part.makeCylinder(5.0, 20.0, App.Vector(22.0, 167.7, 197.2), App.Vector(1, 0, 0))
    bel_parts.extend([x_stage, x_mic])
    add_part(
        "GA_CF35_WeldedBellows_and_XCenterStage",
        Part.makeCompound(bel_parts),
        (0.82, 0.56, 0.96), "亮薰衣草 (波紋管+X微調座)",
        "25 mm 行程焊接波紋管 (200°C 可烘烤) + 大氣側 ±1.5 mm 正交 X 軸微調對心台",
        explode_vec=(0, 115, 0), is_port=True,
    )

    # F6. Air-Side C3 Preloaded Ball Screw Frame + 0.1 um Optical Linear Encoder + Closed-Loop Motor & Zero-Current Brake
    stage_frame = Part.makeBox(48.0, 56.0, 46.0, App.Vector(-24.0, 174.7, 174.2))
    stage_win = Part.makeBox(34.0, 44.0, 50.0, App.Vector(-17.0, 180.7, 172.2))
    ball_screw = Part.makeCylinder(5.0, 54.0, App.Vector(0, 175.0, 197.2), App.Vector(0, 1, 0))
    ball_nut = Part.makeCylinder(11.0, 16.0, App.Vector(0, 194.0, 197.2), App.Vector(0, 1, 0))
    # Direct 0.1 um optical linear encoder glass scale mounted alongside moving carriage!
    enc_scale = Part.makeBox(4.0, 46.0, 8.0, App.Vector(-27.0, 179.0, 193.2))
    enc_head = Part.makeBox(6.0, 12.0, 12.0, App.Vector(-30.0, 196.0, 191.2))
    # Closed-loop microstepper motor + harmonic reducer + power-off holding brake (y = 230.7..278 mm)
    motor_body = Part.makeBox(42.0, 46.0, 42.0, App.Vector(-21.0, 230.7, 176.2))
    brake_cap = Part.makeCylinder(18.0, 14.0, App.Vector(0, 276.7, 197.2), App.Vector(0, 1, 0))
    add_part(
        "GA_AirSide_BallScrew_Encoder_MotorBrake",
        stage_frame.cut(stage_win).fuse(ball_screw).fuse(ball_nut).fuse(enc_scale).fuse(enc_head).fuse(motor_body).fuse(brake_cap),
        (0.12, 0.85, 0.88), "霓虹青 (C3滾珠螺桿+0.1µm光學尺+斷電抱閘)",
        "C3 預壓滾珠螺桿 + 0.1 µm 直讀光學尺 + 閉迴路馬達/減速機 + 0 mA 斷電抱閘 (重複性 ±0.53 µm)",
        explode_vec=(0, 155, 0), is_port=True,
    )

    # =========================================================================
    # GROUP E: SPLIT 2-PIECE EXTERNAL DRY CL & REMOVABLE MU-METAL CLAMSHELLS (OD 152.4 mm!)
    # =========================================================================

    # E1 & E2. Split 2-Piece 50-Permalloy CL Polepiece Yoke (z = 219.2..289.2 mm, OD 152.4 mm!)
    cl_yoke_pts = [
        (10.5, 219.2), (76.2, 219.2), (76.2, 289.2), (10.5, 289.2),
        (10.5, 257.2), (16.5, 257.2), (16.5, 281.2), (63.5, 281.2),
        (63.5, 227.2), (16.5, 227.2), (16.5, 251.2), (10.5, 251.2),
    ]
    cl_full = make_revolve_profile(cl_yoke_pts)
    split_pos = Part.makeBox(160.0, 160.0, 90.0, App.Vector(0.15, -80.0, 212.0))
    split_neg = Part.makeBox(160.0, 160.0, 90.0, App.Vector(-160.15, -80.0, 212.0))
    cl_half_R = cl_full.common(split_pos)
    cl_half_L = cl_full.common(split_neg)
    add_part(
        "CL_50Permalloy_SplitYoke_Right",
        cl_half_R,
        (0.24, 0.42, 0.86), "鈷藍色 (CL右半磁軛)",
        "兩片對開式 50-Permalloy 磁軛，由外部環抱已滿焊之 Ø20 襯管並以埋頭 M4 螺栓對鎖 (齊平 CF100 OD 152.4)",
        explode_vec=(70, 0, 0),
    )
    add_part(
        "CL_50Permalloy_SplitYoke_Left",
        cl_half_L,
        (0.32, 0.56, 0.92), "亮湛藍 (CL左半磁軛)",
        "兩片對開式 50-Permalloy 磁軛左半部，附對心定位銷確保極靴間隙 6.0 mm 精準同軸 (OD 152.4)",
        explode_vec=(-70, 0, 0),
    )

    # E3. Split-Bobbin Dry Copper CL Coil (z = 228.0..280.4 mm)
    cl_coil = make_cyl(62.5, 17.2, 228.0, 280.4)
    add_part(
        "CL_Dry_Copper_Coil",
        cl_coil,
        (0.92, 0.46, 0.14), "亮銅橘 (CL乾式線圈)",
        "大氣側繞製 640T 銅線圈 (CF100 加寬線圈窗 r=17..62.5 mm，溫升更低，免真空饋通)",
        explode_vec=(0, -75, 0),
    )

    # E4 & E5. Upper Removable Split-Clamshell Flush 2.0 mm Mu-Metal Shield (z = 34..219.2 mm, cutouts for +X/-X & +Y GA!)
    mu_up_full = (
        make_cyl(76.2, 74.2, 34.0, 219.2)
        .cut(Part.makeCylinder(21.5, 180.0, App.Vector(-90.0, 0, 140.0), App.Vector(1, 0, 0)))
        .cut(Part.makeCylinder(21.5, 90.0, App.Vector(0, 10.0, 197.0), App.Vector(0, 1, 0)))
    )
    mu_split_py = Part.makeBox(170.0, 90.0, 410.0, App.Vector(-85.0, 0.15, 0.0))
    mu_split_ny = Part.makeBox(170.0, 90.0, 410.0, App.Vector(-85.0, -90.15, 0.0))
    add_part(
        "Upper_MuMetal_Clamshell_Front",
        mu_up_full.common(mu_split_py),
        (0.58, 0.34, 0.88), "紫羅蘭 (上μ-Metal前片)",
        "2.0 mm 退火 μ-Metal 兩片式蛤殼 (含 +Y GA 側口避讓孔)，200°C 烘烤前 30 秒快拆 (齊平 OD 152.4)",
        explode_vec=(0, 65, 0),
    )
    add_part(
        "Upper_MuMetal_Clamshell_Back",
        mu_up_full.common(mu_split_ny),
        (0.46, 0.28, 0.78), "深薰衣紫 (上μ-Metal後片)",
        "上腔後片 2.0 mm μ-Metal 蛤殼，與 CF100 法蘭/CL 完全齊平於 OD 152.4 mm",
        explode_vec=(0, -65, 0),
    )

    # E6 & E7. Lower Removable Split-Clamshell Flush 2.0 mm Mu-Metal Shield (z = 289.2..363.0 mm)
    mu_lo_full = make_cyl(76.2, 74.2, 289.2, 363.0).cut(Part.makeCylinder(21.5, 180.0, App.Vector(0, -90.0, 332.0), App.Vector(0, 1, 0)))
    mu_split_px = Part.makeBox(90.0, 170.0, 410.0, App.Vector(0.15, -85.0, 0.0))
    mu_split_nx = Part.makeBox(90.0, 170.0, 410.0, App.Vector(-90.15, -85.0, 0.0))
    add_part(
        "Lower_MuMetal_Clamshell_Right",
        mu_lo_full.common(mu_split_px),
        (0.68, 0.38, 0.82), "丁香紫 (下μ-Metal右片)",
        "沿下腔 CF35 側口 (+Y/-Y) 對開之 2.0 mm 退火 μ-Metal 蛤殼，快拆免退磁 (OD 152.4)",
        explode_vec=(65, 0, 0),
    )
    add_part(
        "Lower_MuMetal_Clamshell_Left",
        mu_lo_full.common(mu_split_nx),
        (0.52, 0.25, 0.70), "暗紫羅蘭 (下μ-Metal左片)",
        "下腔左片 2.0 mm μ-Metal 蛤殼，與 CF100 下法蘭/CL 完全齊平於 OD 152.4 mm",
        explode_vec=(-65, 0, 0),
    )

    doc.recompute()

    # 1. Export FULL Colored Assembly
    fcstd_full = os.path.join(CAD_DIR, "Schottky_30kV_CF150_Gun_Full.FCStd")
    doc.saveAs(fcstd_full)
    full_objs = [doc.getObject(p["name"]) for p in parts_meta]
    step_full = os.path.join(CAD_DIR, "Schottky_30kV_CF150_Gun_Full.step")
    ImportGui.export(full_objs, step_full)

    # 2. Export 270-degree Colored CUTAWAY Assembly (shows every pin, braze ring, gasket, bolt & S-labyrinth!)
    doc_cut = App.newDocument("Schottky_30kV_CF150_Gun_Cutaway")
    cut_box = Part.makeBox(160.0, 160.0, 480.0, App.Vector(0.0, -160.0, -55.0))
    cut_objs = []
    # Keep the 5 HV leads, internal fasteners & 7-hole GA strip/pushrod uncut in Cutaway so all mechanisms are crystal clear!
    for p in parts_meta:
        if p["name"] in (
            "HVFT_5Pin_Internal_Leads_and_Contacts", "HVFT_Lead_Al2O3_Insulator_Sleeves",
            "DENKA_174C_Suppressor_and_Tip", "GA_Mo_7Hole_Aperture_Strip_Carriage",
            "GA_Mo_LowCTE_Pushrod_and_Flexure",
        ):
            cs = p["shape"]
        else:
            try:
                cs = p["shape"].cut(cut_box)
                if cs.isNull():
                    cs = p["shape"]
            except Exception:
                cs = p["shape"]
        cobj = doc_cut.addObject("Part::Feature", p["name"])
        cobj.Shape = cs
        if cobj.ViewObject is not None:
            cobj.ViewObject.ShapeColor = p["rgb"]
            cobj.ViewObject.Transparency = 0
        cut_objs.append(cobj)
    doc_cut.recompute()
    fcstd_cut = os.path.join(CAD_DIR, "Schottky_30kV_CF150_Gun_Cutaway.FCStd")
    doc_cut.saveAs(fcstd_cut)
    step_cut = os.path.join(CAD_DIR, "Schottky_30kV_CF150_Gun_Cutaway.step")
    ImportGui.export(cut_objs, step_cut)

    # 3. Export EXPLODED Assembly View (shows exact drop-in & split-clamshell assembly directions!)
    doc_exp = App.newDocument("Schottky_30kV_CF150_Gun_Exploded")
    exp_objs = []
    for p in parts_meta:
        shp_copy = p["shape"].copy()
        ex, ey, ez = p["explode"]
        if abs(ex) + abs(ey) + abs(ez) > 1e-6:
            shp_copy.translate(App.Vector(ex, ey, ez))
        eobj = doc_exp.addObject("Part::Feature", p["name"])
        eobj.Shape = shp_copy
        if eobj.ViewObject is not None:
            eobj.ViewObject.ShapeColor = p["rgb"]
            eobj.ViewObject.Transparency = 0
        exp_objs.append(eobj)
    doc_exp.recompute()
    fcstd_exp = os.path.join(CAD_DIR, "Schottky_30kV_CF150_Gun_Exploded.FCStd")
    doc_exp.saveAs(fcstd_exp)
    step_exp = os.path.join(CAD_DIR, "Schottky_30kV_CF150_Gun_Exploded.step")
    ImportGui.export(exp_objs, step_exp)

    # Verification Checks:
    # (1) Flush outer cylinder OD (all vacuum/shield/flange/CL body parts excluding CF35 ports & air-side HVFT)
    cyl_comp = Part.makeCompound([p["shape"] for p in parts_meta if (not p["is_port"]) and (not p["is_air_hvft"])])
    bb_cyl = cyl_comp.BoundBox
    # (2) Drop-in gun cartridge OD check against Top CF63 internal bore ID = 64.0 mm
    cart_names = {
        "HVFT_Main_Al2O3_Corrugated_Ceramic", "HVFT_Kovar_Braze_Collars",
        "HVFT_5Pin_Internal_Leads_and_Contacts", "HVFT_Lead_Al2O3_Insulator_Sleeves",
        "HV_Cathode_Pedestal_and_Shields", "DENKA_174C_Suppressor_and_Tip",
        "Extractor_Molybdenum_SLabyrinth", "AIC_Floating_GunLens",
        "Recessed_Al2O3_InterElectrode_Standoffs",
    }
    cart_comp = Part.makeCompound([p["shape"] for p in parts_meta if p["name"] in cart_names])
    bb_cart = cart_comp.BoundBox
    cart_od = max(bb_cart.XMax - bb_cart.XMin, bb_cart.YMax - bb_cart.YMin)

    summary = {
        "fcstd_full_path": fcstd_full,
        "fcstd_cutaway_path": fcstd_cut,
        "fcstd_exploded_path": fcstd_exp,
        "step_full_path": step_full,
        "step_cutaway_path": step_cut,
        "step_exploded_path": step_exp,
        "num_parts": len(parts_meta),
        "color_and_joint_table": [
            {"part": p["name"], "color_name": p["color_label"], "hex": rgb_hex(p["rgb"]), "joint": p["joint"]}
            for p in parts_meta
        ],
        "flush_cylinder_bbox_mm": {
            "od_x_mm": round(bb_cyl.XMax - bb_cyl.XMin, 2),
            "od_y_mm": round(bb_cyl.YMax - bb_cyl.YMin, 2),
            "z_min": round(bb_cyl.ZMin, 2),
            "z_max": round(bb_cyl.ZMax, 2),
            "chamber_height_mm": round(bb_cyl.ZMax - bb_cyl.ZMin, 2),
        },
        "drop_in_cartridge_check": {
            "cartridge_max_od_mm": round(cart_od, 2),
            "top_cf100_collar_bore_mm": 100.0,
            "radial_clearance_mm": round(0.5 * (100.0 - cart_od), 2),
            "drop_in_pass": cart_od < 100.0,
        },
        "flush_od_152p4mm_pass": abs((bb_cyl.XMax - bb_cyl.XMin) - 152.4) < 0.05 and abs((bb_cyl.YMax - bb_cyl.YMin) - 152.4) < 0.05,
        "height_pass_le_400mm": (bb_cyl.ZMax - bb_cyl.ZMin) <= 400.0,
        "runtime_sec": round(time.time() - t0, 2),
    }
    with open(os.path.join(ROOT, "results", "cad_build_summary.json"), "w", encoding="utf-8") as fp:
        json.dump(summary, fp, indent=2, ensure_ascii=False)
    print("=== 31-Part CF100 (OD 152.4mm) HVFT + Assembly-Ready FreeCAD Build Complete ===")
    print(f"  Parts: {len(parts_meta)} | Flush OD: {summary['flush_cylinder_bbox_mm']['od_x_mm']} x {summary['flush_cylinder_bbox_mm']['od_y_mm']} mm | Chamber Height: {summary['flush_cylinder_bbox_mm']['chamber_height_mm']} mm")
    print(f"  Drop-In Cartridge OD: {summary['drop_in_cartridge_check']['cartridge_max_od_mm']} mm < Top CF100 Bore 100.0 mm (clearance {summary['drop_in_cartridge_check']['radial_clearance_mm']} mm/side) | PASS={summary['drop_in_cartridge_check']['drop_in_pass']}")
    os._exit(0)


if __name__ == "__main__":
    build_assembly()
