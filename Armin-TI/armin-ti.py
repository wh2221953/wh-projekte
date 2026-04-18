#!/usr/bin/env python3
import tkinter as tk
import tkinter.font as tkfont
from PIL import Image, ImageTk
import xml.etree.ElementTree as ET
import re
import math
import sys


# ── Kalibrierung (einmalig ermittelt) ───────────────────────
CAL_SHIFT_X = 0.0
CAL_SHIFT_Y = 0.0
CAL_SCALE_X = 58.0   # Prozent
CAL_SCALE_Y = 91.0   # Prozent


# ================================================================
#  Affine-Transform
# ================================================================

def _I():
    return [1.0, 0.0, 0.0, 0.0, 1.0, 0.0]


def _mul(A, B):
    a1, c1, e1, b1, d1, f1 = A
    a2, c2, e2, b2, d2, f2 = B
    return [
        a1*a2 + c1*b2, a1*c2 + c1*d2, a1*e2 + c1*f2 + e1,
        b1*a2 + d1*b2, b1*c2 + d1*d2, b1*e2 + d1*f2 + f1,
    ]


def _ap(M, x, y):
    return M[0]*x + M[1]*y + M[2], M[3]*x + M[4]*y + M[5]


def _parse_tf(raw):
    if not raw:
        return _I()
    M = _I()
    for mo in re.finditer(r'(\w+)\s*\(([^)]+)\)', raw):
        nm, args = mo.group(1), mo.group(2)
        v = [float(s) for s in re.findall(
            r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', args)]
        if nm == 'translate':
            T = [1, 0, v[0], 0, 1, v[1] if len(v) > 1 else 0]
        elif nm == 'scale':
            sx = v[0]; sy = v[1] if len(v) > 1 else sx
            T = [sx, 0, 0, 0, sy, 0]
        elif nm == 'rotate':
            a = math.radians(v[0]); ca = math.cos(a); sa = math.sin(a)
            if len(v) == 3:
                T = _mul(_mul([1, 0, v[1], 0, 1, v[2]],
                              [ca, -sa, 0, sa, ca, 0]),
                         [1, 0, -v[1], 0, 1, -v[2]])
            else:
                T = [ca, -sa, 0, sa, ca, 0]
        elif nm == 'matrix' and len(v) >= 6:
            T = [v[0], v[2], v[4], v[1], v[3], v[5]]
        elif nm == 'skewX':
            T = [1, math.tan(math.radians(v[0])), 0, 0, 1, 0]
        elif nm == 'skewY':
            T = [1, 0, 0, math.tan(math.radians(v[0])), 1, 0]
        else:
            continue
        M = _mul(M, T)
    return M


# ================================================================
#  Bézier- und Bogen-Sampling
# ================================================================

def _bez3(x0, y0, x1, y1, x2, y2, x3, y3, n=16):
    pts = []
    for i in range(1, n + 1):
        t = i / n; u = 1 - t
        pts.append((u*u*u*x0 + 3*u*u*t*x1 + 3*u*t*t*x2 + t*t*t*x3,
                     u*u*u*y0 + 3*u*u*t*y1 + 3*u*t*t*y2 + t*t*t*y3))
    return pts


def _bez2(x0, y0, x1, y1, x2, y2, n=12):
    pts = []
    for i in range(1, n + 1):
        t = i / n; u = 1 - t
        pts.append((u*u*x0 + 2*u*t*x1 + t*t*x2,
                     u*u*y0 + 2*u*t*y1 + t*t*y2))
    return pts


def _arc(x1, y1, rx, ry, phi_d, fa, fs, x2, y2, n=20):
    if (abs(x1 - x2) < 1e-10 and abs(y1 - y2) < 1e-10) or rx == 0 or ry == 0:
        return [(x2, y2)]
    rx = abs(rx); ry = abs(ry)
    phi = math.radians(phi_d); cp = math.cos(phi); sp = math.sin(phi)
    dx = (x1 - x2) / 2; dy = (y1 - y2) / 2
    x1p = cp*dx + sp*dy; y1p = -sp*dx + cp*dy
    lam = x1p*x1p / (rx*rx) + y1p*y1p / (ry*ry)
    if lam > 1:
        s = math.sqrt(lam); rx *= s; ry *= s
    num = max(rx*rx*ry*ry - rx*rx*y1p*y1p - ry*ry*x1p*x1p, 0)
    den = rx*rx*y1p*y1p + ry*ry*x1p*x1p
    if den == 0:
        return [(x2, y2)]
    sq = math.sqrt(num / den) * (-1 if fa == fs else 1)
    cxp = sq * rx * y1p / ry; cyp = -sq * ry * x1p / rx
    ccx = cp*cxp - sp*cyp + (x1 + x2) / 2
    ccy = sp*cxp + cp*cyp + (y1 + y2) / 2

    def ang(ux, uy, vx, vy):
        d = ux*vx + uy*vy
        l = math.hypot(ux, uy) * math.hypot(vx, vy)
        if l == 0:
            return 0
        a = math.acos(max(-1, min(1, d / l)))
        return -a if ux*vy - uy*vx < 0 else a

    t1 = ang(1, 0, (x1p - cxp) / rx, (y1p - cyp) / ry)
    dt = ang((x1p - cxp) / rx, (y1p - cyp) / ry,
             (-x1p - cxp) / rx, (-y1p - cyp) / ry)
    if fs == 0 and dt > 0:
        dt -= 2 * math.pi
    elif fs == 1 and dt < 0:
        dt += 2 * math.pi

    pts = []
    for i in range(1, n + 1):
        th = t1 + (i / n) * dt
        xr = rx * math.cos(th); yr = ry * math.sin(th)
        pts.append((cp*xr - sp*yr + ccx, sp*xr + cp*yr + ccy))
    return pts


# ================================================================
#  SVG-Pfad-Parser
# ================================================================

def parse_d(d):
    toks = re.findall(
        r'[MmLlHhVvCcSsQqTtAaZz]|[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?',
        d)
    subs = []; cur = []
    cx = cy = sx = sy = 0.0
    lc = None; lcmd = None; i = 0

    def n():
        nonlocal i
        val = float(toks[i]); i += 1; return val

    while i < len(toks):
        t = toks[i]
        if t.isalpha():
            cmd = t; i += 1
        else:
            if lcmd in 'Zz':
                cmd = 'M'
            else:
                cmd = {'M': 'L', 'm': 'l'}.get(lcmd, lcmd)
            if cmd is None:
                i += 1; continue

        if cmd in 'Mm':
            if cur:
                subs.append(cur); cur = []
            x, y = n(), n()
            if cmd == 'm':
                x += cx; y += cy
            cx, cy, sx, sy = x, y, x, y
            cur.append((cx, cy)); lc = None

        elif cmd in 'Ll':
            x, y = n(), n()
            if cmd == 'l':
                x += cx; y += cy
            cx, cy = x, y; cur.append((cx, cy)); lc = None

        elif cmd in 'Hh':
            x = n()
            if cmd == 'h':
                x += cx
            cx = x; cur.append((cx, cy)); lc = None

        elif cmd in 'Vv':
            y = n()
            if cmd == 'v':
                y += cy
            cy = y; cur.append((cx, cy)); lc = None

        elif cmd in 'Cc':
            x1, y1, x2, y2, x, y = n(), n(), n(), n(), n(), n()
            if cmd == 'c':
                x1 += cx; y1 += cy; x2 += cx; y2 += cy; x += cx; y += cy
            cur.extend(_bez3(cx, cy, x1, y1, x2, y2, x, y))
            lc = (x2, y2); cx, cy = x, y

        elif cmd in 'Ss':
            x2, y2, x, y = n(), n(), n(), n()
            if cmd == 's':
                x2 += cx; y2 += cy; x += cx; y += cy
            if lc and lcmd in 'CcSs':
                x1, y1 = 2*cx - lc[0], 2*cy - lc[1]
            else:
                x1, y1 = cx, cy
            cur.extend(_bez3(cx, cy, x1, y1, x2, y2, x, y))
            lc = (x2, y2); cx, cy = x, y

        elif cmd in 'Qq':
            x1, y1, x, y = n(), n(), n(), n()
            if cmd == 'q':
                x1 += cx; y1 += cy; x += cx; y += cy
            cur.extend(_bez2(cx, cy, x1, y1, x, y))
            lc = (x1, y1); cx, cy = x, y

        elif cmd in 'Tt':
            x, y = n(), n()
            if cmd == 't':
                x += cx; y += cy
            if lc and lcmd in 'QqTt':
                x1, y1 = 2*cx - lc[0], 2*cy - lc[1]
            else:
                x1, y1 = cx, cy
            cur.extend(_bez2(cx, cy, x1, y1, x, y))
            lc = (x1, y1); cx, cy = x, y

        elif cmd in 'Aa':
            arx, ary, rot = n(), n(), n()
            fa, fs = int(n()), int(n())
            x, y = n(), n()
            if cmd == 'a':
                x += cx; y += cy
            cur.extend(_arc(cx, cy, arx, ary, rot, fa, fs, x, y))
            lc = None; cx, cy = x, y

        elif cmd in 'Zz':
            cx, cy = sx, sy
            if cur:
                cur.append((cx, cy))
                subs.append(cur); cur = []
            lc = None
        else:
            i += 1

        lcmd = cmd

    if cur:
        subs.append(cur)
    return subs


# ================================================================
#  Point-in-Polygon
# ================================================================

def pip(px, py, poly):
    n = len(poly); inside = False; j = n - 1
    for i in range(n):
        xi, yi = poly[i]; xj, yj = poly[j]
        if ((yi > py) != (yj > py)) and \
           (px < (xj - xi) * (py - yi) / (yj - yi) + xi):
            inside = not inside
        j = i
    return inside


# ================================================================
#  Hauptanwendung
# ================================================================

class App:
    BASE = "/Users/walterhoffmann/Projekte/Armin-TI/"

    def __init__(self, root):
        self.root = root
        root.title("TI-30 Taschenrechner")
        root.geometry("1000x800")

        # ── Taschenrechner-Zustand (String-basiert) ──
        self.expression = ""      # der wachsende Eingabe-String
        self.result_str = ""      # das Ergebnis nach "ent"
        self.pressed_keys = []    # alle gedrückten Tasten
        self.second_active = False  # 2nd-Modus aktiv?

        # ── screen-Position (SVG-Koordinaten) ────
        self.scr_svg_x = self.scr_svg_y = 0.0
        self.scr_svg_w = self.scr_svg_h = 0.0

        # ── SVG-Daten ────────────────────────────
        self.elems = []
        self.bb_x = self.bb_y = 0.0
        self.bb_w = self.bb_h = 1.0

        # ── Viewport (aus Kalibrierung berechnet) ─
        self.vp_x = self.vp_y = 0.0
        self.vp_w = self.vp_h = 1.0

        # ── PNG ──────────────────────────────────
        self.orig = Image.open(self.BASE + "ti30.png")
        self.photo = None
        self.ix = self.iy = 0
        self.iw = self.ih = 1

        # ── UI ───────────────────────────────────
        self._build_ui()

        # ── SVG laden & Viewport berechnen ───────
        self._load_svg(self.BASE + "ti30.svg")
        self._calc_viewport()
        self._find_screen()

        # ── Tasten-Map ───────────────────────────
        self._init_map()

        # ── Events ───────────────────────────────
        self.canvas.bind("<Button-1>", self._click)
        self.left.bind("<Configure>", lambda e: self._draw())

    # ============================================================
    #  It_screen im SVG finden
    # ============================================================

    def _find_screen(self):
        """Findet die Bounding-Box von It_screen in SVG-Koordinaten."""
        for el in self.elems:
            if el['id'] == 'It_screen':
                xs, ys = [], []
                for sp in el['sub']:
                    for x, y in sp:
                        xs.append(x); ys.append(y)
                if xs:
                    self.scr_svg_x = min(xs)
                    self.scr_svg_y = min(ys)
                    self.scr_svg_w = max(xs) - min(xs)
                    self.scr_svg_h = max(ys) - min(ys)
                    print(f"screen : ({self.scr_svg_x:.1f}, {self.scr_svg_y:.1f}) "
                          f"{self.scr_svg_w:.1f}×{self.scr_svg_h:.1f}")
                return
        print("WARNUNG: It_screen nicht im SVG gefunden!")

    # ============================================================
    #  SVG → Canvas Koordinaten
    # ============================================================

    def _s2c(self, svg_x, svg_y):
        """Konvertiert SVG-Koordinaten in Canvas-Pixel-Koordinaten."""
        return (self.ix + (svg_x - self.vp_x) / self.vp_w * self.iw,
                self.iy + (svg_y - self.vp_y) / self.vp_h * self.ih)

    # ============================================================
    #  Anzeige-Ausdruck (Interne Tokens → Bildschirm-Darstellung)
    # ============================================================

    def _display_expr(self):
        """Wandelt den internen Ausdruck in eine Anzeige-Version um.
           @SQRT@ ist ein Präfix-Operator: @SQRT@Zahl → √(Zahl
           @NROOT@ ist ein Infix-Operator:  n@NROOT@Zahl → nx√(Zahl
        """
        s = self.expression
        # 1) Quadratwurzel (Präfix @SQRT@): @SQRT@Zahl → √(Zahl
        s = re.sub(r'@SQRT@([\d.]*)', r'√(\1', s)
        s = s.replace('@SQRT@', '√(')        # Fallback ohne Zahl danach
        # 2) n-te Wurzel (Infix): n@NROOT@x → nx√(x
        s = s.replace('@NROOT@', 'x√(')
        # 3) Normales Quadrat: **(2) → ²
        s = s.replace('**(2)', '²')
        # 4) Normale Potenz: ** → ^  (muss nach **(2) kommen!)
        s = s.replace('**', '^')
        return s

    # ============================================================
    #  Gedrückte-Tasten-Label (Interne Werte → Anzeige)
    # ============================================================

    @staticmethod
    def _key_display(text):
        """Wandelt den intern gespeicherten Tasten-Wert
           in eine hübsche Anzeige für die Tasten-Leiste um."""
        text = text.replace('**(2)', 'x²')
        text = text.replace('**', '^')
        # √( und x√( sind die 2nd-Varianten → physische Taste anzeigen
        if text == 'x√(':
            return '^'
        if text == '√(':
            return 'x²'
        return text

    # ============================================================
    #  Viewport aus Kalibrierung berechnen
    # ============================================================

    def _calc_viewport(self):
        xs, ys = [], []
        for e in self.elems:
            for sp in e['sub']:
                for x, y in sp:
                    xs.append(x); ys.append(y)
        if xs:
            self.bb_x, self.bb_y = min(xs), min(ys)
            self.bb_w = max(xs) - min(xs)
            self.bb_h = max(ys) - min(ys)

        sx = max(CAL_SCALE_X, 1) / 100.0
        sy = max(CAL_SCALE_Y, 1) / 100.0

        vw = self.bb_w / sx
        vh = self.bb_h / sy

        cx = self.bb_x + self.bb_w / 2 - CAL_SHIFT_X
        cy = self.bb_y + self.bb_h / 2 - CAL_SHIFT_Y

        self.vp_x = cx - vw / 2
        self.vp_y = cy - vh / 2
        self.vp_w = vw
        self.vp_h = vh

        print(f"BBox    : ({self.bb_x:.1f}, {self.bb_y:.1f}) "
              f"{self.bb_w:.1f}×{self.bb_h:.1f}")
        print(f"Viewport: ({self.vp_x:.1f}, {self.vp_y:.1f}) "
              f"{self.vp_w:.1f}×{self.vp_h:.1f}")

    # ============================================================
    #  Koordinaten-Umrechnung
    # ============================================================

    def _c2s(self, can_x, can_y):
        return (self.vp_x + (can_x - self.ix) / self.iw * self.vp_w,
                self.vp_y + (can_y - self.iy) / self.ih * self.vp_h)

    # ============================================================
    #  UI  ── GEÄNDERT: Grid-Layout 55:45 ──
    # ============================================================

    def _build_ui(self):
        main = tk.Frame(self.root, bg="white")
        main.pack(fill=tk.BOTH, expand=True)

        # Grid-Layout: linke Spalte (Rechner) / rechte Spalte (Tasten)
        main.columnconfigure(0, weight=55)
        main.columnconfigure(1, weight=45)
        main.rowconfigure(0, weight=1)

        self.left = tk.Frame(main, bg="white")
        self.left.grid(row=0, column=0, sticky="nsew")
        self.canvas = tk.Canvas(self.left, bg="white",
                                highlightthickness=0)
        self.canvas.pack(fill=tk.BOTH, expand=True)

        r = tk.Frame(main, bg="white")
        r.grid(row=0, column=1, sticky="nsew")
        self._panel(r)

    def _panel(self, p):
        # ── Gedrückte Tasten (14pt, am linken Rand) ─────────
        tk.Label(p, text="Gedrückte Tasten", font=("Helvetica", 22, "bold"),
                 bg="white").pack(padx=0, pady=(10, 4), anchor="w")

        self.key_canvas = tk.Canvas(p, bg="white", height=120,
                                    highlightthickness=0)
        self.key_canvas.pack(fill=tk.X, padx=0, pady=(0, 4))
        self.key_canvas.after(50, lambda: self._draw_all_keys())

        # ── Info-Label (für nicht zugeordnete Klicks) ─
        self.info = tk.Label(p, text="Klicke auf eine Taste im Bild",
                             font=("Helvetica", 12), bg="white", fg="#555",
                             anchor="w", wraplength=300, justify="left")
        self.info.pack(fill=tk.X, padx=8, pady=(4, 4))

    # ============================================================
    #  Abgerundetes Rechteck (Hilfsfunktion)
    # ============================================================

    def _rounded_rect(self, canvas, x0, y0, x1, y1, r, **kwargs):
        """Zeichnet ein Rechteck mit abgerundeten Ecken auf dem Canvas."""
        points = [
            x0 + r, y0,
            x1 - r, y0,
            x1 - r, y0,
            x1,     y0,
            x1,     y0 + r,
            x1,     y1 - r,
            x1,     y1 - r,
            x1,     y1,
            x1 - r, y1,
            x0 + r, y1,
            x0 + r, y1,
            x0,     y1,
            x0,     y1 - r,
            x0,     y0 + r,
            x0,     y0 + r,
            x0,     y0,
        ]
        return canvas.create_polygon(points, smooth=True, **kwargs)

    # ============================================================
    #  Alle gedrückten Tasten als kleine 3D-Buttons zeichnen
    # ============================================================

    def _draw_all_keys(self):
        """Zeichnet alle gedrückten Tasten als 14pt-3D-Buttons
           von links nach rechts, mit Zeilenumbruch.
           Beginnt am linken Rand."""
        c = self.key_canvas
        c.delete("all")
        c.update_idletasks()

        cw = c.winfo_width()
        if cw < 20:
            cw = 340

        font = ("Helvetica", 19, "normal")
        try:
            mf = tkfont.Font(family="Helvetica", size=14, weight="bold")
        except Exception:
            mf = None

        btn_h = 28
        x_gap = 3
        y_gap = 3
        x = 0
        y = 3
        rad = 5

        for raw_key in self.pressed_keys:
            # ── Anzeige-Label umwandeln ──
            key_text = self._key_display(raw_key)

            # Textbreite messen
            if mf:
                tw = mf.measure(key_text)
            else:
                tw = len(key_text) * 10
            btn_w = max(24, tw + 12)

            # Zeilenumbruch wenn nötig
            if x + btn_w > cw and x > 0:
                x = 0
                y += btn_h + y_gap

            x0, y0 = x, y
            x1, y1 = x + btn_w, y + btn_h

            # ── Helleres Grau ────────────────────────
            # Schatten
            self._rounded_rect(c, x0 + 1, y0 + 1, x1 + 1, y1 + 1, rad,
                               fill="#999999", outline="")
            # Dunkle Kante
            self._rounded_rect(c, x0, y0, x1, y1, rad,
                               fill="#aaaaaa", outline="")
            # Helle Fläche
            self._rounded_rect(c, x0, y0, x1 - 1, y1 - 1, rad,
                               fill="#e0e0e0", outline="")
            # Hauptfläche
            self._rounded_rect(c, x0 + 1, y0 + 1, x1 - 1, y1 - 1, rad,
                               fill="#d0d0d0", outline="")
            # Text
            c.create_text((x0 + x1) // 2, (y0 + y1) // 2,
                          text=key_text, font=font, fill="black")

            x = x1 + x_gap

        # Canvas-Höhe bei Bedarf vergrößern
        needed = y + btn_h + 6
        if needed > 120:
            c.config(height=int(needed))

    # ============================================================
    #  screen-Overlay (Eingabe + Ergebnis auf It_screen)
    # ============================================================

    def _draw_screen_text(self):
        """Zeichnet Eingabe (Zeile 1, links) und Ergebnis (Zeile 3, rechts)
           direkt auf den Taschenrechner-Bildschirm.
           Text wird auf die Bildschirmgrenzen beschnitten (Clipping)."""
        self.canvas.delete("screen_text")

        if self.scr_svg_w == 0:
            return

        # screen-Grenzen in Canvas-Pixel umrechnen
        sx0, sy0 = self._s2c(self.scr_svg_x, self.scr_svg_y)
        sx1, sy1 = self._s2c(self.scr_svg_x + self.scr_svg_w,
                               self.scr_svg_y + self.scr_svg_h)

        scr_w = sx1 - sx0
        scr_h = sy1 - sy0
        if scr_w < 5 or scr_h < 5:
            return

        # LCD-Hintergrund
        self.canvas.create_rectangle(sx0, sy0, sx1, sy1,
                                     fill="#c8d6a0", outline="",
                                     tags="screen_text")

        pad_x = max(3, int(scr_w * 0.03))
        pad_y = max(2, int(scr_h * 0.05))

        # Schriftgröße (−1pt wie zuvor)
        font_size = max(7, min(20, int((scr_h - 2 * pad_y) / 4.0)) - 3)

        font = ("TI-30XIIS Neue", font_size, "bold")
        line_h = font_size * 1.4

        # Verfügbare Breite & Font-Objekt zum Messen
        available_w = scr_w - 2 * pad_x
        try:
            mf = tkfont.Font(family="TI-30XIIS Neue", size=font_size,
                             weight="bold")
        except Exception:
            mf = None

        # Zeile 1: Eingabe (linksbündig) – bei Überlänge von links kürzen
        display = self._display_expr()
        if display:
            if mf and available_w > 0:
                while display and mf.measure(display) > available_w:
                    display = display[1:]
            self.canvas.create_text(
                sx0 + pad_x, sy0 + pad_y,
                text=display, anchor="nw",
                font=font, fill="#1a1a1a",
                tags="screen_text")

        # Zeile 3: Ergebnis (rechtsbündig, nach einer Leerzeile)
        if self.result_str:
            result_display = self.result_str
            if mf and available_w > 0:
                while result_display and mf.measure(result_display) > available_w:
                    result_display = result_display[:-1]
            self.canvas.create_text(
                sx1 - pad_x, sy0 + pad_y + line_h * 2,
                text=result_display, anchor="ne",
                font=font, fill="#1a1a1a",
                tags="screen_text")

    # ============================================================
    #  Zeichnen (PNG + screen-Overlay)
    #  ── GEÄNDERT: Taschenrechner linksbündig mit 2cm Abstand ──
    # ============================================================

    def _draw(self, *_):
        fw = self.left.winfo_width()
        fh = self.left.winfo_height()
        if fw < 10 or fh < 10:
            return

        # 2cm horizontaler Abstand links und rechts vom Taschenrechner
        pad_x = int(self.root.winfo_fpixels('2c'))
        pad_y = 8
        mw, mh = fw - 2 * pad_x, fh - 2 * pad_y
        if mw < 10 or mh < 10:
            return
        ir = self.orig.width / self.orig.height

        if mw / mh > ir:
            self.ih = mh; self.iw = int(mh * ir)
        else:
            self.iw = mw; self.ih = int(mw / ir)

        # ── Linksbündig mit 2cm linkem Rand ──
        self.ix = pad_x
        self.iy = (fh - self.ih) // 2

        img = self.orig.resize((self.iw, self.ih), Image.LANCZOS)
        self.photo = ImageTk.PhotoImage(img)

        self.canvas.delete("all")
        self.canvas.create_image(self.ix, self.iy,
                                 anchor=tk.NW, image=self.photo)

        # screen-Overlay zeichnen
        self._draw_screen_text()

    # ============================================================
    #  SVG laden
    # ============================================================

    def _load_svg(self, path):
        tree = ET.parse(path)
        self._walk(tree.getroot(), _I())
        print(f"SVG: {len(self.elems)} Elemente geladen")

    SKIP = frozenset({
        'defs', 'clipPath', 'mask', 'pattern', 'symbol', 'metadata',
        'title', 'desc', 'style', 'text', 'tspan', 'image', 'use',
        'marker', 'filter', 'linearGradient', 'radialGradient', 'stop',
        'namedview', 'grid',
    })

    def _walk(self, parent, ptf):
        for el in parent:
            tag = el.tag.split('}')[-1] if '}' in el.tag else el.tag
            if tag in self.SKIP:
                continue
            tf = _mul(ptf, _parse_tf(el.get('transform')))
            if tag in ('g', 'svg'):
                self._walk(el, tf); continue
            sps = self._shape(el, tag)
            if sps:
                tsps = [[_ap(tf, x, y) for x, y in sp] for sp in sps]
                self.elems.append({'id': el.get('id', ''), 'sub': tsps})
            self._walk(el, tf)

    @staticmethod
    def _shape(el, tag):
        if tag == 'path':
            d = el.get('d', '')
            return parse_d(d) if d else []
        elif tag == 'rect':
            x, y = float(el.get('x', 0)), float(el.get('y', 0))
            w, h = float(el.get('width', 0)), float(el.get('height', 0))
            return [[(x, y), (x+w, y), (x+w, y+h), (x, y+h), (x, y)]]
        elif tag == 'circle':
            cx, cy = float(el.get('cx', 0)), float(el.get('cy', 0))
            r = float(el.get('r', 0))
            pts = [(cx + r * math.cos(2*math.pi*j/48),
                    cy + r * math.sin(2*math.pi*j/48)) for j in range(48)]
            return [pts + [pts[0]]]
        elif tag == 'ellipse':
            cx, cy = float(el.get('cx', 0)), float(el.get('cy', 0))
            rx, ry = float(el.get('rx', 0)), float(el.get('ry', 0))
            pts = [(cx + rx * math.cos(2*math.pi*j/48),
                    cy + ry * math.sin(2*math.pi*j/48)) for j in range(48)]
            return [pts + [pts[0]]]
        elif tag in ('polygon', 'polyline'):
            nums = re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)',
                              el.get('points', ''))
            pts = [(float(nums[j]), float(nums[j+1]))
                   for j in range(0, len(nums) - 1, 2)]
            if tag == 'polygon' and pts:
                pts.append(pts[0])
            return [pts] if pts else []
        elif tag == 'line':
            return [[(float(el.get('x1', 0)), float(el.get('y1', 0))),
                     (float(el.get('x2', 0)), float(el.get('y2', 0)))]]
        return []

    # ============================================================
    #  Klick-Erkennung  (mit Priorisierung gemappter Elemente)
    # ============================================================

    def _click(self, event):
        svg_x, svg_y = self._c2s(event.x, event.y)

        hits = []
        for el in self.elems:
            for sp in el['sub']:
                if len(sp) < 3:
                    continue
                bx = [p[0] for p in sp]
                by = [p[1] for p in sp]
                w = max(bx) - min(bx)
                h = max(by) - min(by)
                if w < 2 and h < 2:
                    continue
                if pip(svg_x, svg_y, sp):
                    hits.append((w * h, el))
                    break

        if hits:
            hits.sort(key=lambda x: x[0])

            # 1) Bevorzuge Elemente, die in btn_map stehen
            mapped = [(a, e) for a, e in hits if e['id'] in self.btn_map]
            if mapped:
                el = mapped[0][1]
            else:
                # 2) Auto-generierte pathNN herausfiltern
                filtered = [(a, e) for a, e in hits
                            if not re.match(r'^path\d+$', e['id'])]
                if filtered:
                    el = filtered[0][1]
                else:
                    el = hits[0][1]

            eid = el['id']

            if eid in self.btn_map:
                action, val = self.btn_map[eid]
                self._do(action, val)
                self.info.config(text="")
            else:
                self.info.config(text=f"id = \"{eid}\"  (nicht zugeordnet)")
                print(f"Klick → id=\"{eid}\"")
        else:
            self.info.config(text="—")

    # ============================================================
    #  Tasten-Zuordnung  (Inkscape-IDs → Werte)
    # ============================================================

    def _init_map(self):
        self.btn_map = {
            #Einschalten
            "It_on":   ('append',  ''),
            # 2nd-Taste
            "It_2nd":  ('second',  '2nd'),
            # Pfeile
            "It_up":   ('append',  '↑'),
            "It_do":   ('append',  '↓'),
            "It_le":   ('append',  '←'),
            "It_ri":   ('append',  '→'),
            # Ziffern
            "rect12":  ('append',  '0'),
            "rect13":  ('append',  '1'),
            "rect14":  ('append',  '2'),
            "rect15":  ('append',  '3'),
            "rect16":  ('append',  '4'),
            "rect17":  ('append',  '5'),
            "rect18":  ('append',  '6'),
            "rect19":  ('append',  '7'),
            "rect20":  ('append',  '8'),
            "rect21":  ('append',  '9'),
            # Dezimalpunkt
            "It_dot":  ('append',  '.'),
            # Vorzeichen (negativ)
            "It_vz":   ('append',  '-'),
            # Grundrechenarten
            "It_di":   ('append',  '/'),
            "It_ma":   ('append',  'x'),
            "It_mi":   ('append',  '-'),
            "It_pl":   ('append',  '+'),
            # Klammern
            "It_kl":   ('append',  '('),
            "It_kr":   ('append',  ')'),
            # Potenz / Spezial
            "rect22":  ('append',  '(-1)'),
            "It_xn":   ('append',  '**'),
            "It_xx":   ('append',  '**(2)'),
            # Enter (Berechnung auslösen)
            "It_ent":  ('enter',   'Enter'),
            # On / Clear (Bildschirm löschen)
            "It_clr":  ('clear',   'CLEAR'),
        }

    # ============================================================
    #  Taschenrechner-Logik  (String-basiert, mit 2nd-Modus)
    # ============================================================

    def _do(self, action, val):
        if action == 'second':
            # ── 2nd-Modus umschalten ─────────────────
            self.second_active = not self.second_active
            self.pressed_keys.append('2nd')

        elif action == 'append':
            if self.second_active and val == '**(2)':
                # ── Quadratwurzel statt Quadrat ──────
                self.expression += '@SQRT@'
                self.pressed_keys.append('√(')
                self.second_active = False

            elif self.second_active and val == '**':
                # ── n-te Wurzel statt Potenz ─────────
                self.expression += '@NROOT@'
                self.pressed_keys.append('x√(')
                self.second_active = False

            else:
                # ── Normale Eingabe ──────────────────
                self.expression += val
                if val:
                    self.pressed_keys.append(val)
                if self.second_active:
                    self.second_active = False

        elif action == 'enter':
            self.pressed_keys.append('=')
            self._evaluate()
            self.second_active = False

        elif action == 'clear':
            self._clr()

        self._upd()

    def _evaluate(self):
        """Wandelt den Anzeige-String in einen Python-Ausdruck um
           und wertet ihn aus."""
        if not self.expression:
            self.result_str = ""
            return
        try:
            expr = self.expression
            expr = expr.replace('(-)', '(-1)*')
            expr = expr.replace('x', '*')

            expr = re.sub(
                r'@SQRT@\(([^)]+)\)',
                r'((\1))**(0.5)',
                expr
            )
            expr = re.sub(
                r'@SQRT@([\d.]+)',
                r'(\1)**(0.5)',
                expr
            )

            expr = re.sub(
                r'([\d.]+)@NROOT@\(([^)]+)\)',
                lambda m: f'(({m.group(2)}))**(1/({m.group(1)}))',
                expr
            )
            expr = re.sub(
                r'([\d.]+)@NROOT@([\d.]+)',
                lambda m: f'({m.group(2)})**(1/({m.group(1)}))',
                expr
            )

            result = eval(expr, {"__builtins__": {}}, {})
            self.result_str = self._fmt(result)
        except ZeroDivisionError:
            self.result_str = "Fehler: Division durch 0"
        except Exception:
            self.result_str = "Fehler"

    def _clr(self):
        """Bildschirm löschen – bereit für neue Eingabe."""
        self.expression = ""
        self.result_str = ""
        self.pressed_keys = []
        self.second_active = False

    @staticmethod
    def _fmt(v):
        """Zahl hübsch formatieren."""
        if isinstance(v, float) and v == int(v) and abs(v) < 1e15:
            return str(int(v))
        return f"{v:.10g}"

    def _upd(self):
        """screen-Overlay und Tasten-Anzeige aktualisieren."""
        self._draw_screen_text()
        self._draw_all_keys()


# ================================================================
if __name__ == "__main__":
    root = tk.Tk()
    app = App(root)
    root.mainloop()