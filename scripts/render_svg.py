import ctypes, sys, re

svg_path, png_path, scale = sys.argv[1], sys.argv[2], float(sys.argv[3])
data = open(svg_path, 'rb').read()

# init glib/gobject type system first (librsvg needs it)
glib = ctypes.CDLL("libgobject-2.0.so.0")
try:
    glib.g_type_init()
except Exception:
    pass

cairo = ctypes.CDLL("libcairo.so.2")
rsvg = ctypes.CDLL("librsvg-2.so.2")

vb = re.search(rb'viewBox="([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)"', data)
if vb:
    W, H = float(vb.group(3)), float(vb.group(4))
else:
    m = re.search(rb'width="([\d.]+)[a-z]*"\s+height="([\d.]+)', data)
    W, H = float(m.group(1)), float(m.group(2))
w, h = int(round(W * scale)), int(round(H * scale))

cairo.cairo_image_surface_create.restype = ctypes.c_void_p
cairo.cairo_image_surface_create.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int]
cairo.cairo_create.restype = ctypes.c_void_p
cairo.cairo_create.argtypes = [ctypes.c_void_p]
cairo.cairo_surface_write_to_png.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
cairo.cairo_surface_flush.argtypes = [ctypes.c_void_p]
cairo.cairo_scale.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double]
cairo.cairo_set_source_rgb.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double]
cairo.cairo_paint.argtypes = [ctypes.c_void_p]

is_pdf = png_path.lower().endswith(".pdf")
if is_pdf:
    cairo.cairo_pdf_surface_create.restype = ctypes.c_void_p
    cairo.cairo_pdf_surface_create.argtypes = [ctypes.c_char_p, ctypes.c_double, ctypes.c_double]
    # scale here is points-per-user-unit (use 1.0 for viewBox units -> pt)
    surface = cairo.cairo_pdf_surface_create(png_path.encode(), W * scale, H * scale)
    cr = cairo.cairo_create(surface)
    cairo.cairo_scale(cr, scale, scale)
else:
    surface = cairo.cairo_image_surface_create(0, w, h)
    cr = cairo.cairo_create(surface)
    cairo.cairo_set_source_rgb(cr, 1.0, 1.0, 1.0)
    cairo.cairo_paint(cr)
    cairo.cairo_scale(cr, scale, scale)

rsvg.rsvg_handle_new_from_data.restype = ctypes.c_void_p
rsvg.rsvg_handle_new_from_data.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_void_p]
gerr = ctypes.c_void_p(0)
handle = rsvg.rsvg_handle_new_from_data(data, len(data), ctypes.byref(gerr))
print("handle:", handle, "err:", gerr.value)
if not handle:
    sys.exit("handle null")


class Rect(ctypes.Structure):
    _fields_ = [("x", ctypes.c_double), ("y", ctypes.c_double),
                ("width", ctypes.c_double), ("height", ctypes.c_double)]


vp = Rect(0, 0, float(W), float(H))
rsvg.rsvg_handle_render_document.restype = ctypes.c_int
rsvg.rsvg_handle_render_document.argtypes = [ctypes.c_void_p, ctypes.c_void_p,
                                             ctypes.POINTER(Rect), ctypes.c_void_p]
gerr2 = ctypes.c_void_p(0)
ok = rsvg.rsvg_handle_render_document(handle, cr, ctypes.byref(vp), ctypes.byref(gerr2))
cairo.cairo_surface_flush(surface)
if is_pdf:
    cairo.cairo_surface_finish.argtypes = [ctypes.c_void_p]
    cairo.cairo_surface_finish(surface)
    print("rendered PDF ok=", ok)
else:
    cairo.cairo_surface_write_to_png(surface, png_path.encode())
    print("rendered ok=", ok, "size", w, h)
