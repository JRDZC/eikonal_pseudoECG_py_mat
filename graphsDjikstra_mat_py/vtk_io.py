"""
vtk_io.py - Traduccion de read_VTK.m, write_VTK.m y write_VTK_UNSTRUCTURED_GRID.m
(formato VTK "legacy", ASCII o BINARY).

Convenciones en Python:
  * M es un dict (en vez de un struct).
  * M['tri'] esta en base 0 y las celdas mas cortas se rellenan con -1
    (en MATLAB era base 1 con relleno 0).
  * Los campos por nodo empiezan con 'xyz' y los campos por celda con 'tri',
    igual que en el original (p. ej. 'xyzAT', 'triVOL').
  * Los campos de una sola componente se devuelven como vectores 1D.
"""

import re
import warnings

import numpy as np

_VTK_TO_NP = {
    "double": "f8", "float": "f4",
    "unsigned_long": "u8", "long": "i8",
    "unsigned_int": "u4", "int": "i4",
    "unsigned_short": "u2", "short": "i2",
    "unsigned_char": "u1", "char": "i1",
    "vtkidtype": "i4",
}
_NP_TO_VTK = {
    "f8": "double", "f4": "float",
    "u8": "unsigned_long", "i8": "long",
    "u4": "unsigned_int", "i4": "int",
    "u2": "unsigned_short", "i2": "short",
    "u1": "unsigned_char", "i1": "char",
    "b1": "char",
}


def _code(dtype):
    dtype = np.dtype(dtype)
    return ("b" if dtype.kind == "b" else dtype.kind) + str(dtype.itemsize)


def _valid_name(name):
    """Aproximacion a genvarname / matlab.lang.makeValidName."""
    name = re.sub(r"\s+(\w)", lambda m: m.group(1).upper(), name.strip())
    name = re.sub(r"\W", "_", name)
    if not name or not name[0].isalpha():
        name = "x" + name
    return name


# =============================================================================
# read_VTK.m
# =============================================================================
class _Reader:
    _DELIMS = re.compile(r"[\s\\;,\x08]+")

    def __init__(self, fid, only_hdr):
        self.f = fid
        self.L = ""
        self.eof = False
        self.AB = "ASCII"
        self.endian = ">"          # 'ieee-be' por defecto, como en MATLAB
        self.only_hdr = only_hdr

    def get_line(self):
        while not self.L and not self.eof:
            raw = self.f.readline()
            if not raw:
                self.eof = True
                break
            s = raw.decode("latin-1").rstrip("\r\n")
            if s.strip():
                self.L = s

    def key(self):
        parts = self.L.split()
        return parts[0] if parts else ""

    def tokens(self):
        t = self.L.split()
        self.L = ""
        return t

    def read(self, n, vtk_type):
        code = _VTK_TO_NP.get(vtk_type.strip().lower(), vtk_type)
        if self.AB == "BINARY":
            dt = np.dtype(self.endian + code)
            buf = self.f.read(n * dt.itemsize)
            x = np.frombuffer(buf, dtype=dt).astype(np.dtype(code))
        else:
            toks = []
            while len(toks) < n:
                raw = self.f.readline()
                if not raw:
                    break
                toks.extend(t for t in self._DELIMS.split(raw.decode("latin-1")) if t)
            if len(toks) > n:                # lo que sobra de la linea se procesa despues
                self.L = " ".join(toks[n:])
                toks = toks[:n]
            x = np.array(toks, dtype=np.float64).astype(np.dtype(code)) if toks else np.zeros(0, code)
        if x.size != n:
            warnings.warn("wrong reading!!!")
        if self.only_hdr:
            x = np.zeros(0, dtype=x.dtype)
        return x


def _fix_cells(C, M, R):
    """Convierte la lista VTK [n, i1..in, n, ...] a matriz (nCeldas x nMax), relleno -1."""
    C = np.asarray(C, dtype=np.int32)
    # Oportunidad para verificar el endianness: C[0] tiene que tener sentido
    if C.size and C[0] >= np.int32(1).byteswap():
        C = C.byteswap()
        for k, v in M.items():
            if isinstance(v, np.ndarray):
                M[k] = v.byteswap()
        R.endian = "<" if R.endian == ">" else ">"

    if C.size == 0:
        return np.zeros((0, 0), dtype=np.int32)
    k = int(C[0]) + 1
    if C.size % k == 0:
        rows = C.reshape(-1, k)
        if np.all(rows[:, 0] == C[0]):
            return rows[:, 1:].copy()

    cells, i = [], 0
    while i < C.size:
        n = int(C[i])
        cells.append(C[i + 1:i + 1 + n])
        i += n + 1
    m = max(c.size for c in cells)
    out = np.full((len(cells), m), -1, dtype=np.int32)
    for r, c in enumerate(cells):
        out[r, :c.size] = c
    return out


def _add_cells(M, tri):
    if "tri" not in M or M["tri"].size == 0:
        M["tri"] = tri
        return
    old = M["tri"]
    m = max(old.shape[1], tri.shape[1])
    pad = lambda a: np.pad(a, ((0, 0), (0, m - a.shape[1])), constant_values=-1)
    M["tri"] = np.vstack([pad(old), pad(tri)])


def _shape_data(data, nc, n):
    data = data.reshape(n, nc) if data.size == n * nc else data
    return data.ravel() if (data.ndim == 2 and nc == 1) else data


def read_vtk(filename, convert_to_double=False, only_hdr=False):
    """read_VTK.m: lee un archivo VTK legacy (POLYDATA o UNSTRUCTURED_GRID)."""
    M = {}
    header, title = None, []
    n_cells = n_points = 0
    XT = "field_"
    gN = 0

    with open(filename, "rb") as fid:
        R = _Reader(fid, only_hdr)
        while True:
            R.get_line()
            if not R.L and R.eof:
                break
            KEY = R.key().upper()

            if KEY.startswith("#"):
                header = R.L; R.L = ""
                while not R.eof:
                    R.get_line()
                    if R.key().upper() in ("BINARY", "ASCII"):
                        break
                    if R.L:
                        title.append(R.L)
                    R.L = ""

            elif KEY == "BINARY":
                R.AB = "BINARY"; R.L = ""
            elif KEY == "ASCII":
                R.AB = "ASCII"; R.L = ""

            elif KEY == "DATASET":
                dtype = R.tokens()[1]
                if dtype not in ("POLYDATA", "UNSTRUCTURED_GRID"):
                    raise ValueError(f"This reader is for 'POLYDATA's and 'UNSTRUCTURED_GRID's only, not for '{dtype}'.")
                M["DatasetType"] = dtype

            elif KEY == "POINTS":
                t = R.tokens()
                n_points, rtype = int(t[1]), t[2]
                M["xyz"] = _shape_data(R.read(n_points * 3, rtype), 3, n_points)

            elif KEY in ("LINES", "POLYGONS", "CELLS"):
                t = R.tokens()
                nC, nDATA = int(t[1]), int(t[2])
                n_cells += nC
                C = R.read(nDATA, "int")
                if only_hdr:
                    M["tri"] = np.zeros((n_cells, 0), dtype=np.int32)
                else:
                    _add_cells(M, _fix_cells(C, M, R))

            elif KEY == "CELL_TYPES":
                N = int(R.tokens()[1])
                if N != n_cells:
                    warnings.warn(f"N in CELL_TYPES ({N}) and nCELLS ({n_cells}) differ.")
                ct = R.read(N, "int").ravel()
                M["celltype"] = int(ct[0]) if ct.size and np.all(ct == ct[0]) else ct

            elif KEY == "CELL_DATA":
                N = int(R.tokens()[1])
                if N != n_cells:
                    warnings.warn(f"N in CELL_DATA ({N}) and nCELLS ({n_cells}) differ.")
                XT, gN = "tri", n_cells

            elif KEY == "POINT_DATA":
                N = int(R.tokens()[1])
                if N != n_points:
                    warnings.warn(f"N in POINT_DATA ({N}) and nPOINTS ({n_points}) differ.")
                XT, gN = "xyz", n_points

            elif KEY == "FIELD":
                t = R.tokens()
                nA = int(t[2])
                a = 0
                while a < nA and not R.eof:
                    R.get_line()
                    t = R.tokens()
                    if len(t) < 4:
                        continue
                    name = t[0].replace("%20", " ")
                    nc, nt, rtype = int(t[1]), int(t[2]), t[3]
                    if rtype.lower() == "string":
                        R.get_line(); data = R.L; R.L = ""
                    else:
                        data = _shape_data(R.read(nc * nt, rtype), nc, nt)
                    M[_valid_name(XT + name)] = data
                    a += 1

            elif KEY == "SCALARS":
                t = R.tokens()
                name, rtype = t[1].replace("%20", " "), t[2]
                nc = int(t[3]) if len(t) > 3 else 1
                R.get_line()
                if R.key().upper() != "LOOKUP_TABLE":
                    raise ValueError("LOOKUP_TABLE was expected.")
                t = R.tokens()
                table_name = t[1] if len(t) > 1 else "default"
                if table_name != "default":
                    table_size = int(t[2]) if len(t) > 2 else 0
                    if R.AB == "BINARY":
                        fid.seek(4 * table_size, 1)
                    else:
                        R.read(4 * table_size, "float")
                M[_valid_name(XT + name)] = _shape_data(R.read(nc * gN, rtype), nc, gN)

            elif KEY in ("VECTORS", "NORMALS"):
                t = R.tokens()
                name, rtype = t[1].replace("%20", " "), t[2]
                M[_valid_name(XT + name)] = _shape_data(R.read(3 * gN, rtype), 3, gN)

            elif KEY == "TEXTURE_COORDINATES":
                t = R.tokens()
                name, nc, rtype = t[1].replace("%20", " "), int(t[2]), t[3]
                M[_valid_name(XT + name)] = _shape_data(R.read(nc * gN, rtype), nc, gN)

            elif KEY == "TENSORS":
                t = R.tokens()
                name, rtype = t[1].replace("%20", " "), t[2]
                data = R.read(9 * gN, rtype)
                if data.size == 9 * gN:
                    # Igual que el reshape de MATLAB: [g, a, b] = componente (b, a) del archivo
                    data = data.reshape(gN, 3, 3).transpose(0, 2, 1)
                M[_valid_name(XT + name)] = data

            else:
                print(R.L); R.L = ""

    if header is not None:
        M["HEADER"] = header
    if title:
        M["TITLE"] = title[0] if len(title) == 1 else title

    if convert_to_double:
        for k in list(M):
            if (k.startswith("xyz") or k.startswith("tri")) and isinstance(M[k], np.ndarray):
                M[k] = M[k].astype(np.float64)
    return M


# =============================================================================
# write_VTK.m / write_VTK_UNSTRUCTURED_GRID.m
# =============================================================================
def write_vtk(M, fname, *args):
    """write_VTK.m: elige el escritor segun el tipo de malla."""
    tri = M.get("tri")
    if tri is not None and np.asarray(tri).shape[1] == 3 and "celltype" not in M:
        raise NotImplementedError("Superficies triangulares: requiere write_VTK_POLYDATA.m (no proporcionado). "
                                  "Alternativa: agrega M['celltype'] = 5 para escribirla como UNSTRUCTURED_GRID.")
    write_vtk_unstructured_grid(M, fname, *args)


_DOWNCAST = {"f8": ["f4", "u4", "i4"], "f4": ["u4", "i4"], "u8": ["u4"], "i8": ["i4"],
             "u4": ["u2"], "i4": ["i2"], "u2": ["u1"], "i2": ["i1"]}


def _downcast(F):
    """Reduce el tipo de dato mientras no se pierda informacion (modo COMPRESSED)."""
    while True:
        for target in _DOWNCAST.get(_code(F.dtype), []):
            with np.errstate(all="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                FF = F.astype(target)
            if np.array_equal(FF, F):
                F = FF
                break
        else:
            return F


def _as_2d(x):
    x = np.asarray(x)
    if x.ndim == 1:
        return x[:, None]
    if x.ndim > 2:
        return x.reshape(x.shape[0], -1, order="F")   # M(:,:) de MATLAB
    return x


def _write_block(f, x, AB):
    x = _as_2d(x)
    if AB == "ASCII":
        nc = x.shape[1]
        if x.dtype.kind == "f":
            fmt = " % 0.018e  " * nc
        elif x.dtype.kind == "b":
            x, fmt = x.astype(np.int8), " %d " * nc
        else:
            fmt = " %5d " * nc
        np.savetxt(f, x, fmt=fmt, delimiter="", newline=" \n")
    else:
        if x.dtype.kind == "b":
            x = x.astype(np.int8)
        f.write(np.ascontiguousarray(x).astype(x.dtype.newbyteorder(">")).tobytes())
    f.write(b"\n")


def _is_data(v):
    return isinstance(v, np.ndarray) and v.dtype.kind in "biuf" and v.ndim >= 1


def write_vtk_unstructured_grid(M, filename, AB=None, compressed=False):
    """
    write_VTK_UNSTRUCTURED_GRID.m
    AB: 'ascii' / 'binary' (o 'a' / 'b'). Por defecto 'ascii' ('binary' si compressed=True).
    """
    M = dict(M)
    compressed = bool(compressed)
    if AB is None or AB == "":
        AB = "binary" if compressed else "ascii"
    AB = {"a": "ascii", "b": "binary"}.get(AB.lower(), AB).upper()
    if AB not in ("ASCII", "BINARY"):
        raise ValueError("'ascii' or 'binary' was expected for AB")

    if "tri" in M:
        tri = np.asarray(M["tri"])
        if not np.array_equal(tri, tri.astype(np.int32)):
            raise ValueError("tri cannot be casting to int32.")
        if "celltype" not in M:
            raise ValueError("celltype must be specified! (10 = tetraedro, 5 = triangulo)")
        ct = np.asarray(M["celltype"])
        if not np.array_equal(ct, ct.astype(np.int32)):
            raise ValueError("celltype cannot be casting to int32.")

    if compressed and AB == "BINARY":
        for k in set(M) - {"tri", "celltype"}:
            if _is_data(M[k]):
                M[k] = _downcast(M[k])

    with open(filename, "wb") as f:
        w = lambda s: f.write(s.encode("latin-1"))

        w("# vtk DataFile Version 3.0\n")
        t = M.get("TITLE", "VTK polydata file")
        w((t if isinstance(t, str) else str(t))[:254] + "\n")
        w("ASCII\n" if AB == "ASCII" else "BINARY\n")
        w("DATASET UNSTRUCTURED_GRID \n")

        # Puntos
        N_xyz = 0
        if "xyz" in M and np.asarray(M["xyz"]).shape[0] > 0:
            xyz = np.asarray(M["xyz"])
            N_xyz = xyz.shape[0]
            w(f"\nPOINTS {N_xyz} {'double' if AB == 'ASCII' else _NP_TO_VTK[_code(xyz.dtype)]}\n")
            _write_block(f, xyz, AB)

        # Celdas
        N_tri = 0
        if "tri" in M and np.asarray(M["tri"]).shape[0] > 0:
            tri = np.asarray(M["tri"]).astype(np.int32)
            tri = tri[~np.all(tri < 0, axis=1)]
            N_tri = tri.shape[0]
            counts = (tri >= 0).sum(axis=1).astype(np.int32)
            total = int(counts.sum()) + N_tri
            w(f"\nCELLS {N_tri} {total}\n")
            uniform = np.all(tri >= 0)
            if AB == "ASCII":
                if uniform:
                    # savetxt ya deja el salto de linea final, que en MATLAB se agrega despues
                    np.savetxt(f, np.column_stack([counts, tri]), fmt="%d", delimiter=" ", newline="\n")
                else:
                    w("\n".join(" ".join(str(v) for v in [c] + list(r[r >= 0]))
                                for c, r in zip(counts, tri)) + "\n")
            else:
                if uniform:
                    flat = np.column_stack([counts, tri]).ravel()
                else:
                    flat = np.concatenate([np.concatenate([[c], r[r >= 0]]) for c, r in zip(counts, tri)])
                f.write(flat.astype(">i4").tobytes())
                w("\n")

        # Tipos de celda
        ct = np.asarray(M.get("celltype", []))
        if ct.ndim == 0 or ct.size == 1:
            ct = np.full(N_tri, int(ct.ravel()[0]) if ct.size else 0, dtype=np.int32)
        elif ct.size != N_tri:
            raise ValueError("numel of celltype does not coincide with number of cells")
        else:
            ct = ct.astype(np.int32).ravel()
        w(f"\nCELL_TYPES {N_tri}\n")
        _write_block(f, ct, AB)

        # Nota: el original tampoco escribe 'uv', 'xyzNORMALS' ni 'triNORMALS'
        # (sus isfield tenian un '\n' de mas y nunca se cumplian).
        fields = sorted(set(M) - {"xyz", "tri", "xyzNORMALS", "triNORMALS", "uv"})

        if N_xyz:
            w(f"\nPOINT_DATA {N_xyz}")
            for k in fields:
                if k.startswith("xyz") and _is_data(M[k]):
                    x = _as_2d(M[k])
                    w("\nFIELD field 1\n")
                    w(f"{k[3:]} {x.shape[1]} {N_xyz} {_NP_TO_VTK[_code(x.dtype)]}\n")
                    _write_block(f, x, AB)

        if N_tri:
            w(f"\nCELL_DATA {N_tri}")
            for k in fields:
                if k.startswith("tri") and _is_data(M[k]):
                    x = _as_2d(M[k])
                    w("\nFIELD field 1\n")
                    w(f"{k[3:]} {x.shape[1]} {N_tri} {_NP_TO_VTK[_code(x.dtype)]}\n")
                    _write_block(f, x, AB)

        w("\n")
