"""Minimal NIfTI-1 (.nii / .nii.gz, single file) reader/writer using numpy only, so the
null-check scripts run with the cluster's stock `python scipy-stack` modules (no nibabel)."""
import gzip, struct, numpy as np
DT = {2: np.uint8, 4: np.int16, 8: np.int32, 16: np.float32, 64: np.float64, 256: np.int8, 512: np.uint16, 768: np.uint32}
def _open(p, mode='rb'): return gzip.open(p, mode) if str(p).endswith('.gz') else open(p, mode)
def read_header(p):
    with _open(p) as f: h = f.read(352)
    endian = '<' if struct.unpack('<i', h[:4])[0] == 348 else '>'
    dim = struct.unpack(endian + '8h', h[40:56]); dtype = struct.unpack(endian + 'h', h[70:72])[0]
    slope, inter = struct.unpack(endian + '2f', h[112:120]); off = int(struct.unpack(endian + 'f', h[108:112])[0])
    return dict(raw=h[:348], endian=endian, shape=tuple(dim[1:1 + dim[0]]), dtype=DT[dtype], slope=slope, inter=inter, offset=off or 352)
def load(p, dtype=np.float32):
    """Return (data, header) with data in Fortran (x,y,z[,t]) order like nibabel.get_fdata."""
    h = read_header(p)
    with _open(p) as f:
        f.seek(h['offset']); buf = f.read()
    n = int(np.prod(h['shape']))
    a = np.frombuffer(buf, dtype=np.dtype(h['dtype']).newbyteorder(h['endian']), count=n).reshape(h['shape'], order='F')
    a = a.astype(dtype, copy=True)
    if h['slope'] not in (0.0, 1.0) or h['inter'] != 0.0: a = a * (h['slope'] or 1.0) + h['inter']
    return a, h
def save(p, data, like_header, dtype=np.float32):
    """Write data (3-D) with the geometry of like_header (from read_header/load), as float32 by default."""
    h = bytearray(like_header['raw']); e = like_header['endian']
    data = np.asarray(data, dtype=dtype); dims = [data.ndim] + list(data.shape) + [1] * (7 - data.ndim)
    h[40:56] = struct.pack(e + '8h', *dims)
    h[70:72] = struct.pack(e + 'h', {np.uint8: 2, np.int16: 4, np.int32: 8, np.float32: 16, np.float64: 64}[np.dtype(dtype).type])
    h[72:74] = struct.pack(e + 'h', data.dtype.itemsize * 8)
    h[108:112] = struct.pack(e + 'f', 352.0); h[112:120] = struct.pack(e + '2f', 1.0, 0.0)
    h[344:348] = b'n+1\0'
    with _open(p, 'wb') as f:
        f.write(bytes(h) + b'\0\0\0\0'); f.write(np.asfortranarray(data).astype(np.dtype(dtype).newbyteorder(e)).tobytes(order='F'))
