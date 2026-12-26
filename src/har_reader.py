"""
har_reader.py  –  GEMPACK HAR binary reader (Python 3, little-endian)

Usage:
    from har_reader import read_har
    arrays, sets = read_har("basedata.har")   # arrays: name -> numpy array

Arrays are shaped in COLUMN-MAJOR (Fortran) order, matching GEMPACK storage.
Supported types: 1C (strings), RE (real, full or sparse), 2I (int32 matrix),
2R (float32 matrix). Other types are skipped.

Every record starts with 4 padding bytes. A header is a 4-byte record, followed
by a descriptor (type, storage, long name, dimensions) and by the data records.
"""
import struct
import numpy as np


def read_har(fname):
    """Parse a GEMPACK HAR file and return ({header_name: numpy_array}, {})."""
    arrays = {}

    with open(fname, 'rb') as f:
        def rrec():
            """Read one Fortran unformatted record (None at end of file)."""
            head = f.read(4)
            if len(head) < 4:
                return None
            n = struct.unpack('<i', head)[0]
            data = f.read(n)
            f.read(4)                      # trailing length word
            return data

        def ints(rec, offset, count):
            return struct.unpack_from('<%di' % count, rec, offset)

        while True:
            rec = rrec()
            if rec is None:
                break
            if len(rec) != 4:
                continue                   # body of an unsupported header
            try:
                name = rec.decode('ascii').strip()
            except UnicodeDecodeError:
                continue
            desc = rrec()
            if desc is None:
                break
            if not name or len(desc) < 84:
                continue
            rtype   = desc[4:6].decode('ascii', errors='replace')
            storage = desc[6:10].decode('ascii', errors='replace')
            ndims   = ints(desc, 80, 1)[0]
            dims    = ints(desc, 84, ndims)

            if rtype == '1C':
                n_el, width = dims
                values = []
                while True:                # an empty set still has one record
                    r = rrec()
                    n_here = ints(r, 12, 1)[0]
                    values += [r[16 + i*width : 16 + (i+1)*width]
                               .decode('latin2').strip() for i in range(n_here)]
                    if len(values) >= n_el:
                        break
                arrays[name] = np.array(values, dtype=str)

            elif rtype in ('2I', '2R'):    # [pad][nrec][rows][cols][r0 r1 c0 c1]
                nrow, ncol = dims
                out = np.zeros((nrow, ncol), dtype='<i4' if rtype == '2I' else '<f8')
                got = 0
                while got < out.size:
                    r = rrec()
                    r0, r1, c0, c1 = ints(r, 16, 4)
                    shape = (r1 - r0 + 1, c1 - c0 + 1)
                    vals = np.frombuffer(r, dtype='<i4' if rtype == '2I' else '<f4',
                                         offset=32, count=shape[0] * shape[1])
                    out[r0-1:r1, c0-1:c1] = vals.reshape(shape, order='F')
                    got += vals.size
                arrays[name] = out

            elif rtype == 'RE':
                info = rrec()              # set names of the dimensions
                n_named, _, ndim = ints(info, 4, 3)
                set_names = [info[32 + 12*i : 44 + 12*i] for i in range(ndim)]
                for _ in range(len(set(set_names)) if n_named else 0):
                    rrec()                 # element names, one record per set

                if storage == 'FULL':
                    sizes = rrec()         # [pad][nrec][7][size of each of 7 dims]
                    all_dims = ints(sizes, 12, ints(sizes, 8, 1)[0])
                    out = np.zeros(all_dims)
                    got = 0
                    while got < out.size:  # pairs: index ranges, then values
                        where = rrec()
                        rng = ints(where, 8, 2 * len(all_dims))
                        box = tuple(slice(rng[2*k] - 1, rng[2*k+1])
                                    for k in range(len(all_dims)))
                        vals = np.frombuffer(rrec(), dtype='<f4', offset=8)
                        out[box] = vals.reshape(out[box].shape, order='F')
                        got += vals.size
                    arrays[name] = out.reshape(all_dims[:ndim] or (1,), order='F')

                elif storage == 'SPSE':    # 1-based positions, then values
                    nnz = ints(rrec(), 4, 1)[0]
                    shape = dims[:ndim]
                    flat = np.zeros(int(np.prod(shape)))
                    got = 0
                    while True:
                        r = rrec()
                        cnt = ints(r, 12, 1)[0]
                        where = np.frombuffer(r, dtype='<i4', count=cnt, offset=16)
                        flat[where - 1] = np.frombuffer(r, dtype='<f4', count=cnt,
                                                        offset=16 + 4*cnt)
                        got += cnt
                        if got >= nnz:
                            break
                    arrays[name] = flat.reshape(shape or (1,), order='F')

    return arrays, {}
