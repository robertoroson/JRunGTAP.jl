# Minimal writer for GEMPACK HAR files, used only to build the synthetic test data.
# Real arrays are written in full form (optionally split into pages) or sparse.

_rec(io, parts...) = (b = IOBuffer(); foreach(p -> write(b, p), parts); d = take!(b);
                      write(io, Int32(length(d)), d, Int32(length(d))))
_i32(x...) = Int32[x...]
_name(s, n = 12) = rpad(s, n)

# 1C: list of strings
function write_strings(io, header, longname, values; width = 12)
    n = length(values)
    _rec(io, rpad(header, 4))
    _rec(io, "    ", "1CFULL", _name(longname, 70), _i32(2, n, width))
    _rec(io, "    ", _i32(1, n, n), join(_name.(values, width)))
end

# RE: real array with named dimensions; `dims` is a vector of set_name => elements
function write_real(io, header, longname, coef, dims, data; pages = 1, sparse = false)
    n     = length(dims)
    shape = Int32[length(last(d)) for d in dims]
    all7  = Int32[shape; ones(Int32, 7 - n)]
    names = unique(first.(dims))
    length(data) == prod(shape; init = Int32(1)) || error("$header: wrong size")
    _rec(io, rpad(header, 4))
    _rec(io, "    ", sparse ? "RESPSE" : "REFULL", _name(longname, 70), Int32(7), all7)
    if n == 0
        _rec(io, "    ", _i32(0, 1, 0), _name(coef), _i32(1, 0))
    else
        _rec(io, "    ", _i32(length(names), -1, n), _name(coef), Int32(-1),
                 join(_name.(first.(dims))), "k"^n, zeros(Int32, n + 1))
        for name in names
            elements = last(dims[findfirst(d -> first(d) == name, dims)])
            m = length(elements)
            _rec(io, "    ", _i32(1, m, m), join(_name.(elements)))
        end
    end
    if sparse                             # 1-based positions, then values
        pos = Int32.(findall(!iszero, vec(data)))
        nnz = length(pos)
        _rec(io, "    ", _i32(nnz, 4, 4), zeros(UInt8, 80))
        _rec(io, "    ", _i32(1, nnz, nnz), pos, Float32.(vec(data)[pos]))
        return
    end
    _rec(io, "    ", _i32(3, 7), all7)
    full  = reshape(data, Int.(all7)...)
    parts = collect(Iterators.partition(1:all7[n == 0 ? 1 : n], cld(all7[n == 0 ? 1 : n], pages)))
    for (p, part) in enumerate(parts)     # split along the last dimension
        range = [k == n ? part : 1:all7[k] for k in 1:7]
        left  = 2 * (length(parts) - p + 1)
        _rec(io, "    ", Int32(left), reduce(vcat, [_i32(first(r), last(r)) for r in range]))
        _rec(io, "    ", Int32(left - 1), Float32.(vec(full[range...])))
    end
end

# 2I: integer matrix
function write_int(io, header, longname, data::Matrix)
    r, c = size(data)
    _rec(io, rpad(header, 4))
    _rec(io, "    ", "2IFULL", _name(longname, 70), _i32(2, r, c))
    _rec(io, "    ", _i32(1, r, c, 1, r, 1, c), Int32.(vec(data)))
end
