# =============================================================================
# har_reader.jl — GEMPACK HAR binary reader (little-endian)
#
# Every Fortran record is framed by its length. A header is a 4-byte record,
# followed by a descriptor (type, storage, long name, dimensions) and by the data
# records, each of which starts with 4 padding bytes.
# Supported types: 1C (strings), RE (real, full or sparse), 2I (integer matrix),
# 2R (real matrix). Other types are skipped. Offsets below are 0-based bytes.
# =============================================================================

# Upper half (0xA0–0xFF) of ISO 8859-2, the encoding of HAR labels
const _LATIN2_HIGH = collect(
    "\u00a0Ą˘Ł¤ĽŚ§¨ŠŞŤŹ\u00adŽŻ°ą˛ł´ľśˇ¸šşťź˝žż" *
    "ŔÁÂĂÄĹĆÇČÉĘËĚÍÎĎĐŃŇÓÔŐÖ×ŘŮÚŰÜÝŢß" *
    "ŕáâăäĺćçčéęëěíîďđńňóôőö÷řůúűüýţ˙")

_latin2(bytes) = String(strip(String([b < 0xa0 ? Char(b) : _LATIN2_HIGH[b - 0x9f]
                                      for b in bytes])))

_int(r, offset) = Int(ltoh(reinterpret(Int32, r[offset+1:offset+4])[1]))
_ints(r, offset, n) = Int[_int(r, offset + 4i) for i in 0:n-1]
_values(::Type{T}, r, offset, n) where {T} =
    ltoh.(reinterpret(T, r[offset+1:offset+sizeof(T)*n]))

# One record, or `nothing` at end of file
function _record(io::IO)
    eof(io) && return nothing
    n = Int(ltoh(read(io, Int32)))
    data = read(io, n)
    skip(io, 4)                            # trailing length word
    data
end

function _next(io::IO)
    r = _record(io)
    r === nothing && error("HAR file ends in the middle of a header")
    r
end

function _read_strings(io, dims)
    n, width = dims
    values = String[]
    while true                             # an empty set still has one record
        r = _next(io)
        for i in 0:_int(r, 12)-1
            push!(values, _latin2(view(r, 17 + i*width : 16 + (i+1)*width)))
        end
        length(values) >= n && return values
    end
end

# 2I / 2R: each record is [pad][nrec][rows][cols][r0 r1 c0 c1][values]
function _read_matrix(io, ::Type{T}, ::Type{S}, dims) where {T,S}
    out = zeros(S, dims[1], dims[2])
    got = 0
    while got < length(out)
        r = _next(io)
        r0, r1, c0, c1 = _ints(r, 16, 4)
        n = (r1 - r0 + 1) * (c1 - c0 + 1)
        out[r0:r1, c0:c1] .= reshape(_values(T, r, 32, n), r1 - r0 + 1, c1 - c0 + 1)
        got += n
    end
    out
end

function _read_real(io, storage, dims)
    info = _next(io)                       # set names of the dimensions
    n_named, _, ndim = _ints(info, 4, 3)
    set_names = [info[33 + 12i : 44 + 12i] for i in 0:ndim-1]
    if n_named > 0
        for _ in unique(set_names); _next(io); end     # element names
    end

    if storage == "FULL"
        sizes = _next(io)                  # [pad][nrec][7][size of each of 7 dims]
        all_dims = Tuple(_ints(sizes, 12, _int(sizes, 8)))
        out = zeros(Float64, all_dims)
        got = 0
        while got < length(out)            # pairs: index ranges, then values
            where_ = _next(io)
            rng = _ints(where_, 8, 2 * length(all_dims))
            box = ntuple(k -> rng[2k-1]:rng[2k], length(all_dims))
            n = prod(length, box)
            out[box...] .= reshape(_values(Float32, _next(io), 8, n), length.(box))
            got += n
        end
        return ndim == 0 ? vec(out) : reshape(out, all_dims[1:ndim])

    elseif storage == "SPSE"               # 1-based positions, then values
        nnz = _int(_next(io), 4)
        shape = ndim == 0 ? (1,) : Tuple(dims[1:ndim])
        out = zeros(Float64, shape)
        got = 0
        while true
            r = _next(io)
            n = _int(r, 12)
            out[_values(Int32, r, 16, n)] .= _values(Float32, r, 16 + 4n, n)
            got += n
            got >= nnz && return out
        end
    end
    nothing                                # other storage types are not used
end

"""
    read_har(path) → Dict{String, Any}

Read the GEMPACK HAR file at `path`: header name → array (column-major, as
GEMPACK stores it) or, for string headers, a vector of strings.
"""
function read_har(path::AbstractString)
    arrays = Dict{String, Any}()
    io = IOBuffer(read(path))
    while (rec = _record(io)) !== nothing
        length(rec) == 4 || continue       # body of an unsupported header
        all(b -> b < 0x80, rec) || continue
        name = String(strip(String(rec)))
        desc = _record(io)
        desc === nothing && break
        (isempty(name) || length(desc) < 84) && continue

        rtype   = String(desc[5:6])
        storage = String(desc[7:10])
        dims    = _ints(desc, 84, _int(desc, 80))

        value = rtype == "1C" ? _read_strings(io, dims) :
                rtype == "2I" ? _read_matrix(io, Int32,   Int32,   dims) :
                rtype == "2R" ? _read_matrix(io, Float32, Float64, dims) :
                rtype == "RE" ? _read_real(io, storage, dims) : nothing
        value === nothing || (arrays[name] = value)
    end
    arrays
end
