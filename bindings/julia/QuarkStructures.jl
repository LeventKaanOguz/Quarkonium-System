"""
QuarkStructures from Julia: `ccall` into libqs (src/capi/qs.h). No packages.

    include("bindings/julia/QuarkStructures.jl"); using .QuarkStructures
    r = QuarkStructures.run(Dict("task" => "spectrum",
        "model" => Dict("family" => "AL1"), "particles" => ["c", "c~"]))
    meson_mass(Dict("family" => "AL1"), 'c', 'c'; L=0, S=1)

The library is `ENV["QS_LIBRARY"]`, else build/release/libqs.so of this
repository. Requests and results are the objects of docs/API.md; there is no
physics in this file, only the JSON encoding.
"""
module QuarkStructures

export QSError, version, request, potential, meson_mass, system_masses

struct QSError <: Exception
    message::String
end
Base.showerror(io::IO, e::QSError) = print(io, "QSError: ", e.message)

# in the repository, or installed in <prefix>/share/quarkonium-system/julia
function find_library()
    places = [("..", "..", "build", "release"), ("..", "..", "..", "lib"),
              ("..", "..", "..", "lib64")]
    for p in places
        f = normpath(joinpath(@__DIR__, p..., "libqs.so"))
        isfile(f) && return f
    end
    return "libqs.so"
end
const LIB = get(ENV, "QS_LIBRARY", find_library())

# --- JSON ------------------------------------------------------------------
quoted(s) = "\"" * replace(String(s), "\\" => "\\\\", "\"" => "\\\"",
                           "\n" => "\\n", "\t" => "\\t") * "\""
encode(x::Union{AbstractString,Symbol,Char}) = quoted(string(x))
encode(x::Bool) = x ? "true" : "false"
encode(x::Integer) = string(x)
encode(x::Real) = isfinite(x) ? string(Float64(x)) : throw(QSError("non-finite number"))
encode(x::Nothing) = "null"
encode(x::Union{AbstractVector,Tuple}) = "[" * join(map(encode, collect(x)), ",") * "]"
encode(x::Union{AbstractDict,NamedTuple}) =
    "{" * join([quoted(string(k)) * ":" * encode(v) for (k, v) in pairs(x)], ",") * "}"

# parser of the engine's own output (valid, compact JSON)
function decode(s::String)
    value, _ = parse_value(codeunits(s), 1)
    value
end
skip(b, i) = (while i <= length(b) && b[i] in UInt8.((' ', '\n', '\t', '\r')); i += 1; end; i)
function parse_string(b, i)
    out = IOBuffer(); i += 1
    while b[i] != UInt8('"')
        if b[i] == UInt8('\\')
            c = Char(b[i+1])
            if c == 'u'
                write(out, Char(parse(UInt16, String(b[i+2:i+5]); base=16))); i += 6
                continue
            end
            write(out, c == 'n' ? '\n' : c == 't' ? '\t' : c == 'r' ? '\r' : c); i += 2
        else
            write(out, b[i]); i += 1
        end
    end
    String(take!(out)), i + 1
end
function parse_value(b, i)
    i = skip(b, i); c = Char(b[i])
    if c == '{'
        d = Dict{String,Any}(); i = skip(b, i + 1)
        while Char(b[i]) != '}'
            k, i = parse_string(b, skip(b, i)); i = skip(b, i) + 1
            d[k], i = parse_value(b, i); i = skip(b, i)
            Char(b[i]) == ',' && (i += 1)
        end
        return d, i + 1
    elseif c == '['
        a = Any[]; i = skip(b, i + 1)
        while Char(b[i]) != ']'
            v, i = parse_value(b, i); push!(a, v); i = skip(b, i)
            Char(b[i]) == ',' && (i += 1)
        end
        return a, i + 1
    elseif c == '"'
        return parse_string(b, i)
    elseif c == 't'
        return true, i + 4
    elseif c == 'f'
        return false, i + 5
    elseif c == 'n'
        return nothing, i + 4
    end
    j = i
    while j <= length(b) && Char(b[j]) in "+-0123456789.eE"; j += 1; end
    t = String(b[i:j-1])
    (occursin(r"[.eE]", t) ? parse(Float64, t) : something(tryparse(Int, t), parse(Float64, t))), j
end

# --- calls -----------------------------------------------------------------
version() = unsafe_string(ccall((:qs_version, LIB), Cstring, ()))
last_error() = unsafe_string(ccall((:qs_last_error, LIB), Cstring, ()))

"Run a request; the whole answer (ok, version, request, result)."
function request(obj)
    p = ccall((:qs_run, LIB), Ptr{UInt8}, (Cstring,), encode(obj))
    p == C_NULL && throw(OutOfMemoryError())
    text = try
        unsafe_string(p)
    finally
        ccall((:qs_free, LIB), Cvoid, (Ptr{UInt8},), p)
    end
    answer = decode(text)
    answer["ok"] || throw(QSError(answer["error"]))
    answer
end

"The result object of a request."
run(obj) = request(obj)["result"]

check(v) = isnan(v) ? throw(QSError(last_error())) : v

"Colour-singlet quark-antiquark potential at r (GeV^-1), GeV."
potential(model, quark::Char, antiquark::Char, S::Integer, r::Real) =
    check(ccall((:qs_potential, LIB), Cdouble, (Cstring, Cchar, Cchar, Cint, Cdouble),
                encode(model), quark, antiquark, S, r))

"Mass (GeV) of level n of the partial wave (L, S), J = L + S."
meson_mass(model, quark::Char, antiquark::Char; L::Integer=0, S::Integer=0, n::Integer=0) =
    check(ccall((:qs_meson_mass, LIB), Cdouble, (Cstring, Cchar, Cchar, Cint, Cint, Cint),
                encode(model), quark, antiquark, L, S, n))

"Level masses (GeV) of an N = 2..5 system request."
function system_masses(fields; levels::Integer=4)
    req = merge(Dict{String,Any}(string(k) => v for (k, v) in pairs(fields)),
                Dict{String,Any}("task" => "system", "levels" => levels))
    out = zeros(Cdouble, levels)
    n = ccall((:qs_system_masses, LIB), Cint, (Cstring, Ptr{Cdouble}, Cint),
              encode(req), out, levels)
    n < 0 && throw(QSError(last_error()))
    out[1:n]
end

end # module
