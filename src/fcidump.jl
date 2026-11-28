"""
 FCIDUMP reader and molecular Hamiltonian construction.

 FCIDUMP is the text format written by PySCF (`pyscf.tools.fcidump.from_scf`),
 OpenFermion-PySCF and Molpro/Knowles-Handy FCI codes. Layout:

   &FCI NORB=10,NELEC=14,MS2=0,
    ORBSYM=...,
    ISYM=1,
   &END
   value  i  j  k  l        ! two-electron integrals (ij|kl), chemist notation
   value  i  j  0  0        ! one-electron integrals h_ij
   value  0  0  0  0        ! nuclear repulsion energy (constant)

 Indices are 1-based spatial orbitals. Only symmetry-unique integrals are stored,
 so they are expanded here with the 8-fold real-orbital permutation symmetry.
"""

export FCIDumpData, read_fcidump, fcidump_hamiltonian

"""
    FCIDumpData

Container for the contents of an RHF FCIDUMP file.

Fields
- `norb`, `nelec`, `ms2`, `isym`, `orbsym`: namelist header values
- `ecore`: nuclear repulsion (constant) term
- `h1e`: `norb × norb` one-electron integrals h_pq (symmetric, full)
- `h2e`: `norb⁴` two-electron integrals in chemist notation, `h2e[p,q,r,s] = (pq|rs)` (full)
"""
struct FCIDumpData
    norb::Int
    nelec::Int
    ms2::Int
    isym::Int
    orbsym::Vector{Int}
    ecore::Float64
    h1e::Matrix{Float64}
    h2e::Array{Float64,4}
end

# Parse the namelist body (text between "&FCI" and "&END" / "/") into key => value strings.
# Comma-separated values may continue on following lines, so tokens without "=" are
# appended to the previous key. Bare flags (e.g. "UHF") are recorded with value "T".
function _parse_namelist(text::AbstractString)
    dict = Dict{String,String}()
    lastkey = ""
    for tok in split(text, ',')
        t = strip(tok)
        isempty(t) && continue
        if occursin('=', t)
            k, v = split(t, '=', limit=2)
            lastkey = uppercase(strip(k))
            dict[lastkey] = strip(v)
        elseif occursin(r"^[A-Za-z]+$", t) && !haskey(dict, uppercase(t))
            # bare keyword flag such as UHF
            dict[uppercase(t)] = "T"
            lastkey = ""
        else
            # continuation of the previous list-valued key
            isempty(lastkey) && continue
            dict[lastkey] *= "," * t
        end
    end
    return dict
end

"""
    read_fcidump(path) -> FCIDumpData

Read an RHF FCIDUMP file and expand it to full one- and two-electron integral arrays.
UHF/GHF dumps are rejected (the reader and Hamiltonian builder assume a spin-restricted basis).
"""
function read_fcidump(path::AbstractString)
    lines = readlines(path)

    # --- header: from "&FCI" (or first non-blank line) to "&END" or "/" ---
    i = 1
    while i <= length(lines) && !occursin(r"&FCI"i, lines[i])
        i += 1
    end
    i > length(lines) && throw(ArgumentError("no &FCI namelist found in $path"))
    # keep whatever follows "&FCI" on the same line (e.g. "&FCI NORB=10,NELEC=14,")
    first_line = lines[i]
    header_lines = String[strip(split(first_line, r"&FCI"i, limit=2)[2])]
    i += 1
    while i <= length(lines)
        s = strip(lines[i])
        i += 1
        if occursin(r"^&END"i, s) || s == "/" || startswith(uppercase(s), "&END")
            break
        end
        push!(header_lines, s)
    end
    nl = _parse_namelist(join(header_lines, ","))

    haskey(nl, "NORB") || throw(ArgumentError("NORB missing from FCIDUMP header"))
    norb  = parse(Int, nl["NORB"])
    nelec = parse(Int, get(nl, "NELEC", "0"))
    ms2   = parse(Int, get(nl, "MS2", "0"))
    isym  = parse(Int, get(nl, "ISYM", "1"))
    orbsym = haskey(nl, "ORBSYM") ? parse.(Int, split(nl["ORBSYM"], ',')) : Int[]

    if haskey(nl, "UHF") && uppercase(nl["UHF"]) in ("T", ".TRUE.", "TRUE")
        throw(ArgumentError("UHF FCIDUMP files are not supported; use an RHF dump"))
    end

    # --- integrals: "value i j k l" per line ---
    h1 = zeros(Float64, norb, norb)
    h2 = zeros(Float64, norb, norb, norb, norb)
    ecore = 0.0

    for line in @view lines[i:end]
        t = split(line)
        length(t) < 5 && continue
        v = parse(Float64, replace(t[1], 'D' => 'E', 'd' => 'e'))
        p, q, r, s = (parse(Int, x) for x in t[2:5])

        if p == 0 && q == 0 && r == 0 && s == 0
            ecore = v
        elseif r == 0 && s == 0
            # one-electron integral h_pq (symmetric)
            h1[p, q] = v
            h1[q, p] = v
        else
            # two-electron integral (pq|rs) with 8-fold permutational symmetry
            h2[p, q, r, s] = v
            h2[q, p, r, s] = v
            h2[p, q, s, r] = v
            h2[q, p, s, r] = v
            h2[r, s, p, q] = v
            h2[s, r, p, q] = v
            h2[r, s, q, p] = v
            h2[s, r, q, p] = v
        end
    end

    return FCIDumpData(norb, nelec, ms2, isym, orbsym, ecore, h1, h2)
end

# Spin-orbital indexing (matches molecular_hamiltonian in hamiltonians.jl):
#   block=true       : alpha = p, beta = p + norb
#   block=false (default): interleaved, alpha = 2p-1, beta = 2p
"""
    fcidump_hamiltonian(path; block=false, tol=1e-10, coeff_thresh=1e-6, include_constant=true) -> PauliSum

Build the qubit Hamiltonian (PauliSum over 2·norb spin orbitals) from an RHF FCIDUMP file:

    H = E_nuc + Σ_pqσ h_pq a†_pσ a_qσ + ½ Σ_pqrs Σ_στ (pq|rs) a†_pσ a†_rτ a_sτ a_qσ

Jordan–Wigner mapping is performed by `fermion_op` (qubit_utils.jl).

Keywords
- `block`: spin-orbital ordering (see above)
- `tol`: integrals with |value| ≤ tol are skipped
- `coeff_thresh`: Pauli coefficients with |c| below this are dropped
- `include_constant`: keep the nuclear-repulsion identity term
"""
function fcidump_hamiltonian(path::AbstractString; block::Bool=false, tol=1e-10,
                             coeff_thresh=1e-6, include_constant::Bool=true)
    d = read_fcidump(path)
    return fcidump_hamiltonian(d; block=block, tol=tol, coeff_thresh=coeff_thresh,
                               include_constant=include_constant)
end

function fcidump_hamiltonian(d::FCIDumpData; block::Bool=false, tol=1e-10,
                             coeff_thresh=1e-6, include_constant::Bool=true)
    N = d.norb
    Nso = 2N

    if block
        idx_alpha = p -> p
        idx_beta  = p -> p + N
    else
        idx_alpha = p -> 2p - 1
        idx_beta  = p -> 2p
    end

    ops_dag = [fermion_op(Nso, i, dagger=true)  for i in 1:Nso]
    ops_col = [fermion_op(Nso, i, dagger=false) for i in 1:Nso]

    H = PauliSum(Nso, ComplexF64)

    if include_constant && abs(d.ecore) > tol
        H += d.ecore * Pauli(Nso)
    end

    # One-body: Σ_pq h_pq (a†_pα a_qα + a†_pβ a_qβ)
    for p in 1:N, q in 1:N
        val = d.h1e[p, q]
        abs(val) <= tol && continue
        sum!(H, val * ops_dag[idx_alpha(p)] * ops_col[idx_alpha(q)])
        sum!(H, val * ops_dag[idx_beta(p)]  * ops_col[idx_beta(q)])
    end

    # Two-body: ½ Σ (pq|rs) over all four spin sectors
    for p in 1:N, q in 1:N, r in 1:N, s in 1:N
        val = d.h2e[p, q, r, s]
        abs(val) <= tol && continue

        ap, aq, ar, as = idx_alpha(p), idx_alpha(q), idx_alpha(r), idx_alpha(s)
        bp, bq, br, bs = idx_beta(p),  idx_beta(q),  idx_beta(r),  idx_beta(s)

        # αα and ββ
        sum!(H, 0.5 * val * ops_dag[ap] * ops_dag[ar] * ops_col[as] * ops_col[aq])
        sum!(H, 0.5 * val * ops_dag[bp] * ops_dag[br] * ops_col[bs] * ops_col[bq])
        # αβ and βα
        sum!(H, 0.5 * val * ops_dag[ap] * ops_dag[br] * ops_col[bs] * ops_col[aq])
        sum!(H, 0.5 * val * ops_dag[bp] * ops_dag[ar] * ops_col[as] * ops_col[bq])
    end

    PauliOperators.coeff_clip!(H, coeff_thresh)
    return H
end
