using PauliOperators
using DBF
using NPZ
using Printf
using QuantumChemQC
"""
 This example shows how to use the DBF.jl package to compute the ground state energy of a molecule 
  - One needs to use a NPZ file from the PyQCTools package containing the information related to the one- and two-electron integrals.

"""
function get_H_N(path::String)
    data = npzread(path)
    Norbs = size(data["h1e"], 1) # Number of spatial orbitals

    H = QuantumChemQC.molecular_hamiltonian(
       Norbs,
       path;
       NOI = false,
       block = false,
    )

    println("Constant term (IIII): ", data["hc"])

    return H, Norbs
end

#- - - Helpers for getting the occupation from bitstring - - - -
# return 0 or 1 for bit i (1-based indexing, i in 1:N)
get_bit(k::Union{Ket{N}, Bra{N}}, i::Integer) where N = Int((k.v >> (i-1)) & Int128(1))

# return a Vector{Int} of indices where the bit is 1 (1-based)
function get_on_bits(v::Int128)
    out = Int[]
    w = v
    pos = 1
    while w != 0
        if (w & Int128(1)) != 0
            push!(out, pos)
        end
        w >>= 1
        pos += 1
    end
    return out
end

# occupation vector of length N (Int elements 0/1)
function occvec(k::Union{Ket{N}, Bra{N}}) where N
    [ get_bit(k, i) for i in 1:N ]
end

# Now use DBF to compute ground state energy
function dbf_gstate(H, N)

    Nparticles = 16 # total electrons in molecule
    ket, occ = DBF.particle_ket(N, Nparticles, 0.0; mode=:first)
    
    #kidx = argmin([real(expectation_value(H,Ket{N}(ψi))) for ψi in 1:2^N])
    #ket = Ket{N}(kidx)
    #occ = occvec(ket)
    
    println("Initial state:")
    display(ket)

    # Transform H to make |000> the most stable bitstring
    for i in 1:N
        if occ[i] == 1
            H = Pauli(N, X=[i]) * H * Pauli(N, X=[i])
        end
    end

    H0 = deepcopy(H)
    #Hmat = Matrix(H)
    #evals = eigvals(Hmat)
    #@show minimum(evals)

    ψ = Ket([0 for i in 1:N])
    display(ψ)

    e1 = expectation_value(H,ψ)
    @printf(" Reference = %12.8f\n", e1)

    g = Vector{PauliBasis{N}}([]) 
    θ = Vector{Float64}([]) 

    println("\n ########################")
    res = DBF.dbf_groundstate(H0, ψ,
                     max_iter=400, conv_thresh=1e-4, 
                    evolve_coeff_thresh=1e-4,
                    grad_coeff_thresh=1e-10,
                    energy_lowering_thresh=1e-10)                         
    
    H = res["hamiltonian"]
    gi = res["generators"]
    θi = res["angles"]    

    e2 = real(expectation_value(H,ψ))
    @printf("<H> = %12.8f <U'HU> = %12.8f \n", e1, e2)

    # Diplay evolved Hamiltonian
    #println("\n Evolved Hamiltonian:")
    #display(H)
                    
    return
end

filepath = filepath = joinpath(@__DIR__, "1.1_integrals.npz")

H, N_orbs = get_H_N(filepath)

display(H)
println("Number of qubits: ", 2*N_orbs)
println("Input Hamiltonian #terms: ", length(H))

# Initial energy
hf_string = "1"^N_orbs * "0"^N_orbs #Interveleaved bitstring for closed-shell singlet

println("HF string length: ", length(hf_string))
ket, _ = QuantumChemQC.string_to_ket(hf_string)

e0 = real(expectation_value(H, ket))
@printf(" Initial <H> = %12.8f \n", e0)
println("|ψ0⟩: ", ket)

# RHF energy from SCF calculation 
 @printf(" RHF energy (SCF): %12.8f \n", -107.49650051179788)

#dbf_gstate(H, N_total)