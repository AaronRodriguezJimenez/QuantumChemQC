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

function get_occ_vector(ket::Ket{N}) where N
    return [(ket.v >> (i-1)) & 1 for i in 1:N]
end

function occupied_qubits(ket::Ket{N}) where N
    return findall(i -> ((ket.v >> (i-1)) & 1) == 1, 1:N)
end

# Now use DBF to compute ground state energy
function dbf_gstate(H::PauliSum{N, T}, ket::Ket{N}) where {N,T}

    # = = = DBF parameters = = = 
    max_iter=200
    conv_thresh=1e-10
    operator_truncation = CoeffTruncation(1e-6)
    gradient_truncation = CoeffTruncation(1e-8)
    energy_lowering_thresh=1e-10
    max_rots_per_grad=1
    
    println("Initial state:")
    display(ket)
    e1 = expectation_value(H,ket)
    @printf(" Reference = %12.8f\n", e1)

    occ = get_occ_vector(ket)

    # Transform H to make |000> the most stable bitstring
    for i in 1:N
        if occ[i] == 1
            H = Pauli(N, X=[i]) * H * Pauli(N, X=[i])
        end
    end

    H0 = deepcopy(H)

    ketzero=Ket(N,0)
    e0 = expectation_value(H,ket)
    @printf(" Reference = %12.8f\n", e0)

    println("\n ########### Beginning of vDBF calculation #############")
    res = DBF.dbf_groundstate(H0, ketzero,
                    max_iter=max_iter,
                    conv_thresh= conv_thresh, 
                    operator_truncation = operator_truncation,
                    gradient_truncation = gradient_truncation,
                    energy_lowering_thresh= energy_lowering_thresh,
                    max_rots_per_grad = max_rots_per_grad,
                    n_body=1
                    )                        
    
    H = res["hamiltonian"]

    e2 = real(expectation_value(H, ket))

    #- - - Get Calculation Details
    println("\n===============================")
    println("= = = DBF Parameters = = =")
    println("max_iter : ", max_iter) 
    println("conv_thresh : ",conv_thresh)
    println("operator_truncation : ", operator_truncation)
    println("gradient_truncation : ", gradient_truncation)
    println("energy_lowering_thresh : ", energy_lowering_thresh)

    println("Number of qubits: ", N)
    println("Input Hamiltonian #terms: ", length(H))

    # Initial energy
    println("\n===============================")
    println("\n Initial energy:", e1)
    println("Initial state:")
    display(ket)
    println("Occuation vector: ", occ)
    @printf("<H> = %12.8f <U'HU> = %12.8f \n", e1, e2)
                    
    return
end


filepath = joinpath(@__DIR__,"N2-RHF_STO-3G_integrals.npz")
H, N_orbs = get_H_N(filepath)

display(H)
println("Number of qubits: ", 2*N_orbs)
println("Input Hamiltonian #terms: ", length(H))

# Initial energy
# Interleaved ordering (block=false): qubits (2p-1, 2p) = (alpha, beta) of spatial orbital p.
# Closed-shell RHF occupies the lowest N_electrons/2 spatial orbitals, i.e. the first N_electrons qubits.
# (N2 has 14 electrons -> 7 doubly occupied MOs -> 14 ones, 6 zeros.)
N_electrons = 14
N_occ = N_electrons ÷ 2
hf_string = "1"^(2*N_occ) * "0"^(2*(N_orbs - N_occ))

println("HF string length: ", length(hf_string))
ket, _ = QuantumChemQC.string_to_ket(hf_string)

e0 = real(expectation_value(H, ket))
@printf(" Initial <H> = %12.8f \n", e0)
println("|ψ0⟩: ", ket)

# RHF energy from SCF calculation 
 # (value from pyQCTools/QSP/small_molecules/N2_integrals/N2_STO-3G.out, same run as the npz)
 @printf(" RHF energy (SCF): %12.8f \n", -107.495975030591)

dbf_gstate(H, ket)