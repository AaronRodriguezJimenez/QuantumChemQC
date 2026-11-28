using PauliOperators
using Printf
using QuantumChemQC

"""
 Build the N2 / STO-3G qubit Hamiltonian directly from a PySCF FCIDUMP file.

 The FCIDUMP was written with
     pyscf.tools.fcidump.from_scf(mf, "N2_sto3g.FCIDUMP", tol=1e-15)
 for N2 at R = 1.098 Å, RHF/STO-3G (same run as N2-RHF_STO-3G_integrals.npz).
"""
path = joinpath(@__DIR__, "..", "tests", "N2_sto3g.FCIDUMP")

# Header information (NORB, NELEC, MS2, ORBSYM, ...) and the integral arrays
dump = QuantumChemQC.read_fcidump(path)
N_orbs = dump.norb
N_electrons = dump.nelec
println("NORB = ", N_orbs, "  NELEC = ", N_electrons, "  MS2 = ", dump.ms2)
println("Nuclear repulsion (constant term): ", dump.ecore)

# Qubit Hamiltonian, interleaved spin ordering (block=false):
#   qubits (2p-1, 2p) = (alpha, beta) of spatial orbital p
H = QuantumChemQC.fcidump_hamiltonian(path; block = false)
println("Qubits: ", 2 * N_orbs, "   Pauli terms: ", length(H))

# Hartree-Fock reference: closed shell, lowest N_electrons/2 spatial orbitals doubly occupied
N_occ = N_electrons ÷ 2
hf_string = "1"^(2 * N_occ) * "0"^(2 * (N_orbs - N_occ))
ket, _ = QuantumChemQC.string_to_ket(hf_string)

e_hf = real(expectation_value(H, ket))
@printf("<HF|H|HF> = %12.8f\n", e_hf)
@printf("RHF energy from PySCF = %12.8f\n", -107.49597503059053)
