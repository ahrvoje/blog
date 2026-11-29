# Capacitance of the unit cube: the patch system of cg.jl, with the products on a GPU.
#
#   julia -t auto tables3.jl tH.bin 35 21 0.75 24 12 -66 66 1280  # the tables, on the processor
#   julia -t auto ozaki.jl   tH.bin 35 21 0.75                    # the solver, on the GPU
#   julia -t auto ozaki.jl   tH.bin 35 21 0.75 test               # only the test of the products
#   optional after the mode: a file for the gains, then the bits as cs aq cq
#
# The conjugate gradient method needs the product G(C) = sum_t 2 w1_t A_t C A_t + (rank 2).
# Here the sum of the triple products is ONE exact integer calculation (Ozaki scheme II):
#
#   1. Scale:   B_t = sqrt(2 w1_t) D A_t D  and  C^ = D^-1 C D^-1, with D a diagonal of powers
#               of two that brings the system to a unit diagonal. Round B_t 2^a and C^ 2^c to
#               integer matrices B'_t and C'.
#   2. Modulus: for each modulus p <= 256, the residues of B'_t and C' are INT8 numbers. Two
#               INT8 matrix products (cuBLAS, exact in INT32) give sum_t B'_t C' B'_t mod p.
#   3. Join:    the Chinese remainder theorem gives the exact integer sum from its residues.
#
# The number of moduli sets the precision: 25 for the steps (60-bit tables) and all 54
# for the residual in quadruple precision (118-bit tables). The rank-2 part of a step is
# K N^2 operations in FP64 on the GPU. In quadruple precision it is double-double on the
# processor.

using CUDA
include(joinpath(@__DIR__, "tables3.jl"))                       # load_tables
include(joinpath(@__DIR__, "cg.jl"))                           # Tables, diagonal, product, DD
const CB = CUDA.CUBLAS

# Pairwise coprime moduli up to 256: the largest power of each prime. The largest first.
const MODULI = let ps = Int[]
    for q in 2:256
        all(q % d != 0 for d in 2:isqrt(q)) || continue
        v = q
        while v * q <= 256
            v *= q
        end
        push!(ps, v)
    end
    sort(ps, rev = true)
end
# The smallest number of moduli with a product above 2^bits. It stops if there are too few.
function moduli_for(bits)
    m = findfirst(>=(bits), cumsum(log2.(MODULI)))
    m === nothing && error("the moduli up to 256 give $(floor(Int, sum(log2.(MODULI)))) bits, and $(ceil(Int, bits)) are necessary")
    MODULI[1:m]
end

@inline symres(v::Int64, p::Int64) = (r = mod(v, p); (r >= (p + 1) >> 1 ? r - p : r) % Int8)
const MASK40 = (Int128(1) << 40) - 1
@inline res128(x::Int128, p::Int64, c40::Int64, c80::Int64) =
    symres(mod(Int64(x >> 80), p) * c80 + (Int64((x >> 40) & MASK40) % p) * c40 + Int64(x & MASK40) % p, p)
# round(x 2^sh) for a double-double x
@inline function toint(x::DD, sh)
    v = ldexp(x.hi, sh); vi = trunc(v)
    Int128(vi) + round(Int128, (v - vi) + ldexp(x.lo, sh))
end
# The residue of an INT32 in the symmetric range, on the GPU, without a division.
@inline function red(v::Int32, p::Int32, invp::Float32, lo::Int32, hi::Int32)
    r = v - unsafe_trunc(Int32, Float32(v) * invp) * p
    r = ifelse(r > hi, r - p, r); r = ifelse(r < lo, r + p, r)
    r = ifelse(r > hi, r - p, r); r = ifelse(r < lo, r + p, r)
    r % Int8
end

struct Ozaki
    N::Int
    N4::Int                                                     # N with padding, see edge_size
    K::Int
    Kc::Int                                                     # Gaussians in one chunk
    nch::Int
    e::Vector{Int}                                              # D = diag(2^e)
    as::Int; cs::Int; aq::Int; cq::Int                          # bits: steps, quadruple precision
    ps::Vector{Int}; pq::Vector{Int}                            # the moduli of the two
    Rs::CuArray{Int8,5}                                         # residues for the steps, on the GPU
    Rj::Array{Int8,4}                                           # residues of one modulus for quadruple precision
    sig::Vector{DD}                                             # sqrt(2 w1_t), the weight inside table t
    V::CuMatrix{Int32}; Vp::CuArray{Int8,3}; Zc::CuMatrix{Int32}
    Zs::CuArray{Int64,3}; Zq::CuArray{Int64,3}                  # the sums modulo each p
    A3::CuArray{Float64,3}; S::CuMatrix{Float64}; SWt::CuMatrix{Float64}        # for the rank-2 part
    C64::CuMatrix{Float64}; U::CuMatrix{Float64}; AU::CuArray{Float64,3}; G2::CuMatrix{Float64}
    gpu2::Bool                                                  # is the rank-2 part on the GPU?
    Uc::Matrix{Float64}; AUc::Matrix{Float64}; SWc::Matrix{Float64}             # if not: the same on the processor
end

# The edge size of the INT8 matrices. cuBLAS does not do the INT8 product for each size,
# and its speed changes much from size to size. So the program tries the multiples of 8
# from N upward, tests that the two products are exact, and takes the fastest size.
function edge_size(N)
    best = (Inf, 0); N8 = 8 * cld(N, 8)
    for N4 in N8:8:N8+256
        N4 > N8 + 64 && best[2] > 0 && break
        Kc = 4 * fld(fld(2^31 - 1, 128^2 * N4), 4)
        Q = CuArray(rand(Int8(-127):Int8(127), Kc * N4, N4)); X = CuArray(rand(Int8(-127):Int8(127), Kc * N4, N4))
        C = CuArray(rand(Int8(-127):Int8(127), N4, N4)); V = CUDA.zeros(Int32, Kc * N4, N4); Z = CUDA.zeros(Int32, N4, N4)
        both() = CUDA.@sync begin
            CB.gemmEx!('N', 'N', Int32(1), Q, C, Int32(0), V); CB.gemmEx!('T', 'N', Int32(1), X, Q, Int32(0), Z)
        end
        seconds = try
            both()
            exact = Int64.(Array(X)[:, 1:2])' * Int64.(Array(Q)) == Array(Z)[1:2, :] &&
                    Int64.(Array(Q)[1:2, :]) * Int64.(Array(C)) == Array(V)[1:2, :]
            exact ? minimum(@elapsed(both()) for _ in 1:5) : Inf
        catch
            Inf
        end
        foreach(CUDA.unsafe_free!, (Q, X, C, V, Z))
        cost = seconds / Kc + 8.6e-12 * N4^2                    # one Gaussian: the products and the pass between them
        cost < best[1] && (best = (cost, N4))
    end
    best[2] > 0 || error("cuBLAS did no exact INT8 product for an edge size near $N")
    CUDA.reclaim()
    best[2]
end

# The residue tables for the steps. This loop is a function of its own: all its variables
# then have one type for the compiler. Inside a larger function, a name that is assigned
# two times and used in a threaded loop has no fixed type, and the loop is 100 times slower.
# The threads are over the columns k: a thread over t would write next to the bytes of
# the other threads, and the processor cores would then wait for each other.
function step_residues!(Rs::Array{Int8,5}, tb::Tables, sig::Vector{DD}, e::Vector{Int}, aq::Int, as::Int, ps::Vector{Int}, Kc::Int)
    N = tb.N; K = length(sig)
    @threads :dynamic for k in 1:N
        @inbounds for t in 1:K, i in 1:k                        # one triangle: B' is symmetric in all bits
            ch = (t - 1) ÷ Kc + 1; tc = (t - 1) % Kc + 1
            xs = Int64(toint(tb.A[i, k, t] * sig[t], e[i] + e[k] + aq) >> (aq - as))
            for j in eachindex(ps)
                r = symres(xs, ps[j])
                Rs[tc, i, k, ch, j] = r; Rs[tc, k, i, ch, j] = r
            end
        end
    end
    Rs
end

function Ozaki(tb::Tables, P; as = 60, cs = 60, aq = 0, cq = 0)
    N = tb.N; K = length(tb.w); N4 = edge_size(N)
    e = [round(Int, -log2(P[i, i]) / 4) for i in 1:N]
    sig = [DD(sqrt(2 * big(x))) for x in tb.w1]
    # The integer sum is below 2^(2a + c) * bmax: bmax = max_i sum_t (sum_k |B_t[i, k]|)^2.
    rows = zeros(N, K)
    @threads for t in 1:K
        @inbounds for k in 1:N, i in 1:N
            rows[i, t] += abs(ldexp(tb.A64[i, k, t] * sig[t].hi, e[i] + e[k]))
        end
    end
    bmax = maximum(sum(abs2, rows, dims = 2))
    maximum(rows) < 2^6 || error("the scaled tables are too large")
    if aq == 0                                                  # all bits that the moduli up to 256 give
        aq = cq = min(119, fld(floor(Int, sum(log2.(MODULI)) - log2(bmax) - 3), 3))
    end
    (as <= 60 && cs <= 60 && aq <= 119 && cq <= 119) || error("too many bits for the integer types")
    ps = moduli_for(2as + cs + log2(bmax) + 3)
    pq = moduli_for(2aq + cq + log2(bmax) + 3)
    # One chunk of the second product must not overflow INT32: N4 Kc 128^2 < 2^31.
    Kc = 4 * fld(fld(2^31 - 1, 128^2 * N4), 4); nch = cld(K, Kc)
    # The residues are [t, i, k, chunk, modulus]. The Gaussian is the first index: then the
    # reordering between the two products keeps whole columns, and it is 5 times faster.
    Rs = zeros(Int8, Kc, N4, N4, nch, length(ps)); Rj = zeros(Int8, Kc, N4, N4, nch)
    step_residues!(Rs, tb, sig, e, aq, as, ps, Kc)
    # The rank-2 part goes to the GPU if its FP64 tables fit there too.
    work = 5 * Kc * N4^2 + 16 * N4^2 * length(pq) + sizeof(Rj)
    sizeof(Rs) + work + 2^30 < CUDA.free_memory() || error("the remainder tables do not fit into the GPU memory")
    gpu2 = sizeof(Rs) + work + sizeof(tb.A64) + 3 * 2^29 < CUDA.free_memory()
    @printf("Ozaki tables: edge size %d, bound factor 2^%.1f, %d moduli for the steps (%d + %d bits), %d for quadruple precision (%d + %d bits), %d chunks of %d Gaussians, %.1f GB on the GPU, rank-2 part on the %s\n",
        N4, log2(bmax), length(ps), as, cs, length(pq), aq, cq, nch, Kc, (sizeof(Rs) + (gpu2 ? sizeof(tb.A64) : 0)) / 2^30, gpu2 ? "GPU" : "processor")
    Rsg = CuArray(Rs)
    SW = tb.s64 .* (4 .* tb.w64)'
    K2 = gpu2 ? K : 0
    Ozaki(N, N4, K, Kc, nch, e, as, cs, aq, cq, ps, pq, Rsg, Rj, sig,
        CUDA.zeros(Int32, Kc * N4, N4), CUDA.zeros(Int8, Kc, N4, N4),
        CUDA.zeros(Int32, N4, N4), CUDA.zeros(Int64, N4, N4, length(ps)), CUDA.zeros(Int64, N4, N4, length(pq)),
        CuArray(gpu2 ? tb.A64 : zeros(0, 0, 0)), CuArray(gpu2 ? tb.s64 : zeros(0, 0)), CuArray(gpu2 ? permutedims(SW) : zeros(0, 0)),
        CUDA.zeros(Float64, N, N), CUDA.zeros(Float64, N, K2), CUDA.zeros(Float64, N, 1, K2), CUDA.zeros(Float64, N, N),
        gpu2, zeros(N, gpu2 ? 0 : K), zeros(N, gpu2 ? 0 : K), gpu2 ? zeros(0, 0) : Matrix(SW))
end

# sum_t B'_t C' B'_t modulo each p, from the residues. table(j) is the residue table of
# modulus j on the GPU, [t, i, k, chunk]. All numbers are exact.
function triple!(Zres::Array{Int64,3}, Zg::CuArray{Int64,3}, oz::Ozaki, Cres::Array{Int8,3}, ps, table; free = false)
    N4 = oz.N4; Kc = oz.Kc
    Cg = CuArray(Cres)
    fill!(Zg, 0)
    for (j, p) in enumerate(ps)
        Qj = table(j); Cj = view(Cg, :, :, j); Zj = view(Zg, :, :, j)
        p32 = Int32(p); invp = 1.0f0 / p; hi = Int32((p - 1) >> 1); lo = -Int32(p >> 1)
        for ch in 1:oz.nch
            Qc = reshape(view(Qj, :, :, :, ch), Kc * N4, N4)    # rows (t, i): B'_t stacked
            CB.gemmEx!('N', 'N', Int32(1), Qc, Cj, Int32(0), oz.V)                  # V[(t, i), k] = B'_t C'
            # the residue, and rows (t, k) with columns i, in one pass
            oz.Vp .= red.(PermutedDimsArray(reshape(oz.V, Kc, N4, N4), (1, 3, 2)), p32, invp, lo, hi)
            # tall' * tall: the inner index is (t, k), so this is also the sum over t.
            # In this form cuBLAS is 8 times faster than for wide * tall.
            CB.gemmEx!('T', 'N', Int32(1), reshape(oz.Vp, Kc * N4, N4), Qc, Int32(0), oz.Zc)
            Zj .+= oz.Zc
        end
        free && CUDA.unsafe_free!(Qj)                           # do not wait for the garbage collector
    end
    copyto!(Zres, Zg)
    CUDA.unsafe_free!(Cg)
    Zres
end

# The Chinese remainder theorem. M[j] = 1 mod p_j and 0 mod the other moduli.
# F[:, j] = M[j] / P as a fraction of 2^256, in 4 limbs of 64 bits.
function crt_constants(ps)
    P = prod(big.(ps))
    M = [mod((P ÷ p) * invmod(P ÷ p, big(p)), P) for p in ps]
    F = zeros(UInt64, 4, length(ps))
    for j in eachindex(ps), l in 1:4
        F[l, j] = UInt64((((M[j] << 256) ÷ P) >> (64 * (l - 1))) & typemax(UInt64))
    end
    (; P, M, F, scale = Float64(P / big(2)^256))
end
# x / P for the integer x with the residues r_j: the sum of r_j F_j in 256-bit arithmetic
# that wraps, which is "mod 1". The result is x / P * 2^256 as a Float64.
@inline function crt_float(Zres, i, k, ps, F)
    a1 = zero(UInt128); a2 = zero(UInt128); a3 = zero(UInt128); a4 = zero(UInt128)
    @inbounds for j in eachindex(ps)
        r = UInt128(mod(Zres[i, k, j], ps[j]))
        a1 += r * F[1, j]; a2 += r * F[2, j]; a3 += r * F[3, j]; a4 += r * F[4, j]
    end
    a2 += a1 >> 64; a3 += a2 >> 64; a4 += a3 >> 64
    l1 = a1 % UInt64; l2 = a2 % UInt64; l3 = a3 % UInt64; l4 = a4 % UInt64
    neg = l4 >> 63 == 1
    if neg                                                      # two's complement
        l1 = ~l1; l2 = ~l2; l3 = ~l3; l4 = ~l4
        l1 += 1
        l1 == 0 && (l2 += 1; l2 == 0 && (l3 += 1; l3 == 0 && (l4 += 1)))
    end
    v = ((Float64(l4) * 0x1p64 + Float64(l3)) * 0x1p64 + Float64(l2)) * 0x1p64 + Float64(l1)
    neg ? -v : v
end

# The triple-product part of G(C) in Float64, for a symmetric C in Float64.
function main_product!(G, oz::Ozaki, C, crt, Cres, Zres)
    N = oz.N; e = oz.e; ps = oz.ps
    cmax = 0.0
    for k in 1:N, i in 1:N
        cmax = max(cmax, abs(ldexp(C[i, k], -e[i] - e[k])))
    end
    ec = exponent(cmax) + 1
    @threads for j in eachindex(ps)
        @inbounds for k in 1:N, i in 1:N
            Cres[i, k, j] = symres(round(Int64, ldexp(C[i, k], oz.cs - ec - e[i] - e[k])), ps[j])
        end
    end
    triple!(Zres, oz.Zs, oz, Cres, ps, j -> view(oz.Rs, :, :, :, :, j))
    sh = ec - 2 * oz.as - oz.cs
    @threads for k in 1:N
        @inbounds for i in 1:N
            G[i, k] = ldexp(crt_float(Zres, i, k, ps, crt.F) * crt.scale, sh - e[i] - e[k])
        end
    end
    G
end

# The rank-2 part of G(C): sum_t 4 w_t (A_t C s_t s_t' + s_t s_t' C A_t), in FP64 on the GPU.
# It is K N^2 operations. The batched product gives A_t (C s_t) for all t.
function rank2!(G, oz::Ozaki, tb::Tables, C)
    N = oz.N
    if !oz.gpu2                                                 # the same on the processor
        LinearAlgebra.mul!(oz.Uc, C, tb.s64)
        @threads for t in axes(oz.Uc, 2)
            LinearAlgebra.mul!(view(oz.AUc, :, t), view(tb.A64, :, :, t), view(oz.Uc, :, t))
        end
        H2 = oz.AUc * oz.SWc'
        G .+= H2 .+ H2'
        return G
    end
    copyto!(oz.C64, C)
    LinearAlgebra.mul!(oz.U, oz.C64, oz.S)
    CB.gemm_strided_batched!('N', 'N', 1.0, oz.A3, reshape(oz.U, N, 1, oz.K), 0.0, oz.AU)
    LinearAlgebra.mul!(oz.G2, reshape(oz.AU, N, oz.K), oz.SWt)
    G2 = Array(oz.G2)
    G .+= G2 .+ G2'
end
function rank2(tb::Tables, C::Matrix{DD})
    N = tb.N
    chunks = collect(Iterators.partition(eachindex(tb.w), cld(length(tb.w), nthreads())))
    parts = [zeros(DD, N, N) for _ in chunks]
    @threads :static for n in eachindex(chunks)
        mine = parts[n]; u2 = zeros(DD, N); au2 = zeros(DD, N)  # all names are used only here
        for t in chunks[n]
            At = @view tb.A[:, :, t]; st = @view tb.s[:, t]
            @inbounds for i in 1:N
                acc2 = zero(DD)
                for j in 1:N
                    acc2 += C[i, j] * st[j]
                end
                u2[i] = acc2
            end
            @inbounds for i in 1:N
                acc2 = zero(DD)
                for j in 1:N
                    acc2 += At[i, j] * u2[j]
                end
                au2[i] = acc2
            end
            @inbounds for k in 1:N, i in 1:k
                mine[i, k] += tb.w[t] * 4.0 * (au2[i] * st[k] + st[i] * au2[k])
            end
        end
    end
    G = zeros(DD, N, N)
    for done in parts, k in 1:N, i in 1:k
        G[i, k] += done[i, k]
    end
    for k in 1:N, i in 1:k-1
        G[k, i] = G[i, k]
    end
    G
end

# The residue table of modulus j for quadruple precision. The program makes it when the
# product needs it: the tables of all 54 moduli together are too large to keep.
function quad_table(oz::Ozaki, tb::Tables, j)
    N = oz.N; Kc = oz.Kc; e = oz.e; p = oz.pq[j]; R = oz.Rj
    c40 = powermod(2, 40, p); c80 = powermod(2, 80, p)
    @threads :dynamic for k in 1:N
        @inbounds for t in 1:oz.K, i in 1:k                     # one triangle: B' is symmetric in all bits
            ch = (t - 1) ÷ Kc + 1; tc = (t - 1) % Kc + 1
            r = res128(toint(tb.A[i, k, t] * oz.sig[t], e[i] + e[k] + oz.aq), p, c40, c80)
            R[tc, i, k, ch] = r; R[tc, k, i, ch] = r
        end
    end
    CuArray(R)
end

# G(C) in quadruple precision, for a symmetric C in double-double.
function quad_product(oz::Ozaki, tb::Tables, C::Matrix{DD}, crt)
    N = oz.N; e = oz.e; pq = oz.pq
    cmax = maximum(abs(ldexp(C[i, k].hi, -e[i] - e[k])) for k in 1:N, i in 1:N)
    ec = exponent(cmax) + 1
    Cres = zeros(Int8, oz.N4, oz.N4, length(pq)); Zres = zeros(Int64, oz.N4, oz.N4, length(pq))
    c40 = [powermod(2, 40, p) for p in pq]; c80 = [powermod(2, 80, p) for p in pq]
    for k in 1:N, i in 1:k
        x = toint(C[i, k], oz.cq - ec - e[i] - e[k])
        for j in eachindex(pq)
            Cres[i, k, j] = Cres[k, i, j] = res128(x, pq[j], c40[j], c80[j])
        end
    end
    triple!(Zres, oz.Zq, oz, Cres, pq, j -> quad_table(oz, tb, j); free = true)
    G = rank2(tb, C)
    half = crt.P ÷ 2
    sh = ec - 2 * oz.aq - oz.cq
    for k in 1:N, i in 1:k
        x = big(0)
        for j in eachindex(pq)
            x += mod(Zres[i, k, j], pq[j]) * crt.M[j]
        end
        x = mod(x, crt.P)
        x > half && (x -= crt.P)
        h = Float64(x); l = Float64(x - BigInt(h))
        g = DD(ldexp(h, sh - e[i] - e[k])) + DD(ldexp(l, sh - e[i] - e[k]))
        G[i, k] += g
        i < k && (G[k, i] = G[i, k])
    end
    G
end

function solve3(path, I, top, slope; switches = (1e-6, 1e-11), tol = 1e-15, test = false, bits...)
    BLAS.set_num_threads(1)
    t0 = time()
    L = load_tables(path); N = L.N; K = L.K
    off = cumsum(vcat(0, degrees(I, top, slope) .+ 1))
    off[end] == N || error("the table file does not fit the mesh")
    mass = zeros(N); mass[off[1:end-1].+1] .= 2.0
    tb = Tables(N, DD.(L.Ahi, L.Alo), DD.(L.shi, L.slo), DD.(L.whi, L.wlo), DD.(L.w1hi, L.w1lo),
        L.Ahi, L.shi, L.whi, L.w1hi, 2 .* mass .* mass')
    @printf("layers %d, top degree %d, slope %.2f: %d edge functions, %d unknowns, %d Gaussians\n",
        I, top, slope, N, N * (N + 1) ÷ 2, K)
    L = nothing; GC.gc()
    P = diagonal(tb)
    seconds = @elapsed oz = Ozaki(tb, P; bits...)
    @printf("load %.0f s, residues %.0f s\n", time() - t0 - seconds, seconds); flush(stdout)
    GC.gc(); CUDA.reclaim()
    crts = crt_constants(oz.ps); crtq = crt_constants(oz.pq)
    Cres = zeros(Int8, oz.N4, oz.N4, length(oz.ps)); Zres = zeros(Int64, oz.N4, oz.N4, length(oz.ps))
    tgpu = Ref(0.0); trank = Ref(0.0)
    function product3!(Q, D)
        tgpu[] += @elapsed main_product!(Q, oz, D, crts, Cres, Zres)
        trank[] += @elapsed rank2!(Q, oz, tb, D)
        Q
    end
    Bdd = DD.(tb.B)
    if test                                                     # against the products of cg.jl
        D = randn(N, N); D = (D + D') ./ P; Q = zeros(N, N); Qold = zeros(N, N)
        product3!(Q, D); product!(Qold, tb, D)
        Dd = DD.(D); s1 = @elapsed Gq = quad_product(oz, tb, Dd, crtq); s2 = @elapsed Gold = product(tb, Dd)
        s3 = minimum(@elapsed(product!(Qold, tb, D)) for _ in 1:3); s4 = minimum(@elapsed(product3!(Q, D)) for _ in 1:3)
        big2(x) = big(x.hi) + big(x.lo)
        nrm = sqrt(sum(abs2, Qold ./ sqrt.(P)))
        @printf("test: step product symmetric in all bits: %s. Against cg.jl in Float64: %.1e. Against the quadruple product: %.1e\n",
            issymmetric(Q), sqrt(sum(abs2, (Q .- Qold) ./ sqrt.(P))) / nrm,
            sqrt(sum(abs2, (Q .- map(x -> x.hi, Gq)) ./ sqrt.(P))) / nrm)
        @printf("test: Float64 product of cg.jl against the quadruple product: %.1e\n",
            sqrt(sum(abs2, (Qold .- map(x -> x.hi, Gq)) ./ sqrt.(P))) / nrm)
        @printf("test: quadruple product against the double-double product of cg.jl: %.1e (%.1f s against %.1f s)\n",
            Float64(sqrt(sum(abs2, (big2.(Gq) .- big2.(Gold)) ./ sqrt.(big.(P))))) / nrm, s1, s2)
        @printf("test: one step product: %.3f s here, %.3f s for product! of cg.jl on %d threads\n", s4, s3, nthreads())
        return (; bound = big(0.0), gains = Float64[], marks = Int[])
    end
    # Conjugate gradients as in cg.jl. The charge X is a sum in double-double. At each
    # switch the true residual in quadruple precision replaces the residual of the steps.
    X = zeros(DD, N, N); R = copy(tb.B); Z = R ./ P; D = copy(Z); Q = zeros(N, N)
    rz = dot(R, Z); rz0 = rz
    gains = Float64[]; marks = Int[]; goals = [switches..., tol]; goal = 1; Rdd = Bdd
    tsolve = time(); tquad = 0.0
    while true
        product3!(Q, D)
        alpha = rz / dot(D, Q)
        push!(gains, 3 * alpha * rz)
        for i in eachindex(X)
            X[i] = X[i] + DD(alpha * D[i])
        end
        R .-= alpha .* Q
        if sqrt(dot(R, R ./ P) / rz0) < goals[goal] || length(gains) >= 3000
            tquad += @elapsed Rdd = Bdd .- quad_product(oz, tb, X, crtq)
            Rtrue = map(x -> x.hi + x.lo, Rdd)
            truerel = sqrt(dot(Rtrue, Rtrue ./ P) / rz0)
            bound = 3 * (big(dotdd(Bdd, X)) + big(dotdd(X, Rdd)))
            line = @sprintf("step %d: residual of the steps %.1e, true residual in quadruple precision %.1e, lower bound %.30f, %.0f s",
                length(gains), sqrt(dot(R, R ./ P) / rz0), truerel, bound, time() - t0)
            println(line); flush(stdout)
            open(io -> println(io, line), path * ".progress", "a")
            push!(marks, length(gains))
            R .= Rtrue
            goal < length(goals) && (goal += 1)
            (truerel < 3 * tol || length(gains) >= 3000 || length(marks) >= 8) && break
        end
        Z .= R ./ P
        rznew = dot(R, Z); beta = rznew / rz; rz = rznew
        D .= Z .+ beta .* D
    end
    bound = 3 * (big(dotdd(Bdd, X)) + big(dotdd(X, Rdd)))
    k = length(gains)
    line = @sprintf("steps %d, all gains positive: %s, solve %.0f s: %.3f s for each triple product, %.3f s for its rank-2 part, %.1f s for each product in quadruple precision\nkappa >= %.30f   (total %.0f s, peak memory %.1f GB)",
        k, all(>(0), gains), time() - tsolve, tgpu[] / k, trank[] / k, tquad / length(marks), bound, time() - t0, Sys.maxrss() / 2^30)
    println(line)
    open(io -> println(io, line), path * ".progress", "a")
    (; bound, gains, marks)
end

function ozaki_main()
    path = ARGS[1]; I, top, slope = parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Float64, ARGS[4])
    setprecision(BigFloat, 1024)
    bits = length(ARGS) >= 10 ? (as = parse(Int, ARGS[7]), cs = parse(Int, ARGS[8]), aq = parse(Int, ARGS[9]), cq = parse(Int, ARGS[10])) : (;)
    r = solve3(path, I, top, slope; test = length(ARGS) >= 5 && ARGS[5] == "test", bits...)
    if length(ARGS) >= 6 && !isempty(r.gains)
        open(io -> foreach(g -> println(io, g), r.gains), ARGS[6], "w")
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && ozaki_main()
