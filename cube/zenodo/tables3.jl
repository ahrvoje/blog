# Faster tables for the patch system of patches.jl: the same integrals, fewer operations.
#
#   julia -t auto tables3.jl path I top slope T stepden ulo uhi
#
# factors3 returns the same A[t, a, c] and s[t, a] as factors of patches.jl. Two changes:
#   1. The sum over the derivative orders (i, j) of one panel pair is done in two stages,
#      first over i, then over j. The work for degrees (p, q) falls from about p^2 q^2
#      to about p^2 q + p q^2.
#   2. A is symmetric, so only the panel pairs e <= f are calculated.

include(joinpath(@__DIR__, "patches.jl"))                     # mesh, degrees, integrals, DD, MPFR calls

@inline add!(z, x) = ccall((:mpfr_add, LIB), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Mode), z, z, x, RN)
@inline sub!(z, x) = ccall((:mpfr_sub, LIB), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Mode), z, z, x, RN)

function factors3(x, deg, us; batchsize = nthreads())
    I = length(x) - 1
    nodes = vcat(-reverse(x[2:end]), x)                         # the full edge, 2I panels
    h = diff(nodes)
    full = vcat(reverse(deg), deg)                              # degree of each full panel
    off = cumsum(vcat(0, deg .+ 1))                             # index offset of each half panel
    top = maximum(deg)
    K = 2top + 2
    P = legendre_end_derivatives(top)
    D = [[P[a, i, c] * (2 / h[e])^(i - 1) / h[e] for a in 1:top+1, i in 1:top+1, c in 1:2] for e in 1:2I]
    gap(e, f) = e == f ? big(0) : (e > f ? nodes[e] - nodes[f+1] : nodes[f] - nodes[e+1])
    A = Array{DD}(undef, length(us), off[end], off[end])
    s = Array{DD}(undef, length(us), off[end])

    # a[a+1, b+1] = double integral of phi_a (panel e) phi_b (panel f) exp(-t^2 (x - x')^2).
    # The sign of the term (i, j) in patches.jl is
    #   negative = (ce != cf) xor iseven(i),  and for p < q one more factor (-1)^(i + j).
    # The factor (-1)^i goes into stage 1 and the factor (-1)^j into stage 2.
    function pair3!(a, E, tmp, G, t, e, f)
        pe = full[e]; pf = full[f]; De = D[e]; Df = D[f]
        for bb in 0:pf, aa in 0:pe
            zero!(a[aa+1, bb+1])
        end
        gap(e, f) * t > 27 && return                            # below exp(-729)
        for ce in 1:2, cf in 1:2
            p, q = e + ce - 1, f + cf - 1
            p == q && continue                                  # g_k(0) = 0
            phi, plo = max(p, q), min(p, q)
            flip = p < q
            for j in 0:pf, aa in 0:pe                           # stage 1: the sum over i
                Eaj = E[aa+1, j+1]
                zero!(Eaj)
                for i in 0:aa
                    mul!(tmp, De[aa+1, i+1, ce], G[i+j+2, phi, plo])
                    negative = flip ? (ce == cf) : ((ce != cf) ⊻ iseven(i))
                    negative ? sub!(Eaj, tmp) : add!(Eaj, tmp)
                end
            end
            for bb in 0:pf, aa in 0:pe                          # stage 2: the sum over j
                ab = a[aa+1, bb+1]
                for j in 0:bb
                    mul!(tmp, E[aa+1, j+1], Df[bb+1, j+1, cf])
                    (flip && isodd(j)) ? sub!(ab, tmp) : add!(ab, tmp)
                end
            end
        end
    end

    function one_gaussian3(it)
        t = exp(big(us[it]))
        G = Array{BigFloat}(undef, K, 2I + 1, 2I + 1)           # G[k, p, q] for nodes p >= q
        g = Vector{BigFloat}(undef, K)
        for q in 1:2I+1, p in q:2I+1
            repeated_integrals!(g, t, nodes[p] - nodes[q], K)
            G[:, p, q] .= g
        end
        a1 = [BigFloat() for _ in 1:top+1, _ in 1:top+1]
        a2 = [BigFloat() for _ in 1:top+1, _ in 1:top+1]
        E = [BigFloat() for _ in 1:top+1, _ in 1:top+1]
        tmp = BigFloat()
        for e in 1:I, f in e:I
            pair3!(a1, E, tmp, G, t, I + e, I + f)              # panel f
            pair3!(a2, E, tmp, G, t, I + e, I + 1 - f)          # its mirror image
            for aa in 0:deg[e], bb in 0:deg[f]
                mirror = iseven(bb) ? a2[aa+1, bb+1] : -a2[aa+1, bb+1]
                v = DD(2 * (a1[aa+1, bb+1] + mirror))
                A[it, off[e]+aa+1, off[f]+bb+1] = v
                A[it, off[f]+bb+1, off[e]+aa+1] = v
            end
        end
        for e in 1:I, aa in 0:deg[e]
            v = BigFloat(0)
            for (panel, sign) in ((I + e, 1), (I + 1 - e, iseven(aa) ? 1 : -1)), c in 1:2, j in 0:aa
                v += sign * (c == 2 ? -1 : 1) * D[panel][aa+1, j+1, c] * G[j+1, 2I+1, panel+c-1]
            end
            s[it, off[e]+aa+1] = DD(v)
        end
    end

    # Garbage collection runs only between the batches, when no thread is in MPFR.
    for batch in Iterators.partition(eachindex(us), batchsize)
        GC.enable(false)
        try
            @threads :dynamic for it in batch
                one_gaussian3(it)
            end
        finally
            GC.enable(true)
        end
        GC.gc(false)
    end
    A, s, off
end

# The file: Int64 N, K; A[a, c, t] hi, then lo; s[a, t] hi, then lo; w hi, w lo, w1 hi, w1 lo.
function save_tables(path, I, top, slope, T; step, ulo, uhi, bits = 1024)
    setprecision(BigFloat, bits)
    us = [k * step for k in ceil(Int, ulo / step):floor(Int, uhi / step)]
    A, s, off = factors3(mesh(I, T), degrees(I, top, slope), us)
    N = off[end]; K = length(us)
    c = 2 / sqrt(big(pi)) * step
    w = [DD(c * exp(big(u))) for u in us]
    w1 = [DD(c * exp(big(u)) * (1 + exp(-exp(2 * big(u))))) for u in us]
    open(path, "w") do io
        write(io, Int64(N)); write(io, Int64(K))
        for part in (:hi, :lo)
            for t in 1:K
                write(io, Float64[getfield(A[t, a, b], part) for a in 1:N, b in 1:N])
            end
        end
        for part in (:hi, :lo)
            write(io, Float64[getfield(s[t, a], part) for a in 1:N, t in 1:K])
        end
        for v in (w, w1), part in (:hi, :lo)
            write(io, Float64[getfield(z, part) for z in v])
        end
    end
    (; N, K)
end

function load_tables(path)
    open(path) do io
        N = Int(read(io, Int64)); K = Int(read(io, Int64))
        Ahi = Array{Float64}(undef, N, N, K); read!(io, Ahi)
        Alo = Array{Float64}(undef, N, N, K); read!(io, Alo)
        shi = Array{Float64}(undef, N, K); read!(io, shi)
        slo = Array{Float64}(undef, N, K); read!(io, slo)
        whi = Vector{Float64}(undef, K); read!(io, whi)
        wlo = Vector{Float64}(undef, K); read!(io, wlo)
        w1hi = Vector{Float64}(undef, K); read!(io, w1hi)
        w1lo = Vector{Float64}(undef, K); read!(io, w1lo)
        (; N, K, Ahi, Alo, shi, slo, whi, wlo, w1hi, w1lo)
    end
end

function tables3_main()
    path = ARGS[1]
    I, top, slope, T = parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Float64, ARGS[4]), parse(Int, ARGS[5])
    step = 1 // parse(Int, ARGS[6]); ulo = parse(Int, ARGS[7]); uhi = parse(Int, ARGS[8])
    bits = length(ARGS) >= 9 ? parse(Int, ARGS[9]) : 1024       # optional: bits of the integrals in one variable
    seconds = @elapsed r = save_tables(path, I, top, slope, T; step, ulo, uhi, bits)
    @printf("layers %d, top degree %d, slope %.2f, T %d: %d edge functions, %d Gaussians, tables %.0f s\n",
        I, top, slope, T, r.N, r.K, seconds)
end

abspath(PROGRAM_FILE) == (@__FILE__) && tables3_main()
