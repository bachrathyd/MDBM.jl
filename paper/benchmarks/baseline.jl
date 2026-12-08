# Baseline of the present MDBM.jl (v0.2.2 + vectorized): accuracy, evaluation counts, timings.
# Run: julia --project=. -t 1 paper/benchmarks/baseline.jl
using MDBM, LinearAlgebra, Printf

nsphere(x...) = norm(x) - 1.0
tentacle(x, y) = (abs(x)^(1/3) + abs(y)^(1/3))^3 - 1.0
two_eq(x, y, z) = (norm((x, y, z)) - 1.0, z - 0.3x)
circ(x, y) = x^2 + y^2 - 4.0
con(x, y) = x - y

radius_err(m) = (s = getinterpolatedsolution(m); isempty(s[1]) ? NaN : maximum(abs.(sqrt.(sum(c -> c .^ 2, s)) .- 1.0)))

function run(name, f, axes, iters; errfun=m -> NaN, kw...)
    solve!(MDBM_Problem(f, axes), 1; verbosity=0)             # compile
    m = MDBM_Problem(f, axes; (k => v for (k, v) in kw if k == :constraint)...)
    skw = (; (k => v for (k, v) in kw if k != :constraint)...)
    st = @timed solve!(m, iters; verbosity=0, skw...)
    tc = @timed connect(m)
    (; name, iters, ncubes=length(m.ncubes), nevals=length(m.fc.fvalarg), err=errfun(m),
        t_solve=st.time, alloc_MB=st.bytes / 2^20, nedges=length(tc.value), t_connect=tc.time)
end

ax2 = [-2.0:1.0:2.0, -2.0:1.0:2.0]
ax3 = [-2.0:1.0:2.0, -2.0:1.0:2.0, -2.0:1.0:2.0]
rows = Any[]
for it in (4, 6, 8)
    push!(rows, run("circle2D_o1", nsphere, ax2, it; errfun=radius_err))
    push!(rows, run("circle2D_o0", nsphere, ax2, it; errfun=radius_err, interpolationorder=0))
end
for it in (3, 4, 5)
    push!(rows, run("sphere3D_o1", nsphere, ax3, it; errfun=radius_err))
end
push!(rows, run("curve3D_codim2", two_eq, ax3, 5; errfun=radius_err))
for cn in (0, 1, 2)
    push!(rows, run("tentacle_neigh$cn", tentacle, [-1.1:1.1:1.1, -1.1:1.1:1.1], 7; checkneighbourNum=cn))
end
push!(rows, run("circle_constraint", circ, [-5.0:2.5:5.0, -5.0:2.0:5.0], 6; constraint=con))
push!(rows, run("circle2D_adaptive", nsphere, ax2, 12; errfun=radius_err, refinementratio=0.5, abstol=1e-4))

open(joinpath(@__DIR__, "results", "baseline_v0.2.2.csv"), "w") do io
    println(io, join(keys(rows[1]), ","))
    for r in rows
        println(io, join(values(r), ","))
        @printf("%-20s it=%2d cubes=%7d evals=%8d err=%.3e t=%.4fs alloc=%.1fMB edges=%7d tconn=%.4fs\n",
            r.name, r.iters, r.ncubes, r.nevals, r.err, r.t_solve, r.alloc_MB, r.nedges, r.t_connect)
    end
end
