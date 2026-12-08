using MDBM
using Test

function tests()
    @testset "Testing the Multi-Dimensional Bisection Method (MDBM) object" begin

        @test begin
            foo(x,y)=x^2.0+y^2.0-4.0^2.0
            c(x,y)=x-y

            ax1=Axis([-5,-2.5,0,2.5,5],"x")
            ax2=Axis(-5:2:5.0,"b")

            mymdbm=MDBM_Problem(foo,[ax1,ax2],constraint=c)
            true
        end

        @test begin
            mymdbm=MDBM_Problem((x,y)->x^2.0+y^2.0-4.0^2.0,[-5:5,-5:5])
            true
        end
    end

    @testset "Testing the MDBM solve!" begin
        @test begin
            mymdbm=MDBM_Problem((x,y)->x^2.0+y^2.0-4.0^2.0,[-5:5,-5:5])
            iteration=2 #number of refinements (resolution doubling)
            solve!(mymdbm,iteration)
            true
        end
    end
end

@testset "vectorized evaluation (one call per stage)" begin
    f(x, y) = x^2 + y^2 - 4.0^2
    calls = Ref(0)
    npts = Ref(0)
    fv(pts) = (calls[] += 1; npts[] += length(pts); [f(p...) for p in pts])
    m_scalar = MDBM_Problem(f, [-5.0:5.0, -5.0:5.0])
    m_vector = MDBM_Problem(f, [-5.0:5.0, -5.0:5.0]; vectorized = fv)
    solve!(m_scalar, 3; verbosity = 0)
    solve!(m_vector, 3; verbosity = 0)
    @test getinterpolatedsolution(m_vector) == getinterpolatedsolution(m_scalar)
    @test length(m_vector.fc.fvalarg.keys) == length(m_scalar.fc.fvalarg.keys)
    @test npts[] == length(m_vector.fc.fvalarg.keys)   # every point went through fv
    @test calls[] < 20                                  # a handful of batches, not one call per point
end

# Reference behaviour of v0.2.2 (paper/benchmarks/baseline.jl). The rewrite is checked against these.
@testset "baseline regression" begin
    using LinearAlgebra
    nsphere(x...) = norm(x) - 1.0
    radius_err(m) = (s = getinterpolatedsolution(m); maximum(abs.(sqrt.(sum(c -> c .^ 2, s)) .- 1.0)))
    ax2 = [-2.0:1.0:2.0, -2.0:1.0:2.0]
    ax3 = [-2.0:1.0:2.0, -2.0:1.0:2.0, -2.0:1.0:2.0]

    @testset "circle, order 1: second-order error" begin
        errs = map((4, 6, 8)) do it
            m = MDBM_Problem(nsphere, ax2); solve!(m, it; verbosity=0); radius_err(m)
        end
        @test errs[1] < 6e-4 && errs[2] < 4e-5 && errs[3] < 2.5e-6
        @test 3.5 < log2(errs[1] / errs[2]) < 4.5      # two halvings -> factor ~16
        m = MDBM_Problem(nsphere, ax2); solve!(m, 6; verbosity=0)
        @test length(m.ncubes) == 700
        @test length(m.fc.fvalarg) == 2581
        @test length(connect(m)) == 520
    end

    @testset "circle, order 0: first-order error" begin
        errs = map((4, 6, 8)) do it
            m = MDBM_Problem(nsphere, ax2); solve!(m, it; verbosity=0, interpolationorder=0); radius_err(m)
        end
        @test 1.4 < log2(errs[1] / errs[2]) < 2.4      # two halvings -> factor ~4
        @test errs[3] < 3e-3
    end

    @testset "sphere in 3D and curve of codimension 2" begin
        m = MDBM_Problem(nsphere, ax3); solve!(m, 3; verbosity=0)
        @test length(m.ncubes) == 1352
        @test radius_err(m) < 5e-3
        @test !isempty(triangulation(connect(m)))
        m2 = MDBM_Problem((x, y, z) -> (norm((x, y, z)) - 1.0, z - 0.3x), ax3); solve!(m2, 5; verbosity=0)
        @test radius_err(m2) < 3e-4
        x, y, z = getinterpolatedsolution(m2)
        @test maximum(abs.(z .- 0.3 .* x)) < 1e-10      # the linear equation is met exactly
    end

    @testset "constraint: solution only where c >= 0, edge pinned to c = 0" begin
        m = MDBM_Problem((x, y) -> x^2 + y^2 - 4.0, [-5.0:2.5:5.0, -5.0:2.0:5.0]; constraint=(x, y) -> x - y)
        solve!(m, 6; verbosity=0)
        x, y = getinterpolatedsolution(m)
        @test minimum(x .- y) > -1e-3
        @test minimum(abs.(x .- y)) < 1e-3
        @test maximum(abs.(sqrt.(x .^ 2 .+ y .^ 2) .- 2.0)) < 1e-3
    end

    @testset "neighbour check recovers a set missed by the initial grid" begin
        f(x, y) = (x - 0.3)^2 + (y - 0.2)^2 - 0.35^2    # small circle, mostly inside one initial cell
        m0 = MDBM_Problem(f, [-1.0:1.0:1.0, -1.0:1.0:1.0]); solve!(m0, 5; verbosity=0, checkneighbourNum=0)
        m1 = MDBM_Problem(f, [-1.0:1.0:1.0, -1.0:1.0:1.0]); solve!(m1, 5; verbosity=0, checkneighbourNum=1)
        @test length(m1.ncubes) >= length(m0.ncubes)
    end

    @testset "adaptive refinement stops at the tolerance" begin
        m = MDBM_Problem(nsphere, ax2)
        solve!(m, 12; verbosity=0, refinementratio=0.5, abstol=1e-4)
        @test radius_err(m) < 1e-4
        @test length(m.ncubes) < 2704                  # fewer cubes than 8 uniform refinements
    end
end
