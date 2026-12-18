using Test: @test
using BolometricCorrections
using BolometricCorrections: Bjorklund2021MassLoss, Krticka2025MassLoss, _parse_Mdot
using BolometricCorrections.YBC
using BolometricCorrections.YBC: _phoenix_atlas_interp
using StaticArrays: SVector

"""
    is_between(a, b, c) = (min(b, c) ≤ a ≤ max(b, c)) || (a ≈ b ≈ c)
Determine whether `a` is between `b` and `c` without knowing whether `b` or `c` is larger.
When working with Float32, if `b` and `c` are approximately equal, then the interpolation
that creates `a` also be approximately equal, but may suffer from rounding error. To account for this
possibility, the second clause is added so this function returns `true` if all arguments
are approximately equal.
"""
is_between(a, b, c) = (min(b, c) ≤ a ≤ max(b, c)) || (a ≈ b ≈ c)

# Test that with extrapolation on, we do not error
grid = YBCGrid("acs_wfc"; extrapolate=true)
table1 = grid(-3.0, 0.0)
table2 = grid(0.33, 0.0)
@test table1 isa YBCTable
@test table2 isa YBCTable

@test gridname(YBCGrid) isa String
@test gridname(grid) isa String
@test gridname(YBCTable) isa String
@test gridname(table1) isa String
# The combined grid's Av nodes are the union of those of its constituent grids
@test Av_nodes(grid) == Av_nodes(YBCGrid) == sort!(unique!(reduce(vcat, Av_nodes.(values(grid.grids)))))
# Grids with a subset of the filters give the same BCs for those filters, in the order given, from every
# constituent library: PHOENIX, ATLAS9, Koester (high logg), and WM-basic (high Mdot)
let sub = select_filters(grid, ("F814W", :F475W)), i = [findfirst(==(f), filternames(grid)) for f in (:F814W, :F475W)]
    @test sub isa YBCGrid
    @test filternames(sub) == (:F814W, :F475W)
    @test all(filternames(g) == (:F814W, :F475W) for g in sub.grids)
    @test sub.mag_zpt == grid.mag_zpt[i]
    for (mh, Av) in ((-1.37, 0.43), (-3.0, 0.0), (0.1, 1.7))
        t, ts = grid(mh, Av), sub(mh, Av)
        @test filternames(ts) == (:F814W, :F475W)
        for (Teff, logg, Mdot) in ((3500.0, 1.0, 0.0), (6000.0, 4.0, 0.0), (12_000.0, 8.0, 0.0), (30_000.0, 4.0, 1e-6), (21_000.0, 4.0, 1e-8))
            @test ts(Teff, logg, Mdot) == t(Teff, logg, Mdot)[i]
        end
    end
    @test_throws "not found" select_filters(grid, ("F814W", "F999W"))
end
# Mass-loss rates computed for many stars at once (as when applying a table to an isochrone) equal those from `Mdot`
let model = Bjorklund2021MassLoss(), logL = collect(range(3.0, 6.5; length=50))
    for Zval in (1f-4, 0.002), l in (logL, Float32.(logL))
        @test _parse_Mdot((logL = l, Z = Zval), model) == model.(Zval, l)
    end
end
# Stars too cool for WM-basic get the windless (PHOENIX, ATLAS9, Koester) BCs for any Mdot; luminous cool stars like
# red supergiants have mass-loss rates above the WM-basic transition but were previously given ATLAS9 BCs
let table = grid(-0.5, 0.0)
    for (Teff, logg) in ((3800.0, 0.5), (6000.0, 1.0), (15_000.0, 7.0)), Mdot in (1e-8, 1e-6, 1e-4)
        @test table(Teff, logg, Mdot) == table(Teff, logg, 0.0)
    end
    @test table(3800.0, 0.5, 1e-6) == table.tables.phoenix(3800.0, 0.5)
end
# Test that, for extrapolated [M/H], each constituent table has
# either correct MH (for PHOENIX, which reaches -4)
# or MH == grid minimum for library
let mh = -3.0
    table = grid(mh, 0.0)
    for i in eachindex(table.tables)
        t = table.tables[i]
        if :MH in fieldnames(typeof(t)) # KoesterWDYBCTable doesn't have MH
            @test (t.MH == mh) || (t.MH == minimum(extrema(grid.grids[i]).MH))
        end
    end
end

# Test that with extrapolation off, we error for invalid [M/H]
grid = YBCGrid("acs_wfc"; extrapolate=false)
@test_throws ArgumentError grid(-3.0, 0.0)
@test_throws ArgumentError grid(1.0, 0.0)
# Test invalid A_v
@test_throws ArgumentError grid(0.0, 100.0)

# Validate YBCTable behavior without YBCGrid extrapolation
# Mixed types for mh and Av used to be incorrectly converted, so we test
for mh in Float32.(range(-2, 0; step=0.1))
    for Av in Float64.(range(extrema(grid).Av...; step=0.1))
        # println(mh, " ", Av)
        table = grid(mh, Av)
        @test table isa YBCTable

        #########################
        #########################
        # Test WMbasic -- atlas9
        wmbasic_transitions = table.transitions.wmbasic
        #########################
        # Tests for values on boundaries
        # For Teff, Mdot on lower bounds, should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1], 4.15, wmbasic_transitions.Mdot[1]
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For Teff, Mdot on upper bounds, should return wmbasic result
        Teff, logg, Mdot = wmbasic_transitions.Teff[2], 4.15, wmbasic_transitions.Mdot[2]
        @test table(Teff, logg, Mdot) ≈ table.tables.wmbasic(Teff, logg, Mdot)
        # For Teff on lower bound, Mdot on upper bound, should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1], 4.15, wmbasic_transitions.Mdot[2]
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For Teff on upper bound, Mdot on lower bound, should return interpolation between atlas9, wmbasic
        Teff, logg, Mdot = wmbasic_transitions.Teff[2], 4.15, wmbasic_transitions.Mdot[1]
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.atlas9(Teff, logg), table.tables.wmbasic(Teff, logg, Mdot)
        @test mapreduce(is_between, &, r1, r2, r3) 

        #########################
        # Tests within interp region
        # For lower_bound < Teff < upper_bound, Mdot on lower bound, should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] + 100, 4.15, wmbasic_transitions.Mdot[1]
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For lower_bound < Teff < upper_bound, Mdot on upper bound, should interpolate between atlas9, wmbasic
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] + 100, 4.15, wmbasic_transitions.Mdot[2]
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.atlas9(Teff, logg), table.tables.wmbasic(Teff, logg, Mdot)
        @test mapreduce(is_between, &, r1, r2, r3)
        # For Teff on lower bound, lower bound < Mdot < upper bound, should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1], 4.15, wmbasic_transitions.Mdot[1] * 1.2
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For Teff on upper bound, lower bound < Mdot < upper bound, should interpolate between atlas9, wmbasic
        Teff, logg, Mdot = wmbasic_transitions.Teff[2], 4.15, wmbasic_transitions.Mdot[1] * 1.2
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.atlas9(Teff, logg), table.tables.wmbasic(Teff, logg, Mdot)
        @test mapreduce(is_between, &, r1, r2, r3) # Test element-wise that each entry of table(Teff, logg, Mdot) is between the atlas9 and wmbasic result
        # For lower_bound < Teff < upper_bound *and* lower bound < Mdot < upper bound, should interpolate between atlas9, wmbasic
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] + 100, 4.15, wmbasic_transitions.Mdot[1] * 1.2
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.atlas9(Teff, logg), table.tables.wmbasic(Teff, logg, Mdot)
        @test mapreduce(is_between, &, r1, r2, r3) # Test element-wise that each entry of table(Teff, logg, Mdot) is between the atlas9 and wmbasic result

        #########################
        # Tests beyond interp region
        # For Mdot > upper bound, lower bound < Teff < upper bound, should interpolate between atlas9, wmbasic
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] + 100, 4.15, wmbasic_transitions.Mdot[2] * 1.2
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.atlas9(Teff, logg), table.tables.wmbasic(Teff, logg, Mdot)
        @test mapreduce(is_between, &, r1, r2, r3)
        # For Mdot < lower bound, lower bound < Teff < upper bound, should return atlas9
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] + 100, 4.15, wmbasic_transitions.Mdot[1] * 0.8
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For Mdot > upper bound, Teff < lower bound, should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] - 100, 4.15, wmbasic_transitions.Mdot[2] * 1.2
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For Mdot = upper bound, Teff < lower bound,  should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] - 100, 4.15, wmbasic_transitions.Mdot[2]
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # These two tests technically pass into the phoenix - atlas regime because Mdot < lower bound,
        # but wmbasic_transitions.Teff[1] is outside the phoenix regime so it always returns atlas9
        # For Mdot < lower bound, Teff > lower bound should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] + 100, 4.15, wmbasic_transitions.Mdot[1] * 0.8
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For Mdot < lower bound, Teff < lower bound should return atlas9 result
        Teff, logg, Mdot = wmbasic_transitions.Teff[1] - 100, 4.15, wmbasic_transitions.Mdot[1] * 0.8
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)


        #########################
        #########################
        # Test Koester -- PHOENIX
        koester_transitions = table.transitions.koester
        #########################
        # Tests for values on boundaries
        # For Teff, logg on lower bounds, should return phoenix result
        Teff, logg, Mdot = koester_transitions.Teff[1], koester_transitions.logg[1], 0.0
        @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)
        # For Teff, logg on upper bounds, should return koester result
        Teff, logg, Mdot = koester_transitions.Teff[2], koester_transitions.logg[2], 0.0
        @test table(Teff, logg, Mdot) ≈ table.tables.koester(Teff, logg)
        # For Teff on lower bound, logg on upper bound, should interpolate between phoenix, koester
        Teff, logg, Mdot = koester_transitions.Teff[1], koester_transitions.logg[2], 0.0
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.phoenix(Teff, logg), table.tables.koester(Teff, logg)
        @test mapreduce(is_between, &, r1, r2, r3)
        # For Teff on upper bound, logg on lower bound, should interpolate between phoenix + atlas, koester
        Teff, logg, Mdot = koester_transitions.Teff[2], koester_transitions.logg[1], 0.0
        r1, r2, r3  = table(Teff, logg, Mdot), _phoenix_atlas_interp(table, Teff, logg), table.tables.koester(Teff, logg)
        @test mapreduce(is_between, &, r1, r2, r3)

        #########################
        # Tests within interp region
        # For lower_bound < Teff < upper_bound, logg on lower bound, should return phoenix + atlas9 result
        Teff, logg, Mdot = koester_transitions.Teff[1] + 100, koester_transitions.logg[1], 0.0
        @test table(Teff, logg, Mdot) ≈ _phoenix_atlas_interp(table, Teff, logg)
        # For lower_bound < Teff < upper_bound, logg on upper bound, should interpolate between phoenix, koester
        Teff, logg, Mdot = koester_transitions.Teff[1] + 100, koester_transitions.logg[2], 0.0
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.phoenix(Teff, logg), table.tables.koester(Teff, logg)
        @test mapreduce(is_between, &, r1, r2, r3)
        # For Teff on lower bound, lower bound < logg < upper bound, should return phoenix result
        Teff, logg, Mdot = koester_transitions.Teff[1], koester_transitions.logg[1] * 1.2, 0.0
        @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)
        # For Teff on upper bound, lower bound < logg < upper bound, should interpolate between phoenix, koester
        Teff, logg, Mdot = koester_transitions.Teff[2], koester_transitions.logg[1] * 1.2, 0.0
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.phoenix(Teff, logg), table.tables.koester(Teff, logg)
        @test mapreduce(is_between, &, r1, r2, r3)
        # For lower_bound < Teff < upper_bound *and* lower bound < logg < upper bound, should interpolate between phoenix, koester
        Teff, logg, Mdot = koester_transitions.Teff[1] + 100, koester_transitions.logg[1] * 1.2, 0.0
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.phoenix(Teff, logg), table.tables.koester(Teff, logg)
        @test mapreduce(is_between, &, r1, r2, r3)

        #########################
        # Tests beyond interp region
        # For logg > upper bound, lower bound < Teff < upper bound, should interpolate between phoenix, koester
        Teff, logg, Mdot = koester_transitions.Teff[1] + 100, koester_transitions.logg[2] * 1.2, 0.0
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.phoenix(Teff, logg), table.tables.koester(Teff, logg)
        @test mapreduce(is_between, &, r1, r2, r3)
        # For logg > upper bound, Teff < lower bound, should return phoenix result
        Teff, logg, Mdot = koester_transitions.Teff[1] - 100, koester_transitions.logg[2] * 1.2, 0.0
        @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)
        # For logg = upper bound, Teff < lower bound,  should return phoenix result
        Teff, logg, Mdot = koester_transitions.Teff[1] - 100, koester_transitions.logg[2], 0.0
        @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)
        # When logg < koester_transitions.logg[1] and Teff < koester_transitions.Teff[2],
        # we are in the atlas -- phoenix regime; test this in next block ...

        # For Mdot < lower bound, Teff > lower bound should return phoenix result
        # Teff, logg, Mdot = koester_transitions.Teff[1] + 100, 4.15, koester_transitions.Mdot[1] * 0.8
        # @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)
        # # For Mdot < lower bound, Teff < lower bound should return phoenix result
        # Teff, logg, Mdot = koester_transitions.Teff[1] - 100, 4.15, koester_transitions.Mdot[1] * 0.8
        # @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)
        # For logg < lower bound, lower bound < Teff < upper bound, should return phoenix
        # Note this only works because koester_transitions.Teff[1] + 100 does not reach the phoenix -- atlas transition region
        # Teff, logg, Mdot = koester_transitions.Teff[1] + 100, koester_transitions.logg[1] * 0.8, 0.0
        # @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)


        #########################
        #########################
        # Test PHOENIX -- ATLAS9
        phoenix_transitions = table.transitions.phoenix
        #########################
        # Tests for values on boundaries
        # For Teff on lower bounds, should return phoenix result
        Teff, logg, Mdot = phoenix_transitions.Teff[1], 2.0, 0.0
        @test table(Teff, logg, Mdot) ≈ table.tables.phoenix(Teff, logg)
        # For Teff on upper bounds, should return atlas9 result
        Teff, logg, Mdot = phoenix_transitions.Teff[2], 2.0, 0.0
        @test table(Teff, logg, Mdot) ≈ table.tables.atlas9(Teff, logg)
        # For lower bound < Teff < upper bound, should interpolate beween PHOENIX, ATLAS9
        Teff, logg, Mdot = phoenix_transitions.Teff[1] + 100, 2.0, 0.0
        r1, r2, r3  = table(Teff, logg, Mdot), table.tables.phoenix(Teff, logg), table.tables.atlas9(Teff, logg)
        @test mapreduce(is_between, &, r1, r2, r3)


        #########################
        #########################
        # Loop over Teff, logg, Mdot and verify that calling table returns correct type
        for logTeff in range(log10(3500), 5; length=50)
            Teff = exp10(logTeff)
            for logMdot in (-11.0, -6.0, -4.0)
                Mdot = exp10(logMdot)
                for logg in range(-2.0, 9.0; length=50)
                    @test table(Teff, logg, Mdot) isa SVector{12, BolometricCorrections.YBC.dtype}
                end
            end
        end
    end
end

# Test with different mass-loss models
@testset "YBCGrid with different mass-loss models" begin
    for model in (Bjorklund2021MassLoss(), Krticka2025MassLoss())
        mgrid = YBCGrid("acs_wfc"; extrapolate=true, mass_loss_model=model)
        for mh in Float32.(range(-2, 0; step=0.1))
            for Av in Float64.(range(extrema(mgrid).Av...; step=0.1))
                table = mgrid(mh, Av)
                @test table isa YBCTable
                Teff, logg, logL = 30e3, 5.0, 6.0
                nt = (Teff=Teff, logg=logg, logL=logL)
                Mdot = _parse_Mdot(nt, Z(table), model)
                @test table(Teff, logg, Mdot) isa SVector{12, BolometricCorrections.YBC.dtype}
                @test table(Teff, logg, Mdot) ≈ table(nt)
            end
        end
    end
end
