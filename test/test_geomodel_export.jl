using Test
using MAGEMin_C
using MAGEMinApp

const GM = MAGEMinApp

function gm_mesh()
    data = GM.init_AMR((800.0, 1400.0), (1.0, 25.0), 2)
    data.split_cell_list = [1, 6, 11]
    data.keep_cell_list  = setdiff(1:length(data.cells), data.split_cell_list)
    return GM.perform_AMR(data)
end

function old_fill(field, data, n)
    dx = (data.Xrange[2] - data.Xrange[1]) / (n - 1)
    dy = (data.Yrange[2] - data.Yrange[1]) / (n - 1)
    Xrange, Yrange = data.Xrange, data.Yrange
    g  = Matrix{Float64}(undef, n, n)
    ci = GM.compute_index
    for k in eachindex(data.points)
        g[ci(data.points[k][1], Xrange[1], dx), ci(data.points[k][2], Yrange[1], dy)] = field[k]
    end
    for i in 1:length(data.cells)
        cell = data.cells[i]
        tmp  = field[cell[1]]
        ii_min = ci(data.points[cell[2]][1], Xrange[1], dx); ii_max = ci(data.points[cell[3]][1], Xrange[1], dx); jj_ix = ci(data.points[cell[2]][2], Yrange[1], dy)
        for ii = ii_min+1:ii_max-1; g[ii, jj_ix] = tmp; end
        jj_min = ci(data.points[cell[1]][2], Yrange[1], dy); jj_max = ci(data.points[cell[2]][2], Yrange[1], dy); ii_ix = ci(data.points[cell[1]][1], Xrange[1], dx)
        for jj in jj_min+1:jj_max-1; g[ii_ix, jj] = tmp; end
        jj_min = ci(data.points[cell[4]][2], Yrange[1], dy); jj_max = ci(data.points[cell[3]][2], Yrange[1], dy); ii_ix = ci(data.points[cell[4]][1], Xrange[1], dx)
        for jj in jj_min+1:jj_max-1; g[ii_ix, jj] = tmp; end
        ii_min = ci(data.points[cell[1]][1], Xrange[1], dx); ii_max = ci(data.points[cell[4]][1], Xrange[1], dx); jj_ix = ci(data.points[cell[1]][2], Yrange[1], dy)
        for ii in ii_min+1:ii_max-1
            g[ii, jj_ix] = tmp
            for jj in jj_min+1:jj_max-1; g[ii, jj] = tmp; end
        end
    end
    return g
end

function gm_parse(txt)
    lines = split(txt, '\n')
    names = [strip(split(s, ",")[1]) for s in split(lines[49], "[")[2:end]]
    units = [strip(split(split(s, ",")[3], "]")[1]) for s in split(lines[49], "[")[2:end]]
    syms  = [strip(split(s, ",")[2]) for s in split(lines[49], "[")[2:end]]
    hdr   = parse.(Float64, lines[50:55])
    rows  = [parse.(Float64, split(l)) for l in lines[56:end] if !isempty(strip(l))]
    return (names = names, units = units, syms = syms, T0 = hdr[1], dT = hdr[2], nT = Int(hdr[3]), P0 = hdr[4], dP = hdr[5], nP = Int(hdr[6]), rows = rows)
end

function gm_write(spec, data, out, n)
    io = IOBuffer()
    GM.write_geomodel_file(io, spec; data = data, Out_XY = out, n_phase = Int[], n = n, title = "test diagram")
    return String(take!(io))
end

@testset "GeoModel export" begin
    data = gm_mesh()
    n    = 2^(2 + 1) + 1

    @testset "grid fill matches the previous exporter" begin
        f = rand(length(data.points))
        @test GM.grid_amr_field(f, data, n) == old_fill(f, data, n)
    end

    mag  = Initialize_MAGEMin("ig", verbose = false)
    T    = [p[1] for p in data.points]
    P    = [p[2] for p in data.points]
    out  = multi_point_minimization(P, T, mag; test = 0)
    Finalize_MAGEMin(mag)

    @testset "default file" begin
        spec = GM.default_geomodel_spec()
        txt  = gm_write(spec, data, out, n)
        lines = split(txt, '\n')
        @test lines[1] == string(length(spec["fields"]) + 2)
        @test startswith(lines[49], "[meltRho, rho, kg/m^3]")
        d = gm_parse(txt)
        @test d.names == ["meltRho", "meltFrac", "rockRho", "Vp", "Vs", "SpecificCp", "Temperature", "Pressure"]
        @test d.syms[2] == "wt" && d.units[2] == "NoUnits"
        @test d.units[end] == "bar" && d.units[end-1] == "K"
        @test d.T0 ≈ 800.0 + 273.15 && d.dT ≈ 600.0 / (n - 1) && d.nT == n
        @test d.P0 ≈ 1000.0 && d.dP ≈ 24000.0 / (n - 1) && d.nP == n
        @test length(d.rows) == n * n && all(r -> length(r) == 8, d.rows)
        @test d.rows[2][7] ≈ d.T0 + d.dT && d.rows[n + 1][8] ≈ d.P0 + d.dP
        @test all(r -> r[1] >= 1999.0 && r[3] >= 2999.0, d.rows)
        @test all(r -> 0.0 <= r[2] <= 1.0, d.rows)

        k  = findfirst(o -> o.frac_M_wt > 0.0 && o.frac_M_wt < 1.0, out)
        if !isnothing(k)
            dx = 600.0 / (n - 1); dy = 24.0 / (n - 1)
            ii = GM.compute_index(data.points[k][1], 800.0, dx); jj = GM.compute_index(data.points[k][2], 1.0, dy)
            on_corner = any(c -> c[1] == k, data.cells)
            on_corner && @test d.rows[(jj - 1) * n + ii][2] ≈ out[k].frac_M_wt rtol = 1e-6
        end
    end

    @testset "units" begin
        spec = GM.parse_geomodel_spec(Dict("fields" => ["frac_M", "rho_S", "Vp"],
                                           "units"  => Dict("T" => "°C", "P" => "GPa", "density" => "g/cm^3", "velocity" => "m/s", "frac_M" => "mol%")))
        ref  = gm_parse(gm_write(GM.default_geomodel_spec(), data, out, n))
        d    = gm_parse(gm_write(spec, data, out, n))
        @test d.names == ["meltFrac", "rockRho", "Vp", "Temperature", "Pressure"]
        @test d.syms[1] == "mol" && d.units[1] == "percent"
        @test d.units[2] == "g/cm^3" && d.units[3] == "m/s" && d.units[4] == "°C" && d.units[5] == "GPa"
        @test d.T0 ≈ 800.0 && d.P0 ≈ 0.1 && d.dP ≈ 2.4 / (n - 1)
        @test all(i -> isapprox(d.rows[i][2], ref.rows[i][3] / 1000; rtol = 1e-6), eachindex(d.rows))
        @test all(i -> isapprox(d.rows[i][3], ref.rows[i][4] * 1000; rtol = 1e-6), eachindex(d.rows))
        mol = GM.grid_amr_field(clamp.([o.frac_M for o in out], 0.0, 1.0) .* 100.0, data, n)
        @test all(j -> all(i -> isapprox(d.rows[(j - 1) * n + i][1], mol[i, j]; rtol = 1e-6, atol = 1e-9), 1:n), 1:n)
    end

    @testset "all fields" begin
        spec = GM.parse_geomodel_spec(Dict("fields" => GM.GM_FIELD_IDS))
        txt  = gm_write(spec, data, out, n)
        d    = gm_parse(txt)
        @test length(d.names) == length(GM.GM_FIELD_IDS) + 2
        @test allunique(d.names)
        @test all(r -> length(r) == length(d.names), d.rows)
        @test count(==('\n'), split(txt, "\n[")[1]) == 47
    end

    @testset "preferences" begin
        dir  = mktempdir()
        path = joinpath(dir, "p", "geomodel_export.json")
        @test GM.load_geomodel_prefs(path = path) == GM.default_geomodel_spec()
        spec = GM.parse_geomodel_spec(Dict("fields" => ["Vs", "rho_M", "not_a_field"], "units" => Dict("P" => "Pa", "density" => "furlong")))
        @test spec["fields"] == ["rho_M", "Vs"]
        @test spec["units"]["P"] == "Pa" && spec["units"]["density"] == "kg/m^3"
        @test GM.save_geomodel_prefs(spec; path = path)
        @test GM.load_geomodel_prefs(path = path) == spec
        write(path, "{broken")
        @test (@test_logs (:warn, r"Failed to read GeoModel export preferences") GM.load_geomodel_prefs(path = path)) == GM.default_geomodel_spec()
    end
end
