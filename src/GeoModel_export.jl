#=~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
#   Project      : MAGEMinApp
#   License      : GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007
#   Developers   : Nicolas Riel, Boris Kaus
#   Contributors : Nerone, S., Dominguez, H., Moyen, J-F.
#   Organization : Institute of Geosciences, Johannes-Gutenberg University, Mainz
#   Contact      : nriel[at]uni-mainz.de
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ =#

const GM_UNIT_CHOICES = Dict(
    "T"        => [("K", "K"), ("°C", "°C")],
    "P"        => [("bar", "bar"), ("Pa", "Pa"), ("kbar", "kbar"), ("GPa", "GPa")],
    "density"  => [("kg/m³", "kg/m^3"), ("g/cm³", "g/cm^3")],
    "velocity" => [("km/s", "km/s"), ("m/s", "m/s")],
    "frac_M"   => [("wt fraction", "wt"), ("wt %", "wt%"), ("mol fraction", "mol"), ("mol %", "mol%"), ("vol fraction", "vol"), ("vol %", "vol%")],
    "frac_S"   => [("wt fraction", "wt"), ("wt %", "wt%"), ("mol fraction", "mol"), ("mol %", "mol%"), ("vol fraction", "vol"), ("vol %", "vol%")],
)

const GM_UNIT_LABELS = Dict("T" => "Temperature axis", "P" => "Pressure axis", "density" => "Densities", "velocity" => "Velocities",
                            "frac_M" => "Melt fraction", "frac_S" => "Solid fraction")
const GM_UNIT_ORDER  = ("T", "P", "density", "velocity", "frac_M", "frac_S")
const GM_UNIT_DEFAULTS = Dict("T" => "K", "P" => "bar", "density" => "kg/m^3", "velocity" => "km/s", "frac_M" => "wt", "frac_S" => "wt")

const GM_FIELDS = [
    (id = "rho_M",          label = "ρ melt",                     column = "meltRho",       symbol = "rho",      kind = "density",  unit = "",          geoparams = true,  default = true),
    (id = "frac_M",         label = "Melt fraction",              column = "meltFrac",      symbol = "",         kind = "frac_M",   unit = "",          geoparams = true,  default = true),
    (id = "rho_S",          label = "ρ solid",                    column = "rockRho",       symbol = "rho",      kind = "density",  unit = "",          geoparams = true,  default = true),
    (id = "Vp",             label = "Vp",                         column = "Vp",            symbol = "vp",       kind = "velocity", unit = "",          geoparams = true,  default = true),
    (id = "Vs",             label = "Vs",                         column = "Vs",            symbol = "vs",       kind = "velocity", unit = "",          geoparams = true,  default = true),
    (id = "s_cp",           label = "Specific cp",                column = "SpecificCp",    symbol = "scp",      kind = "fixed",    unit = "J/kg/K",    geoparams = true, default = true),
    (id = "rho",            label = "ρ system",                   column = "Rho",           symbol = "rho",      kind = "density",  unit = "",          geoparams = true,  default = false),
    (id = "Delta_rho",      label = "Δρ (solid − melt)",          column = "Delta_rho",     symbol = "drho",     kind = "density",  unit = "",          geoparams = false, default = false),
    (id = "frac_S",         label = "Solid fraction",             column = "solidFrac",     symbol = "",         kind = "frac_S",   unit = "",          geoparams = false, default = false),
    (id = "Vp/Vs",          label = "Vp/Vs",                      column = "VpVs",          symbol = "vp/vs",    kind = "fixed",    unit = "NoUnits",   geoparams = true,  default = false),
    (id = "Vp_S",           label = "Vp solid",                   column = "solid_Vp",      symbol = "vp",       kind = "velocity", unit = "",          geoparams = true,  default = false),
    (id = "Vs_S",           label = "Vs solid",                   column = "solid_Vs",      symbol = "vs",       kind = "velocity", unit = "",          geoparams = true,  default = false),
    (id = "Vp_S/Vs_S",      label = "Vp/Vs solid",                column = "solid_VpVs",    symbol = "vp/vs",    kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "Vp_cor",         label = "Vp corrected",               column = "Vp_cor",        symbol = "vp",       kind = "velocity", unit = "",          geoparams = false, default = false),
    (id = "Vs_cor",         label = "Vs corrected",               column = "Vs_cor",        symbol = "vs",       kind = "velocity", unit = "",          geoparams = false, default = false),
    (id = "alpha",          label = "Thermal expansivity",        column = "alpha",         symbol = "alpha",    kind = "fixed",    unit = "K^-1",      geoparams = false, default = false),
    (id = "entropy",        label = "Entropy",                    column = "entropy",       symbol = "S",        kind = "fixed",    unit = "kJ/K/mol",  geoparams = false, default = false),
    (id = "enthalpy",       label = "Enthalpy",                   column = "enthalpy",      symbol = "H",        kind = "fixed",    unit = "kJ/mol",    geoparams = false, default = false),
    (id = "G_system",       label = "G system",                   column = "G_system",      symbol = "G",        kind = "fixed",    unit = "kJ/mol",    geoparams = false, default = false),
    (id = "V",              label = "Volume",                     column = "V",             symbol = "V",        kind = "fixed",    unit = "cm^3/mol",  geoparams = false, default = false),
    (id = "eta_M",          label = "Melt viscosity, log10(Pa·s)", column = "log10_eta_M",  symbol = "eta",      kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "fO2",            label = "log10(fO2)",                 column = "log10_fO2",     symbol = "fO2",      kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "dQFM",           label = "log10(dQFM)",                column = "dQFM",          symbol = "dQFM",     kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "aH2O",           label = "H2O activity",               column = "aH2O",          symbol = "a",        kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "aFeO",           label = "FeO activity",               column = "aFeO",          symbol = "a",        kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "aMgO",           label = "MgO activity",               column = "aMgO",          symbol = "a",        kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "aAl2O3",         label = "Al2O3 activity",             column = "aAl2O3",        symbol = "a",        kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "aSiO2",          label = "SiO2 activity",              column = "aSiO2",         symbol = "a",        kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "aTiO2",          label = "TiO2 activity",              column = "aTiO2",         symbol = "a",        kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "Variance",       label = "Variance",                   column = "Variance",      symbol = "var",      kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "#Phases",        label = "Number of stable phases",    column = "nPhases",       symbol = "n",        kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "bulk_res_norm",  label = "Bulk residual (norm)",       column = "bulk_res_norm", symbol = "res",      kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
    (id = "time_ms",        label = "Computation time",           column = "time_ms",       symbol = "t",        kind = "fixed",    unit = "ms",        geoparams = false, default = false),
    (id = "status",         label = "Status",                     column = "status",        symbol = "status",   kind = "fixed",    unit = "NoUnits",   geoparams = false, default = false),
]

const GM_FIELD_IDS = [f.id for f in GM_FIELDS]
gm_field(id) = GM_FIELDS[findfirst(f -> f.id == id, GM_FIELDS)]

default_geomodel_spec() = Dict{String,Any}("version" => 1, "fields" => [f.id for f in GM_FIELDS if f.default],
                                           "units" => copy(GM_UNIT_DEFAULTS))

const GEOMODEL_EXPORT = Ref{Dict{String,Any}}(default_geomodel_spec())

function parse_geomodel_spec(d)
    out    = default_geomodel_spec()
    fields = tick_get(d, "fields")
    if fields isa AbstractVector
        sel = Set(String(f) for f in fields if f isa AbstractString)
        out["fields"] = [id for id in GM_FIELD_IDS if id in sel]
    end
    units = tick_get(d, "units")
    for k in GM_UNIT_ORDER
        u = tick_get(units, k)
        (u isa AbstractString && any(c -> c[2] == u, GM_UNIT_CHOICES[k])) && (out["units"][k] = String(u))
    end
    return out
end

geomodel_prefs_path() = joinpath(mageminapp_user_dir(), "geomodel_export.json")

function load_geomodel_prefs(; path::AbstractString = geomodel_prefs_path())
    isfile(path) || return default_geomodel_spec()
    try
        return parse_geomodel_spec(JSON.parse(read(path, String)))
    catch e
        @warn "Failed to read GeoModel export preferences, using defaults" path=path exception=e
        return default_geomodel_spec()
    end
end

function save_geomodel_prefs(spec; path::AbstractString = geomodel_prefs_path())
    try
        mkpath(dirname(path))
        tmp = path * ".tmp"
        open(tmp, "w") do io
            JSON.print(io, spec, 2)
        end
        mv(tmp, path; force = true)
        return true
    catch e
        @warn "Failed to save GeoModel export preferences" path=path exception=e
        return false
    end
end

gm_frac_property(base, basis) = basis == "mol" ? base : base * "_" * basis

function gm_unit(f, units)
    f.kind == "fixed"    && return (unit = f.unit, factor = 1.0, symbol = f.symbol)
    f.kind == "density"  && return units["density"] == "g/cm^3" ? (unit = "g/cm^3", factor = 1e-3, symbol = f.symbol) :
                                                                  (unit = "kg/m^3", factor = 1.0, symbol = f.symbol)
    f.kind == "velocity" && return units["velocity"] == "m/s" ? (unit = "m/s", factor = 1e3, symbol = f.symbol) :
                                                                (unit = "km/s", factor = 1.0, symbol = f.symbol)
    u     = units[f.kind]
    basis = replace(u, "%" => "")
    pct   = endswith(u, "%")
    return (unit = pct ? "percent" : "NoUnits", factor = pct ? 100.0 : 1.0, symbol = basis)
end

function gm_axis(units)
    tu = units["T"] == "°C" ? (unit = "°C", offset = 0.0) : (unit = "K", offset = 273.15)
    pf = Dict("bar" => 1e3, "Pa" => 1e8, "kbar" => 1.0, "GPa" => 0.1)[units["P"]]
    return tu, (unit = units["P"], factor = pf)
end

function gm_raw_value(id, units, o, k, nph)
    id == "#Phases"   && return Float64(length(o.ph))
    id == "Variance"  && return Float64(n_active_oxides(o) - nph[k] + 2.0)
    id in ("s_cp", "entropy", "enthalpy", "alpha") && return Float64(getproperty(o, Symbol(id))[1])
    id == "eta_M"     && return log10(o.eta_M)
    id == "Vp/Vs"     && return o.Vp / o.Vs
    id == "Vp_S/Vs_S" && return o.Vp_S / o.Vs_S
    id == "Delta_rho" && return (o.frac_M > 0.0 && o.frac_S > 0.0) ? o.rho_S - o.rho_M : 0.0
    id in ("frac_M", "frac_S") && return Float64(getproperty(o, Symbol(gm_frac_property(id, replace(units[id], "%" => "")))))
    return Float64(getproperty(o, Symbol(id)))
end

function gm_point_values(id, units, Out_XY, nph)
    v = [gm_raw_value(id, units, Out_XY[k], k, nph) for k in eachindex(Out_XY)]
    if id == "rho_S" || id == "rho_M"
        fallback = id == "rho_S" ? 3000.0 : 2000.0
        v[.!isfinite.(v) .| (v .< 1e-8)] .= fallback
    elseif id == "frac_M" || id == "frac_S"
        v[.!isfinite.(v)] .= 0.0
        v .= clamp.(v, 0.0, 1.0)
    else
        v[isinf.(v)] .= NaN
    end
    return v
end

function grid_amr_field(field::AbstractVector, data, n::Integer)
    dx = (data.Xrange[2] - data.Xrange[1]) / (n - 1)
    dy = (data.Yrange[2] - data.Yrange[1]) / (n - 1)
    ix(p) = compute_index(p[1], data.Xrange[1], dx)
    iy(p) = compute_index(p[2], data.Yrange[1], dy)
    G  = Matrix{eltype(field)}(undef, n, n)
    for k in eachindex(data.points)
        G[ix(data.points[k]), iy(data.points[k])] = field[k]
    end
    for cell in data.cells
        v      = field[cell[1]]
        i1, i4 = ix(data.points[cell[1]]), ix(data.points[cell[4]])
        j1, j2 = iy(data.points[cell[1]]), iy(data.points[cell[2]])
        for ii in i1:i4, jj in j1:j2
            ((ii == i1 || ii == i4) && (jj == j1 || jj == j2)) && continue
            G[ii, jj] = v
        end
    end
    return G
end

gm_num(v::Real) = isfinite(v) ? @sprintf("%.8g", v) : "NaN"

function write_geomodel_file(io::IO, spec; data, Out_XY, n_phase, n::Integer, title::AbstractString)
    units  = spec["units"]
    fields = [gm_field(id) for id in spec["fields"]]
    nph    = length(n_phase) == length(Out_XY) ? n_phase : [length(o.ph) for o in Out_XY]
    tu, pu = gm_axis(units)
    cols   = [(f, gm_unit(f, units)) for f in fields]
    grids  = [grid_amr_field(gm_point_values(f.id, units, Out_XY, nph) .* u.factor, data, n) for (f, u) in cols]

    Tc = collect(range(data.Xrange[1], data.Xrange[2], length = n))
    Pk = collect(range(data.Yrange[1], data.Yrange[2], length = n))
    T  = Tc .+ tu.offset
    P  = Pk .* pu.factor
    ncol = length(cols) + 2

    o    = Out_XY[1]
    comp = ["$(ox): $(@sprintf("%.6f", b))" for (ox, b) in zip(o.oxides, o.bulk ./ sum(o.bulk))]
    head = String[
        string(ncol),
        "",
        "Lookup table exported by MAGEMinApp (MAGEMin $(o.MAGEMin_ver), database $(o.database), dataset $(o.dataset))",
        "Diagram: $(title)",
        "Columns (line 49): " * join(["$(f.column) [$(u.unit)]" for (f, u) in cols], ", ") * ", T [$(tu.unit)], P [$(pu.unit)]",
        "Rows: temperature varies fastest",
        "1-49:  Comments",
        "50:    Lowest T [$(tu.unit)]",
        "51:    T increment",
        "52:    # of T values",
        "53:    Lowest P [$(pu.unit)]",
        "54:    P increment",
        "55:    # of P values",
        "",
        "Bulk rock composition [mol fraction]",
    ]
    for i in 1:4:length(comp)
        push!(head, join(comp[i:min(i + 3, end)], "   "))
    end
    length(head) > 48 && (head = head[1:48])
    while length(head) < 48
        push!(head, "")
    end
    for h in head
        println(io, h)
    end
    println(io, join(["[$(f.column), $(u.symbol), $(u.unit)]" for (f, u) in cols], " ") *
                " [Temperature, T, $(tu.unit)] [Pressure, P, $(pu.unit)]")
    println(io, gm_num(T[1]))
    println(io, gm_num(n > 1 ? T[2] - T[1] : 0.0))
    println(io, n)
    println(io, gm_num(P[1]))
    println(io, gm_num(n > 1 ? P[2] - P[1] : 0.0))
    println(io, n)
    for j in 1:n, i in 1:n
        for g in grids
            print(io, gm_num(g[i, j]), " ")
        end
        println(io, gm_num(T[i]), " ", gm_num(P[j]))
    end
    return io
end

function geomodel_export_modal()
    small = Dict("font-size" => "85%", "color" => "grey")
    sel   = Dict("font-size" => "85%")
    opts(group) = [Dict("label" => "$(f.label)  →  $(f.column)" * (f.kind == "fixed" ? " [$(f.unit)]" : ""), "value" => f.id)
                   for f in GM_FIELDS if f.geoparams == group]
    spec  = GEOMODEL_EXPORT[]
    unit_cols = [dbc_col([html_div(GM_UNIT_LABELS[k], style = small),
                          dbc_select(id = "gm-unit-" * k, size = "sm", value = spec["units"][k], style = sel,
                                     options = [Dict("label" => l, "value" => v) for (l, v) in GM_UNIT_CHOICES[k]])], width = 4)
                 for k in GM_UNIT_ORDER]
    return dbc_modal([
        dbc_modalheader(dbc_modaltitle("Export lookup table (GeoModel / GeoParams format)")),
        dbc_modalbody([
            html_div("Fields are exported on the regular grid of the computed P-T diagram, one row per (T, P), temperature varying fastest. Names in the first group are the columns GeoParams' PerpleX_LaMEM_Diagram interpolates; all other columns are written as well.",
                     style = small),
            dbc_row(unit_cols[1:3], style = Dict("marginTop" => 8)),
            dbc_row(unit_cols[4:6], style = Dict("marginTop" => 4)),
            html_hr(),
            dbc_row([
                dbc_col([
                    html_div("Read by GeoParams", style = merge(small, Dict("fontWeight" => "bold"))),
                    dcc_checklist(id = "gm-fields-gp", options = opts(true), value = [id for id in spec["fields"] if gm_field(id).geoparams],
                                  labelStyle = Dict("display" => "block", "font-size" => "85%"), inputStyle = Dict("marginRight" => "6px")),
                ], width = 6),
                dbc_col([
                    html_div("Other fields", style = merge(small, Dict("fontWeight" => "bold"))),
                    dcc_checklist(id = "gm-fields-other", options = opts(false), value = [id for id in spec["fields"] if !gm_field(id).geoparams],
                                  labelStyle = Dict("display" => "block", "font-size" => "85%"), inputStyle = Dict("marginRight" => "6px")),
                ], width = 6),
            ]),
            html_hr(),
            dbc_row([
                dbc_col([html_div("File name", style = small),
                         dbc_input(id = "gm-filename", type = "text", value = "phase_diagram.in", size = "sm")], width = 6),
                dbc_col([html_div("‎ ", style = small),
                         dbc_buttongroup([
                             dbc_button("Defaults", id = "gm-defaults", color = "light", size = "sm", n_clicks = 0),
                             dbc_button("All",      id = "gm-all",      color = "light", size = "sm", n_clicks = 0),
                             dbc_button("None",     id = "gm-none",     color = "light", size = "sm", n_clicks = 0),
                         ])], width = 6),
            ]),
            html_div(id = "gm-status", children = "", style = Dict("font-size" => "85%", "marginTop" => 8, "wordBreak" => "break-all")),
        ]),
        dbc_modalfooter([
            dbc_button("Close",  id = "gm-close",  color = "light", n_clicks = 0),
            dbc_button("Export", id = "gm-export", color = "primary", n_clicks = 0),
        ]),
    ], id = "geomodel-modal", is_open = false, size = "lg", scrollable = true)
end

function gm_diagram_title()
    try
        t = layout[:title]
        return t isa AbstractString ? String(t) : string(t[:text])
    catch
        return ""
    end
end

function geomodel_export_callbacks!(app)
    unit_outputs = [Output("gm-unit-" * k, "value") for k in GM_UNIT_ORDER]
    unit_states  = [State("gm-unit-" * k, "value") for k in GM_UNIT_ORDER]

    callback!(
        app,
        Output("gm-fields-gp",    "value"),
        Output("gm-fields-other", "value"),
        unit_outputs...,
        Input("gm-defaults", "n_clicks"),
        Input("gm-all",      "n_clicks"),
        Input("gm-none",     "n_clicks"),
        prevent_initial_call = false,
    ) do _d, _a, _n
        bid  = pushed_button( callback_context() )
        keep = ntuple(_ -> no_update(), length(GM_UNIT_ORDER))
        split_fields(ids) = ([id for id in ids if gm_field(id).geoparams], [id for id in ids if !gm_field(id).geoparams])
        if bid == "gm-all"
            return split_fields(GM_FIELD_IDS)..., keep...
        elseif bid == "gm-none"
            return String[], String[], keep...
        end
        spec = bid == "gm-defaults" ? default_geomodel_spec() : GEOMODEL_EXPORT[]
        return split_fields(spec["fields"])..., (spec["units"][k] for k in GM_UNIT_ORDER)...
    end

    callback!(
        app,
        Output("geomodel-modal",       "is_open"),
        Output("gm-filename",          "value"),
        Output("gm-status",            "children"),
        Output("download-geomodel-in", "data"),
        Input("export-geomodel",       "n_clicks"),
        Input("gm-close",              "n_clicks"),
        Input("gm-export",             "n_clicks"),
        State("gm-fields-gp",          "value"),
        State("gm-fields-other",       "value"),
        State("gm-filename",           "value"),
        unit_states...,
        prevent_initial_call = true,
    ) do _open, _close, _export, f_gp, f_other, fname, unit_vals...
        global data, Out_XY, n_phase_XY, gridded, pd_fig_meta
        bid = pushed_button( callback_context() )
        bid == "gm-close" && return false, no_update(), no_update(), no_update()
        if bid == "export-geomodel"
            stem = replace(strip(gm_diagram_title()), r"[^A-Za-z0-9_.-]+" => "_")
            return true, (isempty(stem) ? "phase_diagram" : stem) * ".in", "", no_update()
        end

        fail(msg) = (no_update(), no_update(), pd_export_status(msg; ok = false), no_update())
        (@isdefined(data) && @isdefined(Out_XY) && @isdefined(gridded) && !isnothing(pd_fig_meta)) || return fail("Compute a phase diagram first.")
        pd_fig_meta.diagType == "pt" || return fail("The lookup table needs a pressure-temperature diagram (current diagram: $(pd_fig_meta.diagType)).")
        spec = parse_geomodel_spec(Dict("fields" => vcat(something(f_gp, []), something(f_other, [])),
                                        "units"  => Dict(zip(GM_UNIT_ORDER, unit_vals))))
        isempty(spec["fields"]) && return fail("Select at least one field.")
        name = String(strip(something(fname, "")))
        name = isempty(name) ? "phase_diagram.in" : (occursin('.', name) ? name : name * ".in")
        n    = size(gridded, 1)
        try
            io = IOBuffer()
            write_geomodel_file(io, spec; data = data, Out_XY = Out_XY, n_phase = @isdefined(n_phase_XY) ? n_phase_XY : Int[],
                                n = n, title = gm_diagram_title())
            GEOMODEL_EXPORT[] = spec
            saved = save_geomodel_prefs(spec)
            msg   = "Exported $(length(spec["fields"])) field(s) to $(name) ($(n) × $(n) grid, T in $(spec["units"]["T"]), P in $(spec["units"]["P"]))." *
                    (saved ? "" : " The selection could not be saved as preference.")
            return no_update(), no_update(), pd_export_status(msg; ok = true), Dict("content" => String(take!(io)), "filename" => name)
        catch e
            return fail("Export failed: " * sprint(showerror, e))
        end
    end
    return app
end
