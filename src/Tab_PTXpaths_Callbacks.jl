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

function Tab_PTXpaths_Callbacks(app)

    callback!(
        app,
        Output("style-canvas", "is_open"),
        Input("style-canvas-button", "n_clicks"),
        State("style-canvas", "is_open"),

        prevent_initial_call=true,
    ) do n1, is_open
        return n1 > 0 ? is_open == 0 : is_open
    end;

    callback!(
        app,
        Output("adv-pathdef-canvas", "is_open"),
        Input("adv-pathdef-button", "n_clicks"),
        State("adv-pathdef-canvas", "is_open"),

        prevent_initial_call=true,
    ) do n1, is_open
        return n1 > 0 ? is_open == 0 : is_open
    end;

    # Same Cp/solver constraint as the phase diagram tab (scp-dropdown callback
    # in Tab_Simulation_Callbacks.jl): G_system (with latent heat) requires the
    # Legacy solver, since it re-equilibrates the assemblage to differentiate
    # G_system rather than just fixing it and differentiating G0. There is no
    # boost-mode toggle in the P-T-X tab, so switching back to G0 always falls
    # back to the tab's own default (Legacy).
    callback!(
        app,
        Output("solver-dropdown-ptx", "value"),
        Input("scp-dropdown-ptx",     "value"),

        prevent_initial_call = true,
    ) do _scp
        return "lp"
    end;

    # show the optimizer choice for the legacy solver with the databases that have a nullspace optimizer
    callback!(
        app,
        Output("display-optimizer-ptx-id",  "style"),
        Input("solver-dropdown-ptx",        "value"),
        Input("database-dropdown-ptx",      "value"),
    ) do solver, dtb
        if solver == "lp" && has_ns_optimizer(dtb)
            return Dict("display" => "block")
        end
        return Dict("display" => "none")
    end;

    # This callback owns only the phase-threshold-store-ptx list itself (which
    # phase/unit/default each configured column represents) -- it does NOT
    # touch "ptx-table"/"ptx-table-adv" columns or data directly. Those two
    # tables are kept in sync by "ptx-table"'s own callback below (the single
    # authority for the combined column list and row/value management), which
    # already has phase-threshold-store-ptx as an Input and rebuilds both
    # tables' columns/data (including backfilling each entry's default into
    # any row missing it) whenever the store changes. Routing add/remove
    # through the store alone -- rather than also writing ptx-table-adv's
    # columns/data here -- avoids a two-callback cycle (this callback reading
    # "ptx-table".data/columns while also writing "ptx-table-adv".data/columns,
    # and the other callback doing the reverse) that made updates land
    # inconsistently between the two tables.
    callback!(
        app,
        Output("phase-threshold-store-ptx",     "data"),
        Output("add-threshold-col-warning-ptx", "is_open"),

        Input("add-threshold-col-button-ptx",   "n_clicks"),
        Input("remove-threshold-col-button-ptx","n_clicks"),

        State("adv-phase-dropdown-ptx",         "value"),
        State("adv-unit-dropdown-ptx",          "value"),
        State("adv-threshold-val-ptx",          "value"),
        State("remove-threshold-dropdown-ptx",  "value"),
        State("phase-threshold-store-ptx",      "data"),

        prevent_initial_call = true,
    ) do n_clicks, remove_clicks, phase, unit, thresh_val, remove_col_id, store

        bid = pushed_button( callback_context() )

        # threshold columns are removed exclusively through the dedicated "Remove"
        # control below, not the DataTable's own native column-delete "x" -- that
        # button only changes the client-side prop; since nothing server-side
        # reads it as an Input, the deletion never actually persists and the
        # column reappears on the next sync from "ptx-table". Hence deletable
        # is false here (and in the mirroring "ptx-table" callback below).
        if bid == "add-threshold-col-button-ptx"
            if n_clicks == 0 || isnothing(phase) || isnothing(thresh_val)
                return no_update(), no_update()
            end

            if any(e -> e[:phase] == phase, store)
                return no_update(), true
            end

            col_id = "col-thresh-$(length(store)+1)"
            label  = "$(display_ph_name(phase)) [$(unit)%]"
            entry  = Dict(:col_id => col_id, :phase => phase, :unit => unit, :label => label, :default => Float64(thresh_val))

            return vcat(store, [entry]), false

        elseif bid == "remove-threshold-col-button-ptx"
            if remove_clicks == 0 || isnothing(remove_col_id)
                return no_update(), no_update()
            end

            new_store = filter(e -> e[:col_id] != remove_col_id, store)
            length(new_store) == length(store) && return no_update(), no_update()

            return new_store, false

        else
            return no_update(), no_update()
        end
    end

    # keeps the "Remove phase threshold" dropdown in sync with whichever columns
    # are currently configured
    callback!(
        app,
        Output("remove-threshold-dropdown-ptx", "options"),
        Input("phase-threshold-store-ptx",      "data"),
        Input("mineral-naming-dropdown",        "value"),
        prevent_initial_call = true,
    ) do store, warr_naming
        global use_warr_names
        use_warr_names[1] = (warr_naming == "warr")

        return [ Dict("label" => "$(display_ph_name(e[:phase])) [$(e[:unit])%]", "value" => e[:col_id]) for e in store ]
    end

    # callback to display the seismic-correction-dependent options (aspect ratio, anelastic correction, shallow correction, fluid as melt)
    callback!(
        app,
        Output("aspect-ratio-row-id-ptx",      "style"),
        Output("anelastic-toggle-row-id-ptx",  "style"),
        Output("shallow-cor-row-id-ptx",       "style"),
        Output("fluid-as-melt-row-id-ptx",     "style"),
        Input("seismic-cor-dropdown-ptx", "value"),

        prevent_initial_call = true,
    ) do seismic_cor
        if seismic_cor == true
            style  = Dict("display" => "block")
        else
            style  = Dict("display" => "none")
        end
        return style, style, style, style
    end

    # callback to display the anelastic model dropdown, only when both seismic correction and anelastic correction are enabled
    callback!(
        app,
        Output("anelastic-cor-row-id-ptx", "style"),
        Input("seismic-cor-dropdown-ptx",   "value"),
        Input("anelastic-cor-dropdown-ptx", "value"),

        prevent_initial_call = true,
    ) do seismic_cor, anelastic_cor
        if seismic_cor == true && anelastic_cor == true
            style  = Dict("display" => "block")
        else
            style  = Dict("display" => "none")
        end
        return style
    end

    #save references to bibtex
    callback!(
        app,
        Output("export-removed-save-ptx",   "is_open"),
        Output("export-removed-failed-ptx", "is_open"),
        Input("export-removed-button-ptx",  "n_clicks"),
        State("export-removed-id-ptx",      "value"),
        State("database-dropdown-ptx",      "value"),
        State("sys-unit-ptx",               "value"),
        State("mode-dropdown-ptx",          "value"),
        State("residual-id",                "value"),

        prevent_initial_call=true,
    ) do n_clicks, fname, dtb, sysunit, mode, nRes

        if fname != "filename"
            mkpath(output_dir[1])
            output  = "_extracted_bulk_"*dtb
            fileout = output_dir[1]*fname*output

            n_ox    = length(Out_PTX[1].oxides)
            oxides  = Out_PTX[1].oxides
            n_tot   = length(Out_PTX)

            P       = Vector{Float64}(undef, n_tot)
            T       = Vector{Float64}(undef, n_tot)

            for k=1:n_tot
                P[k]    = display_pressure(Out_PTX[k].P_kbar)
                T[k]    = Out_PTX[k].T_C
            end

            rmB      = Matrix{Union{Float64,Missing}}(undef, n_tot, n_ox) .= 0.0
            rmB     .= removedBulk
            if any(isnan, rmB)
                rmB[isnan.(rmB)]    .= 0.0
            end
            rmB[rmB .== 0.0]        .= missing

            rmB2        = Matrix{Union{Float64,Missing}}(undef, n_tot, n_ox) .= 0.0
            cumfrac     = accumulate(+, fracEvol[:,2])
            start_id    = findfirst(removedBulk[:,1] .!= 0.0)
        
            if isnothing(start_id)
                rmB2   .= missing
            else
                rmB2[start_id,:]    .= removedBulk[start_id,:]
                for i=start_id+1:n_tot
                    tmp = removedBulk[i,:] .* fracEvol[i,2] .+  rmB2[i-1,:].*cumfrac[i-1]
                    rmB2[i,:] .= tmp ./sum(tmp)
                end
                if any(isnan, rmB2)
                    rmB2[isnan.(rmB2)]     .= 0.0
                end
                rmB2[rmB2 .== 0.0]        .= missing
            end
            
            # Here we create the dataframe's header:
            MAGEMin_db = DataFrame(         Symbol("point[#]")                  => Int64[],
                                            Symbol("P[$(pressure_unit_label())]")  => Float64[],
                                            Symbol("T[°C]")                     => Float64[],
                                            Symbol("Step removed $(sysunit)%")       => Float64[])

            for i in oxides
                col = i*"_step"
                MAGEMin_db[!, col] = Float64[] 
            end

            MAGEMin_db[!, "Instantaneous removed $(sysunit)%"] = Float64[] 
            MAGEMin_db[!, "Accumulated removed $(sysunit)%"] = Float64[] 
            MAGEMin_db[!, "Accumulated remaining $(sysunit)%"] = Float64[] 
            for i in oxides
                col = i*"_acc"
                MAGEMin_db[!, col] = Float64[] 
            end

            # for k=1:n_tot
            #     part_1 = Dict(  "point[#]"                  => k,
            #                     "P[kbar]"                   => P[k],
            #                     "T[°C]"                     => T[k],
            #                     "Removed    $(sysunit)%"    => fracEvol[k,2],
            #                     "Remaining  $(sysunit)%"    => fracEvol[k,1])

            #     part_2 = Dict(  (oxides[j]*"_step" => rmB[k,j].*100.0)
            #                     for j in eachindex(oxides))

            #     part_3 = Dict(  "Integrated $(sysunit)%" => cumfrac[k])

            #     part_4 = Dict(  (oxides[j]*"_int" => rmB2[k,j].*100.0)
            #                     for j in eachindex(oxides))

            #     row    = merge(part_1,part_2,part_3,part_4)   
            #     push!(MAGEMin_db, row, cols=:union)        
            # end

            step_rm = zeros(Float64, n_tot)
            step_rm[2:end] = fracEvol[2:end,2] - fracEvol[1:end-1,2]
            for k=1:n_tot
                part_1 = Dict(  "point[#]"                  => k,
                                "P[$(pressure_unit_label())]" => P[k],
                                "T[°C]"                     => T[k],
                                "Step removed $(sysunit)%"  => step_rm[k])

                part_2 = Dict(  (oxides[j]*"_step" => rmB[k,j].*100.0)
                                for j in eachindex(oxides))

                part_3 = Dict(  "Instantaneous removed $(sysunit)%"   => fracEvol[k,3],
                                "Accumulated removed $(sysunit)%"     => fracEvol[k,2],
                                "Accumulated remaining $(sysunit)%"   => fracEvol[k,1])

                part_4 = Dict(  (oxides[j]*"_acc" => rmB2[k,j].*100.0)
                                for j in eachindex(oxides))

                row    = merge(part_1,part_2,part_3,part_4)   
                push!(MAGEMin_db, row, cols=:union)        
            end


            filename = fileout*".csv"
            CSV.write(filename, MAGEMin_db)
        

            if mode == "fc"
                output  = "_extracted_phases_"*dtb
                fileout = output_dir[1]*fname*output

                n_ox    = length(Out_PTX[1].oxides)
                oxides  = Out_PTX[1].oxides
                n_tot   = length(Out_PTX)

                P       = Vector{Float64}(undef, n_tot)
                T       = Vector{Float64}(undef, n_tot)

                for k=1:n_tot
                    P[k]    = Out_PTX[k].P_kbar
                    T[k]    = Out_PTX[k].T_C
                end

                n_ph    = length(ph_names_ptx)

                ph_names_ext_ptx = []
                for i in ph_names_ptx
                    if i != "liq"
                        push!(ph_names_ext_ptx,i)
                    end
                end
                n_ph_e = length(ph_names_ext_ptx)
                ph_disp_ext_ptx = display_ph_names_tagged(ph_names_ext_ptx, dtb)

                x       = Vector{String}(undef, n_tot)
                melt    = zeros(Int64, n_tot)
                Z       = Matrix{Union{Float64,Missing}}(undef, n_ph_e, n_tot) .= missing
                Y       = zeros(Float64, n_ph_e, n_tot)

                for i=1:n_ph_e
                    
                    ph = ph_names_ext_ptx[i]

                    for k=1:n_tot
                        
                        x[k]    = string(round(Out_PTX[k].P_kbar, digits=1))*"; "*string(round(Out_PTX[k].T_C, digits=1))
                        id      = findall(Out_PTX[k].ph .== ph )
                        if "liq" in Out_PTX[k].ph 
                            melt[k] = 1
                        end

                        if mode == "fc"
                            frac = fracEvol[k,1] * 1.0 - (nRes/100.0)
                        else
                            frac = 0.0
                        end

                        if sysunit == "mol"
                            if ~isempty(id)
                                Y[i,k] = sum(Out_PTX[k].ph_frac[id]) .* frac .*100.0                # we sum in case of solvi
                            end
                        elseif sysunit == "wt"
                            if ~isempty(id)
                                Y[i,k] = sum(Out_PTX[k].ph_frac_wt[id]) .* frac .*100.0                # we sum in case of solvi
                            end
                        elseif sysunit == "vol"
                            if ~isempty(id)
                                Y[i,k] = sum(Out_PTX[k].ph_frac_vol[id]) .* frac .*100.0                # we sum in case of solvi
                            end
                        end

                    end
                end 
                Z .= hcat([accumulate(+,Y[i,:]) for i=1:n_ph_e]...)'
                for i=1:n_tot
                    if melt[i] == 0
                        Z[:,i] .= missing
                    end
                end
        
                # Here we create the dataframe's header:
                MAGEMin_db = DataFrame(         Symbol("point[#]")              => Int64[],
                                                Symbol("P[kbar]")               => Float64[],
                                                Symbol("T[°C]")                 => Float64[],
                                                Symbol("Step removed $(sysunit)%")   => Float64[])


                for i in eachindex(ph_names_ext_ptx)
                    col = ph_disp_ext_ptx[i]*"_$(sysunit)%"
                    MAGEMin_db[!, col] = Float64[]
                end
                
                # Z = hcat(zeros(length(ph_names_ext_ptx)),Z)
                # for k=1:n_tot
                #     part_1 = Dict(  "point[#]"              => k,
                #                     "P[kbar]"               => P[k],
                #                     "T[°C]"                 => T[k],
                #                     "Removed $(sysunit)%"   => fracEvol[k,2],
                #                     "Remaining $(sysunit)%" => fracEvol[k,1])

                #     part_2 = Dict(  (ph_names_ext_ptx[j]*"_$(sysunit)%" => Z[j,k])
                #                     for j in eachindex(ph_names_ext_ptx))

                #     row    = merge(part_1,part_2)   
                #     push!(MAGEMin_db, row, cols=:union)        
                # end
                Z = hcat(zeros(length(ph_names_ext_ptx)),Z)
                step_rm = zeros(Float64, n_tot)
                step_rm[2:end] = fracEvol[2:end,2] - fracEvol[1:end-1,2]
                for k=1:n_tot
                    part_1 = Dict(  "point[#]"                  => k,
                                    "P[kbar]"                   => P[k],
                                    "T[°C]"                     => T[k],
                                    "Step removed $(sysunit)%"     => step_rm[k])

                    part_2 = Dict(  (ph_disp_ext_ptx[j]*"_$(sysunit)%" => Z[j,k])
                                    for j in eachindex(ph_names_ext_ptx))

                    row    = merge(part_1,part_2)   
                    push!(MAGEMin_db, row, cols=:union)        
                end

                filename = fileout*".csv"
                CSV.write(filename, MAGEMin_db)
            end

            return "success", ""
        else
            return  "", "failed"
        end
    end

    #save references to bibtex
    callback!(
        app,
        Output("export-citation-save-ptx", "is_open"),
        Output("export-citation-failed-ptx", "is_open"),
        Input("export-citation-button-ptx", "n_clicks"),
        State("export-citation-id-ptx", "value"),
        State("database-dropdown-ptx","value"),
        State("o18-dropdown-ptx","value"),
        State("o18-melt-dropdown-ptx","value"),
        State("o18-unmapped-dropdown-ptx","value"),
        prevent_initial_call=true,
    ) do n_clicks, fname, dtb, o18_on, o18_melt, o18_unmapped

        if fname != "filename"
            mkpath(output_dir[1])
            output_bib      = "_"*dtb*".bib"
            fileout         = output_dir[1]*fname*output_bib
            magemin         = "MAGEMin"
            bib             = import_bibtex("./references/references.bib")

            print("\nSaving references for computed PTX path\n")
            print("output path: $(output_dir[1])\n")

            n_ref           = length(bib.keys)
            id_db           = findfirst(bib[bib.keys[i]].fields["info"] .== dtb for i=1:n_ref)
            id_magemin      = findfirst(bib[bib.keys[i]].fields["info"] .== magemin for i=1:n_ref)
            
            selection       = String[]

            push!(selection, String(bib.keys[id_db]))
            push!(selection, String(bib.keys[id_magemin]))
            
            if dtb == "ume"
                id_green = findfirst(bib[bib.keys[i]].fields["info"] .== "mb" for i=1:n_ref)
                push!(selection, String(bib.keys[id_green]))
            elseif dtb == "mpe"
                id_green = findfirst(bib[bib.keys[i]].fields["info"] .== "mb" for i=1:n_ref)
                push!(selection, String(bib.keys[id_green]))
                id_flc = findfirst(bib[bib.keys[i]].fields["info"] .== "flc" for i=1:n_ref)
                push!(selection, String(bib.keys[id_flc]))
                id_occm = findfirst(bib[bib.keys[i]].fields["info"] .== "occm" for i=1:n_ref)
                push!(selection, String(bib.keys[id_occm]))
                id_um= findfirst(bib[bib.keys[i]].fields["info"] .== "um" for i=1:n_ref)
                push!(selection, String(bib.keys[id_um]))
            end
            push_bib_infos!(selection, bib, o18_bib_infos(o18_on, o18_melt, o18_unmapped; ptx = true))

            selected_bib    = Bibliography.select(bib, selection)

            export_bibtex(fileout, selected_bib)

            return "success", ""
        else
            return  "", "failed"
        end
    end


    #save all table to file
    callback!(
        app,
        Output("data-all-csv-ptx-save", "is_open"),
        Output("data-all-save-csv-ptx-failed", "is_open"),
        Input("save-all-csv-ptx-button", "n_clicks"),
        State("Filename-all-ptx-id", "value"),
        State("database-dropdown-ptx","value"),
        prevent_initial_call=true,
    ) do n_clicks, fname, dtb

        if fname != "filename"
            mkpath(output_dir[1])
            datab   = "_"*dtb
            fileout = output_dir[1]*fname*datab

            MAGEMin_data2dataframe(Out_PTX,dtb,fileout; use_Warr2021=use_warr_names[1], use_GPA=use_GPa[1])
            return "success", ""
        else
            return  "", "failed"
        end
    end


    #save all table to an inlined CSV file
    callback!(
        app,
        Output("data-all-csv-inlined-ptx-save", "is_open"),
        Output("data-all-save-csv-inlined-ptx-failed", "is_open"),
        Input("save-all-csv-inlined-ptx-button", "n_clicks"),
        State("Filename-all-ptx-id", "value"),
        State("database-dropdown-ptx","value"),
        prevent_initial_call=true,
    ) do n_clicks, fname, dtb

        if fname != "filename"
            mkpath(output_dir[1])
            datab   = "_inlined_"*dtb
            fileout = output_dir[1]*fname*datab

            MAGEMin_data2dataframe_inlined(Out_PTX,dtb,fileout; use_Warr2021=use_warr_names[1], use_GPA=use_GPa[1])
            return "success", ""
        else
            return  "", "failed"
        end
    end

    #save trace-element data along PTX path to CSV file
    callback!(
        app,
        Output("data-te-csv-ptx-save",          "is_open"),
        Output("data-te-save-csv-ptx-failed",   "is_open"),
        Output("data-te-save-csv-ptx-not-computed", "is_open"),
        Input("save-te-csv-ptx-button",         "n_clicks"),
        State("Filename-te-ptx-id",             "value"),
        State("database-dropdown-ptx",          "value"),
        State("kds-dropdown-ptx",               "value"),
        State("zrsat-dropdown-ptx",             "value"),
        State("ssat-dropdown-ptx",              "value"),
        State("P2O5sat-dropdown-ptx",           "value"),
        State("co2sat-dropdown-ptx",            "value"),
        State("mnzsat-dropdown-ptx",            "value"),
        prevent_initial_call=true,
    ) do n_clicks, fname, dtb, kds, zrsat, ssat, P2O5sat, co2sat, mnzsat

        if !@isdefined(Out_TE_PTX) || isempty(Out_TE_PTX)
            return false, false, true
        end

        if fname == "filename"
            return false, true, false
        end

        sat_ext = ""
        if zrsat != "none"
            sat_ext *= "_$zrsat"
        end
        if ssat != "none"
            sat_ext *= "_$ssat"
        end
        if P2O5sat != "none"
            sat_ext *= "_$P2O5sat"
        end
        if co2sat != "none"
            sat_ext *= "_$co2sat"
        end
        if mnzsat != "none"
            sat_ext *= "_$mnzsat"
        end

        mkpath(output_dir[1])
        datab   = "_te_"*dtb*"_"*kds*sat_ext
        fileout = output_dir[1]*fname*datab

        MAGEMin_dataTE2dataframe(Out_PTX, Out_TE_PTX, dtb, fileout; use_Warr2021=use_warr_names[1], use_GPA=use_GPa[1])
        return true, false, false
    end


    #save integrated cumulate trace-element composition to CSV
    callback!(
        app,
        Output("data-te-cumulate-csv-ptx-save",             "is_open"),
        Output("data-te-cumulate-save-csv-ptx-failed",      "is_open"),
        Output("data-te-cumulate-save-csv-ptx-not-computed","is_open"),
        Input("save-te-cumulate-csv-ptx-button",            "n_clicks"),
        State("Filename-te-cumulate-ptx-id",                "value"),
        State("database-dropdown-ptx",                      "value"),
        State("kds-dropdown-ptx",                           "value"),
        State("zrsat-dropdown-ptx",                         "value"),
        State("ssat-dropdown-ptx",                          "value"),
        State("P2O5sat-dropdown-ptx",                       "value"),
        State("co2sat-dropdown-ptx",                        "value"),
        State("mnzsat-dropdown-ptx",                        "value"),
        prevent_initial_call=true,
    ) do n_clicks, fname, dtb, kds, zrsat, ssat, P2O5sat, co2sat, mnzsat

        if !@isdefined(Out_TE_PTX) || isempty(Out_TE_PTX)
            return false, false, true
        end

        if fname == "filename"
            return false, true, false
        end

        sat_ext = ""
        if zrsat != "none"
            sat_ext *= "_$zrsat"
        end
        if ssat != "none"
            sat_ext *= "_$ssat"
        end
        if P2O5sat != "none"
            sat_ext *= "_$P2O5sat"
        end
        if co2sat != "none"
            sat_ext *= "_$co2sat"
        end
        if mnzsat != "none"
            sat_ext *= "_$mnzsat"
        end

        mkpath(output_dir[1])
        datab   = "_extracted_te_"*dtb*"_"*kds*sat_ext
        fileout = output_dir[1]*fname*datab*".csv"

        n_tot   = length(Out_PTX)
        n_te    = length(Out_TE_PTX[1].elements)
        elements = Out_TE_PTX[1].elements

        P = [display_pressure(Out_PTX[k].P_kbar) for k in 1:n_tot]
        T = [Out_PTX[k].T_C    for k in 1:n_tot]

        # extracted TE at each step: computed inline in compute_new_PTXpath, accounting for nRes/nCon mixing
        C_ext(k) = C_ext_TE_PTX[k]

        # stepwise extracted TE at each step
        Csol_step = Matrix{Union{Float64,Missing}}(undef, n_tot, n_te) .= missing
        for k in 1:n_tot
            if !all(isnan, C_ext(k))
                Csol_step[k, :] .= C_ext(k)
            end
        end

        # per-step incremental extracted fraction — fracEvol[:,2] encodes the correct
        # connectivity/residual logic for both fc and fm, so diff gives consistent weights
        step_rm = zeros(Float64, n_tot)
        step_rm[2:end] = fracEvol[2:end,2] - fracEvol[1:end-1,2]
        start_id = findfirst(k -> !all(isnan, C_ext(k)), 1:n_tot)

        # integrated cumulate TE: mass-weighted running average of extracted material
        Csol_int = Matrix{Union{Float64,Missing}}(undef, n_tot, n_te) .= missing
        if !isnothing(start_id)
            if !all(isnan, C_ext(start_id))
                Csol_int[start_id, :] .= C_ext(start_id)
            end
            for i in start_id+1:n_tot
                if !all(isnan, C_ext(i)) && !ismissing(Csol_int[i-1, 1])
                    wt_new = step_rm[i-1]
                    wt_old = fracEvol[i-1,2]
                    denom  = wt_new + wt_old
                    if denom > 0.0
                        Csol_int[i, :] .= (C_ext(i) .* wt_new .+ collect(skipmissing(Csol_int[i-1, :])) .* wt_old) ./ denom
                    else
                        Csol_int[i, :] .= Csol_int[i-1, :]
                    end
                elseif !ismissing(Csol_int[i-1, 1])
                    Csol_int[i, :] .= Csol_int[i-1, :]
                end
            end
        end

        MAGEMin_db = DataFrame(
            Symbol("point[#]")              => Int64[],
            Symbol("P[$(pressure_unit_label())]") => Float64[],
            Symbol("T[°C]")                 => Float64[],
            Symbol("Step removed%")         => Float64[],
            Symbol("Instantaneous removed%") => Float64[],
            Symbol("Accumulated removed%")  => Float64[],
        )
        for e in elements
            MAGEMin_db[!, e*"_step[μg/g]"] = Union{Float64,Missing}[]
        end
        for e in elements
            MAGEMin_db[!, e*"_int[μg/g]"] = Union{Float64,Missing}[]
        end

        for k in 1:n_tot
            part_1 = Dict(
                "point[#]"              => k,
                "P[$(pressure_unit_label())]" => P[k],
                "T[°C]"                 => T[k],
                "Step removed%"         => step_rm[k],
                "Instantaneous removed%" => fracEvol[k,3],
                "Accumulated removed%"  => fracEvol[k,2],
            )
            part_2 = Dict((elements[j]*"_step[μg/g]" => Csol_step[k, j]) for j in eachindex(elements))
            part_3 = Dict((elements[j]*"_int[μg/g]"  => Csol_int[k, j])  for j in eachindex(elements))
            push!(MAGEMin_db, merge(part_1, part_2, part_3), cols=:union)
        end

        CSV.write(fileout, MAGEMin_db)
        return true, false, false
    end


    #save all table to file
    callback!(
        app,
        Output("download-all-table-ptx-text", "data"),
        Output("data-all-table-ptx-save", "is_open"),
        Output("data-all-save-table-ptx-failed", "is_open"),
        Input("save-all-table-ptx-button", "n_clicks"),
        State("Filename-all-ptx-id", "value"),
        State("database-dropdown-ptx","value"),
        prevent_initial_call=true,
    ) do n_clicks, fname, dtb

        if fname != "filename"
            datab   = "_"*dtb
            fileout = fname*datab*".txt"
            file    = MAGEMin_data2table(Out_PTX,dtb)            #point_id is defined as global variable in clickData callback
            output  = Dict("content" => file,"filename" => fileout)
            
            return output, "success", ""
        else
            output = nothing
            return output, "", "failed"
        end
    end


    """
        Callback to update preview of PT path
    """
    callback!(
        app,
        Output("path-plot", "figure"),
        Input("ptx-table", "data"),

        prevent_initial_call = false,
        ) do data

        dataout = copy(data)
        np      = length(dataout)
        x       = zeros(np)
        y       = zeros(np)

        annotations = Vector{PlotlyBase.PlotlyAttribute{Dict{Symbol, Any}}}(undef,np)

        for i=1:np
            x[i] = dataout[i][Symbol("col-2")]
            y[i] = dataout[i][Symbol("col-1")]
            annotations[i] =   attr(    xref        = "x",
                                        yref        = "y",
                                        x           = x[i],
                                        y           = y[i],
                                        xshift      = -10,
                                        yshift      = +10,
                                        text        = "#$i",
                                        showarrow   = false,
                                        visible     = true,
                                        font        = attr( size = 10, color = "#212121"),
                                    )  
        end

        Xmin    = maximum([0.0,minimum(x) - 50.0])
        Xmax    = maximum(x) + 50.0
        Ymin    = maximum([0.0,minimum(y) - 2.0])
        Ymax    = maximum(y) + 2.0

        df = DataFrame(
            x=x,
            y=y,
        )
    
        layout_ptx  = Layout(
            font        = attr(size = 10),
            height      = 240,
            margin      = attr(autoexpand = false, l=16, r=16, b=16, t=16),
            autosize    = false,
            xaxis_title = "Temperature [°C]",
            yaxis_title = "Pressure [$(pressure_unit_label())]",
            xaxis_range = [Xmin,Xmax], 
            yaxis_range = [Ymin,Ymax],
            annotations = annotations,
            showlegend  = false,
            xaxis       = attr(     fixedrange    = true,
                            ),
            yaxis       = attr(     fixedrange    = true,
                            ),
        )

        fig = plot(df, x=:x, y=:y, layout_ptx)
    
        return fig
    end


    callback!(
        app,
        Output("transfer-bulk-db",                  "value"     ),
        Input("database-dropdown-ptx",              "value"     ),
    ) do dtb
        return dtb
    end

    callback!(
        app,
        Output("output-data-uploadn-ptx",           "is_open"    ),
        Output("output-data-uploadn-failed-ptx",    "is_open"    ),
        Output("output-data-uploadn-failed-ptx",    "children"   ),

        Input("transfer-bulk-button",               "n_clicks"  ),
        Input("upload-bulk-ptx",                    "contents"  ),

        State("upload-bulk-ptx",                    "filename"  ),
        State("transfer-bulk-name",                 "value"     ),
        State("transfer-bulk-id",                   "value"     ),
        State("transfer-bulk-db",                   "value"     ),
        State("optimizer-dropdown-ptx",             "value"     ),

        prevent_initial_call=true,
    ) do bulk, contents, filename, transfer_bulk_name, transfer_bulk_id, dbout, optimizer

        bid         = pushed_button( callback_context() ) 
        
        if bid == "upload-bulk-ptx"
            if !(contents isa Nothing)
                status, msg = parse_bulk_rock(contents, filename; ns = optimizer == "ns")
                if status == 1
                    return "success", false, ""
                else
                    return false, true, msg
                end
            end
        elseif bid == "transfer-bulk-button"
            global point_id, using_sample_point, SamplePoint

            out = try
                using_sample_point ? SamplePoint.out : Out_XY[point_id]
            catch
                nothing
            end
            isnothing(out) && return false, true, "No point selected: click on the phase diagram or compute a sample point first"

            bulkrock = transfer_bulk_id == "Solid" ? out.bulk_S : transfer_bulk_id == "Melt" ? out.bulk_M : out.bulk
            sum(bulkrock) == 0.0 && return false, true, "No bulk-rock composition available for the selected point"

            bulkrock, oxides = try
                MAGEMin_C.convertBulk4MAGEMin(Float64.(bulkrock), String.(out.oxides), "mol", String(dbout); ns = optimizer == "ns")
            catch e
                return false, true, "Conversion to database '$dbout' failed: "*sprint(showerror, e)
            end

            bulkrock        = round.(bulkrock, digits = 6)
            bulkrock_wt     = round.(mol2wt(bulkrock, oxides), digits = 6)
            test            = length(db[(db.db .== dbout), :].test)

            push!(db,Dict(  :bulk       => "custom",
                            :title      => transfer_bulk_name*"_"*transfer_bulk_id,
                            :comments   => "pd2ptx",
                            :db         => dbout,
                            :test       => test,
                            :sysUnit    => "mol",
                            :oxide      => oxides,
                            :frac       => bulkrock,
                            :frac2      => copy(bulkrock),
                            :frac_wt    => bulkrock_wt,
                            :frac2_wt   => copy(bulkrock_wt),
                        ), cols=:union)

            return "success", false, ""
        end

    end


    """
        Callback to compute and display PTX path
    """
    callback!(
        app,
        Output("ptx-frac-plot",         "figure"),
        Output("ptx-frac-plot",         "config"),
        
        Input("phase-selector-id",      "value"),

        State("database-dropdown-ptx",  "value"),
        State("test-dropdown-ptx",      "value"),
        State("sys-unit-ptx",           "value"),

        prevent_initial_call = true,

        ) do    phases,
                dtb,    test,   sysunit


        bid         = pushed_button( callback_context() )    # get which button has been pushed
        title       = db[(db.db .== dtb), :].title[test+1]


        if ~isempty(phases)
            layout_comp  = initialize_comp_layout(sysunit)

            data_comp_plot = get_data_comp_plot(sysunit,phases)
            
            fig     = plot( data_comp_plot,layout_comp)
        else
            fig     =  plot(    Layout( height= 360 ))
        end



        config   = PlotConfig(      toImageButtonOptions  = attr(     name     = "Download as svg",
                                    format   = "svg",
                                    filename = "path_composition_"*replace(title, " " => "_"),
                                    width    =  960,
                                    height   =  360,
                                    scale    =  2.0,       ).fields)

        return fig, config
    end



    """
        Callback to compute and display TAS diagram
    """
    callback!(
        app,
        Output("TAS-plot",              "figure"),
        Output("TAS-plot",              "config"),
        Output("TAS-pluto-plot",        "figure"),
        Output("TAS-pluto-plot",        "config"),
        Output("AFM-plot",              "figure"),
        Output("AFM-plot",              "config"),
        Input("phase-selector-id",      "value"),
        Input("ptx-compute-version-store", "data"),
        Input("classification-diagram-colormap", "value"),
        Input("classification-diagram-field",    "value"),

        State("database-dropdown-ptx",  "value"),
        State("test-dropdown-ptx",      "value"),
        State("sys-unit-ptx",           "value"),

        prevent_initial_call = true,

        ) do    phases,     compute_version,    colorMap,   field,
                dtb,        test,   sysunit

        bid         = pushed_button( callback_context() )    # get which button has been pushed
        title       = db[(db.db .== dtb), :].title[test+1]

        liq_present = @isdefined(Out_PTX) && !isempty(Out_PTX) && any(o -> "liq" in o.ph, Out_PTX)

        if liq_present
            colorscale      = haskey(custom_colormaps, colorMap) ? get_custom_colorscale(colorMap, [1,9]) : colorMap

            tas, layout_ptx = get_TAS_diagram(phases,title,field,colorscale)
            figTAS          = plot( tas, layout_ptx)
            tas_pluto, layout_ptx_pluto = get_TAS_pluto_diagram(phases,title,field,colorscale)
            figTAS_pluto    = plot( tas_pluto, layout_ptx_pluto)
            afm, layout_afm = get_AFM(field,colorscale)
            figAFM          = plot( afm, layout_afm)
        else
            figTAS          =  plot(Layout( height= 360 ))
            figTAS_pluto    =  plot(Layout( height= 360 ))
            figAFM          =  plot(Layout( height= 640 ))
        end

        configTAS   = PlotConfig(       toImageButtonOptions  = attr(     name     = "Download as svg",
                                        format   = "svg",
                                        filename = "TAS_diagram_"*replace(title, " " => "_"),
                                        width       = 760,
                                        height      = 480,
                                        scale    =  2.0,       ).fields)

        configTAS_pluto = PlotConfig(   toImageButtonOptions  = attr(     name     = "Download as svg",
                                        format   = "svg",
                                        filename = "TAS_plutonic_diagram_"*replace(title, " " => "_"),
                                        width       = 760,
                                        height      = 480,
                                        scale    =  2.0,       ).fields)

        configAFM = PlotConfig(         toImageButtonOptions  = attr(     name     = "Download as svg",
                                        format   = "svg",
                                        filename = "AFM_diagram_"*replace(title, " " => "_"),
                                        width       = 760,
                                        height      = 480,
                                        scale    =  2.0,       ).fields)

        return figTAS, configTAS, figTAS_pluto, configTAS_pluto, figAFM, configAFM
    end


    """
        Callback to compute and display PTX path
    """
    callback!(
        app,
        Output("display-liquidus-textarea",     "value"),
        Output("display-solidus-textarea",     "value"),
        Input("find-liquidus-button",          "n_clicks"),
        Input("find-solidus-button",           "n_clicks"),

        State("phase-selection-PTX",            "value"),
        # State("liquidus-pressure-val-id",       "value"),
        # State("liquidus-tolerance-val-id",      "value"),
        State("solidus-pressure-val-id",       "value"),
        State("solidus-tolerance-val-id",      "value"),

        State("display-liquidus-textarea",     "value"),
        State("display-solidus-textarea",     "value"),

        State("database-dropdown-ptx",  "value"),
        State("dataset-dropdown-ptx",  "value"),
        State("buffer-dropdown-ptx",    "value"),
        State("solver-dropdown-ptx",    "value"),    
        State("optimizer-dropdown-ptx", "value"),
        State("verbose-dropdown-ptx",   "value"),   
        State("table-bulk-rock-ptx",    "data"),  
        State("buffer-1-mul-id-ptx",    "value"),  

        State("mb-cpx-switch-ptx",      "value"),           # false,true -> 0,1
        State("limit-ca-opx-id-ptx",    "value"),           # ON,OFF -> 0,1
        State("ca-opx-val-id-ptx",      "value"),           # 0.0-1.0 -> 0,1
        State("test-dropdown-ptx",      "value"),
        State("select-bulk-unit-ptx",    "value"),

        prevent_initial_call = true,

        ) do    compute,    compute_sol,     
                phase_selection,   pressure,   tolerance,
                Tliq,       Tsol,
                dtb,        dataset,        bufferType,     solver,     optimizer,
                verbose,    bulk,           bufferN,
                cpx,        limOpx,         limOpxVal,      test,       sysunit

        bid             = pushed_button( callback_context() )    # get which button has been pushed

        pressure        = to_kbar_pressure(Float64(pressure))    # convert displayed pressure unit to kbar

        if bid == "find-liquidus-button"
            bufferN                 = Float64(bufferN)               # convert buffer_n to float
            bulk_ini, bulk_ini, oxi = get_bulkrock_prop(bulk, bulk)  

            Tliq = compute_Tliq(    sysunit,    pressure,   tolerance,  bulk_ini,   oxi,    phase_selection,
                                    dtb,        dataset,    bufferType, solver,
                                    verbose,    bulk,       bufferN,
                                    cpx,        limOpx,     limOpxVal;
                                    optimizer = optimizer  )
        elseif bid == "find-solidus-button"
            bufferN                 = Float64(bufferN)               # convert buffer_n to float
            bulk_ini, bulk_ini, oxi = get_bulkrock_prop(bulk, bulk)  

            Tsol = compute_Tsol(    sysunit,    pressure,   tolerance,  bulk_ini,   oxi,    phase_selection,
                                    dtb,        dataset,    bufferType, solver,
                                    verbose,    bulk,       bufferN,
                                    cpx,        limOpx,     limOpxVal;
                                    optimizer = optimizer  )
        end

        return Tliq, Tsol
    end

    # update the "Find solidus/liquidus" pressure label & value when the pressure unit is toggled
    callback!(app,
        Output("solidus-pressure-label-id",      "children"),
        Output("solidus-pressure-val-id",        "value"),
        Output("pressure-unit-prev-ptx-solidus", "children"),

        Input("pressure-unit-dropdown",          "value"),

        State("solidus-pressure-val-id",         "value"),
        State("pressure-unit-prev-ptx-solidus",  "children"),

        prevent_initial_call = true,

        ) do pressure_unit, pressure_val, pressure_unit_prev

        global use_GPa
        was_gpa    = (pressure_unit_prev == "gpa")
        use_GPa[1] = (pressure_unit == "gpa")

        if was_gpa != use_GPa[1]
            factor       = use_GPa[1] ? (1.0/10.0) : 10.0
            pressure_val = round(pressure_val * factor, digits=10)
        end

        label = "Pressure [$(pressure_unit_label())]"

        return label, pressure_val, pressure_unit
    end

    callback!(
        app,
        Output("colorpicker-mineral-id", "value"),  # Replace with your output
        Input("color-table-change-id", "selected_cells"),
        State("color-table-id", "data"),    

        prevent_initial_call = true,
    ) do selected, data

        row_index       =  selected[1]["row"] + 1
        color           = data[row_index]["Color"]

        return color
    end

    callback!(
        app,
        Output("color-table-id", "data"),    
        Output("color-table-id", "style_data_conditional"), 
        Output("color-table-change-id", "data"),
        Output("colorpicker-mineral-id", "style"),
        Input("ptx-plot",        "figure"),
        Input("colorpicker-mineral-id", "value"),  # Replace with your output
        State("color-table-change-id", "selected_cells"),
        State("color-table-id", "data"),    
        State("color-table-id", "style_data_conditional"), 
        State("color-table-change-id", "data"),
        State("colorpicker-mineral-id", "style"),  # Replace with your output
        prevent_initial_call = true,
    ) do clock, color, selected, data, style, data_select, picker_style
        bid         = pushed_button( callback_context() )    # get which button has been pushed

        if bid == "colorpicker-mineral-id"
            dataout     = copy(data)
            styleout    = copy(style)
            np          = length(dataout)
            row_index   =  selected[1]["row"] + 1
            dataout[row_index][Symbol("Color")]             = color
            styleout[row_index][Symbol("background-color")] = color

            mineral = haskey(data[row_index], "LegacyMineral") ? data[row_index]["LegacyMineral"] : data[row_index]["Mineral"]
            get!(AppData.mineral_style[1], mineral, Any["grey", "solid", 1])[1] = color
        

        elseif bid == "ptx-plot"
            global phase_infos_PTX
            if !@isdefined(phase_infos_PTX)
                return data, style, data_select, picker_style
            end
            phase_selection = vcat(phase_infos_PTX.act_ss, phase_infos_PTX.act_pp)

            dataout = [
                Dict("Mineral" => display_ph_name(mineral), "LegacyMineral" => mineral, "Color" => get_phase_color(mineral))
                for mineral in phase_selection
            ]
            color_list = [get_phase_color(mineral) for mineral in phase_selection]
            styleout = [
                Dict("if" => Dict("row_index" => i-1, "column_id" => "Color"), "background-color" => color_list[i])
                for i in 1:length(color_list)
            ]
            data_select = [
                Dict("Change" => " ")
                for i in 1:length(color_list)
            ]
            picker_style   =  Dict("height" => "$((24 + 6) * (length(color_list)+1))px", "padding" => "0", "margin" => "0" )

        end


        return dataout, styleout, data_select, picker_style
    end


    # Callback to save updated linestyles
    callback!(app,  Output("color-style-save", "is_open"),
                    Input("save-color-style", "n_clicks"),
                    prevent_initial_call = true ) do n_clicks

        if n_clicks == 0
            return false
        end

        # Save the updated dictionary to disk
        save_style(AppData.mineral_style[1])

        return "Success"
    end


    # Callback to refresh / reorder / reset the phase stacking-order table.
    # Targets the table's "data"/"selected_cells" props directly (rather than
    # replacing the whole component) so that after a move, the same phase stays
    # selected and repeated ▲/▼ clicks don't require reselecting it.
    callback!(
        app,
        Output("phase-order-table-id",  "data"),
        Output("phase-order-table-id",  "selected_cells"),
        Output("phase-order-store",     "data"),
        Input("ptx-plot",               "figure"),
        Input("phase-order-up-id",      "n_clicks"),
        Input("phase-order-down-id",    "n_clicks"),
        Input("phase-order-reset-id",   "n_clicks"),
        State("phase-order-table-id",   "selected_cells"),
        State("phase-order-table-id",   "data"),
        State("phase-order-store",      "data"),
        prevent_initial_call = true,
    ) do clock, up_clicks, down_clicks, reset_clicks, selected, data, version

        bid = pushed_button( callback_context() )

        visible = @isdefined(phase_infos_PTX) ? vcat(phase_infos_PTX.act_ss, phase_infos_PTX.act_pp) : AppData.mineral_order[1]

        if bid == "ptx-plot"
            # active phase set may have changed entirely - drop any stale selection
            return phase_order_rows(AppData.mineral_order[1], visible), [], no_update()

        elseif bid in ("phase-order-up-id", "phase-order-down-id")
            if isnothing(selected) || isempty(selected) || isnothing(data) || isempty(data)
                return phase_order_rows(AppData.mineral_order[1], visible), [], no_update()
            end

            row_index = selected[1]["row"] + 1
            ph        = data[row_index]["LegacyMineral"]
            shown     = [d["LegacyMineral"] for d in data]     # already ordered as displayed
            pos       = findfirst(==(ph), shown)

            new_pos = pos
            if !isnothing(pos)
                neighbor = nothing
                if bid == "phase-order-up-id" && pos > 1
                    neighbor = shown[pos-1]
                    new_pos  = pos - 1
                elseif bid == "phase-order-down-id" && pos < length(shown)
                    neighbor = shown[pos+1]
                    new_pos  = pos + 1
                end

                if !isnothing(neighbor)
                    order = AppData.mineral_order[1]
                    i1    = findfirst(==(ph),       order)
                    i2    = findfirst(==(neighbor), order)
                    if !isnothing(i1) && !isnothing(i2)
                        order[i1], order[i2] = order[i2], order[i1]
                    end
                end
            end

            newdata = phase_order_rows(AppData.mineral_order[1], visible)
            sel     = isnothing(new_pos) ? [] :
                      [Dict("row" => new_pos-1, "column" => 0, "row_id" => new_pos-1, "column_id" => "Mineral")]

            return newdata, sel, version + 1

        elseif bid == "phase-order-reset-id"
            AppData.mineral_order[1] = sort(collect(keys(AppData.mineral_style[1])))
            return phase_order_rows(AppData.mineral_order[1], visible), [], version + 1
        end

        return phase_order_rows(AppData.mineral_order[1], visible), [], no_update()
    end


    # Callback to save the phase stacking order to disk
    callback!(app,  Output("phase-order-save-alert", "is_open"),
                    Input("save-phase-order-id",     "n_clicks"),
                    prevent_initial_call = true ) do n_clicks

        if n_clicks == 0
            return false
        end

        save_mineral_order(AppData.mineral_order[1])

        return true
    end

    """
        Callback to compute and display PTX path
    """
    callback!(
        app,
        Output("display-entropy-textarea",  "value"),
        Output("path-isoS-plot",        "figure"),
        Output("path-isoS-plot",        "config"),
        Output("ptx-plot",              "figure"),
        Output("ptx-plot",              "config"),
        Output("ptx-extracted-plot",    "figure"),
        Output("ptx-extracted-plot",    "config"),
        Output("ptx-removed-plot",      "figure"),
        Output("ptx-removed-plot",      "config"),
        Output("ptx-removed-int-plot",  "figure"),
        Output("ptx-removed-int-plot",  "config"),
        Output("phase-selector-id",     "options"),
        Output("output-loading-id-ptx", "children"),
        Output("te-ptx-computed-store", "data"    ),
        Output("ptx-compute-version-store", "data"),
        Output("o18-ptx-computed-store", "data"   ),
        Output("rad-ptx-computed-store", "data"   ),

        Input("compute-path-button",    "n_clicks"),
        Input("sys-unit-ptx",           "value"),
        Input("display-mode",           "value"),
        Input("ext-display-mode",       "value"),
        Input("mineral-naming-dropdown","value"),
        Input("phase-order-store",      "data"),

        State("select-bulk-unit-ptx",   "value"),
        State("phase-selection-PTX",    "value"),
        State("pure-phase-selection-PTX","value"),
        State("phase-selector-id",      "options"),
        State("n-steps-id-ptx",         "value"),
        State("ptx-table",              "data"),
        State("mode-dropdown-ptx",      "value"),
        State("assimilation-dropdown-ptx", "value"),
        State("variable-buffer-ptx-id", "value"),
        
        State("database-dropdown-ptx",  "value"),
        State("dataset-dropdown-ptx",  "value"),
        State("buffer-dropdown-ptx",    "value"),
        State("solver-dropdown-ptx",    "value"),
        State("optimizer-dropdown-ptx", "value"),
        State("scp-dropdown-ptx",       "value"),
        State("verbose-dropdown-ptx",   "value"),
        State("table-bulk-rock-ptx",    "data"),
        State("table-2-bulk-rock-ptx",  "data"),
        State("buffer-1-mul-id-ptx",    "value"),

        State("mb-cpx-switch-ptx",      "value"),           # false,true -> 0,1
        State("limit-ca-opx-id-ptx",    "value"),           # ON,OFF -> 0,1
        State("ca-opx-val-id-ptx",      "value"),           # 0.0-1.0 -> 0,1
        State("test-dropdown-ptx",      "value"),
        State("sys-unit-ptx",           "value"),

        State("connectivity-id",        "value"),
        State("residual-threshold-id",  "value"),
        State("residual-id",            "value"),
        State("color-table-id",         "data"),

        State("starting-temperature-isoS-id",   "value"),
        State("isentropic-dropdown-ptx",        "value"),
        State("display-entropy-textarea",       "value"),

        State("ptx-watsat-dropdown",            "value"),
        State("ptx-watsat-val-id",              "value"),

        State("tepm-dropdown-ptx",              "value"),
        State("kds-dropdown-ptx",               "value"),
        State("zrsat-dropdown-ptx",             "value"),
        State("ssat-dropdown-ptx",              "value"),
        State("P2O5sat-dropdown-ptx",           "value"),
        State("co2sat-dropdown-ptx",            "value"),
        State("mnzsat-dropdown-ptx",            "value"),
        State("table-te-rock-ptx",              "data"  ),
        State("table-te-2-rock-ptx",            "data"  ),

        State("sas-dropdown-ptx",               "value"),
        State("wf-id-ptx",                      "value"),
        State("seismic-cor-dropdown-ptx",       "value"),
        State("aspect-ratio-id-ptx",            "value"),
        State("seismic-water-dropdown-ptx",     "value"),
        State("shallow-cor-dropdown-ptx",       "value"),
        State("fluid-as-melt-dropdown-ptx",     "value"),
        State("anelastic-cor-dropdown-ptx",     "value"),
        State("calc-unit-ptx",                  "value"),
        State("ptx-table-adv",                  "data"),
        State("phase-threshold-store-ptx",      "data"),
        State("adv-reminimize-dropdown-ptx",    "value"),
        State("ptx-compute-version-store",      "data"),
        State("o18-dropdown-ptx",               "value"),
        State("o18-delta-ptx",                  "value"),
        State("o18-delta-assim-ptx",            "value"),
        State("o18-melt-dropdown-ptx",          "value"),
        State("o18-unmapped-dropdown-ptx",      "value"),
        State("o18-tmax-ptx",                   "value"),
        State("rad-dropdown-ptx",               "value"),
        State("rad-systems-ptx",                "value"),
        [State("rad-r0-$(r)-ptx", "value") for r in RADIOGENIC_ORDER]...,
        [State("rad-r2-$(r)-ptx", "value") for r in RADIOGENIC_ORDER]...,

        prevent_initial_call = true,

        ) do    compute,    upsys,      display_mode,               ext_display_mode,   warr_naming,    phase_order_version,
                sys_unit,   phase_selection, pure_phase_selection,  phase_list, nsteps,     PTdata,     mode,   assim,  var_buffer,
                dtb,        dataset,    bufferType, solver,     optimizer,  scp,
                verbose,    bulk,       bulk2,      bufferN,
                cpx,        limOpx,     limOpxVal,  test,   sysunit,
                nCon,       nConRes,    nRes,       color_table,
                T_start,    isentropic_mode, entropy,
                watsat,     watsat_val,
                te_model,   kds_mod,    zrsat_mod,  ssat_mod,   P2O5sat_mod,    co2sat_mod, mnzsat_mod,     bulkte1,    bulkte2,
                sas,        wf,         seismicCorVal,
                aspectRatioVal, seismicWaterMode, shallowCorMode, fluidAsMeltMode, anelasticCorMode,
                calcUnit,   ptxTableAdvData, threshStore, reminimizeThreshold, computeVersion,
                o18_model,  o18_delta,  o18_delta_ass,  o18_melt,   o18_unmapped,   o18_tmax,
                rad_model,  rad_systems, r0_Sr,  r0_Nd,  r0_Hf,  r2_Sr,  r2_Nd,  r2_Hf

        global use_warr_names
        use_warr_names[1]       = (warr_naming == "warr")
        bid                     = pushed_button( callback_context() )    # get which button has been pushed
        phase_selection         = remove_phases(string_vec_diff(to_str_vec(phase_selection),to_str_vec(pure_phase_selection),dtb),dtb)
        title                   = db[(db.db .== dtb), :].title[test+1]
        loading                 = ""

        if bid == "compute-path-button"

            global Out_PTX, ph_names_ptx, phase_infos_PTX, layout_ptx, layout_extracted_ptx, data_plot_ptx, fracEvol, removedBulk, layout_rm_ptx, data_comp_rm_plot, layout_rm_int_ptx, data_comp_rm_int_plot
            global layout_path, figIsoSPath
            global Out_TE_PTX, all_TE_ph_ptx, C_ext_TE_PTX
            global Out_O18_PTX, all_O18_ph_ptx, O18_ext_PTX, O18_resets_PTX
            global Rad_PTX

            bufferN                     = Float64(bufferN)               # convert buffer_n to float
            bulk_ini, bulk_assim, oxi   = get_bulkrock_prop(bulk, bulk2; sys_unit=sys_unit)

            bulkte_ini_te, bulkte_ass_te, elem_te = te_model == "true" ?
                                                    get_terock_prop(bulkte1, bulkte2) :
                                                    (Float64[], Float64[], String[])

            seismicScheme               = sas == 0 ? "VRH" : "HS"
            seismicWeightFactor         = Float64(wf)
            seismicCorMode              = Bool(seismicCorVal)
            aspectRatio                 = Float64(aspectRatioVal)
            seismicWater                = Int64(seismicWaterMode)
            shallowCor                  = Bool(shallowCorMode)
            fluidAsMelt                 = Bool(fluidAsMeltMode)
            anelasticCor                = Bool(anelasticCorMode)

            # per-phase extraction thresholds from the "Advanced path definition" panel:
            # one (phase, unit, per-point values) entry per configured column, only used
            # if the advanced table's row count still matches the path definition
            phase_thresholds = if length(ptxTableAdvData) == length(PTdata)
                                    [ (phase = entry[:phase], unit = entry[:unit],
                                       values = [Float64(get(row, Symbol(entry[:col_id]), entry[:default])) for row in ptxTableAdvData])
                                      for entry in threshStore ]
                                else
                                    []
                                end

            compute_new_PTXpath(    nsteps,     PTdata,     mode,       bulk_ini,  bulk_assim,  oxi,    phase_selection,    assim, var_buffer,
                                    dtb,        dataset,    bufferType, solver,
                                    verbose,    bufferN,    scp,
                                    cpx,        limOpx,     limOpxVal,
                                    nCon,       nConRes,    nRes,
                                    T_start,    isentropic_mode,
                                    watsat,     watsat_val,
                                    te_model,   kds_mod,    zrsat_mod,  ssat_mod,   P2O5sat_mod,    co2sat_mod, mnzsat_mod,
                                    bulkte_ini_te, bulkte_ass_te, elem_te,
                                    seismicScheme, seismicWeightFactor, seismicCorMode,
                                    aspectRatio, seismicWater, shallowCor, fluidAsMelt, anelasticCor,
                                    calcUnit,   phase_thresholds,   Bool(reminimizeThreshold);
                                    optimizer = optimizer,
                                    o18       = o18_ptx_options(o18_model, o18_delta, o18_delta_ass, o18_melt, o18_unmapped, o18_tmax),
                                    rad       = rad_ptx_options(rad_model, rad_systems, [r0_Sr, r0_Nd, r0_Hf], [r2_Sr, r2_Nd, r2_Hf]) )

            if isentropic_mode == true
                entropy                 = string(round(Out_PTX[1].entropy[1],digits=3))

                layout_path             = initialize_layout_isoS_path(Float64(Out_PTX[1].P_kbar), Float64(T_start), Float64(Out_PTX[end].P_kbar))
                df_path_plot            = get_data_plot_isoS_path()
                figIsoSPath             = plot(df_path_plot, x=:x, y=:y, layout_path)
            end

            phase_infos_PTX             = get_phase_infos(Out_PTX)


            layout_ptx                  = initialize_layout(title,sysunit)
            layout_extracted_ptx        = initialize_ext_layout(title,sysunit)
            data_plot_ptx, phase_list   = get_data_plot(display_mode, sysunit)
            data_extracted_plot_ptx, phase_list_ext   = get_extracted_data_plot(ext_display_mode,sysunit,mode,nRes,nCon,isentropic_mode)

            figPTX                      = plot(data_plot_ptx,layout_ptx)
            figExtractedPTX             = plot(data_extracted_plot_ptx,layout_extracted_ptx)

            layout_rm_ptx               = initialize_rm_layout(calcUnit)
            data_comp_rm_plot           = get_data_comp_rm_plot()

            figrmPTX                    = plot(data_comp_rm_plot,layout_rm_ptx)

            layout_rm_int_ptx           = initialize_rm_layout(calcUnit)
            data_comp_rm_int_plot       = get_data_comp_rm_int_plot()

            figrmintPTX                 = plot(data_comp_rm_int_plot,layout_rm_int_ptx)

        elseif (bid == "sys-unit-ptx" || bid == "ext-display-mode" || bid == "display-mode" || bid == "mineral-naming-dropdown" || bid == "phase-order-store") &&
               @isdefined(Out_PTX) && !isempty(Out_PTX) && @isdefined(ph_names_ptx)
            data_plot_ptx, phase_list   = get_data_plot(display_mode,sysunit)
            data_extracted_plot_ptx, phase_list_ext   = get_extracted_data_plot(ext_display_mode,sysunit,mode,nRes,nCon,isentropic_mode)

            layout_ptx[:yaxis_title]    = "Phase fraction ["*sysunit*"%]"
            layout_extracted_ptx[:yaxis_title]        = "Extracted phase fraction ["*sysunit*"%]"
            figPTX                  = plot(data_plot_ptx,layout_ptx)
            figExtractedPTX         = plot(data_extracted_plot_ptx,layout_extracted_ptx)
            figrmPTX                = plot(data_comp_rm_plot,layout_rm_ptx)
            figrmintPTX             = plot(data_comp_rm_int_plot,layout_rm_int_ptx)
        else
            figPTX                  = plot(    Layout( height= 320 ))
            figExtractedPTX         = plot(    Layout( height= 320 ))
            figrmPTX                = plot(    Layout( height= 320 ))
            figrmintPTX             = plot(    Layout( height= 320 ))
        end

        configPTX   = PlotConfig(   toImageButtonOptions  = attr(     name     = "Download as svg",
                                    format   = "svg",
                                    filename =  "PTX_path_"*replace(title, " " => "_"),
                                    height   =  360,
                                    width    =  960,
                                    scale    =  2.0,       ).fields)
        configExtractedPTX   = PlotConfig(   toImageButtonOptions  = attr(     name     = "Download as svg",
                                    format   = "svg",
                                    filename =  "PTX_path_extracted_"*replace(title, " " => "_"),
                                    height   =  360,
                                    width    =  960,
                                    scale    =  2.0,       ).fields)
        configrmPTX   = PlotConfig( toImageButtonOptions  = attr(     name     = "Download as svg",
                                    format   = "svg",
                                    filename =  "PTX_path_removed_"*replace(title, " " => "_"),
                                    height   =  360,
                                    width    =  960,
                                    scale    =  2.0,       ).fields)
        configrmintPTX   = PlotConfig( toImageButtonOptions  = attr(     name     = "Download as svg",
                                    format   = "svg",
                                    filename =  "PTX_path_integrated_removed_"*replace(title, " " => "_"),
                                    height   =  360,
                                    width    =  960,
                                    scale    =  2.0,       ).fields)

        configPathIsoS   = PlotConfig(  toImageButtonOptions  = attr(     name     = "Download as svg",
                                    format   = "svg",
                                    filename =  "PTX_path_isentropic_"*replace(title, " " => "_"),
                                    height   =  640,
                                    width    =  640,
                                    scale    =  2.0,       ).fields)
        te_computed     = bid == "compute-path-button" && te_model == "true"
        compute_version = bid == "compute-path-button" ? (isnothing(computeVersion) ? 1 : computeVersion+1) : no_update()
        o18_computed    = bid == "compute-path-button" ? o18_ptx_available() : no_update()
        rad_computed    = bid == "compute-path-button" ? rad_ptx_available() : no_update()

        if isentropic_mode == true
            return entropy, figIsoSPath, configPathIsoS, figPTX, configPTX, figExtractedPTX, configExtractedPTX, figrmPTX, configrmPTX, figrmintPTX, configrmintPTX, phase_list, loading, te_computed, compute_version, o18_computed, rad_computed
        else
            return entropy, no_update(), no_update(), figPTX, configPTX, figExtractedPTX, configExtractedPTX, figrmPTX, configrmPTX, figrmintPTX, configrmintPTX, phase_list, loading, te_computed, compute_version, o18_computed, rad_computed
        end

    end


    # renders the "selected field across path" plot, either after a new path is
    # computed or when the user picks a different field -- both just re-sample
    # the already-computed Out_PTX, no recomputation needed
    callback!(
        app,
        Output("ptx-field-plot", "figure"),
        Output("ptx-field-plot", "config"),

        Input("ptx-compute-version-store",      "data"),
        Input("ptx-field-dropdown",             "value"),
        Input("fields-dropdown-o18-q-ptxf",     "value"),
        Input("fields-dropdown-o18-p1-ptxf",    "value"),
        Input("fields-dropdown-o18-p2-ptxf",    "value"),
        Input("te-type-ptxf",                   "value"),
        Input("te-name-ptxf",                   "value"),
        Input("te-formula-ptxf",                "value"),
        Input("te-norm-ptxf",                   "value"),

        prevent_initial_call = true,

    ) do _version, field, o18_q, o18_p1, o18_p2, te_type, te_name, te_formula, te_norm

        global Out_PTX

        fieldname = te_main_fieldname(o18_main_fieldname(field, o18_q, o18_p1, o18_p2), te_type, te_name, te_formula, te_norm)

        if @isdefined(Out_PTX) && !isempty(Out_PTX)
            ytitle       = ptx_field_label(fieldname)
            layout_field = initialize_field_layout(ytitle, ytitle)
            missing_msg  = is_te_field(fieldname)  && !te_ptx_available()  ? "Trace-element model not computed for this path" :
                           is_o18_field(fieldname) && !o18_ptx_available() ? "δ18O not computed for this path" : ""
            if isempty(missing_msg)
                fig      = plot(get_ptx_field_plot(fieldname), layout_field)
            else
                layout_field[:annotations] = [attr(text = missing_msg, xref = "paper", yref = "paper", x = 0.5, y = 0.5, showarrow = false, font = attr(size = 14, color = "grey"))]
                fig      = plot(GenericTrace[], layout_field)
            end
        else
            fig          = plot( Layout( height= 360 ))
        end

        config = PlotConfig(    toImageButtonOptions  = attr(     name     = "Download as svg",
                                    format   = "svg",
                                    filename =  "PTX_path_field_"*ptx_field_filename(fieldname),
                                    height   =  360,
                                    width    =  960,
                                    scale    =  2.0,       ).fields)

        return fig, config
    end

    callback!(
        app,
        Output("show-o18-ptxf-id",      "style"),
        Output("show-te-ptxf-id",       "style"),
        Input("ptx-field-dropdown",     "value"),
        prevent_initial_call = false,
    ) do field
        vis(b) = Dict("display" => b ? "block" : "none")
        return vis(field == "o18"), vis(field == "te")
    end

    callback!(
        app,
        Output("o18-p1-row-ptxf",               "style"),
        Output("o18-p2-row-ptxf",               "style"),
        Input("fields-dropdown-o18-q-ptxf",     "value"),
        prevent_initial_call = false,
    ) do q
        return o18_phase_rows_style(q)
    end

    callback!(
        app,
        Output("te-name-row-ptxf",      "style"),
        Output("te-formula-row-ptxf",   "style"),
        Output("te-name-ptxf",          "options"),
        Output("te-name-ptxf",          "value"),
        Input("te-type-ptxf",           "value"),
        prevent_initial_call = false,
    ) do type
        return te_selector_state(type)
    end

    callback!(
        app,
        Output("te-phases-ptxf",                "children"),
        Output("te-type-ptxf",                  "options"),
        Output("te-type-ptxf",                  "value"),
        Output("fields-dropdown-o18-p1-ptxf",   "options"),
        Output("fields-dropdown-o18-p2-ptxf",   "options"),
        Output("fields-dropdown-o18-p1-ptxf",   "value"),
        Output("fields-dropdown-o18-p2-ptxf",   "value"),
        Input("ptx-compute-version-store",      "data"),
        Input("mineral-naming-dropdown",        "value"),
        State("te-type-ptxf",                   "value"),
        State("fields-dropdown-o18-p1-ptxf",    "value"),
        State("fields-dropdown-o18-p2-ptxf",    "value"),
        prevent_initial_call = true,
    ) do _version, warr_naming, type, p1, p2
        global use_warr_names
        use_warr_names[1] = (warr_naming == "warr")

        opts     = te_type_options_ptx()
        vals     = [o.value for o in opts]
        type_val = type in vals ? type : "te"

        o18_opts = o18_phase_options_ptx()
        names    = [o["value"] for o in o18_opts]
        d1, d2   = o18_default_phases_ptx()
        keep(v, d) = v in names ? v : d

        return te_phase_list_ptx(), opts, type_val, o18_opts, o18_opts, keep(p1, d1), keep(p2, d2)
    end


    # callback to display ca-orthopyroxene limiter
    callback!(
        app,
        Output("switch-opx-id-ptx", "style"),
        Output("dataset-ptx-display-id", "style"),
        Input("database-dropdown-ptx", "value"),

        prevent_initial_call = true,
    ) do value
        # global db
        if value == "ig"
            style  = Dict("display" => "none")
        elseif value == "alk"
            style  = Dict("display" => "block")  
        else 
            style  = Dict("display" => "none")
        end

        if value == "sb11" || value == "sb21" || value == "sb24" || value == "rMELTS" || value == "pMELTS" || value == "po"
            style_dataset = Dict("display" => "none")
        else
            style_dataset = Dict("display" => "block")
        end

        return style, style_dataset
    end


    # callback to display clinopyroxene choice for the metabasite database
    callback!(
        app,
        Output("switch-cpx-id-ptx",     "style"),
        Input("database-dropdown-ptx",  "value"),

        prevent_initial_call = true,
    ) do value

        if value == "mb" || value == "mbe"
            style  = Dict("display" => "block")
        else 
            style  = Dict("display" => "none")
        end
        return style
    end

    callback!(
        app,
        Output("ptx-watsat-display-id", "style"),
        Input("ptx-watsat-dropdown",    "value"),

        prevent_initial_call = true,
    ) do value
        if value == "true"
            style = Dict("display" => "block")
        else
            style = Dict("display" => "none")
        end
        return style
    end

    callback!(
        app,
        Output("show-residual-id",      "style"),
        Input("mode-dropdown-ptx",      "value"),

        prevent_initial_call = true,
    ) do value

        if value == "fc"
            style  = Dict("display" => "block")
        else 
            style  = Dict("display" => "none")
        end
        return style
    end

    callback!(
        app,
        Output("show-connectivity-id",      "style"),
        Output("show-residual-threshold-id","style"),
        Input("mode-dropdown-ptx",          "value"),

        prevent_initial_call = true,
    ) do value

        if value == "fm"
            style  = Dict("display" => "block")
        else
            style  = Dict("display" => "none")
        end
        return style, style
    end

    # residual threshold must never exceed the connectivity threshold: clamp
    # it down whenever either field changes and the constraint is violated
    callback!(
        app,
        Output("residual-threshold-id", "value"),
        Input("residual-threshold-id",  "value"),
        Input("connectivity-id",        "value"),

        prevent_initial_call = true,
    ) do nConRes, nCon
        if !isnothing(nConRes) && !isnothing(nCon) && nConRes > nCon
            return nCon
        end
        return no_update()
    end

    # "Cumulate/Connectivity unit" (calc-unit-ptx) only affects the fm nCon /
    # fc nRes melt-solid mixing basis, so only show it for those two modes
    callback!(
        app,
        Output("show-calc-unit-id",     "style"),
        Input("mode-dropdown-ptx",      "value"),

        prevent_initial_call = true,
    ) do value

        if value == "fm" || value == "fc"
            style  = Dict("display" => "block")
        else
            style  = Dict("display" => "none")
        end
        return style
    end

    # keep the connectivity/residual threshold labels in sync with the chosen
    # calculation unit, since nCon/nConRes/nRes are interpreted in that same unit
    callback!(
        app,
        Output("connectivity-label-id",         "children"),
        Output("residual-threshold-label-id",   "children"),
        Output("residual-label-id",             "children"),
        Input("calc-unit-ptx",                  "value"),

        prevent_initial_call = true,
    ) do calc_unit
        return "Connectivity threshold [$(calc_unit)%]", "Residual Threshold [$(calc_unit)%]", "Residual rock fraction [$(calc_unit)%]"
    end

    callback!(
        app,
        Output("show-isentropic-id",        "style"),
        Output("isentropic-dropdown-ptx",   "value"),
        Output("show-fracphases-id",        "style"),
        
        Input("mode-dropdown-ptx",          "value"),
        State("isentropic-dropdown-ptx",    "value"),

        prevent_initial_call = true,
    ) do value, isentropic_value

        if value == "fc" || value == "eq" || value == "fm"
            style  = Dict("display" => "block")
        else 
            style               = Dict("display" => "none")
            isentropic_value    = false
        end

        if value == "fc"
            style2  = Dict("display" => "block")
        else 
            style2  = Dict("display" => "none")
        end

        return style, isentropic_value, style2
    end



    callback!(
        app,
        # Output("show-pathdef-id",           "style"),
        Output("show-isopathdef-id",        "style"),

        Output("show-pathpreview-id",       "style"),
        Output("show-isopathpreview-id",    "style"),

        Input("isentropic-dropdown-ptx",    "value"),

        prevent_initial_call = true,
    ) do value

        if value == true
            style  = Dict("display" => "none")
            style2  = Dict("display" => "block")
        else 
            style  = Dict("display" => "block")
            style2  = Dict("display" => "none")
        end
        return #=style, =#style2, style, style2
    end

    # callback function to display to right set of variables as function of the diagram type
    callback!(
        app,
        Output("buffer-1-id-ptx",               "style"),
        Output("variable-buffer-display-id",    "style"),
        Output("variable-buffer-ptx-id",        "value"),

        Input("buffer-dropdown-ptx", "value"),

        prevent_initial_call = true,
    ) do value

        if value != "none"
            b1              = Dict("display" => "block")
            buffer_display  = Dict("display" => "block")
            var_buff        = false
        else
            b1              = Dict("display" => "none")
            buffer_display  = Dict("display" => "none")
            var_buff        = false
        end

        return b1, buffer_display, var_buff
    end



    callback!(
        app,
        Output("table-bulk-rock-ptx","data"),
        Output("test-dropdown-ptx","options"),
        Output("test-dropdown-ptx","value"),
        Output("database-caption-ptx","value"),
        Output("phase-selection-PTX","options"),
        Output("phase-selection-PTX","value"),
        Output("pure-phase-selection-PTX","options"),
        Output("pure-phase-selection-PTX","value"),
        Output("adv-phase-dropdown-ptx","options"),

        Output("dataset-dropdown-ptx","options"),
        Output("dataset-dropdown-ptx","value"),
        Output("display-o-liquidus-textarea", "value"),
        Output("o-liquidus-failed",           "is_open"),
        Output("o-liquidus-failed",           "children"),
        Output("preset-dropdown-ptx-container", "style"),
        Output("preset-dropdown-ptx",           "value"),

        Input("select-bulk-unit-ptx","value"),

        Input("test-dropdown-ptx","value"),
        Input("database-dropdown-ptx","value"),
        Input("output-data-uploadn-ptx", "is_open"),        # this listens for changes and updated the list
        Input("get-o-liquidus-button",   "n_clicks"),
        Input("mineral-naming-dropdown", "value"),
        Input("preset-dropdown-ptx",     "value"),

        State("table-bulk-rock-ptx","data"),
        State("phase-selection-PTX","value"),
        State("pure-phase-selection-PTX","value"),

        State("display-liquidus-textarea", "value"),
        State("buffer-dropdown-ptx",        "value"),
        State("buffer-1-mul-id-ptx",        "value"),
        State("solidus-pressure-val-id",    "value"),
        State("dataset-dropdown-ptx",       "value"),
        State("solver-dropdown-ptx",        "value"),
        State("optimizer-dropdown-ptx",     "value"),
        State("verbose-dropdown-ptx",       "value"),
        State("mb-cpx-switch-ptx",          "value"),
        State("limit-ca-opx-id-ptx",        "value"),
        State("ca-opx-val-id-ptx",          "value"),

        prevent_initial_call = false,
    ) do sys_unit,
        test, dtb, update, _o_liq_clicks, warr_naming, preset_ptx, tb_data, current_ss_selection, current_pp_selection,
        Tliq_txt, bufferType, bufferN, pressure_val, dataset, solver, optimizer, verbose, cpx, limOpx, limOpxVal

        global use_warr_names
        use_warr_names[1] = (warr_naming == "warr")

        bid = pushed_button( callback_context() )

        if bid == "get-o-liquidus-button"
            no_upd = no_update()
            fail(msg) = no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_update(), true, msg, no_upd, no_upd

            Tliq = tryparse(Float64, string(Tliq_txt))
            if isnothing(Tliq)
                return fail("Compute the liquidus temperature first (Find liquidus)")
            elseif bufferType == "none"
                return fail("Select a buffer in the configuration panel first")
            end

            pressure = to_kbar_pressure(Float64(pressure_val))
            bufferN_f = Float64(bufferN)
            bulk_ini, _, oxi = get_bulkrock_prop(tb_data, tb_data)

            mbCpx, limitCaOpx, CaOpxLim, sol = get_init_param(dtb, solver, cpx, limOpx, limOpxVal)

            GC.gc()
            gv, z_b, DB, splx_data = init_MAGEMin( dtb;
                                                    verbose     = verbose,
                                                    dataset     = dataset,
                                                    mbCpx       = mbCpx,
                                                    limitCaOpx  = limitCaOpx,
                                                    CaOpxLim    = CaOpxLim,
                                                    buffer      = bufferType,
                                                    solver      = sol,
                                                    optimizer   = get_optimizer(dtb, optimizer, sol) )

            sys_in = sys_unit == 1 ? "mol" : "wt"
            gv     = define_bulk_rock(gv, bulk_ini, oxi, sys_in, dtb)

            rm_list = remove_phases(string_vec_diff_ss(current_ss_selection, dtb), dtb)

            out = deepcopy( point_wise_minimization(pressure, Tliq, gv, z_b, DB, splx_data, sys_in;
                                                     buffer_n=bufferN_f, rm_list=rm_list, name_solvus=true) )

            LibMAGEMin.FreeDatabases(gv, DB, z_b, pointer_from_objref(splx_data))

            if !(bufferType in out.ph)
                return fail("Buffer '$(bufferType)' is not part of the stable assemblage — fO2 was not fixed at the liquidus")
            end

            o_idx = findfirst(==("O"), out.oxides)
            if isnothing(o_idx)
                return fail("No 'O' oxide in the current chemical system")
            end

            dataout = copy(tb_data)
            row_idx = findfirst(r -> r[:oxide] == "O", dataout)
            if isnothing(row_idx)
                return fail("No 'O' oxide row in the current bulk-rock table")
            end

            ph_comp(i) = sys_unit == 1 ? (i <= out.n_SS ? out.SS_vec[i].Comp    : out.PP_vec[i-out.n_SS].Comp) :
                                         (i <= out.n_SS ? out.SS_vec[i].Comp_wt : out.PP_vec[i-out.n_SS].Comp_wt)
            ph_f       = sys_unit == 1 ? out.ph_frac : out.ph_frac_wt
            bulk_eff   = sum(ph_f[i] .* ph_comp(i) for i in findall(out.ph .!= bufferType))
            ratio_O    = bulk_eff[o_idx] / (sum(bulk_eff) - bulk_eff[o_idx])
            tb_val(r)  = r[:fraction] isa String ? parse(Float64, r[:fraction]) : Float64(r[:fraction])
            new_O_val  = round(ratio_O * sum(tb_val(r) for r in dataout if r[:oxide] != "O"), digits=6)
            dataout[row_idx] = Dict(:oxide => "O", :fraction => new_O_val)

            return dataout, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, no_upd, string(new_O_val), false, no_update(), no_upd, no_upd
        end

        # catching up some special cases
        if test > length(db[(db.db .== dtb), :].test) - 1 
            t = 0
        else
            t = test
        end

        if sys_unit == 1
            data        =   [Dict(  "oxide"     => db[(db.db .== dtb) .& (db.test .== t), :].oxide[1][i],
                                    "fraction"  => db[(db.db .== dtb) .& (db.test .== t), :].frac[1][i])
                                        for i=1:length(db[(db.db .== dtb) .& (db.test .== t), :].oxide[1]) ]
        elseif sys_unit == 2
            data        =   [Dict(  "oxide"         => db[(db.db .== dtb) .& (db.test .== t), :].oxide[1][i],
                                    "fraction"  => db[(db.db .== dtb) .& (db.test .== t), :].frac_wt[1][i])
                                        for i=1:length(db[(db.db .== dtb) .& (db.test .== t), :].oxide[1]) ]
        end


        db_list     = bulk_list_rows(db[(db.db .== dtb), :], :ptx)
        opts        =  [Dict(   "label" => db_list.title[i],
                                "value" => db_list.test[i]  )
                                    for i=1:length(db_list.test)]

        cap         = dba[(dba.acronym .== dtb) , :].database[1]      
        
        val         = t

        db_in       = retrieve_solution_phase_information(dtb)
        ss_fname_lu = Dict(s.ss_name => s.ss_fName for s in db_in.data_ss)

        # this is the phase selection part for the database when compute a diagram
        phase_selection_options = [Dict(    "label"     => " "*display_ph_name_tagged(i, ss_fname_lu),
                                            "value"     => i )
                                                for i in db_in.ss_name ]

        # this is the phase selection part for the database when compute a diagram
        pp_all  = db_in.data_pp
        pp_disp = setdiff(pp_all, AppData.hidden_pp)

        pure_phase_selection_options = [Dict(    "label"     => " "*display_ph_name(i),
                                                 "value"     => i )
                                                for i in pp_disp ]

        # phase picker for the advanced path-definition (per-phase extraction threshold) panel:
        # also list known solvus-daughter mineral names (e.g. fsp -> afs, pl) so a specific
        # daughter can be targeted directly -- picking the parent name still catches every
        # daughter that shows up along the path (see compute_new_PTXpath)
        adv_phase_options = []
        adv_seen          = Set{String}()
        for i in db_in.ss_name
            push!(adv_phase_options, Dict("label" => " "*display_ph_name_tagged(i, ss_fname_lu), "value" => i))
            push!(adv_seen, i)
            fam = get(AppData.dict_ss, i, nothing)
            isnothing(fam) && continue
            splits, splits_full = fam[2][1], fam[2][2]
            for (k, s) in enumerate(splits)
                (s == i || s in adv_seen) && continue
                push!(adv_phase_options, Dict("label" => "     ↳ "*display_ph_name(s)*" ("*splits_full[k]*")", "value" => s))
                push!(adv_seen, s)
            end
        end
        append!(adv_phase_options, [Dict("label" => " "*display_ph_name(i), "value" => i) for i in pp_disp ])

        # remember the (de)activated phases per database, so switching databases (or
        # reloading the page) restores the last selection made for that database
        cache = AppData.phase_selection_cache_ptx[1]

        preset_style = dtb == "all" ? Dict("display" => "block") : Dict("display" => "none")

        if bid == "database-dropdown-ptx" || bid == ""
            # bid == "" happens on initial load / page reload: restore from cache too,
            # instead of always falling back to "all phases"
            if haskey(cache, dtb)
                saved                       = cache[dtb]
                phase_selection_value       = intersect(saved["ss"], db_in.ss_name)
                pure_phase_selection_value  = intersect(saved["pp"], pp_disp)
                isempty(phase_selection_value)      && (phase_selection_value      = db_in.ss_name)
                isempty(pure_phase_selection_value) && (pure_phase_selection_value = pp_disp)
            else
                phase_selection_value       = db_in.ss_name
                pure_phase_selection_value  = pp_disp
            end
            preset_value_out = "none"
        elseif bid == "preset-dropdown-ptx"
            if isnothing(preset_ptx) || preset_ptx == "none"
                phase_selection_value       = db_in.ss_name
                pure_phase_selection_value  = pp_disp
            else
                phase_selection_value       = preset_ss_selection(preset_ptx, db_in.ss_name)
                pure_phase_selection_value  = preset_pp_selection(preset_ptx, pp_disp)
                isempty(pure_phase_selection_value) && (pure_phase_selection_value = pp_disp)
            end
            preset_value_out = no_update()
        else
            # unrelated trigger (e.g. test/bulk-unit change, upload): leave the current
            # phase selection untouched instead of resetting it to "all phases"
            phase_selection_value       = intersect(to_str_vec(current_ss_selection), db_in.ss_name)
            pure_phase_selection_value  = intersect(to_str_vec(current_pp_selection), pp_disp)
            isempty(phase_selection_value)      && (phase_selection_value      = db_in.ss_name)
            isempty(pure_phase_selection_value) && (pure_phase_selection_value = pp_disp)
            preset_value_out = no_update()
        end

        dataset_options = [Dict(    "label"     => "ds$(d)",
                                    "value"     => d )
                                for d in unique(db_in.dataset_opt) ]
        dataset_value    = keep_dataset(bid in ("database-dropdown-ptx", ""), dataset, db_in)

        return data, opts, val, cap, phase_selection_options, phase_selection_value, pure_phase_selection_options, pure_phase_selection_value, adv_phase_options, dataset_options, dataset_value, no_update(), no_update(), no_update(), preset_style, preset_value_out
    end

    callback!(
        app,
        Output("alert-bulk-oxide-coverage-ptx", "is_open"),
        Output("alert-bulk-oxide-coverage-ptx", "color"),
        Output("alert-bulk-oxide-coverage-ptx", "children"),

        Input("database-dropdown-ptx","value"),
        Input("phase-selection-PTX","value"),
        Input("pure-phase-selection-PTX","value"),
        Input("table-bulk-rock-ptx","data"),

        prevent_initial_call = false,
    ) do dtb, ss_selected, pp_selected, bulk_data
        dtb != "all" && return false, "success", ""
        color, msg = bulk_oxide_coverage_status(bulk_data, ss_selected, pp_selected)
        return true, color, msg
    end

    callback!(
        app,
        Output("alert-ds62-placeholder-ptx", "is_open"),
        Output("alert-ds62-placeholder-ptx", "children"),

        Input("database-dropdown-ptx","value"),
        Input("dataset-dropdown-ptx","value"),
        Input("phase-selection-PTX","value"),

        prevent_initial_call = false,
    ) do dtb, dataset, ss_selected
        return ds62_placeholder_alert(dtb, dataset, ss_selected)
    end

    # persist phase (de)selection into the per-database cache as soon as the user
    # (de)activates a phase, so a page reload can restore it (not only a database switch)
    callback!(
        app,
        Output("phase-selection-cache-store-ptx", "data"),
        Input("phase-selection-PTX","value"),
        Input("pure-phase-selection-PTX","value"),
        State("database-dropdown-ptx","value"),
        prevent_initial_call = true,
    ) do ss_val, pp_val, dtb
        AppData.phase_selection_cache_ptx[1][dtb] = Dict("ss" => to_str_vec(ss_val), "pp" => to_str_vec(pp_val))
        return no_update()
    end



    callback!(
        app,
        Output("table-2-bulk-rock-ptx","data"),
        Output("test-2-dropdown-ptx","options"),
        Output("test-2-dropdown-ptx","value"),

        Input("select-bulk-unit-ptx","value"),

        Input("test-2-dropdown-ptx","value"),
        Input("database-dropdown-ptx","value"),
        Input("output-data-uploadn-ptx", "is_open"),        # this listens for changes and updated the list

        State("table-2-bulk-rock-ptx","data"),

        prevent_initial_call=false, #needs to be load for the remove list
    ) do sys_unit, 
        test, dtb, update, 
        tb_data

        # catching up some special cases
        if test > length(db[(db.db .== dtb), :].test) - 1 
            t = 0
        else
            t = test
        end

        if (~isempty(db[(db.db .== dtb) .& (db.test .== t), :].frac2[1]))
            if sys_unit == 1
                data        =   [Dict(  "oxide"         => db[(db.db .== dtb) .& (db.test .== t), :].oxide[1][i],
                                        "fraction"  => db[(db.db .== dtb) .& (db.test .== t), :].frac2[1][i])
                                            for i=1:length(db[(db.db .== dtb) .& (db.test .== t), :].oxide[1]) ]
            elseif sys_unit == 2
                data        =   [Dict(  "oxide"         => db[(db.db .== dtb) .& (db.test .== t), :].oxide[1][i],
                                        "fraction"  => db[(db.db .== dtb) .& (db.test .== t), :].frac2_wt[1][i])
                                            for i=1:length(db[(db.db .== dtb) .& (db.test .== t), :].oxide[1]) ]
            end
        else
            if sys_unit == 1    
                data        =   [Dict(  "oxide"         => db[(db.db .== dtb) .& (db.test .== t), :].oxide[1][i],
                                        "fraction"  => db[(db.db .== dtb) .& (db.test .== t), :].frac[1][i])
                                            for i=1:length(db[(db.db .== dtb) .& (db.test .== t), :].oxide[1]) ]
            elseif sys_unit == 2
                data        =   [Dict(  "oxide"         => db[(db.db .== dtb) .& (db.test .== t), :].oxide[1][i],
                                        "fraction"  => db[(db.db .== dtb) .& (db.test .== t), :].frac_wt[1][i])
                                            for i=1:length(db[(db.db .== dtb) .& (db.test .== t), :].oxide[1]) ]
            end
        end

        db_list     = bulk_list_rows(db[(db.db .== dtb), :], :ptx)
        opts        =  [Dict(   "label" => db_list.title[i],
                                "value" => db_list.test[i]  )
                                    for i=1:length(db_list.test)]

        # cap         = dba[(dba.acronym .== dtb) , :].database[1]      
        
        val         = t
        return data, opts, val                  
    end

    callback!(app,
        Output("collapse-disp-opt", "is_open"),
        [Input("button-disp-opt", "n_clicks")],
        [State("collapse-disp-opt", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
        
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open
    end

    callback!(
        app,
        Output("phase-order-canvas", "is_open"),
        Input("button-phase-order-ptx", "n_clicks"),
        State("phase-order-canvas", "is_open"),

        prevent_initial_call=true,
    ) do n1, is_open
        return n1 > 0 ? is_open == 0 : is_open
    end;

    callback!(app,
        Output("collapse-path-opt", "is_open"),
        [Input("button-path-opt", "n_clicks")],
        [State("collapse-path-opt", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
        
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open    
    end

    callback!(app,
        Output("collapse-pathdef", "is_open"),
        [Input("button-pathdef", "n_clicks")],
        [State("collapse-pathdef", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
        
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open    
    end

    callback!(app,
        Output("collapse-path", "is_open"),
        [Input("button-path", "n_clicks")],
        [State("collapse-path", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
        
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open    
    end

    callback!(app,
        Output("collapse-path-preview", "is_open"),
        [Input("button-path-preview", "n_clicks")],
        [State("collapse-path-preview", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
            
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open    
    end

    callback!(app,
        Output("collapse-config", "is_open"),
        [Input("button-config", "n_clicks")],
        [State("collapse-config", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
            
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open    
    end

    callback!(app,
        Output("collapse-bulk-ptx", "is_open"),
        [Input("button-bulk-ptx", "n_clicks")],
        [State("collapse-bulk-ptx", "is_open")],

        prevent_initial_call = true, ) do  n, is_open

        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open
    end

    callback!(app,
        Output("collapse-classification-diagram-options-ptx", "is_open"),
        [Input("button-classification-diagram-options-ptx", "n_clicks")],
        [State("collapse-classification-diagram-options-ptx", "is_open")],

        prevent_initial_call = true, ) do  n, is_open

        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open
    end

    # show the Classification diagram options panel only while that sub-tab is active
    callback!(app,
        Output("classification-diagram-options-container-ptx", "style"),
        Input("ptx-main-tabs", "active_tab"),
        prevent_initial_call = true,
    ) do active_tab
        if active_tab == "classification-diagrams-tab"
            return Dict("display" => "block")
        else
            return Dict("display" => "none")
        end
    end

    callback!(
        """
        function(active_tab) {
            if (active_tab === "classification-diagrams-tab") {
                setTimeout(function() {
                    ["TAS-plot", "TAS-pluto-plot", "AFM-plot"].forEach(function(id) {
                        var gd = document.getElementById(id);
                        if (gd && gd.data) {
                            Plotly.Plots.resize(gd);
                        }
                    });
                }, 50);
            }
            return "";
        }
        """,
        app,
        Output("classification-diagram-resize-trigger", "children"),
        Input("ptx-main-tabs", "active_tab"),
        prevent_initial_call = true,
    )


    # open/close Curve interpretation box
    callback!(app,
        Output("collapse-phase-selection-PTX", "is_open"),
        [Input("button-phase-selection-PTX", "n_clicks")],
        [State("collapse-phase-selection-PTX", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
        
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open 
            
    end

    # open/close Curve interpretation box
    callback!(app,
        Output("collapse-pure-phase-selection-PTX", "is_open"),
        [Input("button-pure-phase-selection-PTX", "n_clicks")],
        [State("collapse-pure-phase-selection-PTX", "is_open")],

        prevent_initial_call = true, ) do  n, is_open
        
        if isnothing(n); n=0 end

        if n>0
            if is_open==1
                is_open = 0
            elseif is_open==0
                is_open = 1
            end
        end
        return is_open 
            
    end



    callback!(app,
        Output("ptx-table",                 "data"      ),
        Output("ptx-table",                 "columns"   ),
        Output("table-2-id-ptx",            "style"     ),
        Output("test-2-id-ptx",             "style"     ),
        Output("variable-buffer-display-id2","style"     ),
        Output("pressure-unit-prev-ptx",    "children"  ),
        Output("draw-path-export-success",  "is_open"   ),
        Output("draw-path-export-failed",   "is_open"   ),
        Output("ptx-table-adv",             "data"      ),
        Output("ptx-table-adv",             "columns"   ),
        Output("upload-path-ptx-success",   "is_open"   ),
        Output("upload-path-ptx-failed",    "is_open"   ),
        Output("upload-path-ptx-failed",    "children"  ),

        Input("assimilation-dropdown-ptx",  "value"     ),
        Input("add-row-button",             "n_clicks"  ),
        Input("variable-buffer-ptx-id",     "value"     ),
        Input("isentropic-dropdown-ptx",     "value"    ),
        Input("pressure-unit-dropdown",     "value"     ),
        Input("draw-path-export-button",    "n_clicks"  ),
        Input("calc-unit-ptx",              "value"     ),
        Input("ptx-table-adv",              "data"      ),
        Input("phase-threshold-store-ptx",  "data"      ),
        Input("mineral-naming-dropdown",    "value"     ),
        Input("upload-path-ptx",            "contents"  ),

        State("assimilation-dropdown-ptx",  "value"     ),
        State("ptx-table",                  "data"      ),
        State("ptx-table",                  "columns"   ),
        State("pressure-unit-prev-ptx",     "children"  ),
        State("upload-path-ptx",            "filename"  ),

        prevent_initial_call = true,

        ) do value, n_clicks, var_buffer, isentropic_value, pressure_unit, _export_clicks, calc_unit, adv_data, thresh_store, warr_naming, path_contents,
                assim, data, colout, pressure_unit_prev, path_filename

        global use_warr_names
        use_warr_names[1]      = (warr_naming == "warr")
        bid                     = pushed_button( callback_context() )    # get which button has been pushed
        upload_success          = false
        upload_failed           = false
        upload_failed_msg       = ""

        if bid == "pressure-unit-dropdown"
            global use_GPa
            was_gpa    = (pressure_unit_prev == "gpa")
            use_GPa[1] = (pressure_unit == "gpa")

            dataout    = copy(data)
            colsout    = copy(colout)

            if was_gpa != use_GPa[1]
                factor = use_GPa[1] ? (1.0/10.0) : 10.0
                for row in dataout
                    row[Symbol("col-1")] = round(row[Symbol("col-1")] * factor, digits=10)
                end
            end

            colsout[1][:name] = "P [$(pressure_unit_label())]"

            return dataout, colsout, no_update(), no_update(), no_update(), pressure_unit, no_update(), no_update(), dataout, colsout, no_update(), no_update(), no_update()
        end

        # "ptx-table-adv" is a full mirror of this table (Advanced path definition
        # panel), so a change originating there simply becomes the new starting
        # point for this table's own data, going through the exact same
        # column/backfill pipeline below as every other trigger. A dropped path
        # CSV works the same way: on success it becomes the new starting data
        # (col-3/col-4 backfilled with 0.0 by parse_path_csv when the file
        # doesn't provide them), then the usual column-visibility logic below
        # decides which of those columns are actually shown for the current
        # assim/var_buffer/isentropic mode.
        if bid == "upload-path-ptx" && !(path_contents isa Nothing)
            status, msg, rows = parse_path_csv(path_contents, path_filename,
                                                Dict("P"=>"col-1", "T"=>"col-2", "ASSIM"=>"col-3", "BUFFER"=>"col-4"),
                                                ["col-1", "col-2"], ["col-3", "col-4"])
            if status == 1
                dataout        = rows
                upload_success = true
            else
                dataout           = copy(data)
                upload_failed     = true
                upload_failed_msg = msg
            end
        else
            dataout = bid == "ptx-table-adv" ? copy(adv_data) : copy(data)
        end
        if value == "true"
            table2  = Dict("display" => "block")  
            test2   = Dict("display" => "block")  
        else
            table2  = Dict("display" => "none") 
            test2   = Dict("display" => "none") 
        end

        if assim == "true"
            # assimilation blends two raw bulk-rock compositions directly, before
            # any equilibrium phases (and therefore any volumes) exist -- "vol"
            # has no meaning here, so Add[%] always falls back to displaying/
            # behaving as "wt" or "mol" (matching compute_new_PTXpath's own
            # `calcUnit == "wt"` checks around the assimilation blend, which
            # likewise treat anything other than "wt" as mol-basis)
            add_unit_label = calc_unit == "wt" ? "wt" : "mol"
            if isentropic_value == false
                if var_buffer == false
                    colout = [  Dict("name" => "P [$(pressure_unit_label())]",  "id"    => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "T [°C]",    "id"    => "col-2", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "Add [$(add_unit_label)%]", "id"   => "col-3", "deletable" => false, "renamable" => false, "type" => "numeric")]

                    if n_clicks > 0 && bid == "add-row-button"
                        add = Dict(Symbol("col-1") => display_pressure(7.5), Symbol("col-2") => 1000.0, Symbol("col-3") => 0.0)
                        push!(dataout,add)
                    end
                elseif var_buffer == true
                    colout = [  Dict("name" => "P [$(pressure_unit_label())]",  "id"        => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "T [°C]",    "id"        => "col-2", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "Add [$(add_unit_label)%]", "id"       => "col-3", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "Buffer",     "id"       => "col-4", "deletable" => false, "renamable" => false, "type" => "numeric")]

                    if n_clicks > 0 && bid == "add-row-button"
                        add = Dict(Symbol("col-1") => display_pressure(7.5), Symbol("col-2") => 1000.0, Symbol("col-3") => 0.0, Symbol("col-4") => 0.0)
                        push!(dataout,add)
                    end
                end
            else
                colout = [  Dict("name" => "P [$(pressure_unit_label())]",  "id"    => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                            Dict("name" => "Add [$(add_unit_label)%]", "id"   => "col-3", "deletable" => false, "renamable" => false, "type" => "numeric")]

                if n_clicks > 0 && bid == "add-row-button"
                    add = Dict(Symbol("col-1") => display_pressure(7.5), Symbol("col-3") => 0.0)
                    push!(dataout,add)
                end
            end

        else
            if isentropic_value == false
                if var_buffer == false
                    colout = [  Dict("name" => "P [$(pressure_unit_label())]",  "id"   => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "T [°C]",    "id"   => "col-2", "deletable" => false, "renamable" => false, "type" => "numeric")]

                    if n_clicks > 0 && bid == "add-row-button"
                        add = Dict(Symbol("col-1") => display_pressure(7.5), Symbol("col-2") => 1000.0)
                        push!(dataout,add)
                    end
                elseif var_buffer == true
                    colout = [  Dict("name" => "P [$(pressure_unit_label())]",  "id"        => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "T [°C]",    "id"        => "col-2", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                Dict("name" => "Buffer",    "id"        => "col-4", "deletable" => false, "renamable" => false, "type" => "numeric")]

                    if n_clicks > 0 && bid == "add-row-button"
                        add = Dict(Symbol("col-1") => display_pressure(7.5), Symbol("col-2") => 1000.0, Symbol("col-4") => 0.0)
                        push!(dataout,add)
                    end
                end
            else
                colout = [  Dict("name" => "P [$(pressure_unit_label())]",  "id"   => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric")
                            ]
                if n_clicks > 0 && bid == "add-row-button"
                    add = Dict(Symbol("col-1") => display_pressure(7.5))
                    push!(dataout,add)
                end
            end

        end

        # per-phase extraction threshold columns (Advanced path definition panel),
        # appended on top of the base P/T/Add/Buffer columns computed above -- label
        # is re-derived from e[:phase] (rather than trusting the stored e[:label])
        # so it reflects the current legacy/Warr 2021 naming setting
        colout = vcat(colout, [ Dict("name" => "$(display_ph_name(e[:phase])) [$(e[:unit])%]", "id" => e[:col_id], "deletable" => false, "renamable" => false, "type" => "numeric") for e in thresh_store ])

        export_success = false
        export_failed  = false
        if bid == "draw-path-export-button"
            if @isdefined(draw_path_ids) && !isempty(draw_path_ids)
                col_ids = Set(c["id"] for c in colout)
                dataout = Dict{Symbol,Any}[]
                for id in draw_path_ids
                    row = Dict{Symbol,Any}(Symbol("col-1") => display_pressure(Out_XY[id].P_kbar))
                    "col-2" in col_ids && (row[Symbol("col-2")] = Out_XY[id].T_C)
                    "col-3" in col_ids && (row[Symbol("col-3")] = 0.0)
                    "col-4" in col_ids && (row[Symbol("col-4")] = 0.0)
                    push!(dataout, row)
                end
                export_success = true
            else
                export_failed = true
            end
        end

        # drop stale threshold keys left over from a removed column -- column
        # ids get reused (col-thresh-$(length(store)+1)), so without this a
        # freshly re-added column could inherit a leftover value from whatever
        # was previously removed instead of its own configured default
        valid_thresh_keys = Set(Symbol(e[:col_id]) for e in thresh_store)
        for row in dataout
            for key in collect(keys(row))
                if startswith(string(key), "col-thresh-") && !(key in valid_thresh_keys)
                    delete!(row, key)
                end
            end
        end

        # ensure every row carries every currently-configured threshold key (a
        # freshly added column, or a freshly added/imported row, only gets its
        # stored default; existing values elsewhere are left untouched)
        for entry in thresh_store
            key = Symbol(entry[:col_id])
            for row in dataout
                haskey(row, key) || (row[key] = entry[:default])
            end
        end

        if var_buffer == false
            var_buff_disp = Dict("display" => "block")
        else
            var_buff_disp = Dict("display" => "none")
        end

        return dataout, colout, table2, test2, var_buff_disp, no_update(), export_success, export_failed, dataout, colout, upload_success, upload_failed, upload_failed_msg
    end

    # Show/hide TE section + enable/disable TE tab based on tepm dropdown
    callback!(
        app,
        Output("tepm-section-ptx",      "style"),
        Output("te-tab-ptx",            "disabled"),
        Output("te-export-buttons-ptx", "style"),
        Output("tepm-options-ptx",      "style"),
        Input("tepm-dropdown-ptx",      "value"),
        prevent_initial_call = true,
    ) do tepm
        if tepm == "true"
            return Dict("display" => "block"), false, Dict("display" => "block"), Dict("display" => "block")
        else
            return Dict("display" => "none"), true, Dict("display" => "none"), Dict("display" => "none")
        end
    end

    # Show/hide assimilant TE section based on assimilation dropdown
    callback!(
        app,
        Output("collapse-assim-te-ptx", "is_open"),
        Input("assimilation-dropdown-ptx", "value"),
        prevent_initial_call = true,
    ) do assim
        return assim == "true" ? 1 : 0
    end

    # Toggle TE section
    callback!(
        app,
        Output("collapse-te-ptx",      "is_open"),
        [Input("button-te-ptx",        "n_clicks")],
        [State("collapse-te-ptx",      "is_open")],
        prevent_initial_call = true,
    ) do n, is_open
        if isnothing(n); n = 0 end
        if n > 0
            if is_open == 1
                is_open = 0
            elseif is_open == 0
                is_open = 1
            end
        end
        return is_open
    end

    # Parse and store uploaded TE bulk composition file for PTX paths
    callback!(
        app,
        Output("output-te-uploadn-ptx",         "is_open"),
        Output("output-te-uploadn-ptx-failed",  "is_open"),
        Input("upload-te-ptx",                  "contents"),
        State("upload-te-ptx",                  "filename"),
        State("kds-dropdown-ptx",               "value"),
        prevent_initial_call=true,
    ) do contents, filename, kdsDB
        if !(contents isa Nothing)
            status = parse_bulk_te(contents, filename, kdsDB)
            if status == 1
                return "success", nothing
            else
                return nothing, "failed"
            end
        end
    end

    # Update initial TE bulk table and dropdown options when preset changes or file is uploaded
    callback!(
        app,
        Output("table-te-rock-ptx",    "data"   ),
        Output("test-te-dropdown-ptx", "options"),
        Output("test-te-dropdown-ptx", "value"  ),
        Input("test-te-dropdown-ptx",  "value"  ),
        Input("output-te-uploadn-ptx", "is_open"),
        prevent_initial_call = true,
    ) do test_id, _
        if test_id > size(dbte, 1) - 1
            test_id = 0
        end
        data = [Dict("elements" => dbte.elements[test_id+1][i],
                     "μg_g"     => dbte.μg_g[test_id+1][i])
                for i = 1:length(dbte.elements[test_id+1])]
        opts = [Dict("label" => dbte.title[i], "value" => dbte.test[i])
                for i = 1:size(dbte, 1)]
        return data, opts, test_id
    end

    # Update assimilant TE bulk table and dropdown options when preset changes or file is uploaded
    callback!(
        app,
        Output("table-te-2-rock-ptx",      "data"   ),
        Output("test-te-2-dropdown-ptx",   "options"),
        Output("test-te-2-dropdown-ptx",   "value"  ),
        Input("test-te-2-dropdown-ptx",    "value"  ),
        Input("output-te-uploadn-ptx",     "is_open"),
        prevent_initial_call = true,
    ) do test_id, _
        if test_id > size(dbte, 1) - 1
            test_id = 0
        end
        data = [Dict("elements" => dbte.elements[test_id+1][i],
                     "μg_g"     => dbte.μg_g2[test_id+1][i])
                for i = 1:length(dbte.elements[test_id+1])]
        opts = [Dict("label" => dbte.title[i], "value" => dbte.test[i])
                for i = 1:size(dbte, 1)]
        return data, opts, test_id
    end

    # Extract step from PT path click or reset to 1 on new computation
    callback!(
        app,
        Output("te-ptx-step-id",       "value"   ),
        Input("te-ptx-computed-store", "data"    ),
        Input("pt-path-te-ptx",        "clickData"),
        prevent_initial_call = true,
    ) do _, click_data
        bid = pushed_button(callback_context())
        if bid == "te-ptx-computed-store"
            return 1
        end
        if isnothing(click_data)
            return 1
        end
        sp  = click_data[:points][][:text]
        tmp = match(r"#([0-9]+)#", sp)
        if tmp !== nothing
            return parse(Int64, tmp.captures[1])
        end
        return 1
    end

    # Update PT path plot + REE spectrum when step or display options change
    callback!(
        app,
        Output("pt-path-te-ptx",   "figure"  ),
        Output("pt-path-te-ptx",   "config"  ),
        Output("ree-spectrum-ptx",  "figure"  ),
        Output("ree-spectrum-ptx",  "config"  ),
        Output("te-ptx-step-info",  "children"),
        Input("te-ptx-step-id",         "value"),
        Input("normalization-te-ptx",   "value"),
        Input("show-spectrum-te-ptx",   "value"),
        prevent_initial_call = true,
    ) do step_id, norm, show_type

        empty_pt  = plot(GenericTrace[], Layout())
        empty_ree = plot(GenericTrace[], Layout())

        if !@isdefined(Out_TE_PTX) || isempty(Out_TE_PTX)
            return empty_pt, PlotConfig(), empty_ree, PlotConfig(), ""
        end

        step_id = clamp(Int(step_id), 1, length(Out_TE_PTX))

        # PT path figure
        data_pt, layout_pt = get_pt_path_te_plot(step_id)
        fig_pt   = plot(data_pt, layout_pt)
        config_pt = PlotConfig(displayModeBar = false)

        # REE spectrum figure
        layout_ree = get_layout_ree_ptx(norm, show_type)
        data_ree   = get_data_ree_plot_ptx(step_id, norm, show_type)
        fig_ree    = plot(data_ree, layout_ree)
        config_ree = PlotConfig(toImageButtonOptions = attr(
                        name = "Download as svg", format = "svg",
                        filename = "ptx_te_spectrum_step$(step_id)",
                        height = 280, width = 900, scale = 2.0).fields)

        out  = Out_PTX[step_id]
        info = "\n| Variable | Value | Unit |\n|---|---|---|\n"
        info *= "| P |" * string(round(display_pressure(out.P_kbar); digits=3)) * "| $(pressure_unit_label()) |\n"
        info *= "| T |" * string(round(out.T_C;   digits=3)) * "| °C |\n"

        return fig_pt, config_pt, fig_ree, config_ree, info
    end

    # Populate element + phase dropdowns when TE computation finishes
    callback!(
        app,
        Output("te-evol-element-ptx", "options"),
        Output("te-evol-element-ptx", "value"  ),
        Output("te-evol-phase-ptx",   "options"),
        Output("te-evol-phase-ptx",   "value"  ),
        Input("te-ptx-computed-store",   "data" ),
        Input("mineral-naming-dropdown", "value"),
        prevent_initial_call = true,
    ) do computed, warr_naming

        global use_warr_names
        use_warr_names[1] = (warr_naming == "warr")

        bid = pushed_button(callback_context())

        # helper: build phase options with display labels and legacy values
        function build_phase_opts()
            opts = [Dict("label" => "Cliq", "value" => "Cliq"),
                    Dict("label" => "Csol", "value" => "Csol")]
            if @isdefined(all_TE_ph_ptx)
                for ph in all_TE_ph_ptx
                    push!(opts, Dict("label" => display_ph_name(string(ph)), "value" => string(ph)))
                end
            end
            return opts
        end

        if bid == "mineral-naming-dropdown"
            if !@isdefined(Out_TE_PTX) || isempty(Out_TE_PTX)
                return no_update(), no_update(), no_update(), no_update()
            end
            return no_update(), no_update(), build_phase_opts(), no_update()
        end

        if !computed || !@isdefined(Out_TE_PTX) || isempty(Out_TE_PTX)
            return [], nothing, [], nothing
        end

        elem_opts = [Dict("label" => e, "value" => e) for e in Out_TE_PTX[1].elements]
        elem_val  = Out_TE_PTX[1].elements[1]
        phase_val = ["Cliq", "Csol"]

        return elem_opts, elem_val, build_phase_opts(), phase_val
    end

    # Render TE evolution plot when element or phase selection changes
    callback!(
        app,
        Output("te-evol-ptx", "figure"),
        Output("te-evol-ptx", "config"),
        Input("te-evol-element-ptx", "value"),
        Input("te-evol-phase-ptx",   "value"),
        prevent_initial_call = true,
    ) do element, phases
        empty_fig = plot(GenericTrace[], Layout())
        if !@isdefined(Out_TE_PTX) || isempty(Out_TE_PTX)
            return empty_fig, PlotConfig()
        end
        if isnothing(element) || isnothing(phases) || isempty(phases)
            return empty_fig, PlotConfig()
        end

        phases_vec = phases isa AbstractString ? [String(phases)] : [String(p) for p in phases]
        data_evol, layout_evol = get_te_evolution_plot(String(element), phases_vec)
        fig_evol  = plot(data_evol, layout_evol)
        config_evol = PlotConfig(toImageButtonOptions = attr(
                        name = "Download as svg", format = "svg",
                        filename = "ptx_te_evolution_$(element)",
                        height = 280, width = 900, scale = 2.0).fields)

        return fig_evol, config_evol
    end

    # Field builder: compute custom formula along PTX path
    callback!(
        app,
        Output("te-fieldbuilder-ptx", "figure"),
        Output("te-fieldbuilder-ptx", "config"),
        Input("te-fieldbuilder-button-ptx",  "n_clicks"),
        State("te-fieldbuilder-formula-ptx", "value"   ),
        State("te-fieldbuilder-norm-ptx",    "value"   ),
        prevent_initial_call = true,
    ) do _, varBuilder, norm
        empty_fig = plot(GenericTrace[], Layout())
        if !@isdefined(Out_TE_PTX) || isempty(Out_TE_PTX)
            return empty_fig, PlotConfig()
        end
        if isnothing(varBuilder) || strip(varBuilder) == ""
            return empty_fig, PlotConfig()
        end

        data_fb, layout_fb = get_te_fieldbuilder_plot(String(varBuilder), String(norm))
        fig_fb    = plot(data_fb, layout_fb)
        config_fb = PlotConfig(toImageButtonOptions = attr(
                        name = "Download as svg", format = "svg",
                        filename = "ptx_te_fieldbuilder",
                        height = 280, width = 900, scale = 2.0).fields)

        return fig_fb, config_fb
    end

    # Hide buffers unsupported by sb24
    callback!(
        app,
        Output("buffer-dropdown-ptx", "options"),
        Input("database-dropdown-ptx", "value" ),
        prevent_initial_call = true,
    ) do dtb

        all_opts = [
            (label = "no buffer", value = "none"   ),
            (label = "QFM",       value = "qfm"    ),
            (label = "MW",        value = "mw"     ),
            (label = "IW",        value = "iw"     ),
            (label = "QIF",       value = "qif"    ),
            (label = "CCO",       value = "cco"    ),
            (label = "HM",        value = "hm"     ),
            (label = "NNO",       value = "nno"    ),
            (label = "aH2O",      value = "aH2O"   ),
            (label = "aO2",       value = "aO2"    ),
            (label = "aFeO",      value = "aFeO"   ),
            (label = "aMgO",      value = "aMgO"   ),
            (label = "aAl2O3",    value = "aAl2O3" ),
            (label = "aTiO2",     value = "aTiO2"  ),
        ]

        hidden = ["cco", "nno", "aTiO2", "aH2O"]
        return dtb == "sb24" ? filter(o -> !(o.value in hidden), all_opts) : all_opts
    end

    register_svg_exports!(app, PTX_SVG_EXPORTS)
    register_svg_export!(app, "ree-spectrum-ptx", "PTX_TE_spectrum";
                          extra_states = [("te-ptx-step-id", "value"), ("normalization-te-ptx", "value")],
                          info_fn = (step_id, norm) -> get_ptx_spectrum_info(Int(step_id), norm))
    register_svg_export!(app, "te-evol-ptx", "PTX_TE_evolution"; info_fn = get_ptx_evolution_info)
    register_svg_export!(app, "o18-evol-ptx", "PTX_d18O_evolution")
    register_svg_export!(app, "rad-plot-ptx", "PTX_radiogenic_isotopes")

    callback!(
        app,
        Output("o18-options-ptx",       "style"),
        Output("o18-bulk-1-id-ptx",     "style"),
        Output("o18-bulk-2-id-ptx",     "style"),
        Input("o18-dropdown-ptx",       "value"),
        prevent_initial_call = false,
    ) do o18
        style = o18 == "true" ? Dict("display" => "block") : Dict("display" => "none")
        return style, style, style
    end

    callback!(
        app,
        Output("o18-tab-ptx",           "disabled"),
        Output("o18-evol-phase-ptx",    "options"),
        Output("o18-evol-phase-ptx",    "value"),
        Output("o18-step-ptx",          "max"),
        Input("o18-ptx-computed-store", "data"),
        Input("mineral-naming-dropdown","value"),
        State("o18-evol-phase-ptx",     "value"),
        prevent_initial_call = true,
    ) do computed, warr_naming, selected

        global use_warr_names
        use_warr_names[1] = (warr_naming == "warr")

        (computed == true && o18_ptx_available()) || return true, no_update(), no_update(), no_update()
        opts    = get_o18_ptx_phase_options()
        names   = [String(o.value) for o in opts]
        keep    = [String(s) for s in something(selected, String[]) if String(s) in names]
        isempty(keep) && (keep = ["sys", "ext_cum"])

        return false, opts, keep, length(Out_O18_PTX)
    end

    callback!(
        app,
        Output("o18-evol-ptx",          "figure"),
        Output("o18-evol-ptx",          "config"),
        Input("o18-evol-phase-ptx",     "value"),
        Input("o18-ptx-computed-store", "data"),
        Input("mineral-naming-dropdown","value"),
        prevent_initial_call = true,
    ) do keys, _computed, warr_naming

        global use_warr_names
        use_warr_names[1] = (warr_naming == "warr")

        o18_ptx_available() || return no_update(), no_update()
        config = PlotConfig(    toImageButtonOptions  = attr(   name     = "Download as svg",
                                                                format   = "svg",
                                                                filename = "PTX_d18O_evolution",
                                                                height   =  360,
                                                                width    =  900,
                                                                scale    =  2.0, ).fields)
        return get_o18_ptx_evolution_plot(keys), config
    end

    callback!(
        app,
        Output("o18-step-ptx",          "value"),
        Input("o18-evol-ptx",           "clickData"),
        prevent_initial_call = true,
    ) do click
        pts = isnothing(click) ? nothing : get(click, :points, nothing)
        (isnothing(pts) || isempty(pts)) && return no_update()
        x   = get(pts[1], :x, nothing)
        return x isa Real ? Int(round(x)) : no_update()
    end

    callback!(
        app,
        Output("o18-step-plot-ptx",     "figure"),
        Output("o18-step-info-ptx",     "children"),
        Input("o18-step-ptx",           "value"),
        Input("o18-ptx-computed-store", "data"),
        Input("mineral-naming-dropdown","value"),
        prevent_initial_call = true,
    ) do step, _computed, warr_naming

        global use_warr_names
        use_warr_names[1] = (warr_naming == "warr")

        o18_ptx_available() || return no_update(), no_update()
        k   = clamp(Int(something(step, 1)), 1, length(Out_O18_PTX))
        out = Out_PTX[k]
        dN, δe = O18_ext_PTX[k]
        head = "**Step $k**: P = $(round(display_pressure(out.P_kbar), digits = 3)) $(pressure_unit_label()), T = $(round(out.T_C, digits = 1)) °C\n"
        r    = o18_reset_before(k)
        ref  = r > 0 ? "the oxygen of the system replaced by the assimilant at step $(r)" : "the initial oxygen"
        ext  = dN > 0.0 && isfinite(δe) ? "\nextracted at this step: δ¹⁸O = $(round(δe, digits = 2)) ‰ ($(round(100 * dN, digits = 2)) % of $(ref))\n" : ""
        return get_o18_point_plot(Out_O18_PTX[k]), head * get_o18_point_info(Out_O18_PTX[k]) * ext
    end

    callback!(
        app,
        Output("data-o18-csv-ptx-save",     "is_open"),
        Output("data-o18-csv-ptx-failed",   "is_open"),
        Input("save-o18-csv-ptx-button",    "n_clicks"),
        State("Filename-o18-ptx-id",        "value"),
        State("database-dropdown-ptx",      "value"),
        prevent_initial_call = true,
    ) do n_clicks, fname, dtb
        (o18_ptx_available() && fname isa AbstractString && !isempty(strip(fname)) && fname != "filename") || return false, true
        mkpath(output_dir[1])
        o18_ptx_export_csv(output_dir[1] * String(strip(fname)) * "_" * String(something(dtb, "")) * "_PTX_O18.csv")
        return true, false
    end

    callback!(
        app,
        Output("rad-options-ptx", "style"),
        [Output("rad-r0-$(r)-ptx-row", "style") for r in RADIOGENIC_ORDER]...,
        [Output("rad-r2-$(r)-ptx-row", "style") for r in RADIOGENIC_ORDER]...,
        Input("rad-dropdown-ptx",       "value"),
        Input("rad-systems-ptx",        "value"),
        Input("tepm-dropdown-ptx",      "value"),
        Input("kds-dropdown-ptx",       "value"),
        Input("database-dropdown-ptx",  "value"),
        prevent_initial_call = false,
    ) do rad, systems, te_model, kds_mod, dtb
        on   = rad == "true" && rad_te_gate(te_model, kds_mod, dtb)[1]
        rows = rad_row_styles(on ? "true" : "false", rad_usable_systems(systems, te_model, kds_mod, dtb))
        return (on ? Dict("display" => "block") : Dict("display" => "none")), rows..., rows...
    end

    callback!(
        app,
        Output("rad-dropdown-ptx",      "disabled"),
        Output("rad-systems-ptx",       "options"),
        Output("rad-te-note-ptx",       "children"),
        Input("tepm-dropdown-ptx",      "value"),
        Input("kds-dropdown-ptx",       "value"),
        Input("database-dropdown-ptx",  "value"),
        prevent_initial_call = false,
    ) do te_model, kds_mod, dtb
        te_on, opts, note = rad_te_gate(te_model, kds_mod, dtb)
        return !te_on, opts, note
    end

    callback!(
        app,
        Output("rad-tab-ptx",           "disabled"),
        Output("rad-x-ptx",             "options"),
        Output("rad-x-ptx",             "value"),
        Output("rad-y-ptx",             "options"),
        Output("rad-y-ptx",             "value"),
        Input("rad-ptx-computed-store", "data"),
        State("rad-x-ptx",              "value"),
        State("rad-y-ptx",              "value"),
        prevent_initial_call = true,
    ) do computed, xsel, ysel

        (computed == true && rad_ptx_available()) || return true, no_update(), no_update(), no_update(), no_update()
        opts    = [Dict("label" => q.label, "value" => q.value) for q in rad_ptx_quantities()]
        names   = [String(q.value) for q in rad_ptx_quantities()]
        x       = String(something(xsel, ""))
        y       = [String(v) for v in something(ysel, String[]) if String(v) in names]
        if !(x in names) || isempty(y)
            x, y = rad_ptx_default_axes()
        end
        return false, opts, x, opts, y
    end

    callback!(
        app,
        Output("rad-plot-ptx",          "figure"),
        Output("rad-plot-ptx",          "config"),
        Input("rad-x-ptx",              "value"),
        Input("rad-y-ptx",              "value"),
        Input("rad-ptx-computed-store", "data"),
        Input("pressure-unit-dropdown", "value"),
        prevent_initial_call = true,
    ) do xkey, ykeys, _computed, _punit

        rad_ptx_available() || return no_update(), no_update()
        isnothing(xkey) && return no_update(), no_update()
        config = PlotConfig(    toImageButtonOptions  = attr(   name     = "Download as svg",
                                                                format   = "svg",
                                                                filename = "PTX_radiogenic_isotopes",
                                                                height   =  380,
                                                                width    =  900,
                                                                scale    =  2.0, ).fields)
        return get_rad_ptx_plot(xkey, ykeys), config
    end

    callback!(
        app,
        Output("data-rad-csv-ptx-save",     "is_open"),
        Output("data-rad-csv-ptx-failed",   "is_open"),
        Input("save-rad-csv-ptx-button",    "n_clicks"),
        State("Filename-rad-ptx-id",        "value"),
        State("database-dropdown-ptx",      "value"),
        prevent_initial_call = true,
    ) do n_clicks, fname, dtb
        (rad_ptx_available() && fname isa AbstractString && !isempty(strip(fname)) && fname != "filename") || return false, true
        mkpath(output_dir[1])
        rad_ptx_export_csv(output_dir[1] * String(strip(fname)) * "_" * String(something(dtb, "")) * "_PTX_radiogenic.csv")
        return true, false
    end

    for gid in ("ptx-plot", "ptx-extracted-plot")
        callback!(
            """
            function(restyle) {
                var gd = document.querySelector('#$(gid) .js-plotly-plot');
                if (!gd || !gd.data || !gd.data.length) { return window.dash_clientside.no_update; }
                var sums = {}, any = false, top = 0;
                gd.data.forEach(function(t) {
                    if (t.meta === 'ptx-ref' || t.visible === false || t.visible === 'legendonly' || !t.y) { return; }
                    any = true;
                    var stacked = !!t.stackgroup || t.type === 'bar';
                    for (var k = 0; k < t.y.length; k++) {
                        var y = Number(t.y[k]);
                        if (!isFinite(y)) { continue; }
                        if (stacked) {
                            var key = t.x ? String(t.x[k]) : String(k);
                            sums[key] = (sums[key] || 0) + y;
                        } else {
                            top = Math.max(top, y);
                        }
                    }
                });
                Object.keys(sums).forEach(function(k) { top = Math.max(top, sums[k]); });
                if (!any || !(top > 0)) { return window.dash_clientside.no_update; }
                Plotly.relayout(gd, {'yaxis.autorange': false, 'yaxis.range': [0, top >= 99.5 ? 100 : top]});
                return top;
            }
            """,
            app,
            Output("$(gid)-rescale", "data"),
            Input(gid, "restyleData"),
            prevent_initial_call = true,
        )
    end

    return app
end