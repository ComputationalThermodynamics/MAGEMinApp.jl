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

colormap_dropdown_options() = vcat(
    [Dict("label" => name, "value" => name) for name in ["blackbody","Blues","cividis","Greens","Greys","hot","jet","RdBu","Reds","viridis","YlGnBu","YlOrRd"]],
    [Dict("label" => "- R.J. Tamblyn colormaps -", "value" => "separator", "disabled" => true)],
    [Dict("label" => name, "value" => name) for name in ["Pink","Sunset","Dawn","Almeria","Almeria Extended","Almeria Red","Almeria Blue"]],
)

# "Field coloring" sub-tab of the Figure options panel: an editor (assemblage, loose/strict, colour, alpha) feeding a
# list of colorings kept in the "pd-fc-list" store and selectable from a dropdown
function pd_field_coloring_tab()
    small = Dict("font-size" => "80%", "color" => "grey")
    btn   = Dict("border" => "1px grey solid", "font-size" => "100%", "width" => "100%")
    return Any[
        html_div("Coloring", style = merge(small, Dict("marginTop" => 4))),
        dcc_dropdown(id = "pd-fc-select", options = [Dict("label" => "New coloring", "value" => "new")], value = "new", clearable = false),
        html_hr(style = Dict("marginTop" => 8, "marginBottom" => 8)),
        dbc_row([
            dbc_col([
                html_div("Assemblage", style = small),
                dbc_input(id = "pd-fc-ph", type = "text", value = "", placeholder = "e.g. g bi pl", debounce = true, size = "sm"),
            ], width = 6, style = Dict("padding-right" => "2px")),
            dbc_col([
                html_div("Match", style = small),
                dbc_select(id = "pd-fc-mode", size = "sm", value = "loose",
                            options = [Dict("label" => "loose", "value" => "loose"), Dict("label" => "strict", "value" => "strict")],
                            style = Dict("font-size" => "75%", "padding-left" => "4px", "padding-right" => "16px", "background-position" => "right 3px center")),
            ], width = 4, style = Dict("padding" => "0px 2px")),
            dbc_col([
                html_div("Color", style = small),
                dbc_input(id = "pd-fc-col", type = "color", value = "#e6194b", style = Dict("height" => "31px", "padding" => "0", "margin" => "0")),
            ], width = 2, style = Dict("padding-left" => "2px")),
        ]),
        dbc_row([
            html_div("Alpha", style = merge(small, Dict("marginTop" => 6))),
            dcc_slider(id = "pd-fc-alpha", min = 0.1, max = 1.0, step = 0.05, value = 0.5,
                        marks = Dict(string(v) => Dict("label" => string(v), "style" => Dict("font-size" => "70%")) for v in (0.2, 0.4, 0.6, 0.8, 1.0)),
                        tooltip = Dict("placement" => "bottom")),
        ]),
        dbc_row([
            dbc_button("Select field", id = "pd-fc-pick-btn", color = "light", size = "sm", n_clicks = 0, style = merge(btn, Dict("marginTop" => 8))),
        ]),
        dbc_row([
            dbc_button("Add coloring", id = "pd-fc-add", color = "light", size = "sm", n_clicks = 0,
                        style = merge(btn, Dict("marginTop" => 4, "background-color" => "#d3f2ce"))),
        ]),
        dbc_row([
            dbc_col(dbc_button("Delete selected", id = "pd-fc-del",   color = "light", size = "sm", n_clicks = 0, style = btn), width = 6, style = Dict("padding-right" => "2px")),
            dbc_col(dbc_button("Delete all",      id = "pd-fc-clear", color = "light", size = "sm", n_clicks = 0, style = btn), width = 6, style = Dict("padding-left" => "2px")),
        ], style = Dict("marginTop" => 4)),
        html_div("Loose: the entered phases must all be stable (others may be present). Strict: exactly these phases. \"Select field\" then click a field of the diagram to read its assemblage.",
                    style = Dict("font-size" => "70%", "color" => "grey", "marginTop" => 6)),
        html_div(id = "pd-fc-msg",    children = "", style = Dict("font-size" => "75%", "color" => "#c0392b", "marginTop" => 4)),
        html_div(id = "pd-fc-status", children = "", style = Dict("font-size" => "75%", "color" => "grey", "marginTop" => 4)),
        dcc_store(id = "pd-fc-list",  data = []),
        dcc_store(id = "pd-fc-pick",  data = false),
        dcc_store(id = "pd-fc-polys", data = []),
        dcc_store(id = "pd-fc-cs"),
    ]
end

function axis_tick_options()
    small = Dict("font-size" => "80%", "color" => "grey")
    btn   = Dict("border" => "1px grey solid", "font-size" => "100%", "width" => "100%")
    sel   = Dict("font-size" => "75%", "padding-left" => "4px", "padding-right" => "16px", "background-position" => "right 3px center")
    ax    = AXIS_TICKS[]["axes"]["T"]
    st    = AXIS_TICKS[]["style"]
    num(id, value; kw...) = dbc_input(id = id, type = "number", value = value, size = "sm", style = Dict("font-size" => "80%"); kw...)
    lcol(label, child; w = 4, pad = "0px 2px") = dbc_col([html_div(label, style = small), child], width = w, style = Dict("padding" => pad))
    return Any[
        html_div("Axis ticks", style = Dict("font-size" => "100%", "fontWeight" => "bold", "marginTop" => 4)),
        dbc_row([
            lcol("Axis", dbc_select(id = "axis-ticks-quantity", size = "sm", value = "T", style = sel,
                                    options = [Dict("label" => TICK_QUANTITY_LABELS[q], "value" => q) for q in TICK_QUANTITIES]); w = 7, pad = "0px 2px 0px 12px"),
            lcol("Mode", dbc_select(id = "axis-ticks-mode", size = "sm", value = ax["mode"], style = sel,
                                    options = [Dict("label" => "divisions", "value" => "divisions"), Dict("label" => "step", "value" => "step")]); w = 5, pad = "0px 12px 0px 2px"),
        ]),
        dbc_row([
            lcol("Divisions", num("axis-ticks-ndiv", ax["n_div"]; min = 1, max = 50, step = 1); pad = "0px 2px 0px 12px"),
            lcol("Step",      num("axis-ticks-step", ax["step"]; min = 0)),
            lcol("Start",     num("axis-ticks-start", ax["start"]); pad = "0px 12px 0px 2px"),
        ], style = Dict("marginTop" => 4)),
        html_div(id = "axis-ticks-unit", children = "", style = Dict("font-size" => "70%", "color" => "grey", "marginTop" => 2)),
        dbc_row([
            lcol("Minor between", num("axis-ticks-nminor", ax["n_minor"]; min = 0, max = 10, step = 1); pad = "0px 2px 0px 12px"),
            lcol("Label every",   num("axis-ticks-every", ax["label_every"]; min = 1, max = 50, step = 1)),
            lcol("Decimals",      num("axis-ticks-decimals", ax["decimals"]; min = 0, max = 6, step = 1, placeholder = "auto"); pad = "0px 12px 0px 2px"),
        ], style = Dict("marginTop" => 4)),
        html_div("Style (all axes)", style = merge(small, Dict("marginTop" => 8))),
        dbc_row([
            lcol("Direction", dbc_select(id = "axis-ticks-dir", size = "sm", value = st["direction"], style = sel,
                                         options = [Dict("label" => "outside", "value" => "outside"), Dict("label" => "inside", "value" => "inside")]); pad = "0px 2px 0px 12px"),
            lcol("Major len", num("axis-ticks-majlen", st["major_len"]; min = 0, max = 20, step = 0.5)),
            lcol("Minor len", num("axis-ticks-minlen", st["minor_len"]; min = 0, max = 20, step = 0.5); pad = "0px 12px 0px 2px"),
        ]),
        dbc_switch(label = "Ticks on all four sides", id = "axis-ticks-mirror", value = st["mirror"], style = Dict("font-size" => "80%", "marginTop" => 4)),
        dbc_row([
            dbc_col(dbc_button("Apply ticks", id = "axis-ticks-apply", color = "light", size = "sm", n_clicks = 0,
                               style = merge(btn, Dict("background-color" => "#d3f2ce"))), width = 6, style = Dict("padding-right" => "2px")),
            dbc_col(dbc_button("Reset all", id = "axis-ticks-reset", color = "light", size = "sm", n_clicks = 0, style = btn),
                    width = 6, style = Dict("padding-left" => "2px")),
        ], style = Dict("marginTop" => 4)),
        html_div(id = "axis-ticks-status", children = "", style = Dict("font-size" => "75%", "color" => "grey", "marginTop" => 4, "wordBreak" => "break-all")),
        # html_div("Divisions: equal intervals between the axis limits. Step: ticks at start + k·step (start blank = multiples of step). Settings apply to every diagram and its SVG export, and are kept for the next session.",
                #  style = Dict("font-size" => "70%", "color" => "grey", "marginTop" => 4)),
    ]
end

function phase_pie_section(; unit_id, pie_id, title_id, table_id, div_id)
    return [
        dbc_row([
            dbc_col([
                dcc_dropdown(   id      = unit_id,
                options = [
                    (label = "mol%",                value = 1),
                    (label = "wt%",                 value = 2),
                    (label = "vol%",                value = 3),
                ],
                value       = 1,
                style       = Dict("border" => "none"),
                clearable   = false,
                multi       = false),
            ], width=3),
        ]),

        dbc_row([
            dbc_col([
                pie_plot(id = pie_id),
            ]),
        ]),

        html_div([
            dbc_row([
                dbc_col([
                    html_h3(id=title_id, "Mineral composition", style = Dict("textAlign" => "center","font-size" => "140%", "marginTop" => 8)),
                ], width=11),
                dbc_col([
                        dcc_clipboard(
                            target_id   = table_id,
                            title       = "copy",
                            style       =  Dict(
                                "display"       => "inline-block",
                                "fontSize"      => 20,
                                "verticalAlign" => "top",
                        ),
                    ),
                ], width=1),
            ]),
            dbc_row([
                dash_datatable(
                    id=table_id,
                    columns=(  [    Dict("id" =>  "oxide",  "name"  =>  "oxide",    "editable" => false),
                                    Dict("id" =>  "mol%",   "name"  =>  "mol%",     "editable" => false),
                                    Dict("id" =>  "wt%",    "name"  =>  "wt%",      "editable" => false),
                                    Dict("id" =>  "apfu",   "name"  =>  "apfu",     "editable" => false)
                                    ]
                    ),
                    data            = [],
                    style_cell      = Dict("fontSize" => "140%", "textAlign" => "center", "padding" => "0px"),
                    style_header    = (fontWeight="bold"),
                    editable    = true,
                ),
            ]),
        ], style = Dict("display" => "none"), id = div_id),
    ]
end

function Tab_PhaseDiagram()
    html_div([
    # one column for the plots
        dbc_col([
            html_div("‎ "),
            dbc_row([ 

                    dbc_col([
                        dbc_row([
                            dbc_col([    
                                dbc_buttongroup([
                                    dbc_button("Export ρ for LaMEM", id="export-to-lamem", color="light",  n_clicks=0,
                                    style       = Dict( "textAlign"     => "center",
                                                        "font-size"     => "100%",
                                                        "border"        =>"1px grey solid")), 
                                    dbc_button("Export for GeoModel", id="export-geomodel", color="light",  n_clicks=0,
                                    style       = Dict( "textAlign"     => "center",
                                                        "font-size"     => "100%",
                                                        "border"        =>"1px grey solid")), 
                                ]),
                            ], width=3),

                            dbc_col([    
                                dcc_textarea(
                                    id          ="system-chemistry-id",
                                    value       = "",
                                    readOnly    = true,
                                    disabled    = true,
                                    draggable   = false,
                                    style       = Dict("height" => "26px","resize"=> "none","textAlign" => "center","font-size" => "100%", "width"=> "100%",),
                                ),
                            ], width=6),

                            dbc_col([  
                                dcc_clipboard(
                                    target_id="system-chemistry-id",
                                    title="copy",
                                    style=Dict(
                                        "display" => "inline-block",
                                        "fontSize"=> 20,
                                        "verticalAlign"=> "top",
                                    ),
                                ),
                                ], width=1),

                            dbc_col([
                                dbc_row([
                                    # this parts serves as a relay to trigger an update of the phase diagram and loading the progress bar
                                    html_div([
                                        dbc_input(
                                            id      = "compute-button",
                                            type    = "number", 
                                            value   = -1  ),
                                        dbc_input(
                                            id      = "uni-refine-pb-button",
                                            type    = "number", 
                                            value   = -1   ),
                                        dbc_input(
                                            id      = "refine-pb-button",
                                            type    = "number", 
                                            value   = -1   ),
                                        dbc_input(
                                            id      = "start-trigger",
                                            type    = "number",
                                            value   = -1   ),
                                        dcc_store(
                                            id      = "stop-trigger"),
                                        dbc_input(
                                            id      = "mc-run-trigger",
                                            type    = "number",
                                            value   = -1   ),
                                        dcc_store(
                                            id      = "mc-run-done"),
                                        dbc_input(
                                            id      = "compute-3d-button",
                                            type    = "number",
                                            value   = -1   ),
                                        dcc_store(
                                            id      = "pd2d-goto-tab"),

                                    ], style = Dict("display" => "none"), id      = "show-hidden-relay-button-id"), #none, block
                                ]),
                                html_div([
                                dbc_row([
                                    dbc_button(
                                        "Refine uniformly", id="uni-refine-pb-button-raw", color="light", className="me-2", n_clicks=0,
                                        style       = Dict( "textAlign"     => "center",
                                                            "font-size"     => "100%",
                                                            "border"        => "1px grey solid",
                                                            "background-color" => "#d3f2ce",
                                                            "width"         => "100%" )), 
                                    dbc_button(
                                        "Refine phase boundaries", id="refine-pb-button-raw", color="light", className="me-2", n_clicks=0,
                                        style       = Dict( "textAlign"     => "center",
                                                            "font-size"     => "100%",
                                                            "border"        => "1px grey solid",
                                                            "background-color" => "#d3f2ce",
                                                            "width"         => "100%" )), 
                                ]),
                                ], style = Dict("display" => "block"), id      = "display-refine-option-2-id"), #none, block

                            ], width=2), 

                        ]), 
                        dbc_row([
                            dcc_download(id="download-lamem-in"),  
                            dcc_download(id="download-geomodel-in"), 
                            dbc_alert(
                                "Density diagram saved for LaMEM",
                                id      ="export-to-lamem-text",
                                is_open =false,
                                duration=4000,
                            ),
                            dbc_alert(
                                "Phase diagrams for LaMEM have to be PT",
                                color="danger",
                                id      ="export-to-lamem-text-failed",
                                is_open =false,
                                duration=4000,
                            ),
                            dbc_alert(
                                "Density diagram saved for LaMEM",
                                id      ="export-geomodel-text",
                                is_open =false,
                                duration=4000,
                            ),
                            dbc_alert(
                                "Phase diagrams for LaMEM have to be PT",
                                color="danger",
                                id      ="export-geomodel-text-failed",
                                is_open =false,
                                duration=4000,
                            ),
                        ]),    
                        
                        dbc_row([   
                            dbc_col([
                                html_div("‎ "), 

                                html_div([
                                    dbc_input(
                                        id      = "load-state-id",
                                        type    = "number", 
                                        min     = -1e50, 
                                        max     =  1e50, 
                                        value   =  1.0  ),
                                ], style = Dict("display" => "none"), id      = "load-state-display-id"),

                                dbc_row([
                                    diagram_legend()
                                ]),
                                dbc_row([
                                    diagram_plot()
                                ]),
                            ], width=9),


                            dbc_col([
                                html_div("‎ "),
                                html_div("‎ "),

                                dbc_row([dbc_button("Figure options",id="export-figure"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                      dbc_tabs([
                                      dbc_tab(label="Pie charts", children=[
                                        dbc_row([
                                            dbc_button("Modify phase colors", id="style-canvas-button-pd", color="light", size="sm", n_clicks=0,
                                                        style = Dict("width" => "100%", "border" => "1px grey solid", "font-size" => "100%")),
                                            dbc_offcanvas(
                                                [
                                                    dbc_col([
                                                        dbc_row([
                                                            dbc_button("Save colors/styles",id="save-color-style-pd", color="light", className="me-2", n_clicks=0,
                                                            style       = Dict( "textAlign"     => "center",
                                                                                "font-size"     => "100%",
                                                                                "background-color" => "#d3f2ce",
                                                                                "border"        =>"1px grey solid")),
                                                            dbc_alert(
                                                            "Successfully saved colors/styles",
                                                            id      ="color-style-save-pd",
                                                            is_open =false,
                                                            duration=4000,
                                                        ),
                                                        html_div("‎ "),
                                                        ]),
                                                    ], width=11),
                                                    dbc_row([
                                                        html_h1("Phases of the current diagram. Colors are shared with PTX paths; new pie charts use them directly.", style=Dict("textAlign" => "center", "font-size" => "100%")),
                                                    ]),
                                                    dbc_row([
                                                        dbc_col([
                                                           html_div(create_color_table(Dict{String, Vector{Any}}(); id = "color-table-id-pd"), id="ph-names-container-pd")
                                                        ], width=8),
                                                        dbc_col([
                                                           html_div(create_color_selec(Dict{String, Vector{Any}}(); id = "color-table-change-id-pd"), id="ph-selec-container-pd")
                                                        ], width=2),
                                                        dbc_col([
                                                            dbc_input(
                                                                type    = "color",
                                                                id      = "colorpicker-mineral-id-pd",
                                                                value   =  "white",
                                                                style   =  Dict("height" => "30px", "padding" => "0", "margin" => "0" )
                                                            )
                                                        ], width=1),
                                                    ])
                                                ],
                                                id          = "style-canvas-pd",
                                                title       = "Color/style options",
                                                is_open     = false,
                                                placement   = "start",
                                                style   = Dict( "width"             => "320px",
                                                                "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                            ),
                                        ]),
                                        html_hr(style = Dict("marginTop" => 8, "marginBottom" => 10)),
                                        dbc_row([
                                            html_div([
                                                dbc_button("Record pie chart", id="pd-pie-record", color="light", size="sm", n_clicks=0,
                                                            style = Dict("flex" => "1", "border" => "1px grey solid", "font-size" => "100%")),
                                                dbc_button("Stop record",      id="pd-pie-stop",   color="light", size="sm", n_clicks=0,
                                                            style = Dict("flex" => "1", "border" => "1px grey solid", "font-size" => "100%")),
                                                dbc_button("Delete all",       id="pd-pie-clear",  color="light", size="sm", n_clicks=0,
                                                            style = Dict("flex" => "1", "border" => "1px grey solid", "font-size" => "100%")),
                                            ], style = Dict("display" => "flex", "gap" => "4px", "padding" => "0px")),
                                            dbc_row([
                                                dbc_col([
                                                    html_div("Pie radius (px)", style = Dict("font-size" => "100%", "color" => "grey", "marginTop" => 4)),
                                                    dcc_slider( id      = "pd-pie-radius",
                                                                min     = 10,
                                                                max     = 40,
                                                                step    = 1,
                                                                value   = 20,
                                                                tooltip = Dict("placement" => "bottom", "always_visible" => false),
                                                                marks   = Dict(string(i) => Dict("label" => string(i), "style" => Dict("font-size" => "70%")) for i in 10:10:40)),
                                                ], width = 9),
                                                dbc_col([
                                                    html_div("Unit", style = Dict("font-size" => "100%", "color" => "grey", "marginTop" => 4)),
                                                    dbc_select( id          = "pd-pie-unit",
                                                                options     = [Dict("label" => "mol%", "value" => "mol"), Dict("label" => "wt%", "value" => "wt"), Dict("label" => "vol%", "value" => "vol")],
                                                                value       = "wt",
                                                                size        = "sm",
                                                                style       = Dict("font-size" => "75%", "padding-left" => "4px", "padding-right" => "16px", "background-position" => "right 3px center")),
                                                ], width = 3, style = Dict("padding-left" => "0px")),
                                            ]),
                                            dcc_store(id = "pd-pie-mode", data = false),
                                            dcc_store(id = "pd-pie-list", data = []),
                                            dcc_store(id = "pd-pie-cs"),
                                        ], style = Dict("marginBottom" => 10)),
                                        html_hr(style = Dict("marginTop" => 0, "marginBottom" => 10)),
                                        dbc_row([
                                            dbc_button("Export svg",
                                                        id          = "export-layers", color="light",  n_clicks=0,
                                                        style       =  Dict( "textAlign"    => "center",
                                                                            "font-size"     => "100%",
                                                                            "border"        =>"1px grey solid")), 
                                        ]),
                                        dcc_store(id = "pd-cs-grid"),
                                        dcc_store(id = "pd-cs-lbl"),
                                        dcc_store(id = "pd-cs-lbl-bg"),
                                        dcc_store(id = "pd-cs-hover"),
                                        dbc_row([
                                            html_div(id="export-svg-status", children="",
                                                style = Dict("textAlign" => "center", "font-size" => "75%", "color" => "grey",
                                                             "marginTop" => 6, "wordBreak" => "break-all")),
                                        ]),
                                        dbc_row([
                                            html_div("‎ "),
                                            dcc_textarea(
                                                id          ="state-directory-2",
                                                value       = "Figure directory: $(output_dir[1])",
                                                readOnly    = true,
                                                disabled    = true,
                                                draggable   = false,
                                                style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "resize"=> "none")
                                            )
                                        ]),
                                      ]),
                                      dbc_tab(label="Field colors", children = pd_field_coloring_tab()),
                                      dbc_tab(label="Bulk transfer", children=[
                                            html_h1("Transfer point as bulk for PTX path", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_input(
                                                        id      = "transfer-bulk-name",
                                                        type    = "text",
                                                        style   = Dict("textAlign" => "center") ,
                                                        value   = "bulk-name"   ),
                                                ], width=4),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "transfer-bulk-id",
                                                                    options     =  ["Solid","Melt","Whole-rock"],
                                                                    value       = "Melt" ,
                                                                    clearable   =  false,
                                                                    multi       =  false),
                                                ], width=4),
                                                dbc_col([
                                                    dbc_button("transfer", id="transfer-bulk-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")),
                                                ], width=4),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Database", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=4),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "transfer-bulk-db",
                                                                    options     = dtb_dict,
                                                                    value       = "ig",
                                                                    clearable   = false,
                                                                    multi       = false),
                                                ], width=8),
                                            ], style = Dict("marginTop" => 4)),
                                            html_hr(),
                                            html_h1("Add bulk to phase diagram", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_input(
                                                        id      = "transfer-bulk-pd-name",
                                                        type    = "text",
                                                        style   = Dict("textAlign" => "center") ,
                                                        value   = "bulk-name"   ),
                                                ], width=4),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "transfer-bulk-pd-id",
                                                                    options     =  ["Solid","Melt","Whole-rock"],
                                                                    value       = "Solid" ,
                                                                    clearable   =  false,
                                                                    multi       =  false),
                                                ], width=4),
                                                dbc_col([
                                                    dbc_button("add", id="transfer-bulk-pd-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")),
                                                ], width=4),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Database", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=4),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "transfer-bulk-pd-db",
                                                                    options     = dtb_dict,
                                                                    value       = "ig",
                                                                    clearable   = false,
                                                                    multi       = false),
                                                ], width=8),
                                            ], style = Dict("marginTop" => 4)),
                                            dbc_alert(
                                                "",
                                                id      = "transfer-bulk-pd-success",
                                                is_open = false,
                                                duration= 4000,
                                            ),
                                            dbc_alert(
                                                "",
                                                id      = "transfer-bulk-pd-failed",
                                                color   = "danger",
                                                is_open = false,
                                                duration= 6000,
                                            ),

                                      ]),
                                      dbc_tab(label="Boundaries", children=[
                                        dbc_row([
                                            dbc_switch(label="Clean boundaries", id="smooth-boundaries-switch", value=true),
                                        ], style = Dict("marginTop" => 4)),
                                        dbc_row([
                                            html_div("Smoothing (cells)", style = Dict("font-size" => "100%", "color" => "grey")),
                                            dcc_slider( id      = "smooth-boundaries-sigma",
                                                        min     = 0.0,
                                                        max     = 5.0,
                                                        step    = 0.25,
                                                        value   = 2.5,
                                                        marks   = Dict(string(i) => string(i) for i in 0:5),
                                                        tooltip = Dict("placement" => "bottom")),
                                        ]),
                                      ]),
                                      dbc_tab(label="Ticks", children = axis_tick_options()),
                                      ]),
                                    ])),
                                    id          = "collapse-export-figure",
                                    is_open     =  true,
                                ),
                                ]),

                                dbc_row([dbc_button("Phase assemblages",id="phase-label"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([

                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    dcc_clipboard(
                                                        id          = "phase-assemblage-clipboard-id",
                                                        title       = "copy",
                                                        style       =  Dict(    "display"       => "inline-block",
                                                                                "fontSize"      =>  20,
                                                                                "verticalAlign" => "top"    ),
                                                    ),
                                                ]),
                                                dbc_col([
                                                    dbc_button(     "Clear", id="clear-assemblage-highlight-button", color="light", size="sm", n_clicks=0,
                                                                    style       = Dict(     "display"       => "inline-block",
                                                                                            "marginLeft"    =>  8,
                                                                                            "border"        => "1px grey solid",
                                                                                            "verticalAlign" => "top"    ),
                                                    ),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_card([
                                                    create_assemblage_table(Dict{String,String}[])
                                                ])
                                            ]),
                                        ], style = Dict("display" => "block"), id      = "show-text-list-id"), #none, block

                                    ])),
                                    id="collapse-phase-label",
                                    is_open=true,
                                    dimension="width",
                                ),
                                ]),



                            ], width=3),

                        
                        ]),

                    ], width=9),
                    dbc_col([
                        
                        dbc_tabs(id="pd-sidebar-tabs", [
                            dbc_tab(label="Informations", children=[
                                dbc_row([

                                # dbc_button("Phase diagram information",id="infos-phase-diagram"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([

                                            dbc_row([
                                                dbc_card([
                                                    dcc_markdown(   id          = "computation-info-id",
                                                                    children    = "",
                                                                    style       = Dict("white-space" => "pre"))
                                                ])
                                            ]),
                                            phase_pie_section(  unit_id = "select-pie-unit", pie_id = "pie-diagram", title_id = "ph-comp-title",
                                                                table_id = "table-phase-composition", div_id = "disp-test-id")...,

                                            html_div([
                                            ], style = Dict("display" => "none"), id      = "test-show-id"),

                                            html_div([
                                                html_div("‎ "),
                                                html_hr(),
                                                html_h1("δ18O", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                                dcc_graph(  id      = "o18-point-pd",
                                                            figure  = plot(Layout(height = 320, plot_bgcolor = "#FFF", paper_bgcolor = "#FFF")),
                                                            config  = PlotConfig(displaylogo = false)),
                                                dbc_card([
                                                    dcc_markdown(   id          = "o18-point-info-pd",
                                                                    children    = "",
                                                                    style       = Dict("white-space" => "pre"))
                                                ]),
                                            ], style = Dict("display" => "none"), id = "o18-point-section-id"),

                                            html_div([
                                                html_div("‎ "),
                                                html_hr(),
                                                html_h1("Trace elements", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                                dbc_row([
                                                    dbc_col([
                                                        dcc_dropdown(   id          = "te-spectrum-show",
                                                                        options     = [(label = "REE", value = "ree"), (label = "All", value = "all")],
                                                                        value       = "ree",
                                                                        clearable   = false,
                                                                        multi       = false),
                                                    ], width = 6),
                                                    dbc_col([
                                                        dcc_dropdown(   id          = "te-spectrum-norm",
                                                                        options     = te_norm_options(["bulk", "chondrite", "pm_sm89", "pm_ms95"]),
                                                                        value       = "bulk",
                                                                        clearable   = false,
                                                                        multi       = false),
                                                    ], width = 6),
                                                ]),
                                                dcc_graph(  id      = "te-spectrum-pd",
                                                            figure  = plot(Layout(height = 280, plot_bgcolor = "#FFF", paper_bgcolor = "#FFF")),
                                                            config  = PlotConfig(displaylogo = false,
                                                                                 toImageButtonOptions = attr(name = "Download as svg", format = "svg", filename = "trace_element_spectrum",
                                                                                                             height = 340, width = 600, scale = 2.0).fields)),
                                            ], style = Dict("display" => "none"), id = "te-spectrum-section-id"),

                                            html_div("‎ "),
                                            html_hr(),
                                            html_div([
                                                html_h1("Sample point", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Pressure [kbar]", id = "sample-point-p-label-id", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "sample-point-p-id", type = "number", value = 5.0, style = Dict("textAlign" => "center")),
                                                    ], width=6, id = "sample-point-p-div-id"),
                                                    dbc_col([
                                                        html_h1("Temperature [°C]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "sample-point-t-id", type = "number", value = 600.0, style = Dict("textAlign" => "center")),
                                                    ], width=6, id = "sample-point-t-div-id"),
                                                    dbc_col([
                                                        html_h1("X (bulk-rock 1 → 2)", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "sample-point-x-id", type = "number", min = 0.0, max = 1.0, value = 0.5, style = Dict("textAlign" => "center")),
                                                    ], width=6, id = "sample-point-x-div-id", style = Dict("display" => "none")),
                                                ]),
                                                dbc_row([
                                                    dbc_col([
                                                        dbc_button("Compute", id = "compute-sample-point-button", color="light",  n_clicks=0,
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "border"        => "1px grey solid",
                                                                            "width"         => "100%" )),
                                                    ]),
                                                ]),
                                                dbc_alert(
                                                    "",
                                                    id      = "sample-point-error-id",
                                                    color   = "danger",
                                                    is_open = false,
                                                    duration= 6000,
                                                ),
                                            ], style = Dict("display" => "block"), id = "sample-point-section-id"),
                                            html_hr(),
                                            # SAVE POINTS INFORMATION
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Save point", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),    
                                                ], width=3),
                                                dbc_col([ 
                                                    dbc_input(
                                                        id      = "Filename-eq-id",
                                                        type    = "text", 
                                                        style   = Dict("textAlign" => "center") ,
                                                        value   = "filename"   ),     
                                                ], width=4),
                                                # dbc_col([    
                                                #     dbc_button("Table", id="save-eq-table-button", color="light",  n_clicks=0,
                                                #     style       = Dict( "textAlign"     => "center",
                                                #                         "font-size"     => "100%",
                                                #                         "border"        =>"1px grey solid")), 
                                                #     dcc_download(id="download-table-text"),  
                                                # ]),
                                                dbc_col([    
                                                    dbc_button("csv file", id="save-eq-csv-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")), 
                                                    dcc_download(id="download-csv-text"),  
                                                ]),
                                                dbc_col([    
                                                    dbc_button("Text", id="save-eq-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")), 
                                                    dcc_download(id="download-text"),  
                                                ]),

                                            ]),
                                            dbc_row([
                                                dbc_alert(
                                                    "Successfully saved data point information",
                                                    id      ="data-eq-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Provide a valid filename (without extension)",
                                                    color="danger",
                                                    id      ="data-eq-save-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Successfully saved data point information",
                                                    id      ="data-eq-table-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Provide a valid filename (without extension)",
                                                    color="danger",
                                                    id      ="data-eq-save-table-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Successfully saved data point information",
                                                    id      ="data-eq-csv-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Provide a valid filename (without extension)",
                                                    color="danger",
                                                    id      ="data-eq-save-csv-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Save all", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),    
                                                ], width=3),
                                                dbc_col([ 
                                                    dbc_input(
                                                        id      = "Filename-all-id",
                                                        type    = "text", 
                                                        style   = Dict("textAlign" => "center") ,
                                                        value   = "filename"   ),     
                                                ], width=4),
                                                dbc_col([    
                                                    dbc_button("csv file", id="save-all-table-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")), 
                                                    dbc_tooltip([
                                                        html_div("Saving all data takes time and depends on the number of points"),
                                                        html_div("Output path and progress are displayed in the Julia terminal")],target="save-all-table-button"),
                                                    dcc_download(id="download-all-table-text"),  
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_alert(
                                                    "Successfully saved all data points information",
                                                    id      ="data-all-table-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Provide a valid filename (without extension)",
                                                    color="danger",
                                                    id      ="data-all-save-table-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                            ]),
                                            # html_div("‎ "),

                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Export references", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 0)),    
                                                ], width=3),
                                                dbc_col([ 
                                                    dbc_input(
                                                        id      = "export-citation-id",
                                                        type    = "text", 
                                                        style   = Dict("textAlign" => "center") ,
                                                        value   = "filename"   ),     
                                                ], width=4),
                                                dbc_col([    
                                                    dbc_button("bibtex file", id="export-citation-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")), 
                                                    dbc_tooltip([
                                                        html_div("Saving list of citation for the computed phase diagram"),
                                                        html_div("Output path and progress are displayed in the Julia terminal")],target="export-citation-button"),
                                                ]),
                                            ]),
                                            html_hr(),
                                            dbc_row([   
                                                dbc_button("Statement of code availability",id="button-code-avail",color="light"),
                                                dbc_collapse(
                                                    dbc_card(dbc_cardbody([
                                                        dbc_button("Retrieve statement",id="retrieve-statement", color="light", className="me-2", n_clicks=0),
                                                        dcc_textarea(
                                                            id          = "code-avail",
                                                            value       = "Retrieving Zenodo links can take up to a few minutes...",
                                                            readOnly    = true,
                                                            disabled    = true,
                                                            draggable   = false,
                                                            style       = Dict("textAlign" => "left","font-size" => "100%", "width"=> "100%", "resize"=> "auto","height" => "100px")
                                                        ),
                                                        dcc_clipboard(
                                                            target_id="code-avail",
                                                            title="copy",
                                                            style=Dict(
                                                                "display" => "inline-block",
                                                                "fontSize"=> 20,
                                                                "verticalAlign"=> "top",
                                                            ),
                                                        ),
                                                    ])),
                                                    id="collapse-code-avail",
                                                    is_open=false,
                                                ),
                                            ]),
                                            html_hr(),

                                            dbc_row([   
                                                dbc_button("Display point snippet for MAGEMin_C",id="button-export-magemin_c",color="light"),
                                                dbc_collapse(
                                                    dbc_card(dbc_cardbody([
                                                        dcc_textarea(
                                                            id          = "magemin_c-snippet",
                                                            value       = "",
                                                            readOnly    = true,
                                                            disabled    = true,
                                                            draggable   = false,
                                                            style       = Dict("textAlign" => "left","font-size" => "100%", "width"=> "100%", "resize"=> "auto","height" => "160px")
                                                        ),
                                                        dcc_clipboard(
                                                            target_id="magemin_c-snippet",
                                                            title="copy",
                                                            style=Dict(
                                                                "display" => "inline-block",
                                                                "fontSize"=> 20,
                                                                "verticalAlign"=> "top",
                                                            ),
                                                        ),
                                                    ])),
                                                    id="collapse-export-magemin_c",
                                                    is_open=false,
                                                ),
                                            ]),
                    
                                
                                        ])),
                                        id="collapse-infos-phase-diagram",
                                        is_open=true,
                                ),
                                # html_div("‎ "),
                                ]),
                            ]),
                            dbc_tab(label="Display options", children=[
                                # dbc_button("Display options",id="button-display-options"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                    # html_div("‎ "),
                                    html_h1("Select field to display", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                    html_hr(),
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Field", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                        ], width=5),
                                        dbc_col([
                                            dcc_dropdown(   id      = "fields-dropdown",
                                                            options = vcat(field_dropdown_options(), ENABLE_O18 ? [(label = "δ18O", value = "o18")] : [], [(label = "Trace elements", value = "te")]),
                                                            value="Variance" ,
                                                            clearable   = false,
                                                            multi       = false),
                                        ]), 
                                    ]),
                                    html_div(o18_selector("-pd"), style = Dict("display" => "none"), id = "show-o18-pd-id"),
                                    html_div(te_selector("-pd"), style = Dict("display" => "none"), id = "show-te-pd-id"),
                                    html_div("‎ "),
                                    html_h1("Diagram options", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                    html_hr(),
                
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Show grid", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=5),
                                            dbc_col([
                                                dcc_dropdown(   id          = "show-full-grid",
                                                                options     =  ["true","false"],
                                                                value       = "false" ,
                                                                clearable   =  false,
                                                                multi       =  false),
                                            ]), 
                                        ]),
                                        dbc_row([    
                                            dbc_col([
                                                html_h1("Minimum field size", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                            ],width=5),
                                            dbc_col([ 
                                                dbc_input(
                                                id      = "field-size-id",
                                                type    = "number", 
                                                min     = 0,  
                                                max     = 1024,  
                                                value   = 16   ),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Show phase label", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=5),
                                            dbc_col([
                                                dcc_dropdown(   id          = "show-lbl-id",
                                                                options     =  ["true","false"],
                                                                value       = "true" ,
                                                                clearable   =  false,
                                                                multi       =  false),
                                            ]), 
                                        ]),

                                        dbc_row([
                                            dbc_col([
                                                html_h1("White label background", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=5),
                                            dbc_col([
                                                dcc_dropdown(   id          = "lbl-bg-id",
                                                                options     =  ["true","false"],
                                                                value       = "false" ,
                                                                clearable   =  false,
                                                                multi       =  false),
                                            ]),
                                        ]),

                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Show reaction lines", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=5),
                                            dbc_col([
                                                dcc_dropdown(   id          = "show-grid",
                                                                options     =  ["true","false"],
                                                                value       = "true" ,
                                                                clearable   =  false,
                                                                multi       =  false),
                                            ]), 
                                        ]),

                                        html_div([
                                            dbc_input(
                                                id      = "trigger-update-reaction-line-list",
                                                type    = "number", 
                                                value   = -1,
                                                debounce = true   ),
                                        ], style = Dict("display" => "none"), id      = "trigger-update-reaction-line-list-display"),

                                        # html_h1("Reaction line style", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                        # html_hr(),
                                        html_div([
                                        html_div("‎ "),
                                    html_h1("Phase boundaries", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                    html_hr(),
                                        
                                        dbc_row([

                                            dbc_col([ 
                                                dbc_row([
                                                    # html_h1("Phase", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    dcc_dropdown(   id      = "reaction-line-dropdown",
                                                        options = [Dict(    "label"     => " "*i,
                                                                            "value"     => i )
                                                                        for i in AppData.db_inf.ss_name ],

                                                        value       = AppData.db_inf.ss_name[1],
                                                        clearable   = false,
                                                        multi       = false),
                                                ]),
                                                html_div("‎ "),
                                                dbc_row([  
                                                    dbc_button( "Apply", id="apply-reaction-line", color="light", className="me-2", n_clicks=0,
                                                                    style       = Dict( "textAlign"     => "center",
                                                                                        "font-size"     => "100%",
                                                                                        "border"        => "1px grey solid",
                                                                                        "width"         => "86%" )),
                                                ],justify="center"),
                                                dbc_row([
                                                    dbc_button( "Delete", id="delete-reaction-line", color="light", className="me-2", n_clicks=0,
                                                                    style       = Dict( "textAlign"     => "center",
                                                                                        "font-size"     => "100%",
                                                                                        "border"        => "1px grey solid",
                                                                                        "width"         => "86%" )),
                                                ],justify="center"),
                                            ], width=4),
                                            dbc_col([
                                                html_div("", style = Dict("borderLeft" => "1px solid grey", "height" => "100%", "display" => "flex", "alignItems" => "center", "justifyContent" => "center"))
                                            ], width = 1),
                                            dbc_col([
                                                dbc_row([    
                                                    dbc_col([
                                                        html_h1("Line style", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ],width=6),
                                                    dbc_col([ 
                                                        dcc_dropdown(   id      = "line-style-dropdown-reaction",
                                                        options = [
                                                            (label = "Solid",                   value = "solid"),
                                                            (label = "Dot",                     value = "dot"),
                                                            (label = "Dash",                    value = "dash"),
                                                            (label = "Longdash",                value = "longdash"),
                                                            (label = "Dashdot",                 value = "dashdot"),
                                                            (label = "Longdashdot",             value = "longdashdot"),
                                                        ],
                                                        value       = "solid",
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),
                                                ]),
                                                dbc_row([    
                                                    dbc_col([
                                                        html_h1("Line width", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ],width=6),
                                                    dbc_col([ 
                                                        dbc_input(
                                                        id      = "iso-line-width-id-reaction",
                                                        type    = "number", 
                                                        min     = 0,  
                                                        max     = 10,  
                                                        value   = 0.75   ),
                                                    ]),
                                                ]),
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Color", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ],width=6),
                                                    dbc_col([ 
                                                        dbc_input(
                                                            type    = "color",
                                                            id      = "colorpicker-reaction",
                                                            value   = "#000000",
                                                            style   = Dict("width" => 75, "height" => 25),
                                                        ),
                                                    ]),

                                                ]),
                                                dbc_row([    
                                                    dbc_col([
                                                        html_h1("Label size", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ],width=6),
                                                    dbc_col([ 
                                                        dbc_input(
                                                        id      = "iso-text-size-id-reaction",
                                                        type    = "number", 
                                                        min     = 6,  
                                                        max     = 20,  
                                                        value   = 10   ),
                                                    ]),
                                                ]),
                                            ],width=7),
                                        ]),
                                        ], style = Dict("display" => "block"), id      = "reaction-line-display"),
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Preset", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=2),
                                            dbc_col([
                                                dcc_dropdown(   id          = "reaction-preset-dropdown",
                                                                options     = reaction_preset_options(),
                                                                value       = reaction_preset_last(),
                                                                placeholder = "select or type a new name",
                                                                searchable  = true,
                                                                clearable   = true,
                                                                multi       = false),
                                            ], width=10),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                dbc_button( "Load", id="load-reaction-preset", color="light", className="me-2", n_clicks=0,
                                                                style       = Dict( "textAlign"     => "center",
                                                                                    "font-size"     => "100%",
                                                                                    "border"        => "1px grey solid",
                                                                                    "width"         => "100%" )),
                                            ], width=3),
                                            dbc_col([
                                                dbc_button( "Save", id="save-reaction-preset", color="light", className="me-2", n_clicks=0,
                                                                style       = Dict( "textAlign"     => "center",
                                                                                    "font-size"     => "100%",
                                                                                    "border"        => "1px grey solid",
                                                                                    "width"         => "100%" )),
                                            ], width=3),
                                            dbc_col([
                                                dbc_button( "Delete", id="delete-reaction-preset", color="light", className="me-2", n_clicks=0,
                                                                style       = Dict( "textAlign"     => "center",
                                                                                    "font-size"     => "100%",
                                                                                    "border"        => "1px grey solid",
                                                                                    "width"         => "100%" )),
                                            ], width=3),
                                            dbc_col([
                                                dbc_button( "Reset", id="reset-reaction-preset", color="light", className="me-2", n_clicks=0,
                                                                style       = Dict( "textAlign"     => "center",
                                                                                    "font-size"     => "100%",
                                                                                    "border"        => "1px grey solid",
                                                                                    "width"         => "100%" )),
                                            ], width=3),
                                        ], style = Dict("marginTop" => 4)),
                                        dbc_row([
                                            dbc_col([
                                                html_div("", id = "reaction-preset-status", style = Dict("font-size" => "85%", "color" => "#555555", "marginTop" => 2)),
                                            ], width=12),
                                        ]),
                                        dcc_store(id = "reaction-preset-forget"),
                                        dcc_store(id = "reaction-preset-base-options", data = reaction_preset_options()),

                                        html_div("‎ "),
                                        html_h1("Color options", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                        html_hr(),
                                        dbc_row([
                                                dbc_col([ 
                                                    html_h1("Colormap", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "colormaps_cross",
                                                                    options     = colormap_dropdown_options(),
                                                                    value       = "Blues",
                                                                    clearable   = false,
                                                                    placeholder = "Colormap")
                                                ]), 
                                            ]),
        
                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_col([ 
                                                ], width=5),
                                                dbc_col([ 
                                                    html_h1("min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                ]),
                                                dbc_col([ 
                                                    html_h1("max", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Value range", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([ 
                                                    dbc_row([
                                                    dbc_col([ 
                                                            dbc_input(
                                                                id      = "min-color-id",
                                                                type    = "number", 
                                                                min     = -1e50, 
                                                                max     = 1e50, 
                                                                value   = 800.0,
                                                                debounce = true   ),
                                                        ]),
                                                        dbc_col([ 
                                                            dbc_input(
                                                                id      = "max-color-id",
                                                                type    = "number", 
                                                                min     = -1e50, 
                                                                max     = 1e50, 
                                                                value   = 1400.0,
                                                                debounce = true   ),
                                                        ]),
                                                    ]),
                                                ]),
                                            ]),
        
                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Colormap range", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([
                                                    dcc_rangeslider(
                                                        id="range-slider-color",
                                                        count=1,
                                                        min=1,
                                                        max=9,
                                                        step=1,
                                                        value=[1, 9]
                                                    ),
                                                ]), 
                                            ]),
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Set min to white", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=5),
                                            dbc_col([
                                                dcc_dropdown(   id          = "set-min-white",
                                                                options     = ["true","false"],
                                                                value       = "false",
                                                                clearable   = false)
                                            ]), 
                                        ]),
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Reverse colormap", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "reverse-colormap",
                                                                    options     = ["true","false"],
                                                                    value       = "false",
                                                                    clearable   = false)
                                                ]), 
                                            ]),
        
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Smooth colormap", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "smooth-colormap",
                                                                    options     = ["fast","best",false],
                                                                    value       = "fast",
                                                                    clearable   = false)
                                                ]), 
                                            ]),
        
                                        ])
                                    ),
                                    id="collapse",
                                    is_open=true,
                                ),
        
        
                                ]),

                                # dbc_tab(label="Diagram options", children=[
                                #     dbc_collapse(
                                #         dbc_card(dbc_cardbody([ 


                                #         ])),
                                #         id="collapse-diagram-options",
                                #         is_open=true,
                                #     ),

                                # ]),

                                dbc_tab(label="Isopleths", children=[

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                        dbc_row([
                                            # this parts serves as a relay to trigger an update of the phase list for the isopleth
                                            html_div([
                                                dbc_input(
                                                    id      = "trigger-update-ss-list",
                                                    type    = "number", 
                                                    value   = -1,
                                                    debounce = true   ),
                                            ], style = Dict("display" => "none"), id      = "trigger-update-ss-list-display"),

                                            dbc_col([
                                                html_h1("Isopleth type", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                            ]),
                                            dbc_col([
                                                html_div([
                                                    dcc_dropdown(   id      = "phase-dropdown",
                                                    options = [
                                                        (label = "Pure phase",          value = "pp"),
                                                        (label = "Solution phase",      value = "ss"),
                                                        (label = "Other",               value = "of"),
                                                        (ENABLE_O18 ? [(label = "δ18O", value = "o18")] : [])...,
                                                        (label = "Trace elements",      value = "te"),
                                                    ],
                                                    value       = "pp",
                                                    clearable   = false,
                                                    multi       = false),
                                                ], style = Dict("display" => "block"), id      = "phase-1-id"),

                                            ]),
                                        ]),
                                        html_div(o18_selector("-iso"), style = Dict("display" => "none"), id = "o18-iso-id"),
                                        html_div(te_selector("-iso"), style = Dict("display" => "none"), id = "te-iso-id"),
                                            html_div([
                                                dbc_row([

                                                    dbc_col([
                                                        html_h1("Phase", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ]),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "ss-dropdown",
                                                        options = [],
                                                        value       = 0,
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),

                                                ]),
                                            ], style = Dict("display" => "none"), id      = "ss-1-id"),

                                            html_div([
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Field", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ]),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "other-dropdown",
                                                        options = [
                                                            (label = "Mode",                value = "mode"),
                                                            (label = "Oxide composition",   value = "oxComp"),
                                                            (label = "Endmember mode",      value = "emMode"),
                                                            (label = "Mg#",                 value = "MgNum"),
                                                            (label = "Calculator oxides",   value = "calc_ox"),
                                                            (label = "Calculator apfu",     value = "calc"),
                                                            (label = "Calculator site fractions",       value = "calc_sf"),
                                                            ],
                                                        value       = "mode",
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),
                                                ]),
                                            ], style = Dict("display" => "none"), id      = "other-1-id"),

                                            html_div([
                                                dbc_row([

                                                    dbc_col([
                                                        html_h1("Remove excess fluid\n (renormalize)", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ]),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "rm-exfluid-isopleth-dropdown",
                                                        options = [ (label = "true",    value = true),
                                                                    (label = "false",     value = false)
                                                                    ],
                                                        value       = false,
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),

                                                ]),
                                            ], style = Dict("display" => "block"), id      = "rm-exfluid-isopleth-id"),

                                            html_div([
                                                dbc_row([

                                                    dbc_col([
                                                        html_h1("Unit", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ]),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "sys-unit-isopleth-dropdown",
                                                        options = [ (label = "mol",    value = "mol"),
                                                                    (label = "wt",     value = "wt"),
                                                                    (label = "vol",    value = "vol")
                                                                    ],
                                                        value       = "mol",
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),

                                                ]),
                                            ], style = Dict("display" => "none"), id      = "sys-unit-isopleth-id"),



                                            html_div([
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Calculator (apfu)", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    ]),
                                                    dbc_col([
                                                        dbc_input(
                                                            id      = "input-calc-id",
                                                            type    = "text", 
                                                            value   = "Mg / (Mg + Fe)"   ),
                                                    ]), 
                                                ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Custom name", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    ]),
                                                    dbc_col([
                                                        dbc_input(
                                                            id      = "input-cust-id",
                                                            type    = "text", 
                                                            value   = "none"   ),
                                                    ]), 
                                                ]),
                                            ], style = Dict("display" => "none"), id      = "calc-1-id"),

                                            html_div([
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Calculator (oxides)", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    ]),
                                                    dbc_col([
                                                        dbc_input(
                                                            id      = "input-calc-ox-id",
                                                            type    = "text", 
                                                            value   = "MgO / (MgO + FeO)"   ),
                                                    ]), 
                                                ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Custom name", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    ]),
                                                    dbc_col([
                                                        dbc_input(
                                                            id      = "input-cust-ox-id",
                                                            type    = "text", 
                                                            value   = "none"   ),
                                                    ]), 
                                                ]),
                                            ], style = Dict("display" => "none"), id      = "calc-1-ox-id"),

                                            html_div([


                                            dbc_row([
                                                dbc_col([    
                                                    dcc_textarea(
                                                        id          ="display-sites-id",
                                                        value       = "",
                                                        readOnly    = true,
                                                        disabled    = true,
                                                        draggable   = false,
                                                        style       = Dict("height" => "48px","resize"=> "none","textAlign" => "center","font-size" => "100%", "width"=> "100%",),
                                                    ),
                                                ]),
                                            ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Calculator (site fractions)", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    ]),
                                                    dbc_col([
                                                        dbc_input(
                                                            id      = "input-calc-sf-id",
                                                            type    = "text", 
                                                            value   = " ... "   ),
                                                    ]), 
                                                ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Custom name", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    ]),
                                                    dbc_col([
                                                        dbc_input(
                                                            id      = "input-cust-sf-id",
                                                            type    = "text", 
                                                            value   = "none"   ),
                                                    ]), 
                                                ]),
                                            ], style = Dict("display" => "none"), id      = "calc-1-sf-id"),


                                            html_div([
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Endmember", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ]),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "em-dropdown",
                                                        options = ["none"],
                                                        value       = 0,
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),
                                                ]),
                                            ], style = Dict("display" => "none"), id      = "em-1-id"),

                                            html_div([
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Oxide", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ]),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "ox-dropdown",
                                                        options = ["none"],
                                                        value       = 0,
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),
                                                ]),
                                            ], style = Dict("display" => "none"), id      = "ox-1-id"),

                                            html_div([
                                                dbc_row([
                                                    
                                                    dbc_col([
                                                        html_h1("Field", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                    ]),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "of-dropdown",
                                                        options = [
                                                                (label = "Pressure",                value = "P_kbar"),
                                                                (label = "Temperature [°C]",        value = "T_C"),
                                                                (label = "G system",                value = "G_system"),    
                                                                (label = "Entropy",                 value = "entropy"),
                                                                (label = "Volume [cm³/mol]",        value = "V"),
                                                                (label = "Enthalpy",                value = "enthalpy"),
                                                                (label = "Specific cp",             value = "s_cp"),
                                                                (label = "Thermal expansivity",     value = "alpha"),
                                                                (label = "log10(fO2)",              value = "fO2"),
                                                                (label = "log10(dQFM)",             value = "dQFM"),
                                                                (label = "H2O activity",            value = "aH2O"),
                                                                (label = "FeO activity",            value = "aFeO"),
                                                                (label = "MgO activity",            value = "aMgO"),
                                                                (label = "Al2O3 activity",          value = "aAl2O3"),
                                                                (label = "SiO2 activity",           value = "aSiO2"),
                                                                (label = "TiO2 activity",           value = "aTiO2"),
                                                                (label = "Melt viscosity [log10(Pa*s)]",          value = "eta_M"),
                                                                (label = "ρ_system",                value = "rho"),
                                                                (label = "ρ_solid",                 value = "rho_S"),
                                                                (label = "ρ_melt",                  value = "rho_M"),
                                                                (label = "Δρ",                      value = "Delta_rho"),
                                                                (label = "Solid mol fraction",      value = "frac_S"),
                                                                (label = "Solid wt fraction",       value = "frac_S_wt"),
                                                                (label = "Solid vol fraction",      value = "frac_S_vol"),
                                                                (label = "Melt mol fraction",       value = "frac_M"), 
                                                                (label = "Melt wt fraction",        value = "frac_M_wt"),
                                                                (label = "Melt vol fraction",       value = "frac_M_vol"),    
                                                                (label = "Vp/Vs",                   value = "Vp/Vs"),        
                                                                (label = "Vp_S/Vs_S",               value = "Vp_S/Vs_S"),                                                           
                                                                (label = "Vp",                      value = "Vp"),
                                                                (label = "Vs",                      value = "Vs"),     
                                                                (label = "Vp_cor",                  value = "Vp_cor"),
                                                                (label = "Vs_cor",                  value = "Vs_cor"),                                                       
                                                                (label = "Vp_S",                    value = "Vp_S"),
                                                                (label = "Vs_S",                    value = "Vs_S"),
                                                                (label = "Bulk residual (norm)",    value = "bulk_res_norm"),
                                                                (label = "Computation time (ms)",   value = "time_ms"),
                                                                (label = "Status",                  value = "status"),

                                                        ],
                                                        value       = "G_system",
                                                        clearable   = false,
                                                        multi       = false),
                                                    ]),
                                                ]),
                                            ], style = Dict("display" => "none"), id      = "of-1-id"),

                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    html_div("Range", className="vertical-text", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 24))
                                                ],width=1),
                                                dbc_col([
                                                    dbc_row([
                                                        dbc_col([
                                                            html_h1("Min", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                        ]),
                                                        dbc_col([ 
                                                            dbc_input(
                                                                id="iso-min-id",
                                                                type="number", 
                                                                min=-1e8, 
                                                                max= 1e8, 
                                                                value=0.0   ),
                                                        ]),
                                                    ]),
                                                    dbc_row([
                                                        dbc_col([
                                                            html_h1("Step", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                        ]), 
                                                        dbc_col([ 
                                                            dbc_input(
                                                                id="iso-step-id",
                                                                type="number", 
                                                                min=-1e8, 
                                                                max= 1e8, 
                                                                value=0.1   ),
                                                        ]),
                                                    ]),
                                                    dbc_row([  
                                                        dbc_col([
                                                            html_h1("Max", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                        ]),
                                                        dbc_col([ 
                                                            dbc_input(
                                                                id="iso-max-id",
                                                                type="number", 
                                                                min=-1e8, 
                                                                max= 1e8, 
                                                                value=1.0   ),
                                                        ]),
                                                    ]),
                                                ],width=11),
                                            ]),

                                            html_hr(),
                                            dbc_row([    
                                                dbc_col([
                                                    html_div("Plotting options", className="vertical-text", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 24))
                                                ],width=1),
                                                dbc_col([
                                                    dbc_row([    
                                                        dbc_col([
                                                            html_h1("Line style", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                        ]),
                                                        dbc_col([ 
                                                            dcc_dropdown(   id      = "line-style-dropdown",
                                                            options = [
                                                                (label = "Solid",                   value = "solid"),
                                                                (label = "Dot",                     value = "dot"),
                                                                (label = "Dash",                    value = "dash"),
                                                                (label = "Longdash",                value = "longdash"),
                                                                (label = "Dashdot",                 value = "dashdot"),
                                                                (label = "Longdashdot",             value = "longdashdot"),
                                                            ],
                                                            value       = "solid",
                                                            clearable   = false,
                                                            multi       = false),
                                                        ]),
                                                    ]),
                                                    dbc_row([    
                                                        dbc_col([
                                                            html_h1("Line width", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                        ]),
                                                        dbc_col([ 
                                                            dbc_input(
                                                            id      = "iso-line-width-id",
                                                            type    = "number", 
                                                            min     = 0,  
                                                            max     = 10,  
                                                            value   = 1   ),
                                                        ]),
                                                    ]),
                                                    dbc_row([
                                                        dbc_col([
                                                            html_h1("Color", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                        ]),
                                                        dbc_col([ 
                                                            dbc_input(
                                                                type    = "color",
                                                                id      = "colorpicker_isoL",
                                                                value   = "#000000",
                                                                style   = Dict("width" => 75, "height" => 25),
                                                            ),
                                                        ]),

                                                    ]),
                                                    dbc_row([
                                                        dbc_col([
                                                            html_h1("White background", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                        ]),
                                                        dbc_col([
                                                            dcc_dropdown(   id          = "iso-label-bg-id",
                                                                            options     = ["true","false"],
                                                                            value       = "false",
                                                                            clearable   = false,
                                                                            multi       = false),
                                                        ]),
                                                    ]),
                                                    dbc_row([    
                                                        dbc_col([
                                                            html_h1("Label size", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),    
                                                        ]),
                                                        dbc_col([ 
                                                            dbc_input(
                                                            id      = "iso-text-size-id",
                                                            type    = "number", 
                                                            min     = 6,  
                                                            max     = 20,  
                                                            value   = 10   ),
                                                        ]),
                                                    ]),
                                                ],width=11),
                                            ]),

                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_button("Add",id="button-add-isopleth", color="light",
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px lightgray solid")),
                                            ]),  

                                            html_hr(),
                                            dbc_row([

                                            dbc_col([
                                                    html_h1("Displayed", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    dbc_row([
                                                        html_div([
                                                            dcc_dropdown(   id      = "isopleth-dropdown",
                                                            options = [],
                                                            value       = nothing,
                                                            clearable   = false,
                                                            multi       = false),
                                                        ],  style       = Dict("display" => "block"), id      = "isopleth-1-id"),
                                                    ]),

                                                    html_div("‎ "),
                                                    dbc_row([
                                                    dbc_button("Hide",id="button-hide-isopleth", color="light",
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "border"        =>"1px lightgray solid")),
                                                    ]), 
                                                    dbc_row([
                                                        dbc_button("Hide all",id="button-hide-all-isopleth", color="light",
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "border"        =>"1px lightgray solid")),  
                                                    ]),
                                                    html_div("‎ "),
                                                    dbc_row([
                                                        dbc_button("Remove",id="button-remove-isopleth", color="light",
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "border"        =>"1px lightgray solid")), 
                                                    ]), 
                                                    dbc_row([
                                                        dbc_button("Remove all",id="button-remove-all-isopleth", color="light",
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "border"        =>"1px lightgray solid")),
                                                    ]), 
        

                                                ], width=6),

                                                dbc_col([
                                                    html_h1("Hidden", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                    dbc_row([
                                                        html_div([
                                                            dcc_dropdown(   id      = "hidden-isopleth-dropdown",
                                                            options = [],
                                                            value       = nothing,
                                                            clearable   = false,
                                                            multi       = false),
                                                        ],  style       = Dict("display" => "block"), id      = "hidden-isopleth-1-id"),
                                                    ]),

                                                    html_div("‎ "),
                                                    dbc_row([
                                                        dbc_button("Show",id="button-show-isopleth", color="light",
                                                            style       = Dict( "textAlign"     => "center",
                                                                                "font-size"     => "100%",
                                                                                "border"        =>"1px lightgray solid")),
                                                    ]),
                                                    dbc_row([
                                                        dbc_button("Show all",id="button-show-all-isopleth", color="light",
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "border"        =>"1px lightgray solid")), 
                                                    ]),

                                                ], width=6),

                                            ]),
                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_button("Export isocontour(s)",id="button-export-isopleth", color="light",
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px lightgray solid")),
                                                                                                  
                                                dbc_alert(
                                                    "Successfully exported isopleths",
                                                    id      ="iso-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Isopleths need to be displayed before exporting",
                                                    color="danger",
                                                    id      ="iso-save-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                    
                                            ]),  

                                        ])),
                                        id="collapse-isopleths",
                                        is_open=true,
                                ),
                            ]),
                            subduction_geotherm_tab(""),
                            dbc_tab(label="Draw path", children=[
                                dbc_row([
                                    dbc_collapse(
                                        dbc_card(dbc_cardbody([
                                            html_h1("Path recording", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_switch(label="Record", id="draw-path-record-switch", value=false),
                                                ], width=7),
                                                dbc_col([
                                                    html_div(id="draw-path-point-count", children="0 point(s)",
                                                        style = Dict("textAlign" => "center", "font-size" => "100%", "marginTop" => 6)),
                                                ], width=5),
                                            ]),
                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Display",
                                                        style = Dict("textAlign" => "left",
                                                                     "font-size" => "120%",
                                                                     "marginTop" => 4)),
                                                ], width=4),
                                                dbc_col([
                                                    dcc_dropdown(
                                                        id      = "draw-path-mode-dropdown",
                                                        options = [
                                                            (label = "Phase fractions", value = "phases"),
                                                            (label = "Field profile",   value = "field"),
                                                        ],
                                                        value     = "phases",
                                                        clearable = false,
                                                        style     = Dict("border" => "none"),
                                                    ),
                                                ], width=8),
                                            ]),
                                            html_div([
                                                html_div("‎ "),
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Field",
                                                            style = Dict("textAlign" => "left",
                                                                         "font-size" => "120%",
                                                                         "marginTop" => 4)),
                                                    ], width=4),
                                                    dbc_col([
                                                        dcc_dropdown(
                                                            id      = "draw-path-field-dropdown",
                                                            options = [
                                                                (label = "G system",                value = "G_system"),
                                                                (label = "Entropy",                 value = "entropy"),
                                                                (label = "Enthalpy",                value = "enthalpy"),
                                                                (label = "Specific cp",             value = "s_cp"),
                                                                (label = "Thermal expansivity",     value = "alpha"),
                                                                (label = "log10(fO2)",              value = "fO2"),
                                                                (label = "log10(dQFM)",             value = "dQFM"),
                                                                (label = "H2O activity",            value = "aH2O"),
                                                                (label = "FeO activity",            value = "aFeO"),
                                                                (label = "MgO activity",            value = "aMgO"),
                                                                (label = "Al2O3 activity",          value = "aAl2O3"),
                                                                (label = "SiO2 activity",           value = "aSiO2"),
                                                                (label = "TiO2 activity",           value = "aTiO2"),
                                                                (label = "Melt viscosity [log10(Pa*s)]",          value = "eta_M"),
                                                                (label = "ρ_system",                value = "rho"),
                                                                (label = "ρ_solid",                 value = "rho_S"),
                                                                (label = "ρ_melt",                  value = "rho_M"),
                                                                (label = "Δρ",                      value = "Delta_rho"),
                                                                (label = "Solid mol fraction",      value = "frac_S"),
                                                                (label = "Solid wt fraction",       value = "frac_S_wt"),
                                                                (label = "Solid vol fraction",      value = "frac_S_vol"),
                                                                (label = "Melt mol fraction",       value = "frac_M"),
                                                                (label = "Melt wt fraction",        value = "frac_M_wt"),
                                                                (label = "Melt vol fraction",       value = "frac_M_vol"),
                                                                (label = "Vp/Vs",                   value = "Vp/Vs"),
                                                                (label = "Vp_S/Vs_S",               value = "Vp_S/Vs_S"),
                                                                (label = "Vp",                      value = "Vp"),
                                                                (label = "Vs",                      value = "Vs"),
                                                                (label = "Vp_cor",                  value = "Vp_cor"),
                                                                (label = "Vs_cor",                  value = "Vs_cor"),
                                                                (label = "Vp_S",                    value = "Vp_S"),
                                                                (label = "Vs_S",                    value = "Vs_S"),
                                                                (label = "Bulk residual (norm)",    value = "bulk_res_norm"),
                                                                (label = "Computation time (ms)",   value = "time_ms"),
                                                                (label = "Status",                  value = "status"),
                                                            ],
                                                            value     = "G_system",
                                                            clearable = false,
                                                            style     = Dict("border" => "none"),
                                                        ),
                                                    ], width=8),
                                                ]),
                                            ], style = Dict("display" => "none"), id = "draw-path-field-id"),
                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Intermediate points",
                                                        style = Dict("textAlign" => "left",
                                                                     "font-size" => "120%",
                                                                     "marginTop" => 4)),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_input(
                                                        id       = "draw-path-npts",
                                                        type     = "number",
                                                        value    = 0,
                                                        min      = 0,
                                                        max      = 500,
                                                        step     = 1,
                                                        debounce = true,
                                                    ),
                                                ], width=6),
                                            ]),
                                            dbc_tooltip("Number of MAGEMin points computed between two recorded points (0: off)", target="draw-path-npts"),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Path interpolation",
                                                        style = Dict("textAlign" => "left",
                                                                     "font-size" => "120%",
                                                                     "marginTop" => 4)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_dropdown(
                                                        id      = "draw-path-interp",
                                                        options = [
                                                            (label = "Linear", value = "linear"),
                                                            (label = "PCHIP",  value = "pchip"),
                                                        ],
                                                        value     = "linear",
                                                        clearable = false,
                                                        style     = Dict("border" => "none"),
                                                    ),
                                                ], width=6),
                                            ]),
                                            html_div(id="draw-path-smooth-note", children="",
                                                style = Dict("textAlign" => "center", "font-size" => "90%", "marginTop" => 4, "color" => "grey")),
                                            html_div(id="draw-path-smooth-status", children="",
                                                style = Dict("textAlign" => "center", "font-size" => "90%", "marginTop" => 4)),
                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Clear", id="draw-path-clear-button", color="light", n_clicks=0,
                                                        style = Dict("textAlign" => "center", "font-size" => "100%",
                                                                     "border" => "1px grey solid", "width" => "100%")),
                                                ], width=4),
                                                dbc_col([
                                                    dcc_dropdown(
                                                        id      = "draw-path-sysunit",
                                                        options = [
                                                            (label = "mol%", value = "mol"),
                                                            (label = "wt%",  value = "wt"),
                                                            (label = "vol%", value = "vol"),
                                                        ],
                                                        value     = "mol",
                                                        clearable = false,
                                                        style     = Dict("border" => "none"),
                                                    ),
                                                ], width=4),
                                                dbc_col([
                                                    dbc_button("Generate", id="draw-path-generate-button", color="light", n_clicks=0,
                                                        style = Dict("textAlign" => "center", "font-size" => "100%",
                                                                     "border" => "1px grey solid", "width" => "100%")),
                                                ], width=4),
                                            ]),
                                            html_div("‎ "),
                                            dbc_row([
                                                dash_datatable(
                                                    id          = "draw-path-table",
                                                    columns     = [
                                                        Dict("id" => "#",       "name" => "#"      ),
                                                        Dict("id" => "P[kbar]", "name" => "P[kbar]"),
                                                        Dict("id" => "T[°C]",   "name" => "T[°C]" ),
                                                    ],
                                                    data        = [],
                                                    style_cell  = (textAlign="center", fontSize="100%"),
                                                    style_header= (fontWeight="bold",),
                                                    page_size   = 16,
                                                ),
                                            ]),
                                            html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Remove last", id="draw-path-remove-button", color="light", n_clicks=0,
                                                        style = Dict("textAlign" => "center", "font-size" => "100%",
                                                                     "border" => "1px grey solid", "width" => "100%")),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Export to PTX path", id="draw-path-export-button", color="light", n_clicks=0,
                                                        style = Dict("textAlign" => "center", "font-size" => "100%",
                                                                     "border" => "1px grey solid", "width" => "100%")),
                                                ], width=6),
                                            ]),
                                            dbc_alert(
                                                "Path exported to PTX path → Define path",
                                                id      ="draw-path-export-success",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Record a path on the diagram before exporting",
                                                color="danger",
                                                id      ="draw-path-export-failed",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_row([
                                                dbc_offcanvas(
                                                    [
                                                        dbc_row([
                                                            dbc_col([
                                                                draw_path_diagram_plot(),
                                                            ], width=8),
                                                        ], justify="center"),
                                                    ],
                                                    id        = "draw-path-canvas",
                                                    title     = "Phase fractions along path",
                                                    is_open   = false,
                                                    placement = "bottom",
                                                    style     = Dict( "height"           => "460px",
                                                                      "background-color" => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-draw-path",
                                        is_open = true,
                                    ),
                                ]),
                            ]),
                            # dbc_tab(label="Thermobarometric intersection", children=[
                            #     dbc_row([
                            #         dbc_collapse(
                            #             dbc_card(dbc_cardbody([

                            #                 # ── Natural samples CSV loader ──────────────────
                            #                 html_h1("Natural samples", style = Dict("textAlign" => "center", "font-size" => "120%", "marginTop" => 8)),
                            #                 html_hr(),
                            #                 dbc_row([
                            #                     dbc_col([
                            #                         dcc_upload(
                            #                             id       = "tb-csv-upload",
                            #                             children = html_div(["Drop CSV or ", html_a("select file")]),
                            #                             style    = Dict(
                            #                                 "borderWidth"  => "1px",
                            #                                 "borderStyle"  => "dashed",
                            #                                 "borderRadius" => "5px",
                            #                                 "textAlign"    => "center",
                            #                                 "padding"      => "6px",
                            #                                 "width"        => "100%",
                            #                             ),
                            #                             multiple = false,
                            #                         ),
                            #                     ]),
                            #                 ]),
                            #                 dbc_row([
                            #                     dbc_col([
                            #                         html_div(id="tb-csv-info",
                            #                             children = "No file loaded",
                            #                             style    = Dict("font-size" => "80%", "marginTop" => 4, "textAlign" => "center")),
                            #                     ]),
                            #                 ]),
                            #                 html_div("‎ "),

                            #                 # ── Formula editor ──────────────────────────────
                            #                 html_h1("Formulae", style = Dict("textAlign" => "center", "font-size" => "120%", "marginTop" => 8)),
                            #                 html_hr(),
                            #                 dbc_row([
                            #                     dbc_col([
                            #                         dcc_dropdown(
                            #                             id          = "tb-phase-dropdown",
                            #                             placeholder = "Phase...",
                            #                             clearable   = true,
                            #                             multi       = false,
                            #                         ),
                            #                     ], width=4),
                            #                     dbc_col([
                            #                         dbc_button("↺", id="tb-refresh-phases-button", color="light", n_clicks=0,
                            #                             style = Dict("textAlign" => "center", "font-size" => "100%",
                            #                                          "border" => "1px grey solid", "width" => "100%")),
                            #                     ], width=1),
                            #                     dbc_col([
                            #                         dbc_input(
                            #                             id    = "tb-color-picker",
                            #                             type  = "color",
                            #                             value = "#808080",
                            #                             style = Dict("height" => "36px", "width" => "100%", "padding" => "2px"),
                            #                         ),
                            #                     ], width=2),
                            #                     dbc_col([
                            #                         dcc_dropdown(
                            #                             id      = "tb-compunit-dropdown",
                            #                             options = [
                            #                                 (label = "wt%",   value = "wt"),
                            #                                 (label = "mol%",  value = "mol"),
                            #                                 (label = "apfu",  value = "apfu"),
                            #                             ],
                            #                             value     = "wt",
                            #                             clearable = false,
                            #                             multi     = false,
                            #                         ),
                            #                     ], width=5),
                            #                 ]),
                            #                 html_div("‎ "),
                            #                 dbc_row([
                            #                     dbc_col([
                            #                         dbc_input(
                            #                             id          = "tb-formula-input",
                            #                             type        = "text",
                            #                             placeholder = "e.g. FeO/(MgO+FeO)",
                            #                             debounce    = true,
                            #                             style       = Dict("font-size" => "90%"),
                            #                         ),
                            #                     ], width=9),
                            #                     dbc_col([
                            #                         dbc_button("Add", id="tb-add-formula-button", color="light", n_clicks=0,
                            #                             style = Dict("textAlign" => "center", "font-size" => "100%",
                            #                                          "border" => "1px grey solid", "width" => "100%")),
                            #                     ], width=3),
                            #                 ]),
                            #                 html_div("‎ "),
                            #                 dash_datatable(
                            #                     id         = "tb-formula-table",
                            #                     columns    = [
                            #                         Dict("id" => "#",       "name" => "#"),
                            #                         Dict("id" => "phase",   "name" => "Phase"),
                            #                         Dict("id" => "formula", "name" => "Formula"),
                            #                     ],
                            #                     data       = [],
                            #                     page_size  = 8,
                            #                     style_cell = Dict("textAlign" => "left", "font-size" => "80%", "padding" => "3px 6px"),
                            #                     style_header = Dict("fontWeight" => "bold"),
                            #                 ),
                            #                 html_div("‎ "),
                            #                 dbc_row([
                            #                     dbc_col([
                            #                         dbc_button("Remove last", id="tb-remove-formula-button", color="light", n_clicks=0,
                            #                             style = Dict("textAlign" => "center", "font-size" => "100%",
                            #                                          "border" => "1px grey solid", "width" => "100%")),
                            #                     ], width=4),
                            #                     dbc_col([
                            #                         dbc_button("Remove all", id="tb-remove-all-formula-button", color="light", n_clicks=0,
                            #                             style = Dict("textAlign" => "center", "font-size" => "100%",
                            #                                          "border" => "1px grey solid", "width" => "100%")),
                            #                     ], width=4),
                            #                     dbc_col([
                            #                         dbc_button("Generate", id="tb-generate-button", color="light", n_clicks=0,
                            #                             style = Dict("textAlign" => "center", "font-size" => "100%",
                            #                                          "border" => "1px grey solid", "width" => "100%")),
                            #                     ], width=4),
                            #                 ]),

                            #                 # ── Hidden stores ────────────────────────────────
                            #                 dcc_store(id="tb-csv-store",     data=[]),
                            #                 dcc_store(id="tb-formula-store", data=[]),
                            #                 dcc_store(id="tb-color-store",   data=Dict()),

                            #                 # ── Left-side canvas ─────────────────────────────
                            #                 dbc_row([
                            #                     dbc_offcanvas(
                            #                         [
                            #                             dbc_row([
                            #                                 thermobar_canvas_plot(),
                            #                             ]),
                            #                             html_div("‎ "),
                            #                             dbc_row([
                            #                                 dbc_col([
                            #                                     dash_datatable(
                            #                                         id           = "tb-stats-table",
                            #                                         columns      = [
                            #                                             Dict("id" => "phase",   "name" => "Phase"),
                            #                                             Dict("id" => "formula", "name" => "Formula"),
                            #                                             Dict("id" => "n",       "name" => "N"),
                            #                                             Dict("id" => "mean",    "name" => "Mean"),
                            #                                             Dict("id" => "std",     "name" => "Std dev"),
                            #                                         ],
                            #                                         data         = [],
                            #                                         style_cell   = Dict("textAlign" => "center", "font-size" => "85%", "padding" => "3px 8px"),
                            #                                         style_header = Dict("fontWeight" => "bold"),
                            #                                     ),
                            #                                 ]),
                            #                             ]),
                            #                         ],
                            #                         id        = "tb-canvas",
                            #                         title     = "Isopleth intersection",
                            #                         is_open   = false,
                            #                         placement = "start",
                            #                         style     = Dict(
                            #                             "width"            => "800px",
                            #                             "background-color" => "rgba(255,255,255,1.0)",
                            #                         ),
                            #                     ),
                            #                 ]),

                            #             ])),
                            #             id      = "collapse-thermobar",
                            #             is_open = true,
                            #         ),
                            #     ]),
                            # ]),
                            Tab_MonteCarlo(),
                            dbc_tab(label="Classifications", children=[
                        dbc_row([

                                # dbc_button("Phase diagram information",id="infos-phase-diagram"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Melt", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([ 
                                                    dbc_button("Compute TAS & AFM",id="compute-TAS-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )), 
                                                ], width=6),
                                                dbc_col([ 
                                                    dbc_button("Display",id="classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )), 
                                                ], width=6),
                                            ]),
                                            dbc_row([    
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("TAS-plot-pd"),
                                                    dbc_row([                                                                                     
                                                        TAS_plot_pd()
                                                    ]),
                                                    svg_export_button_row("TAS-pluto-plot-pd"),
                                                    dbc_row([                                                                                     
                                                        TAS_pluto_plot_pd()
                                                    ]),
                                                    svg_export_button_row("AFM-plot-pd"),
                                                    dbc_row([                                                                                     
                                                        AFM_plot_pd()
                                                    ]),
                                                ],
                
                                                    id      = "classification-canvas",
                                                    title   = "Classfication canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),

                                        ])),
                                        id      = "collapse-class-phase-diagram",
                                        is_open =  true,
                                ),
                                # html_div("‎ "),
                                ]),
                        dbc_row([

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Amphibole", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Compute Ca-amphibole classification",id="compute-CaAmp-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Display",id="CaAmp-classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                            ]),
                                            dbc_row([
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("CaAmpPanelA-plot-pd"),
                                                    dbc_row([
                                                        CaAmpPanelA_plot_pd()
                                                    ]),
                                                    svg_export_button_row("CaAmpPanelB-plot-pd"),
                                                    dbc_row([
                                                        CaAmpPanelB_plot_pd()
                                                    ]),
                                                    svg_export_button_row("CaAmpPanelC-plot-pd"),
                                                    dbc_row([
                                                        CaAmpPanelC_plot_pd()
                                                    ]),
                                                ],

                                                    id      = "CaAmp-classification-canvas",
                                                    title   = "Ca-amphibole classification canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-CaAmp-phase-diagram",
                                        is_open =  true,
                                ),
                                ]),
                        dbc_row([

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Clinopyroxene", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Compute clinopyroxene classification",id="compute-Cpx-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Display",id="Cpx-classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                            ]),
                                            dbc_row([
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("CpxQJ-plot-pd"),
                                                    dbc_row([
                                                        CpxQJ_plot_pd()
                                                    ]),
                                                    svg_export_button_row("CpxQuad-plot-pd"),
                                                    dbc_row([
                                                        CpxQuad_plot_pd()
                                                    ]),
                                                    svg_export_button_row("CpxNaPx-plot-pd"),
                                                    dbc_row([
                                                        CpxNaPx_plot_pd()
                                                    ]),
                                                ],

                                                    id      = "Cpx-classification-canvas",
                                                    title   = "Clinopyroxene classification canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-Cpx-phase-diagram",
                                        is_open =  true,
                                ),
                                ]),
                        dbc_row([

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Orthopyroxene", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Compute orthopyroxene classification",id="compute-Opx-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Display",id="Opx-classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                            ]),
                                            dbc_row([
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("OpxQuad-plot-pd"),
                                                    dbc_row([
                                                        OpxQuad_plot_pd()
                                                    ]),
                                                ],

                                                    id      = "Opx-classification-canvas",
                                                    title   = "Orthopyroxene classification canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-Opx-phase-diagram",
                                        is_open =  true,
                                ),
                                ]),
                        dbc_row([

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Muscovite", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Compute muscovite classification",id="compute-Mica-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Display",id="Mica-classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                            ]),
                                            dbc_row([
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("MicaInterlayer-plot-pd"),
                                                    dbc_row([
                                                        MicaInterlayer_plot_pd()
                                                    ]),
                                                    svg_export_button_row("MicaCeladonite-plot-pd"),
                                                    dbc_row([
                                                        MicaCeladonite_plot_pd()
                                                    ]),
                                                ],

                                                    id      = "Mica-classification-canvas",
                                                    title   = "Muscovite classification canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-Mica-phase-diagram",
                                        is_open =  true,
                                ),
                                ]),
                        dbc_row([

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Feldspar", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Compute feldspar classification",id="compute-Feldspar-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Display",id="Feldspar-classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                            ]),
                                            dbc_row([
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("Feldspar-plot-pd"),
                                                    dbc_row([
                                                        Feldspar_plot_pd()
                                                    ]),
                                                ],

                                                    id      = "Feldspar-classification-canvas",
                                                    title   = "Feldspar classification canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-Feldspar-phase-diagram",
                                        is_open =  true,
                                ),
                                ]),
                        dbc_row([

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Garnet", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Compute garnet classification",id="compute-Garnet-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Display",id="Garnet-classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                            ]),
                                            dbc_row([
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("Garnet-plot-pd"),
                                                    dbc_row([
                                                        Garnet_plot_pd()
                                                    ]),
                                                ],

                                                    id      = "Garnet-classification-canvas",
                                                    title   = "Garnet classification canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-Garnet-phase-diagram",
                                        is_open =  true,
                                ),
                                ]),
                        dbc_row([

                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                            html_h1("Fe-Ti oxides", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Compute Fe-Ti oxide classification",id="compute-Oxide-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Display",id="Oxide-classification-canvas-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid",
                                                                        "width"         => "100%" )),
                                                ], width=6),
                                            ]),
                                            dbc_row([
                                                dbc_offcanvas(
                                                [
                                                    svg_export_button_row("Spinel-plot-pd"),
                                                    dbc_row([
                                                        Spinel_plot_pd()
                                                    ]),
                                                    svg_export_button_row("Ilmenite-plot-pd"),
                                                    dbc_row([
                                                        Ilmenite_plot_pd()
                                                    ]),
                                                ],

                                                    id      = "Oxide-classification-canvas",
                                                    title   = "Fe-Ti oxide classification canvas",
                                                    is_open = false,
                                                    placement = "start",
                                                    style   = Dict( "width"             => "660px",
                                                                    "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                                ),
                                            ]),
                                        ])),
                                        id      = "collapse-Oxide-phase-diagram",
                                        is_open =  true,
                                ),
                                ]),
                            ]),

                    
                    ]),

                    ], width=3),

                ], justify="left"),

            ], width=12)
    ])
end