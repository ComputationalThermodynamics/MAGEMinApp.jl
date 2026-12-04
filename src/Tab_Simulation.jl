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

function Tab_Simulation()
    html_div([
    # dummy store used solely to persist phase (de)selection into AppData.phase_selection_cache as it changes
        dcc_store(id="phase-selection-cache-store", data=0),
    # one column for the plots
        dbc_col([
                html_div("‎ "),
                # first row with 2 columns for plot added related buttons
                dbc_row([   

                        dbc_col([ 
                        dbc_row([dbc_button("Phase diagram parameters",id="button-PT-conditions"),
                        dbc_collapse(
                            dbc_card(dbc_cardbody([
                                    dbc_tabs([
                                    dbc_tab(    tab_id      = "pd-tab-general",
                                                label       = "General",
                                                children    = [
                                    html_div("‎ "),
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Thermodynamic database", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "database-dropdown",
                                                            # options = [
                                                            #     Dict(   "label" => dba.database[i],
                                                            #             "value" => dba.acronym[i]  )
                                                            #                 for i=1:size(dba,1)
                                                            # ],
                                                            options     = dtb_dict,
                                                            value       ="ig",
                                                            clearable   = false,
                                                            multi       = false),
                                        ]),
                                    ]),
                                    html_div([
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Dataset", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "dataset-dropdown",
                                                                options = [Dict(    "label"     => "ds$(AppData.db_inf.dataset_opt[i])",
                                                                                    "value"     => AppData.db_inf.dataset_opt[i] )
                                                                                for i = 1:length(AppData.db_inf.dataset_opt) ],
                                                                value       = AppData.db_inf.db_dataset,
                                                                clearable   = false,
                                                                multi       = false),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "block"), id  = "dataset-display-id"), #none, block
                                    html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Preset", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "preset-dropdown",
                                                                options     = TC_PRESET_OPTIONS,
                                                                value       = "none",
                                                                clearable   = false,
                                                                multi       = false),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id  = "preset-dropdown-container"), #none, block
                                    dbc_row([
                                        dbc_col([
                                            html_h1("Phase selection", style = Dict("textAlign" => "center","font-size" => "120%")),
                                        ],width=6),

                                        dbc_col([ 
                                            dbc_row([  
                                                html_h1("Solution phase", style = Dict("textAlign" => "center","font-size" => "100%")),
                                            ]),
                            
                                            dbc_row([  
                                                dbc_button( "", id="button-phase-selection", color="light", className="me-2", n_clicks=0,
                                                                style       = Dict( "textAlign"     => "center",
                                                                                    "font-size"     => "100%",
                                                                                    "border"        =>"1px grey solid",
                                                                                    "width"         => "40px" )), 
                                            ],justify="center"),                                        
                                            dbc_row([  
                                                dbc_collapse(
                                                    dbc_card(dbc_cardbody([
                    
                                                            dbc_col([ 
                    
                                                                dcc_checklist(
                                                                    id      = "phase-selection",
                                                                    options = [Dict(    "label"     => " "*i,
                                                                                        "value"     => i )
                                                                                    for i in AppData.db_inf.ss_name ],
                                                                    value = AppData.db_inf.ss_name,
                                                                    # inline = true,
                                                                ),
                        
                                                            ]),
                    
                                                        ])),
                                                        id="collapse-phase-selection",
                                                        is_open=false,
                                                ),
                                            ]),
                                        ]),

                                        dbc_col([ 
                                            dbc_row([  
                                                html_h1("Pure phase", style = Dict("textAlign" => "center","font-size" => "100%")),
                                            ]),
                                    
                                            dbc_row([  
                                                dbc_button( "", id="button-pure-phase-selection", color="light", className="me-2", n_clicks=0,
                                                                    style       = Dict( "textAlign"     => "center",
                                                                                        "font-size"     => "100%",
                                                                                        "border"        =>"1px grey solid",
                                                                                        "width"         => "40px" )), 
                                                ],justify="center"),                                        
                                                dbc_row([ 
                                                dbc_collapse(
                                                    dbc_card(dbc_cardbody([
                    
                                                            dbc_col([ 
                    
                                                                dcc_checklist(
                                                                    id      = "pure-phase-selection",
                                                                    options = [],
                                                                    value = "",
                                                                    # inline = true,
                                                                ),
                        
                                                            ]),
                    
                                                        ])),
                                                        id="collapse-pure-phase-selection",
                                                        is_open=false,
                                                ),
                                            ]),
                                        ]),

                                    ],style = Dict("marginTop" => "2px", "marginBottom" => "2px")),
                                    #clinopyroxene for metabasite
                                    html_div([
                                        html_div("‎ "),  
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("clinopyroxene", style = Dict("textAlign" => "center","font-size" => "120%")),
                                            ],width=6),
                                            dbc_col([ 
                                                html_div("Omphacite"),
                                            ],width=3),
                                            dbc_col([ 
                                                dbc_row(dbc_switch(label="", id="mb-cpx-switch", value=false),justify="center"),
                                            ]),
                                            dbc_col([ 
                                                html_div("Augite"),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "switch-cpx-id"), #none, block
                                    #clinopyroxene for metabasite
                                    html_div([
                                        html_div("‎ "),  
                                        dbc_row([
                                            dbc_col([ 
                                            ],width=6),

                                            dbc_col([ 
                                                dcc_checklist(
                                                    id      ="limit-ca-opx-id",
                                                    options = [
                                                        Dict("label" => " Limit Ca-opx", "value" => "CAOPX"),
                                                    ],
                                                    value   = [""],
                                                    inline  = true,
                                                ),
                                                dbc_tooltip("This activate a smaller range for compositional variable of opx for the igneous database sets",target="limit-ca-opx-id"),

                                            ]),
                                            dbc_col([ 
                                                html_div([
                                                dbc_input(
                                                    id      = "ca-opx-val-id",
                                                    type    = "number", 
                                                    min     = 0.0, 
                                                    max     = 1.0, 
                                                    value   = 0.5   ),
                                                ], style = Dict("marginTop" => -5)),
                                            ],width=3),

                                        ]),
                                    ], style = Dict("display" => "none"), id      = "switch-opx-id"), #none, block
                                    #diagram type
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Diagram type", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "diagram-dropdown",
                                            options = [
                                                (label = "P-T diagram (fixed composition)",         value = "pt"),
                                                (label = "P-X diagram (fixed temperature)",         value = "px"),
                                                (label = "T-X diagram (fixed pressure)",            value = "tx"),
                                                (label = "PT-X diagram",                            value = "ptx"),
                                                (label = "T-T diagram (poly-metamorphic)",          value = "tt"),
                                                (label = "μ-μ diagram (chemical potential)",        value = "mumu"),
                                                (label = "P-μ diagram (fixed temperature)",         value = "pmu"),
                                                (label = "T-μ diagram (fixed pressure)",            value = "tmu"),
                                                (label = "P-T-X 3D diagram",                        value = "ptx3d"),
                                                (label = "- S-V-H diagrams -",                      value = "sep-sections",         disabled = true),
                                                (label = "P-S diagram (fixed composition)",         value = "ps"),
                                                (label = "P-V diagram (fixed composition)",         value = "pv"),
                                                (label = "T-S diagram (fixed composition)",         value = "ts"),
                                                (label = "T-V diagram (fixed composition)",         value = "tv"),
                                                (label = "S-V diagram (fixed composition)",         value = "sv"),
                                                (label = "P-H diagram (fixed composition)",         value = "ph"),
                                                (label = "S-H diagram (fixed composition)",         value = "sh"),
                                                (label = "V-H diagram (fixed composition)",         value = "vh"),
                                                # (label = "ρ-H diagram (fixed composition)",         value = "rh"),
                                                (label = "S-X diagram (fixed pressure)",            value = "sx"),
                                                (label = "H-X diagram (fixed pressure)",            value = "hx"),
                                                (label = "V-X diagram (fixed temperature)",         value = "vx"),
                                            ],
                                            value="pt" ,
                                            clearable   = false,
                                            multi   = false),
                                        ]),
                                    ]),
                                        html_div("‎ "),
                                    # PT path
                                    html_div([
                                        dbc_row([                                            
                                            dbc_col([ 
                                                html_h1("Pressure-Temperature path", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                html_h1("(using pChip interpolation)", style = Dict("textAlign" => "center","font-size" => "120%")),
                                            ], width=6),
                                            dbc_col([ 
                                                dbc_row([
                                                    dash_datatable(
                                                        id="pt-x-table",
                                                        columns=[Dict("name" => "P [kbar]", "id"    => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                                                    Dict("name" => "T [°C]", "id"   => "col-2", "deletable" => false, "renamable" => false, "type" => "numeric")],
                                                        data=[
                                                            Dict("col-1" => 1.0, "col-2"    => 500.0),
                                                            Dict("col-1" => 16.0, "col-2"   => 900.0),
                                                        ],
                                                        style_cell      = (textAlign="center", fontSize="140%",),
                                                        style_header    = (fontWeight="bold",),
                                                        editable        = true,
                                                        row_deletable   = true
                                                    ),

                                                ]),
                                                dbc_row([
                                                    dbc_button("Add new point",id="add-ptx-row-button", color="light", className="me-2", n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px lightgray solid")),
                                                ]),
                                                html_div("‎ "),
                                                dbc_row([
                                                    dcc_upload(
                                                        id="upload-pt-path",
                                                        children=html_div([
                                                            "Drag and drop path",
                                                        ]),
                                                        style=Dict(
                                                            "width" => "100%",
                                                            "height" => "40px",
                                                            "lineHeight" => "40px",
                                                            "borderWidth" => "1px",
                                                            "borderStyle" => "dashed",
                                                            "borderRadius" => "5px",
                                                            "textAlign" => "center",
                                                            "font-size" => "90%"
                                                        ),
                                                        multiple=false
                                                    ),
                                                    dbc_alert(
                                                        "Path successfully loaded",
                                                        id      = "upload-pt-path-success",
                                                        color   = "success",
                                                        is_open = false,
                                                        duration= 4000,
                                                    ),
                                                    dbc_alert(
                                                        "Path failed to load, check input file format",
                                                        id      = "upload-pt-path-failed",
                                                        color   = "danger",
                                                        is_open = false,
                                                        duration= 4000,
                                                    ),
                                                ]),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"),id = "pt-x-id"), #none, block
                                    html_div([
                                        dbc_row([
                                            dbc_col([ 
                                            ], width=6),
                                            dbc_col([ 
                                                html_h1("min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                            ]),
                                            dbc_col([ 
                                                html_h1("max", style = Dict("textAlign" => "center","font-size" => "100%")),
                                            ]),
                                        ]),
                                    #pressure
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Pressure [kbar]", id = "pressure-range-label-id", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ], width=6),
                                        dbc_col([ 
                                            dbc_row([
                                            dbc_col([ 
                                                dbc_input(
                                                    id="pmin-id",
                                                    type="number", 
                                                    min=0.001, 
                                                    max=1500.01, 
                                                    value=0.01   ),
                                            ]),
                                            dbc_col([ 
                                                dbc_input(
                                                    id="pmax-id",
                                                    type="number", 
                                                    min=0.001, 
                                                    max=1500.01, 
                                                    value=20.01   ),
                                            ]), 
                                            ]),
                                        ]),
                                    ]),
                                    ], style = Dict("display" => "block"), id      = "pressure-id"), #none, block
                                    html_div([
                                    #temperature                                                        
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Temperature [°C]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ], width=6),
                                        dbc_col([ 
                                            dbc_row([
                                            dbc_col([ 
                                                    # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                    dbc_input(
                                                        id="tmin-id",
                                                        type="number", 
                                                        min=0.0, 
                                                        max=4000.0, 
                                                        value=800.0   ),
                                                ]),
                                                dbc_col([ 
                                                    # html_h1("T max", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                    dbc_input(
                                                        id      = "tmax-id",
                                                        type    = "number", 
                                                        min     = 0.0, 
                                                        max     = 4000.0,
                                                        value   = 1400.0   ),
                                                ]),
                                            ]),
                                        ]),
                                    ]),
                                    ], style = Dict("display" => "block"), id      = "temperature-id"), #none, block
                                    # Fixed pressure
                                    html_div([
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Fixed pressure [kbar]", id = "fixed-pressure-label-id", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                                dbc_input(
                                                id      = "fixed-pressure-val-id",
                                                type    = "number", 
                                                min     = 0.001, 
                                                max     = 1500.01, 
                                                value   = 10.01   ),
                                        ]),
                                    ]),
                                    ], style = Dict("display" => "none"), id      = "fixed-pressure-id"), #none, block
                                    # Fixed temperature
                                    html_div([
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Fixed temperature", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                                dbc_input(
                                                id      = "fixed-temperature-val-id",
                                                type    = "number", 
                                                min     = 0.0, 
                                                max     = 10000.0, 
                                                value   = 800.0   ),
                                        ]),
                                    ]),
                                    ], style = Dict("display" => "none"),id = "fixed-temperature-id"), #none, block
                                    # poly meta T 1
                                    html_div([
                                        html_div("‎ "),  
                                        dbc_row([    
                                            dbc_col([
                                                html_div("Event 1", className="vertical-text", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 40))
                                            ],width=1),
                                            dbc_col([
                                                html_div("", style = Dict("borderLeft" => "1px solid grey", "height" => "100%", "display" => "flex", "alignItems" => "center", "justifyContent" => "center"))
                                            ], width = 1),
                                            dbc_col([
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
                                                        html_h1("Temperature [°C]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                    ], width=5),
                                                    dbc_col([ 
                                                        dbc_row([
                                                        dbc_col([ 
                                                                # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                                dbc_input(
                                                                    id      ="event1-tmin-id",
                                                                    type    ="number", 
                                                                    min     = 0.0, 
                                                                    max     = 4000.0, 
                                                                    value   = 400.0   ),
                                                            ]),
                                                            dbc_col([ 
                                                                # html_h1("T max", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                                dbc_input(
                                                                    id      = "event1-tmax-id",
                                                                    type    = "number", 
                                                                    min     = 0.0, 
                                                                    max     = 4000.0,
                                                                    value   = 1000.0   ),
                                                            ]),
                                                        ]),
                                                    ]),
                                                ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Remaing water [mol%]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                    ], width=5),
                                                    dbc_col([ 
                                                        dbc_row([
                                                        dbc_col([ 
                                                                # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                                dbc_input(
                                                                    id      ="event1-remaining-water-id",
                                                                    type    ="number", 
                                                                    min     = 0.0, 
                                                                    max     = 101.0, 
                                                                    value   = 0.1   ),
                                                            ]),
                                                        ]),
                                                    ]),
                                                ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Liq extract threshold [vol%]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                    ], width=5),
                                                    dbc_col([ 
                                                        dbc_row([
                                                        dbc_col([ 
                                                                # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                                dbc_input(
                                                                    id      ="event1-threshold-id",
                                                                    type    ="number", 
                                                                    min     = 0.0, 
                                                                    max     = 101.0, 
                                                                    value   = 7.0   ),
                                                            ]),
                                                        ]),
                                                    ]),
                                                ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Remaining liq fraction [vol%]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                    ], width=5),
                                                    dbc_col([ 
                                                        dbc_row([
                                                        dbc_col([ 
                                                                # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                                dbc_input(
                                                                    id      ="event1-remain-id",
                                                                    type    ="number", 
                                                                    min     = 0.0, 
                                                                    max     = 100.0, 
                                                                    value   = 2.0   ),
                                                            ]),
                                                        ]),
                                                    ]),
                                                ]),
                                            
                                            ], width=10)
                                        ]),
                                        



                                    ], style = Dict("display" => "none"), id      = "event1-temperature-id"), #none, block
                                    # poly meta T 2
                                    html_div("‎ "),  
                                    html_div([
                                        dbc_row([  
                                        dbc_col([
                                            html_div("Event 2", className="vertical-text", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 40 ))
                                        ],width=1),
                                        dbc_col([
                                            html_div("", style = Dict("borderLeft" => "1px solid grey", "height" => "100%", "display" => "flex", "alignItems" => "center", "justifyContent" => "center"))
                                        ], width = 1),
                                        dbc_col([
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
                                                    html_h1("Temperature [°C]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([ 
                                                    dbc_row([
                                                    dbc_col([ 
                                                            # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                            dbc_input(
                                                                id      ="event2-tmin-id",
                                                                type    ="number", 
                                                                min     = 0.0, 
                                                                max     = 4000.0, 
                                                                value   = 400.0   ),
                                                        ]),
                                                        dbc_col([ 
                                                            # html_h1("T max", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                            dbc_input(
                                                                id      = "event2-tmax-id",
                                                                type    = "number", 
                                                                min     = 0.0, 
                                                                max     = 4000.0,
                                                                value   = 1000.0   ),
                                                        ]),
                                                    ]),
                                                ]),
                                            ]),
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("Remaing water [mol%]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                    ], width=5),
                                                    dbc_col([ 
                                                        dbc_row([
                                                        dbc_col([ 
                                                                # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                                dbc_input(
                                                                    id      ="event2-remaining-water-id",
                                                                    type    ="number", 
                                                                    min     = 0.0, 
                                                                    max     = 101.0, 
                                                                    value   = 0.1   ),
                                                            ]),
                                                        ]),
                                                    ]),
                                                ]),
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Liq extract threshold [vol%]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([ 
                                                    dbc_row([
                                                    dbc_col([ 
                                                            # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                            dbc_input(
                                                                id      ="event2-threshold-id",
                                                                type    ="number", 
                                                                min     = 0.0, 
                                                                max     = 101.0, 
                                                                value   = 101.0   ),
                                                        ]),
                                                    ]),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Remaining liq fraction [vol%]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ], width=5),
                                                dbc_col([ 
                                                    dbc_row([
                                                    dbc_col([ 
                                                            # html_h1("T min", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                            dbc_input(
                                                                id      ="event2-remain-id",
                                                                type    ="number", 
                                                                min     = 0.0, 
                                                                max     = 100.0, 
                                                                value   = 2.0   ),
                                                        ]),
                                                    ]),
                                                ]),
                                            ]),
                                        ], width=10),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "event2-temperature-id"), #none, block
                                    html_div([
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("μ oxide 1", style = Dict("textAlign" => "center","font-size" => "120%")),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "mumu-oxide1-dropdown",
                                                options = [ Dict("label" => ox, "value" => ox)
                                                            for ox in db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1] ],
                                                value       = "MgO",
                                                clearable   = false,
                                                multi       = false),
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("min [mol%]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-oxide1-min-id", type = "number", min = 0.0, max = 100.0, value = 0.1),
                                                    ]),
                                                    dbc_col([
                                                        html_h1("max [mol%]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-oxide1-max-id", type = "number", min = 0.0, max = 100.0, value = 20.0),
                                                    ]),
                                                ]),
                                            ]),
                                        ]),
                                        html_div([
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("μ oxide 2", style = Dict("textAlign" => "center","font-size" => "120%")),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "mumu-oxide2-dropdown",
                                                options = [ Dict("label" => ox, "value" => ox)
                                                            for ox in db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1] ],
                                                value       = "O",
                                                clearable   = false,
                                                multi       = false),
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("min [mol%]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-oxide2-min-id", type = "number", min = 0.0, max = 100.0, value = 0.1),
                                                    ]),
                                                    dbc_col([
                                                        html_h1("max [mol%]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-oxide2-max-id", type = "number", min = 0.0, max = 100.0, value = 2.0),
                                                    ]),
                                                ]),
                                            ]),
                                        ]),
                                        ], id = "mumu-oxide2-row-id"),
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("μ bounds", style = Dict("textAlign" => "center","font-size" => "120%")),
                                            ]),
                                            dbc_col([
                                                dbc_button("Compute μ bounds", id="compute-mumu-bounds-button", color="light", n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid",
                                                                    "width"         => "100%" )),
                                                html_div("‎ "),
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("min [μ1, kJ/mol]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-mu1-min-id", type = "number", value = 0.0),
                                                    ]),
                                                    dbc_col([
                                                        html_h1("max [μ1, kJ/mol]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-mu1-max-id", type = "number", value = 1.0),
                                                    ]),
                                                ]),
                                                html_div([
                                                html_div("‎ "),
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("min [μ2, kJ/mol]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-mu2-min-id", type = "number", value = 0.0),
                                                    ]),
                                                    dbc_col([
                                                        html_h1("max [μ2, kJ/mol]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        dbc_input(id = "mumu-mu2-max-id", type = "number", value = 1.0),
                                                    ]),
                                                ]),
                                                ], id = "mumu-mu2-row-id"),
                                            ]),
                                        ]),
                                        html_div("‎ "),
                                        dbc_alert(
                                            "",
                                            id      = "mumu-bounds-warning",
                                            color   = "warning",
                                            is_open = false,
                                            duration= 6000,
                                        ),
                                    ], style = Dict("display" => "none"), id = "mumu-setup-id"), #none, block
                                    html_div([
                                        # html_div("‎ "),
                                        html_div([
                                        dbc_row([
                                            dbc_col([], width=6),
                                            dbc_col([
                                                dbc_row([
                                                    dbc_col([ html_h1("min", style = Dict("textAlign" => "center","font-size" => "100%")) ]),
                                                    dbc_col([ html_h1("max", style = Dict("textAlign" => "center","font-size" => "100%")) ]),
                                                ]),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Pressure [kbar]", id = "sec-p-unit-label-id", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dbc_row([
                                                    dbc_col([ dbc_input(id = "sec-p1-id", type = "number", min = 0.001, value = 1.0) ]),
                                                    dbc_col([ dbc_input(id = "sec-p2-id", type = "number", min = 0.001, value = 16.0) ]),
                                                ]),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Temperature [°C]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dbc_row([
                                                    dbc_col([ dbc_input(id = "sec-t1-id", type = "number", min = 0.0,   value = 500.0) ]),
                                                    dbc_col([ dbc_input(id = "sec-t2-id", type = "number", min = 0.0,   value = 900.0) ]),
                                                ]),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Ranges from box", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dcc_dropdown(   id          = "sec-range-mode-id",
                                                                options     = [
                                                                    (label = "inscribed (no blank area)",   value = "inscribed"),
                                                                    (label = "inscribed (reachable space)", value = "reachable"),
                                                                    (label = "bounding (whole image)",      value = "bounding"),
                                                                    (label = "manual",                      value = "manual"),
                                                                ],
                                                                value       = "inscribed",
                                                                clearable   = false,
                                                                multi       = false),
                                            ], style = Dict("marginTop" => 8)),
                                        ]),
                                        html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("S [J/K/mol]", id = "sec-xaxis-label-id", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dbc_row([
                                                    dbc_col([ dbc_input(id = "sec-xmin-id", type = "number", debounce = true) ]),
                                                    dbc_col([ dbc_input(id = "sec-xmax-id", type = "number", debounce = true) ]),
                                                ]),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("V [cm³/mol]", id = "sec-yaxis-label-id", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dbc_row([
                                                    dbc_col([ dbc_input(id = "sec-ymin-id", type = "number", debounce = true) ]),
                                                    dbc_col([ dbc_input(id = "sec-ymax-id", type = "number", debounce = true) ]),
                                                ]),
                                            ]),
                                        ]),
                                        ], style = Dict("display" => "none"), id = "sec-manual-id"),
                                        ], id = "sec-corners-id"),
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Diagram ranges", style = Dict("textAlign" => "center","font-size" => "120%")),
                                            ], width=6),
                                            dbc_col([
                                                dbc_button("Show diagram ranges", id="compute-section-ranges-button", color="light", n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid",
                                                                    "width"         => "100%" )),
                                            ]),
                                        ]),
                                        html_div("", id = "section-ranges-text-id", style = Dict("textAlign" => "center", "font-size" => "95%", "marginTop" => 6)),
                                        html_div([
                                            dcc_graph(  id      = "section-image-graph-id",
                                                        figure  = Dict(),
                                                        config  = PlotConfig(displayModeBar = false, responsive = true),
                                                        style   = Dict("height" => "340px", "width" => "100%")),
                                        ], id = "section-image-wrap-id", style = Dict("display" => "none", "position" => "relative", "clear" => "both", "marginBottom" => 10)),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Search limits", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dbc_button("Advanced", id = "sec-adv-btn", color = "light", n_clicks = 0,
                                                            style = Dict("textAlign" => "center", "font-size" => "100%", "border" => "1px grey solid", "width" => "100%", "marginTop" => 8)),
                                            ]),
                                        ]),
                                        dbc_collapse(html_div([
                                            dbc_row([
                                                dbc_col([], width=6),
                                                dbc_col([
                                                    dbc_row([
                                                        dbc_col([ html_h1("min", style = Dict("textAlign" => "center","font-size" => "100%")) ]),
                                                        dbc_col([ html_h1("max", style = Dict("textAlign" => "center","font-size" => "100%")) ]),
                                                    ]),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Pressure [kbar]", id = "sec-search-p-label-id", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_row([
                                                        dbc_col([ dbc_input(id = "sec-search-pmin-id", type = "number", placeholder = "0.001", debounce = true) ]),
                                                        dbc_col([ dbc_input(id = "sec-search-pmax-id", type = "number", placeholder = "34", debounce = true) ]),
                                                    ]),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Temperature [°C]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_row([
                                                        dbc_col([ dbc_input(id = "sec-search-tmin-id", type = "number", placeholder = "25", debounce = true) ]),
                                                        dbc_col([ dbc_input(id = "sec-search-tmax-id", type = "number", placeholder = "1700", debounce = true) ]),
                                                    ]),
                                                ]),
                                            ]),

                                        ]), id = "sec-adv-collapse", is_open = false),

                                        dbc_alert(
                                            "",
                                            id      = "section-ranges-warning",
                                            color   = "warning",
                                            is_open = false,
                                            duration= 6000,
                                        ),
                                    ], style = Dict("display" => "none"), id = "section-setup-id"), #none, block
                                    html_div([
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Solidus H₂O-saturated", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "watsat-dropdown",
                                                options = [
                                                    (label = "true",         value = "true"),
                                                    (label = "false",        value = "false"),
                                                ],
                                                value       = "false" ,
                                                clearable   =  false,
                                                multi       =  false),
                                            ]),
                                        ]),

                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Additional H₂O [mol%]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([ 
                                                    dbc_input(
                                                        id      = "watsat-val-id",
                                                        type    = "number", 
                                                        min     =  0.0, 
                                                        max     =  100.0, 
                                                        value   =  0.0  ),
                                                ]),
                                            ]),
                                            
                                        ], style = Dict("display" => "none"), id  = "watsat-display-id"), #none, block


                                    ], style = Dict("display" => "block"), id      = "subsolsat-id"), #none, block
                                    #buffer
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Buffer", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "buffer-dropdown",
                                            options = [
                                                (label = "no buffer",value = "none"),
                                                (label = "QFM",      value = "qfm"),
                                                (label = "MW",       value = "mw"), 
                                                (label = "IW",       value = "iw"), 
                                                (label = "QIF",      value = "qif"),
                                                (label = "CCO",      value = "cco"),
                                                (label = "HM",       value = "hm"), 
                                                (label = "NNO",      value = "nno"), 
                                                (label = "aH2O",     value = "aH2O"), 
                                                (label = "aO2",      value = "aO2"), 
                                                (label = "aFeO",     value = "aFeO"), 
                                                (label = "aMgO",     value = "aMgO"), 
                                                (label = "aAl2O3",   value = "aAl2O3"), 
                                                (label = "aTiO2",    value = "aTiO2"), 
                                            ],
                                            value="none" ,
                                            clearable   = false,
                                            multi       = false),
                                        ]),
                                    ]),
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Latent heat", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "scp-dropdown",
                                            options = [
                                                (label = "G0 (no latent heat)",         value =  0),
                                                (label = "G_system (with latent heat)", value =  1),
                                            ],
                                            value       = 0,
                                            clearable   = false,
                                            multi       = false),
                                        ]),
                                    ]),
                                    html_hr(),
                                    #subdivision
                                    html_div([
                                    dbc_row([
                                        dbc_col([
                                            html_h1("Initial grid subdivision", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ], width=6),
                                        dbc_col([ 
                                                dbc_input(
                                                id      = "gsub-id",
                                                type    = "number", 
                                                min     = 2, 
                                                max     = 9, 
                                                value   = 4   ),
                                        ], width=3),
                                        dbc_col([ 
                                            dcc_textarea(
                                                id          ="grid-subdivision",
                                                value       = "16 × 16 grid",
                                                readOnly    = true,
                                                disabled    = true,
                                                draggable   = false,
                                                style       = Dict("height" => "26px","resize"=> "none","textAlign" => "center","font-size" => "100%", "width"=> "100%",),
                                            ),
                                        ], width=3),

                                    ]),
                                    ], style = Dict("display" => "block"), id      = "gsub-row-id"), #none, block
                                    #3D grid resolution
                                    html_div([
                                    dbc_row([
                                        dbc_col([
                                        ], width=6),
                                        dbc_col([
                                            html_h1("P", style = Dict("textAlign" => "center","font-size" => "100%")),
                                        ], width=2),
                                        dbc_col([
                                            html_h1("T", style = Dict("textAlign" => "center","font-size" => "100%")),
                                        ], width=2),
                                        dbc_col([
                                            html_h1("X", style = Dict("textAlign" => "center","font-size" => "100%")),
                                        ], width=2),
                                    ]),
                                    dbc_row([
                                        dbc_col([
                                            html_h1("3D grid [points per axis]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ], width=6),
                                        dbc_col([
                                            dbc_input(id = "pd3d-nP-id", type = "number", min = 3, max = 65, step = 1, value = 20),
                                        ], width=2),
                                        dbc_col([
                                            dbc_input(id = "pd3d-nT-id", type = "number", min = 3, max = 65, step = 1, value = 20),
                                        ], width=2),
                                        dbc_col([
                                            dbc_input(id = "pd3d-nX-id", type = "number", min = 2, max = 65, step = 1, value = 20),
                                        ], width=2),
                                    ]),
                                    dbc_row([
                                        dbc_col([
                                        ], width=6),
                                        dbc_col([
                                            dcc_textarea(
                                                id          = "pd3d-estimate-id",
                                                value       = "",
                                                readOnly    = true,
                                                disabled    = true,
                                                draggable   = false,
                                                style       = Dict("height" => "26px","resize"=> "none","textAlign" => "center","font-size" => "100%", "width"=> "100%",),
                                            ),
                                        ], width=6),
                                    ]),
                                    ], style = Dict("display" => "none"), id      = "pd3d-resolution-id"), #none, block
                                    #refinement type
                                    html_div([
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Refinement type", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "refinement-dropdown",
                                            options = [
                                                (label = "Phases only",         value = "ph"),
                                                (label = "End-members",         value = "em"),
                                            ],
                                            value   = "ph", 
                                            clearable   = false,
                                            multi       = false),
                                        ]),
                                    ]),
                                    #refinement levels 
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Refinement levels", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dbc_input(
                                                id      = "refinement-levels",
                                                type    = "number", 
                                                min     = 0,  
                                                value   = 4   ),
                                        ]),
                                    ]),
                                    ], style = Dict("display" => "block"), id      = "display-refine-option-id"), #none, block
                                                ]),
                                    dbc_tab(    tab_id      = "pd-tab-te",
                                                label       = "Trace elements",
                                                children    = [
                                    html_div("‎ "),
                                    #Trace element predictive models
                                    html_div([
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("TE predictive model", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "tepm-dropdown",
                                            options = [
                                                (label = "true",         value = "true"),
                                                (label = "false",        value = "false"),
                                            ],
                                            value       = "false" ,
                                            clearable   =  false,
                                            multi       =  false),
                                        ]),
                                    ]),
                                    ], style = Dict("display" => "block"), id      = "tepm-row-id"), #none, block
                                    #options for trace element predictive modelling
                                    html_div([
                                        dbc_row([
                                            # this parts serves as a relay to trigger an update of the phase diagram and loading the progress bar
                                            html_div([
                                                dcc_dropdown(   id      = "kds-dropdown-trigger",
                                                options = [
                                                    (label = "O. Laurent (2012)", value = "OL"),
                                                    (label = "J. Cornet (2019)",  value = "CO"),
                                                    (label = "Yakymchuk et al. (2025)", value = "Yak25"),
                                                ],
                                                value       = "OL" ,
                                                clearable   =  false,
                                                multi       =  false),
                                            ], style = Dict("display" => "none"), id      = "KDs-relay-id"), #none, block
                                        ]),
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Upload Kd's", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([ 
                                                dcc_upload(
                                                    id          = "upload-TE-data",
                                                    children    =  html_div("Select an XLSX File"),
                                                    style       =  Dict("borderWidth" => "1px",
                                                                        "borderStyle" => "dashed",
                                                                        "borderRadius" => "5px",
                                                                        "textAlign" => "center",
                                                                        "margin" => "10px"
                                                    ),
                                                    multiple=false
                                                ),
                                            ]),
                                        ]),   
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Kd's database", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "kds-dropdown",
                                                options = [
                                                    (label = "O. Laurent (2012)", value = "OL"),
                                                    (label = "J. Cornet (2019)",  value = "CO"),
                                                    (label = "Yakymchuk et al. (2025)", value = "Yak25"),
                                                ],
                                                value       = "OL" ,
                                                clearable   =  false,
                                                multi       =  false),
                                            ]),
                                        ]),
                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Zr saturation", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "zrsat-dropdown",
                                                    options = [
                                                        (label = "none",                        value = "none"),
                                                        (label = "Watson & Harrison (1983)",    value = "WH"),
                                                        (label = "Boehnke et al. (2013)",       value = "B"),
                                                        (label = "Crisp and Berry (2022)",      value = "CB"),
                                                    ],
                                                    value       = "none" ,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("P2O5 saturation", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "P2O5sat-dropdown",
                                                    options = [
                                                        (label = "none",                            value = "none"),
                                                        (label = "Klein et al., 2026",              value = "Klein26"),
                                                        (label = "Tollari et al., 2006",            value = "Tollari06"),
                                                        (label = "Bea et al., 1992 (after HW84)",   value = "HWBea92"),
                                                    ],
                                                    value       = "none" ,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("S saturation", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "ssat-dropdown",
                                                    options = [
                                                        (label = "none",                    value = "none"),
                                                        (label = "Liu et al., 2007",        value = "Liu07"),
                                                        (label = "O'Neill, 2021",           value = "Oneill21"),
                                                    ],
                                                    value       = "none" ,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("CO2 saturation", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "co2sat-dropdown",
                                                    options = [
                                                        (label = "none",                    value = "none"),
                                                        (label = "Sun & Yao, 2026",         value = "SY26"),
                                                    ],
                                                    value       = "none" ,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Monazite saturation", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "mnzsat-dropdown",
                                                    options = [
                                                        (label = "none",                    value = "none"),
                                                        (label = "Stepanov et al., 2012",   value = "Stepanov12"),
                                                        (label = "Montel, 1993",            value = "Montel93"),
                                                        (label = "Maimaiti et al., 2019",   value = "Maimaiti19"),
                                                    ],
                                                    value       = "none" ,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),

                                        ], style = Dict("display" => "none"), id  = "zr-options-id"), #none, block
                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Options", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "eodc-options-dropdown",
                                                    options = [
                                                        (label = "Li - Exp. Koopmans 23",        value = "KP"),
                                                        (label = "Li - Exp. London 1995-2003",   value = "IL"),
                                                        (label = "Li - Nat. Baloaurd 2023",      value = "B"),
                                                        (label = "Li - Nat. Acosta-Vigil 2012",  value = "AV"),
                                                    ],
                                                    value       = "KP" ,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                            html_div([
                                                dbc_row([
                                                    dbc_col([ 
                                                        html_h1("min to max [0-1]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                    ]),
                                                    dbc_col([ 
                                                        dbc_input(
                                                            id      = "eodc-ratio-id",
                                                            type    = "number", 
                                                            min     = 0.0, 
                                                            max     =  1.0, 
                                                            value   =  0.5  ),
                                                    ]),
                                                ]),
                                                
                                            ], style = Dict("display" => "none"), id  = "eodc-ratio-display-id"), #none, block
                                        ], style = Dict("display" => "none"), id  = "eodc-options-id"), #none, block


                                    ], style = Dict("display" => "none"), id      = "tepm-options-id"), #none, block
                                                ]),
                                    dbc_tab(    tab_id      = "pd-tab-o18",
                                                label       = "Oxygen isotopes",
                                                tab_style   = ENABLE_O18 ? Dict() : Dict("display" => "none"),
                                                children    = [
                                    html_div("‎ "),
                                    dbc_row([
                                        dbc_col([
                                            html_h1("δ18O model", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([
                                            dcc_dropdown(   id      = "o18-dropdown",
                                            options = [
                                                (label = "true",         value = "true"),
                                                (label = "false",        value = "false"),
                                            ],
                                            value       = "false" ,
                                            clearable   =  false,
                                            multi       =  false),
                                        ]),
                                    ]),
                                    html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Database", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                html_h1("DBOxygen 2.0.3 (Vho et al., 2019)", style = Dict("textAlign" => "center","font-size" => "100%",  "marginTop" => 8)),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Anchor phase", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dbc_input(  id          = "o18-anchor-id",
                                                            type        = "text",
                                                            placeholder = "none: the bulk δ18O is used",
                                                            value       = ""    ),
                                            ]),
                                        ]),
                                        html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Anchor δ18O [‰]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dbc_input(  id      = "o18-anchor-delta-id",
                                                            type    = "number",
                                                            value   = 10.0  ),
                                            ]),
                                        ]),
                                        ], style = Dict("display" => "none"), id = "o18-anchor-delta-row"),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Melt model", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id          = "o18-melt-dropdown",
                                                                options     = O18_MELT_MODELS,
                                                                value       = "norm",
                                                                clearable   = false,
                                                                multi       = false),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Unmapped phases", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id          = "o18-unmapped-dropdown",
                                                                options     = O18_UNMAPPED,
                                                                value       = "exclude",
                                                                clearable   = false,
                                                                multi       = false),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("1/T² above [°C]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dbc_input(  id      = "o18-tmax-id",
                                                            type    = "number",
                                                            min     = 0.0,
                                                            value   = 900.0 ),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id = "o18-options-id"),
                                                ]),
                                    dbc_tab(    tab_id      = "pd-tab-seismic",
                                                label       = "Seismic properties",
                                                children    = [
                                    html_div("‎ "),
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Seismic averaging scheme", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "sas-dropdown",
                                            options = [
                                                (label = "VRH",         value =  0),
                                                (label = "HS",          value =  1),
                                            ],
                                            value       = 0,
                                            clearable   = false,
                                            multi       = false),
                                        ]),
                                    ]),
                                    dbc_row([
                                        dbc_col([
                                            html_h1("Weight factor", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([
                                            dbc_row([
                                            dbc_col([
                                                    dbc_input(
                                                        id      ="wf-id",
                                                        type    ="number",
                                                        min     = 0.0,
                                                        max     = 1.0,
                                                        value   = 0.5   ),
                                                ]),
                                            ]),
                                        ]),
                                    ]),
                                    dbc_row([
                                        dbc_col([
                                            html_h1("Seismic correction", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([
                                            dcc_dropdown(   id      = "seismic-cor-dropdown",
                                            options = [
                                                (label = "true",         value = true),
                                                (label = "false",        value = false),
                                            ],
                                            value       = false,
                                            clearable   =  false,
                                            multi       =  false),
                                        ]),
                                    ]),
                                    html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Aspect ratio", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dbc_row([
                                                dbc_col([
                                                        dbc_input(
                                                            id      ="aspect-ratio-id",
                                                            type    ="number",
                                                            min     = 0.0,
                                                            max     = 1.0,
                                                            value   = 0.3   ),
                                                    ]),
                                                ]),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "aspect-ratio-row-id"), #none, block
                                    html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Anelastic correction", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "anelastic-cor-dropdown",
                                                options = [
                                                    (label = "true",         value = true),
                                                    (label = "false",        value = false),
                                                ],
                                                value       = false,
                                                clearable   =  false,
                                                multi       =  false),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "anelastic-toggle-row-id"), #none, block
                                    html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Anelastic model", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "seismic-water-dropdown",
                                                options = [
                                                    (label = "Dry mantle",             value =  0),
                                                    (label = "Damp mantle",            value =  1),
                                                    (label = "Wet mantle (saturated)", value =  2),
                                                ],
                                                value       = 0,
                                                clearable   =  false,
                                                multi       =  false),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "anelastic-cor-row-id"), #none, block
                                    html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Shallow correction", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "shallow-cor-dropdown",
                                                options = [
                                                    (label = "true",         value = true),
                                                    (label = "false",        value = false),
                                                ],
                                                value       = false,
                                                clearable   =  false,
                                                multi       =  false),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "shallow-cor-row-id"), #none, block
                                    html_div([
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Fluid as melt", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "fluid-as-melt-dropdown",
                                                options = [
                                                    (label = "true",         value = true),
                                                    (label = "false",        value = false),
                                                ],
                                                value       = false,
                                                clearable   =  false,
                                                multi       =  false),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "fluid-as-melt-row-id"), #none, block
                                                ]),
                                    dbc_tab(    tab_id      = "pd-tab-solver",
                                                label       = "Solver",
                                                children    = [
                                    html_div("‎ "),
                                    #solver
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Solver", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "solver-dropdown",
                                            options = [
                                                (label = "PGE",         value = "pge"),
                                                (label = "Legacy",      value = "lp"),
                                                (label = "Hybrid",      value = "hyb")
                                            ],
                                            value="lp" ,
                                            clearable   = false,
                                            multi       = false),
                                        ]),
                                    ]),
                                    html_div([
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Optimizer", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "optimizer-dropdown",
                                                options = [
                                                    (label = "NLopt",       value = "nlopt"),
                                                    (label = "Nullspace",   value = "ns")
                                                ],
                                                value="ns" ,
                                                clearable   = false,
                                                multi       = false),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "block"), id      = "display-optimizer-id"), #none, block
                                    html_div([
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Boost mode", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "boost-mode-dropdown",
                                            options = [
                                                (label = "true",         value = true),
                                                (label = "false",        value = false),
                                            ],
                                            value       =  true,
                                            clearable   =  false,
                                            multi       =  false),
                                        ]),
                                    ]),
                                    ], style = Dict("display" => "block"), id      = "display-boost-option-id"), #none, block
                                    #verbose
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Verbose", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                        ]),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "verbose-dropdown",
                                            options = [
                                                (label = "none",        value = -1),
                                                (label = "light",       value =  0),
                                                (label = "full",        value =  1),
                                            ],
                                            value       = -1,
                                            clearable   = false,
                                            multi       = false),
                                        ]),
                                    ]),
                                                ]),
                                    ], id = "pd-param-tabs", active_tab = "pd-tab-general"),
                                ])
                            ),
                            id="collapse-PT-conditions",
                            is_open=true,
                            ),
                            dbc_row([dbc_label("", id="label-id")])                                                  
                            ]),
                        ], width=4),


                        dbc_col([ 
                        ]),

                        dbc_col([ 
                                     
                        dbc_row([dbc_button("Bulk-rock composition",id="button-bulk"),
                        dbc_collapse(
                            dbc_card(dbc_cardbody([

                                        dbc_row([
                                                dbc_col([

                                                    dbc_row([
                                                        dbc_col([ 
                                                            dcc_dropdown(   id      = "select-bulk-unit",
                                                            options = [
                                                                (label = "mol%",                value = 1),
                                                                (label = "wt%",                 value = 2),
                                                            ],
                                                            value       = 1,
                                                            style       = Dict("border" => "none"),
                                                            clearable   = false,
                                                            multi       = false),
                                                        ], width=2),


                                                        dbc_col([ 

                                                            dcc_upload(
                                                                id="upload-bulk",
                                                                children=html_div([
                                                                    "Drag and drop or select bulk-rock file",
                                                                ]),
                                                                style=Dict(
                                                                    "width"         => "100%",
                                                                    "height"        => "60px",
                                                                    "lineHeight"    => "60px",
                                                                    "borderWidth"   => "1px",
                                                                    "borderStyle"   => "dashed",
                                                                    "borderRadius"  => "5px",
                                                                    "textAlign"     => "center"
                                                                ),
                                                                # Allow multiple files to be uploaded
                                                                multiple=false
                                                            ),
                                                            dbc_alert(
                                                                "Bulk-rock(s) composition(s) successfully loaded",
                                                                id      = "output-data-uploadn",
                                                                is_open = false,
                                                                duration= 4000,
                                                            ),
                                                            dbc_alert(
                                                                "Bulk-rock(s) composition(s) failed to load, check input file format",
                                                                color="danger",
                                                                id      ="output-data-uploadn-failed",
                                                                is_open = false,
                                                                duration= 4000,
                                                            ),
                                                            # html_div(id="output-data-uploadn"),
                                                            dbc_tooltip([
                                                                html_div("An example of file providing bulk-rock compositions is given in the 'examples' folder"),
                                                                html_div("The structure of the file should comply with the following structure:"),
                                                                html_div("title::String; comments::String; db::String; sysUnit::String; oxide::Vector{String}; frac::Vector{Float64}")
                                                                        ],target="upload-bulk"),

                                                        ], width=10),


                                                    ]),


                                                    html_div("‎ "),
                                                    dbc_row([
                                                        
                                                            dbc_col([
                                                                html_div([
                                                                    html_div("X = 0", id = "pd3d-x0-label", style = Dict("display" => "none", "textAlign" => "center", "fontWeight" => "bold", "font-size" => "110%", "marginBottom" => 4)),
                                                                    dcc_dropdown(   id      = "test-dropdown",
                                                                    options = [
                                                                        Dict(   "label" => db[(db.db .== "ig"), :].title[i],
                                                                                "value" => db[(db.db .== "ig"), :].test[i]  )
                                                                                    for i=1:length(db[(db.db .== "ig"), :].test)
                                                                    ],
                                                                    value       = 0,
                                                                    clearable   = false,
                                                                    multi       = false),
                                                                ], style = Dict("display" => "block"), id      = "test-1-id"),
                                                            ]),
                                                        
                                                            dbc_col([
                                                                html_div([
                                                                    html_div("X = 1", id = "pd3d-x1-label", style = Dict("display" => "none", "textAlign" => "center", "fontWeight" => "bold", "font-size" => "110%", "marginBottom" => 4)),
                                                                    dcc_dropdown(   id      = "test-2-dropdown",
                                                                    options = [
                                                                        Dict(   "label" => db[(db.db .== "ig"), :].title[i],
                                                                                "value" => db[(db.db .== "ig"), :].test[i]  )
                                                                                    for i=1:length(db[(db.db .== "ig"), :].test)
                                                                    ],
                                                                    value       = 0,
                                                                    clearable   = false,
                                                                    multi       = false),
                                                                ], style = Dict("display" => "none"), id      = "test-2-id"),
                                                            ]),
                                                    ]),


                                                    html_div("‎ "),


                                                    dbc_row([
                                                        
                                                            dbc_col([
                                                                html_div([
                                                                    dash_datatable(
                                                                        id="table-bulk-rock",
                                                                        columns=(  [    Dict("id" =>  "oxide",          "name" =>  "oxide",         "editable" => false),
                                                                                        Dict("id" =>  "fraction",   "name" =>  "fraction",  "editable" => true)]
                                                                        ),
                                                                        data        =   [Dict(  "oxide"         => db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1][i],
                                                                                                "fraction"           => db[(db.db .== "ig") .& (db.test .== 0), :].frac[1][i])
                                                                                                    for i=1:length(db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1]) ],
                                                                        style_cell  = (textAlign="center", fontSize="140%",),
                                                                        style_header= (fontWeight="bold",),
                                                                        editable    = true,
                                                                    ),
                                                                    dbc_alert(
                                                                        "Bulk-rock covered by phase selection",
                                                                        id      = "alert-bulk-oxide-coverage",
                                                                        color   = "success",
                                                                        is_open = false,
                                                                    ),
                                                                    dbc_alert(
                                                                        "",
                                                                        id      = "alert-ds62-placeholder",
                                                                        color   = "warning",
                                                                        is_open = false,
                                                                    ),
                                                                    dbc_alert(
                                                                        "Successfully tested",
                                                                        id      ="test-id-test",
                                                                        is_open =false,
                                                                        duration=4000,
                                                                    ),

                                                                    # buffer offset
                                                                    html_div([
                                                                    html_div("‎ "),
                                                                    dbc_row([
                                                                        dbc_col([ 
                                                                            html_h1("buffer offset", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                                        ]),
                                                                        dbc_col([ 
                                                                                dbc_input(
                                                                                id      = "buffer-1-mul-id",
                                                                                type    = "number", 
                                                                                min     = -50.0, 
                                                                                max     = +50.0, 
                                                                                value   = 0.0   ),
                                                                        ]),
                                                                    ]),
                                                                    ], style = Dict("display" => "none"), id      = "buffer-1-id"), #none, block

                                                                    html_div([
                                                                    html_div("‎ "),
                                                                    dbc_row([
                                                                        dbc_col([ 
                                                                            html_h1("δ18O [‰]", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                                        ]),
                                                                        dbc_col([ 
                                                                                dbc_input(
                                                                                id      = "o18-delta-id",
                                                                                type    = "number", 
                                                                                value   = 6.0   ),
                                                                        ]),
                                                                    ]),
                                                                    ], style = Dict("display" => "none"), id      = "o18-bulk-1-id"),

                                                                ], style = Dict("display" => "block"), id      = "table-1-id"), #none, block
                                                            ]),
                                                        
                                                        
                                                        dbc_col([
                                                            html_div([
                                                                dash_datatable(
                                                                    id="table-2-bulk-rock",
                                                                    columns=(  [    Dict("id" =>  "oxide",          "name" =>  "oxide",         "editable" => false),
                                                                                    Dict("id" =>  "fraction",   "name" =>  "fraction",  "editable" => true)]
                                                                    ),
                                                                    data        =   [Dict(  "oxide"         => db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1][i],
                                                                                            "fraction"  => db[(db.db .== "ig") .& (db.test .== 0), :].frac2[1][i])
                                                                                                for i=1:length(db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1]) ],
                                                                    style_cell  = (textAlign="center", fontSize="140%",),
                                                                    style_header= (fontWeight="bold",),
                                                                    editable    = true,
                                                                ),


                                                                    # buffer offset
                                                                    html_div([
                                                                    html_div("‎ "),
                                                                    dbc_row([
                                                                        dbc_col([ 
                                                                            html_h1("buffer offset", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                                        ]),
                                                                        dbc_col([ 
                                                                                dbc_input(
                                                                                id      = "buffer-2-mul-id",
                                                                                type    = "number", 
                                                                                min     = -50.0, 
                                                                                max     = +50.0, 
                                                                                value   = 0.0   ),
                                                                        ]),
                                                                    ]),
                                                                    ], style = Dict("display" => "none"), id      = "buffer-2-id"), #none, block

                                                                    html_div([
                                                                    html_div("‎ "),
                                                                    dbc_row([
                                                                        dbc_col([ 
                                                                            html_h1("δ18O [‰]", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                                        ]),
                                                                        dbc_col([ 
                                                                                dbc_input(
                                                                                id      = "o18-delta2-id",
                                                                                type    = "number", 
                                                                                value   = 6.0   ),
                                                                        ]),
                                                                    ]),
                                                                    ], style = Dict("display" => "none"), id      = "o18-bulk-2-id"),

                                                            ], style = Dict("display" => "none"), id      = "table-2-id"), #none, block
                                                        ]),
                                                    ]),


                                                    html_div("‎ "),
                                                    dcc_textarea(
                                                        id          ="database-caption",
                                                        value       = db[(db.db .== "ig") .& (db.test .== 0), :].db[1],
                                                        readOnly    = true,
                                                        disabled    = true,
                                                        draggable   = false,
                                                        style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "resize"=> "none")
                                                    ),
                                                    dbc_alert(
                                                        "",
                                                        id      = "pd3d-bulk-x-alert",
                                                        color   = "info",
                                                        is_open = false,
                                                    ),

                                                ]),

                                                ], justify="center"),
                                                ])
                                            ),
                                            id="collapse-bulk",
                                            is_open=true,
                                    ),

                            ]),

                            html_div([
                                dbc_row([dbc_button("Trace-element composition",id="button-te"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
    
                                            dbc_row([
                                                    dbc_col([
    
                                                        dcc_upload(
                                                            id="upload-te",
                                                            children=html_div([
                                                                "Drag and drop or select trace-element file",
                                                            ]),
                                                            style=Dict(
                                                                "width"         => "100%",
                                                                "height"        => "60px",
                                                                "lineHeight"    => "60px",
                                                                "borderWidth"   => "1px",
                                                                "borderStyle"   => "dashed",
                                                                "borderRadius"  => "5px",
                                                                "textAlign"     => "center"
                                                            ),
                                                            # Allow multiple files to be uploaded
                                                            multiple=false
                                                        ),
                                                        dbc_alert(
                                                            "Trace-element composition(s) successfully loaded",
                                                            id      = "output-te-uploadn",
                                                            is_open = false,
                                                            duration= 4000,
                                                        ),
                                                        dbc_alert(
                                                            "Trace-element composition(s) failed to load, check input file format",
                                                            color="danger",
                                                            id      ="output-te-uploadn-failed",
                                                            is_open = false,
                                                            duration= 4000,
                                                        ),
    
                                                        html_div("‎ "),
                                                        dbc_row([
                                                            
                                                                dbc_col([
                                                                    html_div([
                                                                        dcc_dropdown(   id      = "test-te-dropdown",
                                                                        options = [
                                                                            Dict(   "label" => dbte.title[i],
                                                                                    "value" => dbte.test[i]  )
                                                                                        for i=1:length(dbte.test)
                                                                        ],
                                                                        value       = 0,
                                                                        clearable   = false,
                                                                        multi       = false),
                                                                    ], style = Dict("display" => "block"), id      = "test-1-te-id"),
                                                                ]),
                                                            
                                                                dbc_col([
                                                                    html_div([
                                                                        dcc_dropdown(   id      = "test-2-te-dropdown",
                                                                        options = [
                                                                            Dict(   "label" => dbte.title[i],
                                                                                    "value" => dbte.test[i]  )
                                                                                        for i=1:length(dbte.test)
                                                                        ],
                                                                        value       = 0,
                                                                        clearable   = false,
                                                                        multi       = false),
                                                                    ], style = Dict("display" => "none"), id      = "test-2-te-id"),
                                                                ]),
                                                        ]),
                                                        html_div("‎ "),
                                                        dbc_row([
                                                            
                                                                dbc_col([
                                                                    html_div([
                                                                        dash_datatable(
                                                                            id="table-te-rock",
                                                                            columns=(  [    Dict("id" =>  "elements",   "name" =>  "elements",   "editable" => false),
                                                                                            Dict("id" =>  "μg_g",        "name" =>  "μg/g",        "editable" => true)]
                                                                            ),
                                                                            data        =   [Dict(  "elements"      => dbte[(dbte.test .== 0), :].elements[1][i],
                                                                                                    "μg_g"           => dbte[(dbte.test .== 0), :].μg_g[1][i])
                                                                                                        for i=1:length(dbte[(dbte.test .== 0), :].elements[1]) ],
                                                                            style_cell  = (textAlign="center", fontSize="140%",),
                                                                            style_header= (fontWeight="bold",),
                                                                            editable    = true,
                                                                        ),
    
                                                                    ], style = Dict("display" => "block"), id      = "table-1-te-id"), #none, block
                                                                ]),
                                                            
                                                            
                                                            dbc_col([
                                                                html_div([
                                                                    dash_datatable(
                                                                        id="table-te-2-rock",
                                                                        columns=(  [    Dict("id" =>  "elements",   "name" =>  "elements",   "editable" => false),
                                                                                        Dict("id" =>  "μg_g",        "name" =>  "μg/g",        "editable" => true)]
                                                                        ),
                                                                        data        =   [Dict(  "elements"      => dbte[(dbte.test .== 0), :].elements[1][i],
                                                                                                "μg_g"           => dbte[(dbte.test .== 0), :].μg_g2[1][i])
                                                                                                    for i=1:length(dbte[(dbte.test .== 0), :].elements[1]) ],
                                                                        style_cell  = (textAlign="center", fontSize="140%",),
                                                                        style_header= (fontWeight="bold",),
                                                                        editable    = true,
                                                                    ),
    
                                                                ], style = Dict("display" => "none"), id      = "table-2-te-id"), #none, block
                                                            ]),
                                                        ]),
    
                                                    ]),
    
                                                    ], justify="center"),
                                                    ])
                                                ),
                                                id="collapse-te",
                                                is_open=true,
                                            ),
    
                                    ]),
                                ], style = Dict("display" => "none"), id      = "te-panel-id"), #none, block

                        
                            ], width=4),

                        dbc_col([ 
                        ]),

                        dbc_col([ 

                        dbc_row([   
                            dbc_button("General parameters",id="button-general-parameters",color="primary"),
                            dbc_collapse(
                                dbc_card(dbc_cardbody([

                                        dbc_col([                                                          
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Title", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                ], width=3),
                                                dbc_col([ 
                                                    dbc_input(
                                                        id              = "title-id",
                                                        type            = "text",  
                                                        value           = db[(db.db .== "ig"), :].title[1] ),            
                                                ]),
                                            ]),
                                            # update/reset title
                                            dbc_row([
                                                dbc_col([ 
                                                ], width=4),        
                                                dbc_col([ 
                                                    dbc_button(
                                                        "Update", id="update-title-button", color="light",  n_clicks=0,
                                                    ),
                                                ]),
                                                dbc_col([ 
                                                    dbc_button(
                                                        "Reset", id="reset-title-button", color="light",  n_clicks=0,
                                                    ),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_alert(
                                                    "Successfully saved references",
                                                    id      ="export-citation-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Provide a valid filename (without extension)",
                                                    color="danger",
                                                    id      ="export-citation-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                            ]),
                                            html_div("‎ "),
                                            dbc_row([
                                                # html_div([
                                                    dbc_button(
                                                        "Compute phase diagram", id="compute-button-raw", color="light", className="me-2", n_clicks=0,
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "background-color" => "#d3f2ce",
                                                                            "border"        =>"1px grey solid")
                                                    ),

                                                # ], className="overlay-container"),
                                            ]),

                                            html_div("‎ "),
                                            html_h1("Save/Load Diagram", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            html_hr(),
                                            dbc_row([
                                                dbc_col([
                                                    dbc_button("Save state", id="open-save-modal-button", color="light", n_clicks=0,
                                                        style=Dict("textAlign"=>"center","font-size"=>"100%",
                                                                   "border"=>"1px grey solid","width"=>"100%")),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_button("Load state", id="open-load-modal-button", color="light", n_clicks=0,
                                                        style=Dict("textAlign"=>"center","font-size"=>"100%",
                                                                   "border"=>"1px grey solid","width"=>"100%")),
                                                ], width=6),
                                            ]),

                                            # ── Save modal ──────────────────────────────────────────
                                            dbc_modal([
                                                dbc_modalheader(dbc_modaltitle("Save phase diagram")),
                                                dbc_modalbody([
                                                    dbc_row([
                                                        dbc_col([html_label("File name:")], width=3),
                                                        dbc_col([
                                                            dbc_input(id="save-state-filename-id", type="text",
                                                                value="my_diagram",
                                                                placeholder="e.g. my_diagram",
                                                                style=Dict("width"=>"100%")),
                                                        ]),
                                                    ]),
                                                    html_div("‎ "),
                                                    html_small("Or pick an existing save to overwrite:", style=Dict("color"=>"grey")),
                                                    dcc_dropdown(id="save-modal-existing-dropdown",
                                                        options=[], value=nothing,
                                                        placeholder="Select existing save…",
                                                        clearable=true, multi=false,
                                                        style=Dict("marginTop"=>"4px")),
                                                ]),
                                                dbc_modalfooter([
                                                    dbc_button("Save", id="save-state-diagram-button", color="primary", n_clicks=0),
                                                    dbc_button("Cancel", id="close-save-modal-button", color="secondary", n_clicks=0, className="ms-2"),
                                                ]),
                                            ], id="save-state-modal", is_open=false),

                                            # ── Load modal ──────────────────────────────────────────
                                            dbc_modal([
                                                dbc_modalheader(dbc_modaltitle("Load phase diagram")),
                                                dbc_modalbody([
                                                    html_small("Select a save:", style=Dict("color"=>"grey")),
                                                    dcc_dropdown(id="load-modal-file-dropdown",
                                                        options=[], value=nothing,
                                                        placeholder="Select a saved diagram…",
                                                        clearable=false, multi=false,
                                                        style=Dict("marginTop"=>"4px")),
                                                    html_div("‎ "),
                                                    html_small("Or type a name manually:", style=Dict("color"=>"grey")),
                                                    dbc_input(id="load-state-filename-id", type="text",
                                                        placeholder="file name (without extension)",
                                                        style=Dict("marginTop"=>"4px","width"=>"100%")),
                                                ]),
                                                dbc_modalfooter([
                                                    dbc_button("Load", id="load-state-diagram-button", color="primary", n_clicks=0),
                                                    dbc_button("Cancel", id="close-load-modal-button", color="secondary", n_clicks=0, className="ms-2"),
                                                ]),
                                            ], id="load-state-modal", is_open=false),
                                            dbc_alert(
                                                "Saved phase diagram state successfully",
                                                id      = "save-options-diagram-success",
                                                is_open = false,
                                                duration= 4000,
                                            ),
                                            dbc_alert(
                                                "Loaded phase diagram state successfully",
                                                id      = "load-options-diagram-success",
                                                is_open = false,
                                                duration= 4000,
                                            ),
                                            dbc_alert(
                                                "Phase diagram state composition(s) failed to load, check input file format",
                                                color="danger",
                                                id      ="load-options-diagram-failed",
                                                is_open = false,
                                                duration= 4000,
                                            ),
        

                                            html_div("‎ "),
                                            dcc_textarea(
                                                id          ="state-directory",
                                                value       = state_directory_text(output_dir[1]),
                                                rows        = 2,
                                                readOnly    = true,
                                                disabled    = true,
                                                draggable   = false,
                                                style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "resize"=> "none")
                                            ),


                                            dbc_row([dbc_button("",id="button-advanced", color="light"),
                                            dbc_collapse(
                                                dbc_card(dbc_cardbody([

                                                        dbc_row([
                                                            dbc_col([ 
                                                                dbc_input(
                                                                    id      = "load-exp-id",
                                                                    type    = "text", 
                                                                    style   = Dict("textAlign" => "center") ,
                                                                    value   = "filename path"   ),     
                                                            ], width=6),
                                                            dbc_col([    
                                                                dbc_button("Load W's", id="load-exp-button", color="light",  n_clicks=0,
                                                                style       = Dict( "textAlign"     => "center",
                                                                                    "font-size"     => "100%",
                                                                                    "border"        => "1px grey solid")), 
                                                            ], width=3),
                                                            dbc_col([ 
                                                                dcc_dropdown(   id      = "exp-dropdown",
                                                                                options = [
                                                                                    (label = "on",         value = true),
                                                                                    (label = "off",        value = false),
                                                                                ],
                                                                                value       = false,
                                                                                clearable   = false,
                                                                                multi       = false),
                                                            ],width=3),

                                                        ]),
                                                        dbc_alert(
                                                            "Loaded W's successfully",
                                                            id      = "load-exp-success",
                                                            is_open = false,
                                                            duration= 4000,
                                                        ),
                                                        dbc_alert(
                                                            "W's failed to load, check input file format",
                                                            color="danger",
                                                            id      ="load-exp-failed",
                                                            is_open = false,
                                                            duration= 4000,
                                                        ),

                                                    ])
                                                ),
                                                id="collapse-advanced",
                                                is_open=false,
                                                ),                                                 
                                            ])


                                        ])

                                    ])),
                                    id="collapse-general-parameters",
                                    is_open=true,
                            ),
                        ]),

                        ], width=3),
                    ]),

                ], width=12)
    ])
end