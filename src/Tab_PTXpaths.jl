function Tab_PTXpaths()
    html_div([
        dcc_store(id="te-ptx-computed-store", data=false),
        dcc_store(id="o18-ptx-computed-store", data=false),
        dcc_store(id="rad-ptx-computed-store", data=false),
    # dummy store used solely to persist phase (de)selection into AppData.phase_selection_cache_ptx as it changes
        dcc_store(id="phase-selection-cache-store-ptx", data=0),
        dcc_store(id="ptx-compute-version-store", data=0),
        html_div(id="classification-diagram-resize-trigger", style=Dict("display"=>"none")),
        html_div("‎ "),
        dbc_row([ 
                #= configuration column =#
                dbc_col([  

                    dbc_row([

                        dbc_button("Configuration",id="button-config"),
                        dbc_collapse(
                            dbc_card(dbc_cardbody([
                                    dbc_tabs([
                                    dbc_tab(    tab_id      = "ptx-tab-general",
                                                label       = "General",
                                                children    = [
                                        html_div("‎ "),
                                    dbc_row([
                                        dbc_col([ 
                                            html_h1("Thermodynamic database", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 2)),
                                        ],width=4),
                                        dbc_col([ 
                                            dcc_dropdown(   id      = "database-dropdown-ptx",
                                                            # options = [
                                                            #     Dict(   "label" => dba.database[i],
                                                            #             "value" => dba.acronym[i]  )
                                                            #                 for i=1:size(dba,1)
                                                            # ],
                                                            options     = dtb_dict,
                                                            value       ="mp" ,
                                                            clearable   = false,
                                                            multi       = false),
                                            ]),
                                        ]),
                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Dataset", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ],width=4),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "dataset-dropdown-ptx",
                                                                    options = [Dict(    "label"     => "ds$(d)",
                                                                                        "value"     => d )
                                                                                    for d in unique(AppData.db_inf.dataset_opt) ],
                                                                    value       = AppData.db_inf.db_dataset,
                                                                    clearable   = false,
                                                                    multi       = false),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id  = "dataset-ptx-display-id"), #none, block

                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Preset", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ],width=4),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "preset-dropdown-ptx",
                                                                    options     = TC_PRESET_OPTIONS,
                                                                    value       = "none",
                                                                    clearable   = false,
                                                                    multi       = false),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id  = "preset-dropdown-ptx-container"), #none, block

                                        dbc_row([
                                            dbc_col([
                                                html_h1("Phase selection", style = Dict("textAlign" => "center","font-size" => "120%")),
                                            ],width=4),

                                            dbc_col([ 
                                                dbc_row([  
                                                    html_h1("Solution phase", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                ]),
                            
                                                dbc_row([  
                                                    dbc_button( "", id="button-phase-selection-PTX", color="light", className="me-2", n_clicks=0,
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
                                                                        id      = "phase-selection-PTX",
                                                                        options = [Dict(    "label"     => " "*i,
                                                                                            "value"     => i )
                                                                                        for i in AppData.db_inf.ss_name ],
                                                                        value = AppData.db_inf.ss_name,
                                                                        # inline = true,
                                                                    ),
                        
                                                                ]),
                    
                                                            ])),
                                                            id="collapse-phase-selection-PTX",
                                                            is_open=false,
                                                    ),
                                                ]),
                                            ]),

                                            dbc_col([ 
                                                dbc_row([  
                                                    html_h1("Pure phase", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                ]),
                                    
                                                dbc_row([  
                                                    dbc_button( "", id="button-pure-phase-selection-PTX", color="light", className="me-2", n_clicks=0,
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
                                                                        id      = "pure-phase-selection-PTX",
                                                                        options = [],
                                                                        value = "",
                                                                        # inline = true,
                                                                    ),
                        
                                                                ]),
                    
                                                            ])),
                                                            id="collapse-pure-phase-selection-PTX",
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
                                                    html_h1("Clinopyroxene", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                ],width=4),
                                                dbc_col([ 
                                                    html_div("Omph"),
                                                ],width=3),
                                                dbc_col([ 
                                                    dbc_row(dbc_switch(label="", id="mb-cpx-switch-ptx", value=false),justify="center"),
                                                ]),
                                                dbc_col([ 
                                                    html_div("Aug"),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id      = "switch-cpx-id-ptx"), #none, block

                                        #clinopyroxene for metabasite
                                        html_div([
                                            html_div("‎ "),  
                                            dbc_row([
                                                dbc_col([ 
                                                ],width=4),

                                                dbc_col([ 
                                                    dcc_checklist(
                                                        id      ="limit-ca-opx-id-ptx",
                                                        options = [
                                                            Dict("label" => " Limit Ca-opx", "value" => "CAOPX"),
                                                        ],
                                                        value   = [""],
                                                        inline  = true,
                                                    ),
                                                    dbc_tooltip("This activate a smaller range for compositional variable of opx for the igneous database sets",target="limit-ca-opx-id-ptx"),

                                                ]),
                                                dbc_col([ 
                                                    html_div([
                                                    dbc_input(
                                                        id      = "ca-opx-val-id-ptx",
                                                        type    = "number", 
                                                        min     = 0.0, 
                                                        max     = 1.0, 
                                                        value   = 0.5   ),
                                                    ], style = Dict("marginTop" => -5)),
                                                ],width=3),

                                            ]),
                                        ], style = Dict("display" => "none"), id      = "switch-opx-id-ptx"), #none, block

                                        # buffer
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Buffer", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ],width=4),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "buffer-dropdown-ptx",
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

                                        # buffer

                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Variable buffer", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ],width=4),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "variable-buffer-ptx-id",
                                                    options = [
                                                        (label = "true",       value = true ),
                                                        (label = "false",      value = false),
                                                    ],
                                                    value       = false ,
                                                    clearable   = false,
                                                    multi       = false),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id  = "variable-buffer-display-id"), #none, block
                                    ]),
                                    dbc_tab(    tab_id      = "ptx-tab-te",
                                                label       = "Trace elements",
                                                children    = [
                                        html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("TE predictive model", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "tepm-dropdown-ptx",
                                                    options = [
                                                        (label = "true",         value = "true"),
                                                        (label = "false",        value = "false"),
                                                    ],
                                                    value       = "false",
                                                    clearable   = false,
                                                    multi       = false),
                                                ]),
                                            ]),
                                        html_div([
                                dbc_row([
                                    dbc_col([
                                        html_h1("Kd's database", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                    ],width=6),
                                    dbc_col([
                                        dcc_dropdown(   id      = "kds-dropdown-ptx",
                                                        options = [Dict("label" => "OL", "value" => "OL"),
                                                                   Dict("label" => "CO", "value" => "CO"),
                                                                   Dict("label" => "Yak25", "value" => "Yak25")],
                                                        value   = "OL",
                                                        clearable = false,
                                                        multi   = false),
                                    ]),
                                ]),

                                dbc_row([
                                    dbc_col([
                                        html_h1("Zr saturation", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                    ],width=6),
                                    dbc_col([
                                        dcc_dropdown(   id      = "zrsat-dropdown-ptx",
                                                        options = [
                                                            (label = "none",                        value = "none"),
                                                            (label = "Watson & Harrison (1983)",    value = "WH"),
                                                            (label = "Boehnke et al. (2013)",       value = "B"),
                                                            (label = "Crisp and Berry (2022)",      value = "CB"),
                                                        ],
                                                        value   = "none",
                                                        clearable = false,
                                                        multi   = false),
                                    ]),
                                ]),

                                dbc_row([
                                    dbc_col([
                                        html_h1("S saturation", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                    ],width=6),
                                    dbc_col([
                                        dcc_dropdown(   id      = "ssat-dropdown-ptx",
                                                        options = [
                                                            (label = "none",                value = "none"),
                                                            (label = "Liu et al., 2007",    value = "Liu07"),
                                                            (label = "O'Neill, 2021",       value = "Oneill21"),
                                                        ],
                                                        value   = "none",
                                                        clearable = false,
                                                        multi   = false),
                                    ]),
                                ]),

                                dbc_row([
                                    dbc_col([
                                        html_h1("P₂O₅ saturation", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                    ],width=6),
                                    dbc_col([
                                        dcc_dropdown(   id      = "P2O5sat-dropdown-ptx",
                                                        options = [
                                                            (label = "none",                            value = "none"),
                                                            (label = "Klein et al., 2026",              value = "Klein26"),
                                                            (label = "Tollari et al., 2006",            value = "Tollari06"),
                                                            (label = "Bea et al., 1992 (after HW84)",   value = "HWBea92"),
                                                        ],
                                                        value   = "none",
                                                        clearable = false,
                                                        multi   = false),
                                    ]),
                                ]),

                                dbc_row([
                                    dbc_col([
                                        html_h1("CO₂ saturation", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                    ],width=6),
                                    dbc_col([
                                        dcc_dropdown(   id      = "co2sat-dropdown-ptx",
                                                        options = [
                                                            (label = "none",            value = "none"),
                                                            (label = "Sun & Yao, 2026", value = "SY26"),
                                                        ],
                                                        value   = "none",
                                                        clearable = false,
                                                        multi   = false),
                                    ]),
                                ]),

                                dbc_row([
                                    dbc_col([
                                        html_h1("Monazite saturation", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                    ],width=6),
                                    dbc_col([
                                        dcc_dropdown(   id      = "mnzsat-dropdown-ptx",
                                                        options = [
                                                            (label = "none",                  value = "none"),
                                                            (label = "Stepanov et al., 2012", value = "Stepanov12"),
                                                            (label = "Montel, 1993",          value = "Montel93"),
                                                            (label = "Maimaiti et al., 2019", value = "Maimaiti19"),
                                                        ],
                                                        value   = "none",
                                                        clearable = false,
                                                        multi   = false),
                                    ]),
                                ]),
                                        ], style = Dict("display" => "none"), id = "tepm-options-ptx"), #none, block
                                    ]),
                                    dbc_tab(    tab_id      = "ptx-tab-o18",
                                                label       = "Oxygen isotopes",
                                                tab_style   = ENABLE_O18 ? Dict() : Dict("display" => "none"),
                                                children    = [
                                        html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("δ18O model", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "o18-dropdown-ptx",
                                                    options = [
                                                        (label = "true",         value = "true"),
                                                        (label = "false",        value = "false"),
                                                    ],
                                                    value       = "false",
                                                    clearable   = false,
                                                    multi       = false),
                                                ]),
                                            ]),
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Melt model", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "o18-melt-dropdown-ptx",
                                                                    options     = O18_MELT_MODELS,
                                                                    value       = "norm",
                                                                    clearable   = false,
                                                                    multi       = false),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Unmapped phases", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_dropdown(   id          = "o18-unmapped-dropdown-ptx",
                                                                    options     = O18_UNMAPPED,
                                                                    value       = "exclude",
                                                                    clearable   = false,
                                                                    multi       = false),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("1/T² above [°C]", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dbc_input(  id      = "o18-tmax-ptx",
                                                                type    = "number",
                                                                min     = 0.0,
                                                                value   = 900.0 ),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id = "o18-options-ptx"),
                                    ]),
                                    dbc_tab(    tab_id      = "ptx-tab-rad",
                                                label       = "Radiogenic isotopes",
                                                children    = [
                                        html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Radiogenic isotopes", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "rad-dropdown-ptx",
                                                    disabled    = true,
                                                    options = [
                                                        (label = "true",         value = "true"),
                                                        (label = "false",        value = "false"),
                                                    ],
                                                    value       = "false",
                                                    clearable   = false,
                                                    multi       = false),
                                                ]),
                                            ]),
                                            html_div("", id = "rad-te-note-ptx", style = Dict("color" => "#b00020", "marginTop" => 6)),
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Systems", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_checklist(  id          = "rad-systems-ptx",
                                                                    options     = [(label = " " * RADIOGENIC_SYSTEMS[s].ratio, value = s) for s in RADIOGENIC_ORDER],
                                                                    value       = ["Sr", "Nd"],
                                                                    inline      = true),
                                                ]),
                                            ]),
                                            html_div("Initial and assimilant ratios are set below the bulk-rock and assimilant compositions. Phases share the system ratio (no mass-dependent fractionation); it changes only through assimilation.",
                                                     style = Dict("color" => "grey", "marginTop" => 8)),
                                        ], style = Dict("display" => "none"), id = "rad-options-ptx"),
                                    ]),
                                    dbc_tab(    tab_id      = "ptx-tab-seismic",
                                                label       = "Seismic properties",
                                                children    = [
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Seismic averaging scheme", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "sas-dropdown-ptx",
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
                                                dbc_input(
                                                    id      = "wf-id-ptx",
                                                    type    = "number",
                                                    min     = 0.0,
                                                    max     = 1.0,
                                                    value   = 0.5   ),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Seismic correction", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                            ]),
                                            dbc_col([
                                                dcc_dropdown(   id      = "seismic-cor-dropdown-ptx",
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
                                                                id      ="aspect-ratio-id-ptx",
                                                                type    ="number",
                                                                min     = 0.0,
                                                                max     = 1.0,
                                                                value   = 0.3   ),
                                                        ]),
                                                    ]),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id      = "aspect-ratio-row-id-ptx"), #none, block
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Anelastic correction", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "anelastic-cor-dropdown-ptx",
                                                    options = [
                                                        (label = "true",         value = true),
                                                        (label = "false",        value = false),
                                                    ],
                                                    value       = false,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id      = "anelastic-toggle-row-id-ptx"), #none, block
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Anelastic model", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "seismic-water-dropdown-ptx",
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
                                        ], style = Dict("display" => "none"), id      = "anelastic-cor-row-id-ptx"), #none, block
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Shallow correction", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "shallow-cor-dropdown-ptx",
                                                    options = [
                                                        (label = "true",         value = true),
                                                        (label = "false",        value = false),
                                                    ],
                                                    value       = false,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id      = "shallow-cor-row-id-ptx"), #none, block
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Fluid as melt", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 8)),
                                                ]),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "fluid-as-melt-dropdown-ptx",
                                                    options = [
                                                        (label = "true",         value = true),
                                                        (label = "false",        value = false),
                                                    ],
                                                    value       = false,
                                                    clearable   =  false,
                                                    multi       =  false),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id      = "fluid-as-melt-row-id-ptx"), #none, block
                                    ]),
                                    dbc_tab(    tab_id      = "ptx-tab-solver",
                                                label       = "Solver",
                                                children    = [
                                        html_div("‎ "),
                                        #solver
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Solver", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ],width=4),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "solver-dropdown-ptx",
                                                options = [
                                                    (label = "PGE",         value = "pge"),
                                                    (label = "Legacy",      value = "lp"),
                                                    (label = "Hybrid",      value = "hyb")
                                                ],
                                                value="lp" ,
                                                clearable   = false,
                                                multi   = false),
                                            ]),
                                        ]),
                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Optimizer", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ],width=4),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "optimizer-dropdown-ptx",
                                                    options = [
                                                        (label = "NLopt",       value = "nlopt"),
                                                        (label = "Nullspace",   value = "ns")
                                                    ],
                                                    value="ns" ,
                                                    clearable   = false,
                                                    multi   = false),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id  = "display-optimizer-ptx-id"), #none, block

                                        dbc_row([
                                            dbc_col([
                                                html_h1("Specific Cp", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ],width=4),
                                            dbc_col([
                                                dcc_dropdown(   id      = "scp-dropdown-ptx",
                                                options = [
                                                    (label = "G0 (no latent heat)",         value =  0),
                                                    (label = "G_system (with latent heat)", value =  1),
                                                ],
                                                value       = 0,
                                                clearable   = false,
                                                multi       = false),
                                            ]),
                                        ]),
                                        #verbose
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Verbose", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ],width=4),
                                            dbc_col([
                                                dcc_dropdown(   id      = "verbose-dropdown-ptx",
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
                                    ], id = "ptx-config-tabs"),

                                ])),
                                id="collapse-config",
                                is_open=true,
                        ),
                    
                    ])


                    dbc_row([dbc_button("Bulk-rock composition",id="button-bulk-ptx"),
                    dbc_collapse(
                        dbc_card(dbc_cardbody([

                                    dbc_row([
                                            dbc_col([


                                            dbc_row([
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "select-bulk-unit-ptx",
                                                    options = [
                                                        (label = "mol%",                value = 1),
                                                        (label = "wt%",                 value = 2),
                                                    ],
                                                    value       = 1,
                                                    style       = Dict("border" => "none"),
                                                    clearable   = false,
                                                    multi       = false),
                                                ], width=3),


                                                dbc_col([ 
                                                    dcc_upload(
                                                        id="upload-bulk-ptx",
                                                        children=html_div([
                                                            "Drag and drop or select bulk-rock file",
                                                        ]),
                                                        style=Dict(
                                                            "width" => "100%",
                                                            "height" => "60px",
                                                            "lineHeight" => "60px",
                                                            "borderWidth" => "1px",
                                                            "borderStyle" => "dashed",
                                                            "borderRadius" => "5px",
                                                            "textAlign" => "center"
                                                        ),
                                                        # Allow multiple files to be uploaded
                                                        multiple=false
                                                    ),
                                                    dbc_alert(
                                                        "Bulk-rock(s) composition(s) successfully loaded",
                                                        id      = "output-data-uploadn-ptx",
                                                        is_open = false,
                                                        duration= 4000,
                                                    ),
                                                    dbc_alert(
                                                        "Bulk-rock(s) composition(s) failed to load, check input file format",
                                                        color="danger",
                                                        id      ="output-data-uploadn-failed-ptx",
                                                        is_open = false,
                                                        duration= 4000,
                                                    ),

                                                    dbc_tooltip([
                                                        html_div("An example of file providing bulk-rock compositions is given in the 'examples' folder"),
                                                        html_div("The structure of the file should comply with the following structure:"),
                                                        html_div("title::String; comments::String; db::String; sysUnit::String; oxide::Vector{String}; frac::Vector{Float64}")
                                                                ],target="upload-bulk-ptx"),

                                                    ], width=9),

                                                ]),

                                                html_div("‎ "),
                                                dbc_row([
                                                    dbc_col([
                                                        html_div([
                                                            dcc_dropdown(   id      = "test-dropdown-ptx",
                                                            options = [
                                                                Dict(   "label" => db[(db.db .== "ig"), :].title[i],
                                                                        "value" => db[(db.db .== "ig"), :].test[i]  )
                                                                            for i=1:length(db[(db.db .== "ig"), :].test)
                                                            ],
                                                            value       = 0,
                                                            clearable   = false,
                                                            multi       = false),
                                                        ], style = Dict("display" => "block"), id      = "test-1-id-ptx"),
                                                    ]),

                                                        
                                                    dbc_col([
                                                        html_div([
                                                            dcc_dropdown(   id      = "test-2-dropdown-ptx",
                                                            options = [
                                                                Dict(   "label" => db[(db.db .== "ig"), :].title[i],
                                                                        "value" => db[(db.db .== "ig"), :].test[i]  )
                                                                            for i=1:length(db[(db.db .== "ig"), :].test)
                                                            ],
                                                            value       = 0,
                                                            clearable   = false,
                                                            multi       = false),
                                                        ], style = Dict("display" => "none"), id      = "test-2-id-ptx"),
                                                    ]),

                                                ]),


                                                html_div("‎ "),
                                                dbc_row([
                                                        dbc_col([
                                                            html_div([
                                                                dash_datatable(
                                                                    id="table-bulk-rock-ptx",
                                                                    columns=(  [    Dict("id" =>  "oxide",      "name" =>  "oxide",     "editable" => false),
                                                                                    Dict("id" =>  "fraction",   "name" =>  "fraction",  "editable" => true)]
                                                                    ),
                                                                    data        =   [Dict(  "oxide"         => db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1][i],
                                                                                            "fraction"  => db[(db.db .== "ig") .& (db.test .== 0), :].frac[1][i])
                                                                                                for i=1:length(db[(db.db .== "ig") .& (db.test .== 0), :].oxide[1]) ],
                                                                    style_cell  = (textAlign="center", fontSize="140%",),
                                                                    style_header= (fontWeight="bold",),
                                                                    editable    = true,
                                                                ),
                                                                dbc_alert(
                                                                    "Bulk-rock covered by phase selection",
                                                                    id      = "alert-bulk-oxide-coverage-ptx",
                                                                    color   = "success",
                                                                    is_open = false,
                                                                ),
                                                                dbc_alert(
                                                                    "",
                                                                    id      = "alert-ds62-placeholder-ptx",
                                                                    color   = "warning",
                                                                    is_open = false,
                                                                ),

                                                                # buffer offset
                                                                html_div([
                                                                html_div([
                                                                html_div("‎ "),
                                                                dbc_row([
                                                                    dbc_col([ 
                                                                        html_h1("buffer offset", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                                    ]),
                                                                    dbc_col([ 
                                                                            dbc_input(
                                                                            id      = "buffer-1-mul-id-ptx",
                                                                            type    = "number", 
                                                                            min     = -50.0, 
                                                                            max     = +50.0, 
                                                                            value   = 0.0   ),
                                                                    ]),
                                                                ]),
                                                                ], style = Dict("display" => "none"), id  = "buffer-1-id-ptx"), #none, block
                                                                ], style = Dict("display" => "none"), id  = "variable-buffer-display-id2"), #none, block

                                                                html_div([
                                                                html_div("‎ "),
                                                                dbc_row([
                                                                    dbc_col([ 
                                                                        html_h1("δ18O [‰]", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                                    ]),
                                                                    dbc_col([ 
                                                                            dbc_input(
                                                                            id      = "o18-delta-ptx",
                                                                            type    = "number", 
                                                                            value   = 6.0   ),
                                                                    ]),
                                                                ]),
                                                                ], style = Dict("display" => "none"), id  = "o18-bulk-1-id-ptx"),
                                                rad_ratio_rows("-ptx", "r0")...,


                                                            ], style = Dict("display" => "block"), id      = "table-1-id-ptx"), #none, block

                                                        ]),
                                                        dbc_col([
                                                            html_div([
                                                                dash_datatable(
                                                                    id="table-2-bulk-rock-ptx",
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
                                                                                id      = "buffer-2-mul-id-ptx",
                                                                                type    = "number", 
                                                                                min     = -50.0, 
                                                                                max     = +50.0, 
                                                                                value   = 0.0   ),
                                                                        ]),
                                                                    ]),
                                                                    ], style = Dict("display" => "none"), id      = "buffer-2-id-ptx"), #none, block

                                                                html_div([
                                                                html_div("‎ "),
                                                                dbc_row([
                                                                    dbc_col([ 
                                                                        html_h1("δ18O assimilant [‰]", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                                    ]),
                                                                    dbc_col([ 
                                                                            dbc_input(
                                                                            id      = "o18-delta-assim-ptx",
                                                                            type    = "number", 
                                                                            value   = 6.0   ),
                                                                    ]),
                                                                ]),
                                                                ], style = Dict("display" => "none"), id  = "o18-bulk-2-id-ptx"),
                                                rad_ratio_rows("-ptx", "r2"; label_suffix = " assimilant")...,

                                                            ], style = Dict("display" => "none"), id      = "table-2-id-ptx"), #none, block
                                                        ]),

                                                ]),


                                                html_div("‎ "),
                                                dcc_textarea(
                                                    id="database-caption-ptx",
                                                    value       = db[(db.db .== "ig") .& (db.test .== 0), :].db[1],
                                                    readOnly    = true,
                                                    disabled    = true,
                                                    draggable   = false,
                                                    style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "resize"=> "none")
                                                ),

                                            ]),

                                            ], justify="center"),
                                            ])
                                        ),
                                        id="collapse-bulk-ptx",
                                        is_open=true,
                                ),

                        ])

                    html_div([
                        dbc_row([dbc_button("Classification diagram options",id="button-classification-diagram-options-ptx"),
                        dbc_collapse(
                            dbc_card(dbc_cardbody([
                                dbc_row([
                                    dbc_col([
                                        html_h1("Colormap", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                    ], width=5),
                                    dbc_col([
                                        dcc_dropdown(   id          = "classification-diagram-colormap",
                                                        options     = vcat(
                                                                        [Dict("label" => name, "value" => name) for name in ["blackbody","Blues","cividis","Greens","Greys","hot","jet","RdBu","Reds","viridis","YlGnBu","YlOrRd"]],
                                                                        [Dict("label" => "- R.J. Tamblyn colormaps -", "value" => "separator", "disabled" => true)],
                                                                        [Dict("label" => name, "value" => name) for name in ["Pink","Sunset","Dawn","Almeria","Almeria Extended","Almeria Red","Almeria Blue"]],
                                                                    ),
                                                        value       = "jet",
                                                        clearable   = false,
                                                        placeholder = "Colormap"),
                                    ]),
                                ]),
                                html_div("‎ "),
                                dbc_row([
                                    dbc_col([
                                        html_h1("Field", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                    ], width=5),
                                    dbc_col([
                                        dcc_dropdown(   id          = "classification-diagram-field",
                                                        options     = [
                                                            Dict("label" => "Point number",    "value" => "point"),
                                                            Dict("label" => "Pressure",         "value" => "pressure"),
                                                            Dict("label" => "Temperature",      "value" => "temperature"),
                                                            Dict("label" => "liq [mol%]",       "value" => "liq_mol"),
                                                            Dict("label" => "liq [wt%]",        "value" => "liq_wt"),
                                                            Dict("label" => "liq [vol%]",       "value" => "liq_vol"),
                                                        ],
                                                        value       = "temperature",
                                                        clearable   = false,
                                                        multi       = false),
                                    ]),
                                ]),
                            ])),
                            id="collapse-classification-diagram-options-ptx",
                            is_open=true,
                        ),
                        ]),
                    ], id="classification-diagram-options-container-ptx", style = Dict("display" => "none"))

                dbc_row([dbc_button("Trace-element composition",id="button-te-ptx"),
                dbc_collapse(
                    dbc_card(dbc_cardbody([

                        html_div("‎ "),
                        dcc_upload(
                            id="upload-te-ptx",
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
                            multiple=false
                        ),
                        dbc_alert(
                            "Trace-element composition(s) successfully loaded",
                            id      = "output-te-uploadn-ptx",
                            is_open = false,
                            duration= 4000,
                        ),
                        dbc_alert(
                            "Trace-element composition(s) failed to load, check input file format",
                            color   = "danger",
                            id      = "output-te-uploadn-ptx-failed",
                            is_open = false,
                            duration= 4000,
                        ),
                        html_div("‎ "),
                        html_h1("Initial TE bulk composition [μg/g]", style = Dict("textAlign" => "center","font-size" => "110%")),
                        dbc_row([
                            dbc_col([
                                dcc_dropdown(   id      = "test-te-dropdown-ptx",
                                                options = [
                                                    Dict("label" => AppData.dbte.title[i], "value" => AppData.dbte.test[i])
                                                    for i = 1:size(AppData.dbte, 1)
                                                ],
                                                value       = 0,
                                                clearable   = false,
                                                multi       = false),
                            ]),
                        ]),
                        dbc_row([
                            dash_datatable(
                                id          = "table-te-rock-ptx",
                                columns     = [
                                    Dict("id" => "elements", "name" => "element",  "editable" => false),
                                    Dict("id" => "μg_g",     "name" => "μg/g",     "editable" => true ),
                                ],
                                data        = [Dict("elements" => AppData.dbte.elements[1][i],
                                                    "μg_g"     => AppData.dbte.μg_g[1][i])
                                               for i = 1:length(AppData.dbte.elements[1])],
                                style_cell  = (textAlign="center", fontSize="120%",),
                                style_header= (fontWeight="bold",),
                                editable    = true,
                                page_size   = 10,
                            ),
                        ]),

                        dbc_collapse([
                            html_div("‎ "),
                            html_h1("Assimilant TE bulk composition [μg/g]", style = Dict("textAlign" => "center","font-size" => "110%")),
                            dbc_row([
                                dcc_dropdown(   id      = "test-te-2-dropdown-ptx",
                                                options = [
                                                    Dict("label" => AppData.dbte.title[i], "value" => AppData.dbte.test[i])
                                                    for i = 1:size(AppData.dbte, 1)
                                                ],
                                                value       = 0,
                                                clearable   = false,
                                                multi       = false),
                            ]),
                            dbc_row([
                                dash_datatable(
                                    id          = "table-te-2-rock-ptx",
                                    columns     = [
                                        Dict("id" => "elements", "name" => "element",  "editable" => false),
                                        Dict("id" => "μg_g",     "name" => "μg/g",     "editable" => true ),
                                    ],
                                    data        = [Dict("elements" => AppData.dbte.elements[1][i],
                                                        "μg_g"     => AppData.dbte.μg_g2[1][i])
                                                   for i = 1:length(AppData.dbte.elements[1])],
                                    style_cell  = (textAlign="center", fontSize="120%",),
                                    style_header= (fontWeight="bold",),
                                    editable    = true,
                                    page_size   = 10,
                                ),
                            ]),
                        ], id="collapse-assim-te-ptx", is_open=false),


                    ])),
                    id="collapse-te-ptx",
                    is_open=true,
                ),
                ], style = Dict("display" => "none"), id = "tepm-section-ptx")



                ], width=3),

                dbc_col([  

                    dbc_row([ 
                        dbc_col([  
                        ]),

                        #= path options =# 
                        dbc_col([ 

                            dbc_row([

                                dbc_button("Path options",id="button-path-opt"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([
                                        # resolution is number of computational steps between two points
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Resolution", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([ 
                                                    dbc_input(
                                                    id      = "n-steps-id-ptx",
                                                    type    = "number", 
                                                    min     = 1, 
                                                    max     = 1024, 
                                                    value   = 32  ),
                                            ]),
                                        ]),                               
                                        # PTX mode
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("P-T-X Mode", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "mode-dropdown-ptx",
                                                options = [
                                                    (label = "Equilibrium",                 value = "eq"),
                                                    (label = "Fractional melting",          value = "fm"),
                                                    (label = "Fractional crystallization",  value = "fc"), 
                                                ],
                                                value       = "eq",
                                                clearable   =  false,
                                                multi       =  false    ),
                                            ]),
                                        ]),

                                        # PTX mode
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Assimilation", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dcc_dropdown(   id      = "assimilation-dropdown-ptx",
                                                options = [
                                                    (label = "true",           value = "true"),
                                                    (label = "false",          value = "false"),
                                                ],
                                                value       = "false",
                                                clearable   =  false,
                                                multi       =  false    ),
                                            ]),
                                        ]),

                                        # unit basis for assimilation blending and melt/solid extraction mass balance
                                        # -- only meaningful for fractional melting/crystallization, so only shown then
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Cumulate/Connectivity unit", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                    dcc_dropdown(   id      = "calc-unit-ptx",
                                                    options = [
                                                        (label = "mol",         value = "mol"),
                                                        (label = "wt",          value = "wt"),
                                                        (label = "vol",         value = "vol"),
                                                    ],
                                                    value       = "mol",
                                                    clearable   =  false,
                                                    multi       =  false    ),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id      = "show-calc-unit-id"), #none, block
                                        # connectivity threshold for fracitonal melting
                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Connectivity threshold [mol%]", id = "connectivity-label-id", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([ 
                                                        dbc_input(
                                                        id      = "connectivity-id",
                                                        type    = "number", 
                                                        min     = 0, 
                                                        max     = 100.0, 
                                                        value   = 7.0   ),
                                                ]),
                                            ]), 
                                        ], style = Dict("display" => "none"), id      = "show-connectivity-id"), #none, block

                                        # residual threshold for fractional melting: once melt fraction reaches the
                                        # connectivity threshold, melt is drained down to this (lower) fraction instead
                                        html_div([
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Residual Threshold [mol%]", id = "residual-threshold-label-id", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([
                                                        dbc_input(
                                                        id      = "residual-threshold-id",
                                                        type    = "number",
                                                        min     = 0,
                                                        max     = 100.0,
                                                        value   = 7.0   ),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "none"), id      = "show-residual-threshold-id"), #none, block

                                        # residual fraction for fractional crystallization
                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Residual rock fraction [mol%]", id = "residual-label-id", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([ 
                                                        dbc_input(
                                                        id      = "residual-id",
                                                        type    = "number", 
                                                        min     = 0, 
                                                        max     = 100.0, 
                                                        value   = 0.0   ),
                                                ]),
                                            ]), 
                                        ], style = Dict("display" => "none"), id      = "show-residual-id"), #none, block

                                        html_div([
                                            dbc_row([
                                                dbc_col([ 
                                                    html_h1("Isentropic", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                ], width=6),
                                                dbc_col([ 
                                                    dcc_dropdown(   id      = "isentropic-dropdown-ptx",
                                                    options = [
                                                        (label = "true",           value = true),
                                                        (label = "false",          value = false),
                                                    ],
                                                    value       = false,
                                                    clearable   =  false,
                                                    multi       =  false    ),
                                                ]),
                                            ]),
                                        ], style = Dict("display" => "block"), id      = "show-isentropic-id"), #none, block

                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Solidus H₂O-saturated", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dcc_dropdown(   id      = "ptx-watsat-dropdown",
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
                                                ], width=6),
                                                dbc_col([
                                                    dbc_input(
                                                        id      = "ptx-watsat-val-id",
                                                        type    = "number",
                                                        min     =  0.0,
                                                        max     =  100.0,
                                                        value   =  0.0  ),
                                                ]),
                                            ]),

                                        ], style = Dict("display" => "none"), id  = "ptx-watsat-display-id"), #none, block

                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_button("Compute path",id="compute-path-button", color="light", className="me-2", n_clicks=0,
                                            style       = Dict( "textAlign"     => "center",
                                                                "font-size"     => "100%",
                                                                "background-color" => "#d3f2ce",
                                                                "border"        =>"1px grey solid")), 
                                        ]),
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Save path", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),    
                                            ], width=4),
                                            dbc_col([ 
                                                dbc_input(
                                                    id      = "Filename-all-ptx-id",
                                                    type    = "text", 
                                                    style   = Dict("textAlign" => "center") ,
                                                    value   = "filename"   ),     
                                            ], width=4),
                                            # dbc_col([    
                                            #     dbc_button("Table", id="save-all-table-ptx-button", color="light",  n_clicks=0,
                                            #     style       = Dict( "textAlign"     => "center",
                                            #                         "font-size"     => "100%",
                                            #                         "border"        =>"1px grey solid")), 
                                            #     dcc_download(id="download-all-table-ptx-text"),  
                                            # ], style=Dict("padding"=>"0px", "margin"=>"0px", "width"=>"auto")),
                                            dbc_col([    
                                                dbc_button("csv", id="save-all-csv-ptx-button", color="light",  n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid")), 
                                                dcc_download(id="download-all-csv-ptx-text"),  

                                                dbc_button("csv line", id="save-all-csv-inlined-ptx-button", color="light",  n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid")), 
                                                dcc_download(id="download-all-csv-inlined-ptx-text"),  
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_alert(
                                                "Successfully saved all data points information",
                                                id      ="data-all-table-ptx-save",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Provide a valid filename (without extension)",
                                                color="danger",
                                                id      ="data-all-save-table-ptx-failed",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Successfully saved all data points information",
                                                id      ="data-all-csv-ptx-save",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Provide a valid filename (without extension)",
                                                color="danger",
                                                id      ="data-all-save-csv-ptx-failed",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Successfully saved all data points information",
                                                id      ="data-all-csv-inlined-ptx-save",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Provide a valid filename (without extension)",
                                                color="danger",
                                                id      ="data-all-save-csv-inlined-ptx-failed",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                        ]),
                                        # html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Save cumulate", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                            ], width=4),
                                            dbc_col([ 
                                                dbc_input(
                                                    id      = "export-removed-id-ptx",
                                                    type    = "text", 
                                                    style   = Dict("textAlign" => "center") ,
                                                    value   = "filename"   ),     
                                            ], width=4),
                                            dbc_col([    
                                                dbc_button("csv file", id="export-removed-button-ptx", color="light",  n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid")), 
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_alert(
                                                "Successfully saved removed composition information",
                                                id      ="export-removed-save-ptx",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Provide a valid filename (without extension)",
                                                color="danger",
                                                id      ="export-removed-failed-ptx",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                        ]),
                                        html_div([
                                            # html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Save trace elements", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                                ], width=4),
                                                dbc_col([
                                                    dbc_input(
                                                        id      = "Filename-te-ptx-id",
                                                        type    = "text",
                                                        style   = Dict("textAlign" => "center") ,
                                                        value   = "filename"   ),
                                                ], width=4),
                                                dbc_col([
                                                    dbc_button("csv file", id="save-te-csv-ptx-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")),
                                                    dbc_tooltip([
                                                        html_div("Save trace-element data along the PTX path"),
                                                        html_div("Requires trace elements to be computed first")],target="save-te-csv-ptx-button"),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_alert(
                                                    "Successfully saved trace-element data",
                                                    id      ="data-te-csv-ptx-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Provide a valid filename (without extension)",
                                                    color="danger",
                                                    id      ="data-te-save-csv-ptx-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Compute trace elements first",
                                                    color="warning",
                                                    id      ="data-te-save-csv-ptx-not-computed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                            ]),
                                            # html_div("‎ "),
                                            dbc_row([
                                                dbc_col([
                                                    html_h1("Save cumulate TE", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                                ], width=4),
                                                dbc_col([
                                                    dbc_input(
                                                        id      = "Filename-te-cumulate-ptx-id",
                                                        type    = "text",
                                                        style   = Dict("textAlign" => "center") ,
                                                        value   = "filename"   ),
                                                ], width=4),
                                                dbc_col([
                                                    dbc_button("csv file", id="save-te-cumulate-csv-ptx-button", color="light",  n_clicks=0,
                                                    style       = Dict( "textAlign"     => "center",
                                                                        "font-size"     => "100%",
                                                                        "border"        =>"1px grey solid")),
                                                    dbc_tooltip([
                                                        html_div("Save integrated cumulate trace-element composition along the PTX path"),
                                                        html_div("Requires trace elements to be computed first")],target="save-te-cumulate-csv-ptx-button"),
                                                ]),
                                            ]),
                                            dbc_row([
                                                dbc_alert(
                                                    "Successfully saved cumulate trace-element data",
                                                    id      ="data-te-cumulate-csv-ptx-save",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Provide a valid filename (without extension)",
                                                    color="danger",
                                                    id      ="data-te-cumulate-save-csv-ptx-failed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                                dbc_alert(
                                                    "Compute trace elements first",
                                                    color="warning",
                                                    id      ="data-te-cumulate-save-csv-ptx-not-computed",
                                                    is_open =false,
                                                    duration=4000,
                                                ),
                                            ]),
                                        ], style = Dict("display" => "none"), id = "te-export-buttons-ptx"),

                                        # html_div("‎ "),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Export references", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),    
                                            ], width=4),
                                            dbc_col([ 
                                                dbc_input(
                                                    id      = "export-citation-id-ptx",
                                                    type    = "text", 
                                                    style   = Dict("textAlign" => "center") ,
                                                    value   = "filename"   ),     
                                            ], width=4),
                                            dbc_col([    
                                                dbc_button("bibtex file", id="export-citation-button-ptx", color="light",  n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid")), 
                                                dbc_tooltip([
                                                    html_div("Saving list of citation for the computed phase diagram"),
                                                    html_div("Output path and progress are displayed in the Julia terminal")],target="export-citation-button"),
                                            ]),
                                        ]),
    
                                        dbc_row([
                                            dbc_alert(
                                                "Successfully saved all data points information",
                                                id      ="export-citation-save-ptx",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                            dbc_alert(
                                                "Provide a valid filename (without extension)",
                                                color="danger",
                                                id      ="export-citation-failed-ptx",
                                                is_open =false,
                                                duration=4000,
                                            ),
                                        ]),
                                    ])),
                                    id="collapse-path-opt",
                                    is_open=true,
                                ),                                  
                            ]),
                            html_div("‎ ")

                        ], width=4),
                        dbc_col([  
                        ]),

                        #= path definition =#
                        dbc_col([ 
                        
                            dbc_row([

                                dbc_button("Path definition",id="button-pathdef"),
                                dbc_collapse(
                                dbc_card(dbc_cardbody([


                                    dbc_row([
                                        dbc_col([ 
                                            dbc_row([
                                                html_h1("Pressure [kbar]", id = "solidus-pressure-label-id", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 4)),
                                            ]),
                                            dbc_row([
                                                html_h1("Tolerance [K]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 4)),
                                            ]),
                                            dbc_row([
                                                dbc_button("Find solidus",id="find-solidus-button", color="light", className="me-2", n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px lightgray solid")), 
                                            ]),
                                        ],width=6),
                                        dbc_col([ 
                                        ],width=1),
                                        dbc_col([ 
                                            dbc_row([
                                                dbc_input(
                                                id      = "solidus-pressure-val-id",
                                                type    = "number", 
                                                min     = 0.001, 
                                                max     = 100.01, 
                                                value   = 10.0   ),
                                            ]),
                                            dbc_row([
                                                dbc_input(
                                                id      = "solidus-tolerance-val-id",
                                                type    = "number", 
                                                min     = 1e-8, 
                                                max     = 1.0, 
                                                value   = 1e-2   ),
                                            ]),
                                            dbc_row([
                                                dcc_textarea(
                                                    id="display-solidus-textarea",
                                                    value       = "",
                                                    readOnly    = true,
                                                    disabled    = true,
                                                    draggable   = false,
                                                    style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "height" => 24, "resize"=> "none")
                                                ),
                                            ]),


                                        ]),
                                    ]),

                                    dbc_row([
                                        dbc_col([
                                            dbc_row([
                                                dbc_button("Find liquidus",id="find-liquidus-button", color="light", className="me-2", n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px lightgray solid")),
                                            ]),
                                        ],width=6),
                                        dbc_col([
                                        ],width=1),
                                        dbc_col([
                                            dbc_row([
                                                dcc_textarea(
                                                    id="display-liquidus-textarea",
                                                    value       = "",
                                                    readOnly    = true,
                                                    disabled    = true,
                                                    draggable   = false,
                                                    style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "height" => 24, "resize"=> "none")
                                                ),
                                            ]),


                                        ]),
                                    ]),

                                    html_div("‎ "),
                                    dbc_row([
                                        dbc_col([
                                            dbc_row([
                                                dbc_button("Get O at liquidus",id="get-o-liquidus-button", color="light", className="me-2", n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px lightgray solid")),
                                            ]),
                                        ],width=6),
                                        dbc_col([
                                        ],width=1),
                                        dbc_col([
                                            dbc_row([
                                                dcc_textarea(
                                                    id="display-o-liquidus-textarea",
                                                    value       = "",
                                                    readOnly    = true,
                                                    disabled    = true,
                                                    draggable   = false,
                                                    style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "height" => 24, "resize"=> "none")
                                                ),
                                            ]),
                                        ]),
                                    ]),
                                    dbc_alert(
                                        "Oxygen fugacity could not be fixed at the liquidus",
                                        color   ="danger",
                                        id      ="o-liquidus-failed",
                                        is_open =false,
                                        duration=4000,
                                    ),

                                    html_div("‎ "),
                                    html_h1("Define path", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 4)),
                                    html_hr(),
                                    html_div([
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Starting Temp. [°C]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 4)),
                                            ],width=7),
                                            dbc_col([ 
                                                dbc_input(
                                                id      = "starting-temperature-isoS-id",
                                                type    = "number", 
                                                min     = 1.0, 
                                                max     = 3000.0, 
                                                value   = 800.0   ),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "show-isopathdef-id"), #none, block    
                                    
                                    html_div([
                                        dbc_row([

                                            dash_datatable(
                                                id      = "ptx-table",
                                                columns =[  Dict("name" => "P_kbar",  "id"   => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                                            Dict("name" => "T_°C",    "id"   => "col-2", "deletable" => false, "renamable" => false, "type" => "numeric")],
                                                data=[
                                                    Dict("col-1" => 10.0,    "col-2"   => 1200.0, Symbol("col-3") => 0.0, Symbol("col-4") => 0.0),
                                                    Dict("col-1" => 2.0,   "col-2"   => 600.0, Symbol("col-3") => 0.0, Symbol("col-4") => 0.0),
                                                ],
                                                style_table     = (overflowX="auto",),
                                                style_cell      = (textAlign="center", fontSize="140%",),
                                                style_header    = (fontWeight="bold",),
                                                editable        = true,
                                                row_deletable   = true
                                            ),

                                        ]),
                                        dbc_row([
                                            dbc_button("Add new point",id="add-row-button", color="light", className="me-2", n_clicks=0,
                                            style       = Dict( "textAlign"     => "center",
                                                                "font-size"     => "100%",
                                                                "border"        =>"1px lightgray solid")),
                                        ]),
                                        html_div("‎ "),
                                        dbc_row([
                                            dcc_upload(
                                                id="upload-path-ptx",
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
                                                id      = "upload-path-ptx-success",
                                                color   = "success",
                                                is_open = false,
                                                duration= 4000,
                                            ),
                                            dbc_alert(
                                                "Path failed to load, check input file format",
                                                id      = "upload-path-ptx-failed",
                                                color   = "danger",
                                                is_open = false,
                                                duration= 4000,
                                            ),
                                        ]),

                                        # html_hr(),
                                        html_div("‎ "),
                                        dbc_row([
                                            dbc_button("Add phase extraction", id="adv-pathdef-button", color="light", className="me-2", n_clicks=0,
                                            style       = Dict( "textAlign"     => "center",
                                                                "font-size"     => "100%",
                                                                "border"        =>"1px lightgray solid")),
                                        ]),
                                        dbc_row([
                                            dbc_offcanvas(
                                                [
                                                    html_h1("Per-phase extraction thresholds", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                    html_div("Cap a mineral's modal proportion along the path -- once its proportion exceeds the threshold at a step, only the excess is removed from the bulk composition that step.", style = Dict("font-size" => "90%", "color" => "grey")),
                                                    dbc_row([
                                                        dbc_col([
                                                            html_h1("Re-minimize after capping", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                        ], width=8),
                                                        dbc_col([
                                                            dcc_dropdown(   id      = "adv-reminimize-dropdown-ptx",
                                                                            options = [
                                                                                (label = "true",  value = true),
                                                                                (label = "false", value = false),
                                                                            ],
                                                                            value       = false,
                                                                            clearable   = false,
                                                                            multi       = false),
                                                        ], width=4),
                                                    ]),
                                                    html_div("When true, each capped point is re-equilibrated with the post-extraction bulk, so the plotted phase proportion is pinned at the threshold instead of showing the pre-cap value. When false (default), the point's own equilibrium is left untouched and only the bulk carried into the next step is reduced -- matching how fractional melting/crystallization already display.", style = Dict("font-size" => "80%", "color" => "grey")),
                                                    html_hr(),

                                                    dash_datatable(
                                                        id      = "ptx-table-adv",
                                                        columns =[  Dict("name" => "P_kbar",  "id"   => "col-1", "deletable" => false, "renamable" => false, "type" => "numeric"),
                                                                    Dict("name" => "T_°C",    "id"   => "col-2", "deletable" => false, "renamable" => false, "type" => "numeric")],
                                                        data=[
                                                            Dict("col-1" => 10.0,    "col-2"   => 1200.0, Symbol("col-3") => 0.0, Symbol("col-4") => 0.0),
                                                            Dict("col-1" => 2.0,   "col-2"   => 600.0, Symbol("col-3") => 0.0, Symbol("col-4") => 0.0),
                                                        ],
                                                        style_table     = (overflowX="auto",),
                                                        style_cell      = (textAlign="center", fontSize="110%",),
                                                        style_header    = (fontWeight="bold",),
                                                        editable        = true,
                                                        row_deletable   = false
                                                    ),

                                                    html_div("‎ "),
                                                    html_h1("Add phase threshold", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                    dbc_row([
                                                        dbc_col([
                                                            html_h1("Phase", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                            dcc_dropdown(   id      = "adv-phase-dropdown-ptx",
                                                                            options = [],
                                                                            clearable   = false,
                                                                            multi       = false),
                                                        ], width=5),
                                                        dbc_col([
                                                            html_h1("Unit", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                            dcc_dropdown(   id      = "adv-unit-dropdown-ptx",
                                                                            options = [
                                                                                (label = "mol", value = "mol"),
                                                                                (label = "wt",  value = "wt"),
                                                                                (label = "vol", value = "vol"),
                                                                            ],
                                                                            value       = "mol",
                                                                            clearable   = false,
                                                                            multi       = false),
                                                        ], width=3),
                                                        dbc_col([
                                                            html_h1("Threshold [%]", style = Dict("textAlign" => "center","font-size" => "100%")),
                                                            dbc_input(
                                                                id      = "adv-threshold-val-ptx",
                                                                type    = "number",
                                                                min     = 0.0,
                                                                max     = 100.0,
                                                                value   = 5.0   ),
                                                        ], width=4),
                                                    ]),
                                                    html_div("‎ "),
                                                    dbc_row([
                                                        dbc_button("Add column", id="add-threshold-col-button-ptx", color="light", className="me-2", n_clicks=0,
                                                        style       = Dict( "textAlign"     => "center",
                                                                            "font-size"     => "100%",
                                                                            "background-color" => "#d3f2ce",
                                                                            "border"        =>"1px grey solid")),
                                                        dbc_alert(
                                                            "This phase already has a threshold column",
                                                            color   = "warning",
                                                            id      = "add-threshold-col-warning-ptx",
                                                            is_open = false,
                                                            duration= 4000,
                                                        ),
                                                    ]),

                                                    html_div("‎ "),
                                                    html_h1("Remove phase threshold", style = Dict("textAlign" => "center","font-size" => "120%")),
                                                    dbc_row([
                                                        dbc_col([
                                                            dcc_dropdown(   id      = "remove-threshold-dropdown-ptx",
                                                                            options = [],
                                                                            clearable   = false,
                                                                            multi       = false),
                                                        ], width=8),
                                                        dbc_col([
                                                            dbc_button("Remove", id="remove-threshold-col-button-ptx", color="light", n_clicks=0,
                                                            style       = Dict( "textAlign"     => "center",
                                                                                "font-size"     => "100%",
                                                                                "border"        =>"1px grey solid")),
                                                        ], width=4),
                                                    ]),

                                                    dcc_store(id="phase-threshold-store-ptx", data=[]),
                                                ],

                                                id          = "adv-pathdef-canvas",
                                                title       = "Advanced path definition",
                                                is_open     = false,
                                                placement   = "start",
                                                style   = Dict( "width"             => "480px",
                                                                "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                            ),
                                        ]),

                                    ], style = Dict("display" => "block"), id      = "show-pathdef-id"), #none, block

                                ])),
                                id="collapse-pathdef",
                                is_open=true,
                                ),
                                                                                
                            ])

                        ], width=3),
                        dbc_col([  
                        ]),

                        #= path preview and display options =#                                                                            
                        dbc_col([ 
                        
                            dbc_row([

                                dbc_button("Path preview",id="button-path"),
                                dbc_collapse(
                                dbc_card(dbc_cardbody([
                                    html_div([
                                        dbc_row([
                                            path_plot(),
                                        ]),
                                    ], style = Dict("display" => "block"), id      = "show-pathpreview-id"), #none, block    
                                    html_div([
                                        dbc_row([
                                            path_isoS_plot(),
                                        ]),
                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Starting entropy [kJ/K]", style = Dict("textAlign" => "center","font-size" => "120%",  "marginTop" => 4)),
                                            ]),
                                            dbc_col([ 
                                                dcc_textarea(
                                                    id="display-entropy-textarea",
                                                    value       = "",
                                                    readOnly    = true,
                                                    disabled    = true,
                                                    draggable   = false,
                                                    style       = Dict("textAlign" => "center","font-size" => "100%", "width"=> "100%", "height" => 24, "resize"=> "none")
                                                ),
                                            ]),
                                        ]),
                                    ], style = Dict("display" => "none"), id      = "show-isopathpreview-id"), #none, block    
                                ])),
                                    id="collapse-path",
                                    is_open=true,
                                ),                                                
                            ]),
                            dbc_row([
                                dbc_button("Display options",id="button-disp-opt"),
                                dbc_collapse(
                                    dbc_card(dbc_cardbody([

                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("System unit", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([ 
                                                dcc_dropdown(   id      = "sys-unit-ptx",
                                                options = [
                                                    (label = "mol%",  value = "mol"),
                                                    (label = "wt%",   value = "wt"),
                                                    (label = "vol%",  value = "vol"), 
                                                ],
                                                value       = "mol",
                                                clearable   =  false,
                                                multi       =  false    ),
                                            ]),
                                        ]),

                                        dbc_row([
                                            dbc_col([ 
                                                html_h1("Color options", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([ 
                                                dbc_button("Modify phase colors",id="style-canvas-button", color="light",  n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid",
                                                                    "width"         => "100%" )), 
                                            ]),
                                        ]),


                                        dbc_row([    
                                            dbc_offcanvas(
                                                [
                                                    dbc_col([ 
                                                        dbc_row([
                                                            dbc_button("Save colors/styles",id="save-color-style", color="light", className="me-2", n_clicks=0,
                                                            style       = Dict( "textAlign"     => "center",
                                                                                "font-size"     => "100%",
                                                                                "background-color" => "#d3f2ce",
                                                                                "border"        =>"1px grey solid")), 
                                                            dbc_alert(
                                                            "Successfully saved colors/styles",
                                                            id      ="color-style-save",
                                                            is_open =false,
                                                            duration=4000,
                                                        ),
                                                        html_div("‎ "),
                                                        ]),
                                                    ], width=11),
                                                    dbc_row([
                                                        html_h1("Recompute PTX path to apply changes!", style=Dict("textAlign" => "center", "font-size" => "120%")),  # Add header here
                                                    ]),
                                                    dbc_row([
                                                        dbc_col([ 
                                                           html_div(create_color_table(AppData.mineral_style[1]), id="ph-names-container")
                                                        ], width=8),
                                                        dbc_col([ 
                                                           html_div(create_color_selec(AppData.mineral_style[1]), id="ph-selec-container")
                                                        ], width=2),

                                                        dbc_col([ 
                                                            dbc_input(
                                                                type    = "color",
                                                                id      = "colorpicker-mineral-id",
                                                                value   =  "white",
                                                                style   =  Dict("height" => "$((24 + 6) * (length(collect(keys(AppData.mineral_style[1])))+1))px", "padding" => "0", "margin" => "0" )
                                                            )
                                                        ], width=1),
            
                                                    ])
                                                ],

                                                id          = "style-canvas",
                                                title       = "Color/style options",
                                                is_open     = false,
                                                placement   = "start",
                                                style   = Dict( "width"             => "320px",
                                                                "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                            ),
                                        ]),

                                        dbc_row([
                                            dbc_col([
                                                html_h1("Phase order", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=6),
                                            dbc_col([
                                                dbc_button("Modify phase order",id="button-phase-order-ptx", color="light",  n_clicks=0,
                                                style       = Dict( "textAlign"     => "center",
                                                                    "font-size"     => "100%",
                                                                    "border"        =>"1px grey solid",
                                                                    "width"         => "100%" )),
                                            ]),
                                        ]),
                                        dbc_row([
                                            dbc_offcanvas(
                                                [
                                                    dbc_row([
                                                        html_h1("Stacking order (area/bar plots)", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 4)),
                                                    ]),
                                                    dbc_row([
                                                        dbc_col([
                                                            html_div(create_order_table(AppData.mineral_order[1], AppData.mineral_order[1]), id="phase-order-container")
                                                        ], width=9),
                                                        dbc_col([
                                                            dbc_button("▲", id="phase-order-up-id", color="light", size="sm", n_clicks=0,
                                                                style = Dict("width" => "100%", "border" => "1px grey solid", "margin-bottom" => "4px")),
                                                            dbc_button("▼", id="phase-order-down-id", color="light", size="sm", n_clicks=0,
                                                                style = Dict("width" => "100%", "border" => "1px grey solid")),
                                                        ], width=3),
                                                    ]),
                                                    dbc_row([
                                                        dbc_button("Reset to alphabetical", id="phase-order-reset-id", color="light", n_clicks=0,
                                                            style = Dict("textAlign" => "center", "font-size" => "100%", "border" => "1px grey solid", "margin-top" => "8px")),
                                                    ]),
                                                    dbc_row([
                                                        dbc_button("Save order", id="save-phase-order-id", color="light", n_clicks=0,
                                                            style = Dict("textAlign" => "center", "font-size" => "100%", "background-color" => "#d3f2ce", "border" => "1px grey solid", "margin-top" => "8px")),
                                                        dbc_alert(
                                                            "Successfully saved phase order",
                                                            id      = "phase-order-save-alert",
                                                            is_open = false,
                                                            duration= 4000,
                                                        ),
                                                    ]),
                                                    dcc_store(id="phase-order-store", data=0),
                                                ],

                                                id          = "phase-order-canvas",
                                                title       = "Phase order",
                                                is_open     = false,
                                                placement   = "end",
                                                style   = Dict( "width"             => "320px",
                                                                "background-color"  => "rgba(255, 255, 255, 1.0)"),
                                            ),
                                        ]),
                                    ])),
                                    id="collapse-disp-opt",
                                    is_open=true,
                                )
                             ]),
                        ], width=4),
                    ]),
                    # html_div("‎ "),
                    dbc_tabs([
                        dbc_tab(label="PTX path", children=[

                            dbc_row([                                                                                     
                                dbc_col([

                                        dbc_card(dbc_cardbody([
                                            dbc_row([

                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Stable phase fraction", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 16)),
                                                    ],width=10),
                                                    dbc_col([ 
                                                        dcc_dropdown(   id      = "display-mode",
                                                                        options = [
                                                                            (label = "stacked bars",   value = "bars"),
                                                                            (label = "stacked lines",  value = "stacked"),
                                                                            (label = "lines",    value = "lines"),
                                                                        ],
                                                                        value=     "stacked" ,
                                                                        clearable   = false,
                                                                        multi       = false),
                                                    ],width=2),
                                                ]),
                                                dbc_row([
                                                    html_hr(),
                                                    html_div("‎ "),
                                                ]),
svg_export_button_row("ptx-plot"),
                                                dbc_row([
                                                    PTX_plot(),
                                                    dcc_store(id = "ptx-plot-rescale"),
                                                ]),
                                            ]),

                                            dbc_row([
                                                dbc_row([
                                                    dbc_col([
                                                        html_h1("Selected field across path", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 16)),
                                                    ],width=10),
                                                    dbc_col([
                                                        dcc_dropdown(   id      = "ptx-field-dropdown",
                                                                        options = vcat(field_dropdown_options(), ENABLE_O18 ? [(label = "δ18O", value = "o18")] : [], [(label = "Trace elements", value = "te")]),
                                                                        value       = "rho" ,
                                                                        clearable   = false,
                                                                        multi       = false),
                                                    ],width=2),
                                                ]),
                                                dbc_row([
                                                    dbc_col([
                                                        html_div(o18_selector("-ptxf"), style = Dict("display" => "none"), id = "show-o18-ptxf-id"),
                                                        html_div(te_selector("-ptxf"),  style = Dict("display" => "none"), id = "show-te-ptxf-id"),
                                                    ], width = Dict("size" => 6, "offset" => 6)),
                                                ]),
                                                dbc_row([
                                                    html_hr(),
                                                    html_div("‎ "),
                                                ]),
svg_export_button_row("ptx-field-plot"),
                                                dbc_row([
                                                    PTX_field_plot()
                                                ]),
                                            ]),

                                            dbc_row([
                                                html_div([                                                     
                                                    dbc_row([
                                                        html_div("‎ "),
                                                    ]),
                                                    dbc_row([
                                                        dbc_col([
                                                            html_h1("Extracted phase fraction (integrated)", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 16)),
                                                        ],width=10),
                                                        dbc_col([ 
                                                            dcc_dropdown(   id      = "ext-display-mode",
                                                                            options = [
                                                                                (label = "stacked bars",    value = "bars"),
                                                                                (label = "stacked lines",  value = "stacked"),
                                                                                (label = "lines",    value = "lines"),
                                                                            ],
                                                                            value       = "bars" ,
                                                                            clearable   = false,
                                                                            multi       = false),
                                                        ],width=2),
                                                    ]),
                                                    dbc_row([
                                                        html_hr(),
                                                        html_div("‎ "),
                                                    ]),
svg_export_button_row("ptx-extracted-plot"),
                                                    dbc_row([
                                                        PTX_extracted_plot(),
                                                        dcc_store(id = "ptx-extracted-plot-rescale"),
                                                    ]),
                                                ], style = Dict("display" => "none"), id      = "show-fracphases-id"), #none, block   
                                            ]),                                                        
                                        ])),

                                ], width=12),
                            ]),

                        ]),
                        dbc_tab(label="Phase composition", children=[
                            dbc_row([                                                                                     
                                dbc_col([
                                    # html_div("‎ "),
                                    # dbc_row([
                                        dbc_card(dbc_cardbody([
                                            dbc_row([
                                                html_h1("Stable phase composition", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 8)),
                                                html_hr(),
                                                html_div("‎ "),
                                            ]),
svg_export_button_row("ptx-frac-plot"),
                                            dbc_row([
                                                dbc_col([ 
                                                    PTX_frac_plot()
                                                ], width=10)

                                                dbc_col([ 
                                                    html_div("‎ "),
                                                    html_div("‎ "),
                                                    html_div("‎ "),
                                                    dbc_card(dbc_cardbody([

                                                        # mineral list
                                                        dcc_checklist(
                                                            id      = "phase-selector-id",
                                                            options = [],
                                                            value   = [],
                                                        )

                                                    ])),

                                                ], width=2)
                                            ]),
                                            dbc_row([
                                                html_div("‎ "),
                                                # html_hr(),
                                                html_h1("Extracted composition", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 8)),
                                                html_hr(),
                                                html_div("‎ "),
                                            ]),
                                            dbc_tabs([
                                                dbc_tab(label="Stepwise", children=[
                                                    dbc_row([                                                                                     
                                                        dbc_col([
                
svg_export_button_row("ptx-removed-plot"),
                                                            dbc_row([
                                                                dbc_card(dbc_cardbody([
                                                                    PTX_removed_plot()
                                                                ])),
                                                            ]),
                                                    ], width=12),
                                                    ]),
                                                ]),
                                                dbc_tab(label="Integrated", children=[
                                                    dbc_row([                                                                                     
                                                        dbc_col([
                
svg_export_button_row("ptx-removed-int-plot"),
                                                            dbc_row([
                                                                dbc_card(dbc_cardbody([
                                                                    PTX_removed_int_plot()
                                                                ])),
                                                            ]),
                                                    ], width=12),
                                                    ]),
                                                ]),
                                            ]), 


                                        ])),

                                    # ]),      
                                
                                ], width=12),
                            ]),
                        ]),
                        # dbc_tab(label="Removed composition", children=[

                        # ]),

                        dbc_tab(label="Classification diagrams", tab_id="classification-diagrams-tab", children=[
                            dbc_col([
                                dbc_card(dbc_cardbody([
                                    dbc_row([
                                        html_h1("Total alkali-silica diagram", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 8)),
                                        html_hr(),
                                        html_div("‎ "),
                                    ]),
svg_export_button_row("TAS-plot"),
                                    dbc_row([
                                        TAS_plot()
                                    ]),
svg_export_button_row("TAS-pluto-plot"),
                                    dbc_row([
                                        TAS_pluto_plot()
                                    ]),
svg_export_button_row("AFM-plot"),
                                    dbc_row([
                                        AFM_plot()
                                    ]),
                                ])),
                            ]),
                        ]),
                        dbc_tab(label="Trace Elements", id="te-tab-ptx", disabled=true, children=[
                            dbc_row([
                                dbc_col([
                                    dbc_card(dbc_cardbody([
                                        dbc_row([
                                            html_h1("Trace Element Spectrum", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 8)),
                                            html_hr(),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                dbc_row([
                                                    dbc_col([
                                                        dcc_dropdown(id="show-spectrum-te-ptx",
                                                            options = ["ree","all"],
                                                            value   = "ree",
                                                            clearable = false, multi = false),
                                                    ], width=3),
                                                    dbc_col([
                                                        dcc_dropdown(id="normalization-te-ptx",
                                                            options = te_norm_options(["bulk", "chondrite", "pm_sm89", "pm_ms95"]),
                                                            value   = "chondrite",
                                                            clearable = false, multi = false),
                                                    ], width=3),
                                                ]),
                                                dbc_input(id="te-ptx-step-id", type="number", min=1, max=10000, value=1,
                                                          style = Dict("display" => "none")),
                                                dbc_row([
                                                    dcc_graph(
                                                        id     = "pt-path-te-ptx",
                                                        figure = plot(GenericTrace[], Layout()),
                                                        config = PlotConfig(displayModeBar=false),
                                                        style  = Dict("height" => "160px"),
                                                    ),
                                                ]),
svg_export_button_row("ree-spectrum-ptx"),
                                                dbc_row([
                                                    dcc_graph(
                                                        id     = "ree-spectrum-ptx",
                                                        figure = plot(GenericTrace[], Layout()),
                                                        config = PlotConfig(displayModeBar=false),
                                                        style  = Dict("height" => "280px"),
                                                    ),
                                                ]),
                                                dbc_row([
                                                    dbc_card([
                                                        dcc_markdown(id="te-ptx-step-info", children="", style=Dict("white-space" => "pre")),
                                                    ]),
                                                ]),
                                                dbc_row([
                                                    html_h1("TE evolution along path", style = Dict("textAlign" => "center","font-size" => "160%", "marginTop" => 12)),
                                                    html_hr(),
                                                ]),
                                                dbc_row([
                                                    dbc_col([
                                                        dcc_dropdown(id="te-evol-element-ptx",
                                                            options=[], value=nothing,
                                                            placeholder="Select element...",
                                                            clearable=false, multi=false),
                                                    ], width=4),
                                                    dbc_col([
                                                        dcc_dropdown(id="te-evol-phase-ptx",
                                                            options=[], value=nothing,
                                                            placeholder="Select phase/concentration...",
                                                            clearable=false, multi=true),
                                                    ], width=8),
                                                ]),
svg_export_button_row("te-evol-ptx"),
                                                dbc_row([
                                                    dcc_graph(
                                                        id     = "te-evol-ptx",
                                                        figure = plot(GenericTrace[], Layout()),
                                                        config = PlotConfig(displayModeBar=false),
                                                        style  = Dict("height" => "280px"),
                                                    ),
                                                ]),
                                                dbc_row([
                                                    html_h1("Field builder", style = Dict("textAlign" => "center","font-size" => "160%", "marginTop" => 12)),
                                                    html_hr(),
                                                ]),
                                                dbc_row([
                                                    dbc_col([
                                                        dbc_input(id="te-fieldbuilder-formula-ptx", type="text",
                                                            value="[M_Dy] / [M_Yb]",
                                                            placeholder="e.g. [M_Dy] / [M_Yb]"),
                                                    ], width=5),
                                                    dbc_col([
                                                        dcc_dropdown(id="te-fieldbuilder-norm-ptx",
                                                            options=te_norm_options(["none", "bulk", "chondrite", "pm_sm89", "pm_ms95"]),
                                                            value="none", clearable=false, multi=false),
                                                    ], width=3),
                                                    dbc_col([
                                                        dbc_button("Compute and display",
                                                            id="te-fieldbuilder-button-ptx",
                                                            color="light", className="me-2", n_clicks=0,
                                                            style=Dict("font-size"=>"100%","border"=>"1px grey solid")),
                                                    ], width=4),
                                                ]),
                                                dbc_row([
                                                    dbc_col([
                                                        dcc_markdown(children="""
**Syntax** — wrap each term in `[ ]` with prefix `_` element:
- `[M_La]` → Cliq (melt)  |  `[S_La]` → Csol (solid)  |  `[C0_La]` → bulk
- `[opx_La]` → mineral phase (use phase name from dropdown above)

*Examples:* `[M_Dy] / [M_Yb]`  ·  `log([M_La] / [M_Lu])`  ·  `[M_Eu] / sqrt([M_Sm] * [M_Gd])`
                                                        """,
                                                        style=Dict("font-size"=>"100%","color"=>"grey")),
                                                    ]),
                                                ]),
svg_export_button_row("te-fieldbuilder-ptx"),
                                                dbc_row([
                                                    dcc_graph(
                                                        id     = "te-fieldbuilder-ptx",
                                                        figure = plot(GenericTrace[], Layout()),
                                                        config = PlotConfig(displayModeBar=false),
                                                        style  = Dict("height" => "280px"),
                                                    ),
                                                ]),
                                            ], width=12),
                                        ]),
                                    ])),
                                ], width=12),
                            ]),
                        ]),
                        dbc_tab(label="δ18O", id="o18-tab-ptx", disabled=true, tab_style = ENABLE_O18 ? Dict() : Dict("display" => "none"), children=[
                            dbc_row([
                                dbc_col([
                                    dbc_card(dbc_cardbody([
                                        dbc_row([
                                            html_h1("δ18O evolution along path", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 8)),
                                            html_hr(),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                dcc_dropdown(id="o18-evol-phase-ptx",
                                                    options=[], value=["sys"],
                                                    placeholder="Select phases...",
                                                    clearable=false, multi=true),
                                            ], width=12),
                                        ]),
svg_export_button_row("o18-evol-ptx"),
                                        dbc_row([
                                            dcc_graph(
                                                id     = "o18-evol-ptx",
                                                figure = plot(GenericTrace[], Layout()),
                                                config = PlotConfig(displayModeBar=false),
                                                style  = Dict("height" => "360px"),
                                            ),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Step", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=2),
                                            dbc_col([
                                                dbc_input(id="o18-step-ptx", type="number", min=1, value=1),
                                            ], width=2),
                                            dbc_col([
                                                html_div("Click a point of the evolution plot or enter a step", style = Dict("color" => "grey", "marginTop" => 8)),
                                            ], width=8),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                dcc_graph(  id      = "o18-step-plot-ptx",
                                                            figure  = plot(GenericTrace[], Layout()),
                                                            config  = PlotConfig(displayModeBar=false)),
                                            ], width=7),
                                            dbc_col([
                                                dbc_card([
                                                    dcc_markdown(id="o18-step-info-ptx", children="", style=Dict("white-space" => "pre")),
                                                ]),
                                            ], width=5),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Save δ18O table", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=3),
                                            dbc_col([
                                                dbc_input(id="Filename-o18-ptx-id", type="text", style = Dict("textAlign" => "center"), value="filename"),
                                            ], width=4),
                                            dbc_col([
                                                dbc_button("csv file", id="save-o18-csv-ptx-button", color="light", n_clicks=0,
                                                    style = Dict("textAlign" => "center", "font-size" => "100%", "border" => "1px grey solid")),
                                            ], width=2),
                                            dbc_col([
                                                dbc_alert("δ18O table saved in the output directory", id="data-o18-csv-ptx-save", is_open=false, duration=4000),
                                                dbc_alert("Provide a valid filename (without extension)", color="danger", id="data-o18-csv-ptx-failed", is_open=false, duration=4000),
                                            ], width=3),
                                        ]),
                                    ])),
                                ], width=12),
                            ]),
                        ]),
                        dbc_tab(label="Radiogenic isotopes", id="rad-tab-ptx", disabled=true, children=[
                            dbc_row([
                                dbc_col([
                                    dbc_card(dbc_cardbody([
                                        dbc_row([
                                            html_h1("Radiogenic isotopes along path", style = Dict("textAlign" => "center","font-size" => "200%", "marginTop" => 8)),
                                            html_hr(),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("x axis", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                dcc_dropdown(id="rad-x-ptx", options=[], value="step", clearable=false, multi=false),
                                            ], width=4),
                                            dbc_col([
                                                html_h1("y axis", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                                dcc_dropdown(id="rad-y-ptx", options=[], value=[], clearable=false, multi=true),
                                            ], width=8),
                                        ]),
svg_export_button_row("rad-plot-ptx"),
                                        dbc_row([
                                            dcc_graph(
                                                id     = "rad-plot-ptx",
                                                figure = plot(GenericTrace[], Layout()),
                                                config = PlotConfig(displayModeBar=false),
                                                style  = Dict("height" => "380px"),
                                            ),
                                        ]),
                                        dbc_row([
                                            dbc_col([
                                                html_h1("Save table", style = Dict("textAlign" => "center","font-size" => "120%", "marginTop" => 8)),
                                            ], width=3),
                                            dbc_col([
                                                dbc_input(id="Filename-rad-ptx-id", type="text", style = Dict("textAlign" => "center"), value="filename"),
                                            ], width=4),
                                            dbc_col([
                                                dbc_button("csv file", id="save-rad-csv-ptx-button", color="light", n_clicks=0,
                                                    style = Dict("textAlign" => "center", "font-size" => "100%", "border" => "1px grey solid")),
                                            ], width=2),
                                            dbc_col([
                                                dbc_alert("Table saved in the output directory", id="data-rad-csv-ptx-save", is_open=false, duration=4000),
                                                dbc_alert("Provide a valid filename (without extension)", color="danger", id="data-rad-csv-ptx-failed", is_open=false, duration=4000),
                                            ], width=3),
                                        ]),
                                    ])),
                                ], width=12),
                            ]),
                        ]),
                    ], id="ptx-main-tabs"),




                ], width=9),


            ]),

    ])

end

