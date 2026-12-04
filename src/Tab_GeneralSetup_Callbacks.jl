#=~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
#   Project      : MAGEMinApp
#   License      : GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007
#   Developers   : Nicolas Riel, Boris Kaus
#   Contributors : Dominguez, H., Moyen, J-F.
#   Organization : Institute of Geosciences, Johannes-Gutenberg University, Mainz
#   Contact      : nriel[at]uni-mainz.de
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ =#

function resolve_output_dir(path::AbstractString)
    p = expanduser(String(strip(path)))
    return joinpath(normpath(joinpath(launch_dir[1], p)), "")
end

function prepare_output_dir(path::AbstractString)
    mkpath(path)
    probe = tempname(path; cleanup = false)
    touch(probe)
    rm(probe; force = true)
    return path
end

output_dir_prefs_path() = joinpath(mageminapp_user_dir(), "output_dir.json")

function load_output_dir_pref(default::AbstractString; path::AbstractString = output_dir_prefs_path())
    isfile(path) || return String(default)
    try
        dir = JSON.parse(read(path, String))["output_dir"]
        return prepare_output_dir(joinpath(String(dir), ""))
    catch e
        @warn "Saved output directory cannot be used, using default" path=path exception=e
        return String(default)
    end
end

function save_output_dir_pref(dir::AbstractString; path::AbstractString = output_dir_prefs_path())
    try
        mkpath(dirname(path))
        tmp = path * ".tmp"
        open(tmp, "w") do io
            JSON.print(io, Dict("output_dir" => dir), 2)
        end
        mv(tmp, path; force = true)
        return true
    catch e
        @warn "Failed to save output directory preference" path=path exception=e
        return false
    end
end

state_directory_text(dir) = "State directory: $(abspath(state_dir()))\nOutput directory: $(dir)"

function Tab_GeneralSetup_Callbacks(app)

    callback!(
        app,
        Output("state-directory2",     "value"),
        Output("state-directory-2",    "value"),
        Output("pd3d-output-dir",      "children"),
        Output("state-directory",      "value"),
        Output("output-dir-active",    "data"),
        Output("output-dir-feedback",  "children"),
        Input("apply-output-dir-button", "n_clicks"),
        Input("state-directory2",      "n_submit"),
        State("state-directory2",      "value"),

        prevent_initial_call = false,
    ) do n_clicks, n_submit, path

        global output_dir

        current(msg) = (output_dir[1], "Figure directory: $(output_dir[1])", "Directory: $(output_dir[1])",
                        state_directory_text(output_dir[1]), output_dir[1], msg)

        if something(n_clicks, 0) == 0 && something(n_submit, 0) == 0
            return current("")
        end

        if path === nothing || isempty(strip(path))
            return current("Path cannot be empty - keeping $(output_dir[1])")
        end

        resolved = resolve_output_dir(path)
        try
            prepare_output_dir(resolved)
        catch e
            return current("Cannot write to $(resolved) ($(sprint(showerror, e))) - keeping $(output_dir[1])")
        end

        output_dir[1] = resolved
        saved = save_output_dir_pref(resolved)
        return current("Output directory set to $(resolved)" * (saved ? "" : " (could not be remembered for the next session)"))
    end

    callback!(
        """
        function(value, active) {
            var norm = function(s) { return (s || '').trim().replace(/[\\/\\\\]+\$/, ''); };
            if (active === null || active === undefined) { return ''; }
            return norm(value) === norm(active) ? '' : 'Not applied yet - press Enter or click Apply.';
        }
        """,
        app,
        Output("output-dir-pending",   "children"),
        Input("state-directory2",      "value"),
        Input("output-dir-active",     "data"),
    )

    return app
end
