
# check if checkpoint file exists, if so return dictionary saved in
# checkpoint file
function find_checkpoint(params::DEACParameters)
    file = params.checkpoint_file
    file === nothing && return false, nothing
    check_exists = isfile(file)
    if check_exists
        check_dict = FileIO.load(file)
        return true, check_dict
    else
        return false, nothing
    end
end # find_checkpoint()


# Check if parameters that must be identical between current run and checkpoint 
# are identical
function compare_checkpoint(checkpoint_dict,params::DEACParameters,G_tuple)
    check_params = checkpoint_dict["params"]
    cor_dat = checkpoint_dict["G_tuple"]
    return check_params == params && cor_dat == G_tuple
end # compare_checkpoint()

# Deletes checkpoint file
function delete_checkpoint(params::DEACParameters)
    file = params.checkpoint_file
    file === nothing && return nothing
    if isfile(file)
        rm(file)
    end
end # delete_checkpoint()

# Save a checkpoint file
function save_checkpoint(bin_data, generations, bin_num, params::DEACParameters,G_tuple,zeroth_momentum::AbstractArray,fitness,seed_vec;
                         fit_config=nothing, fit_diagnostics=nothing, genome_bins=nothing)
    file = params.checkpoint_file
    file === nothing && return nothing
    seeds = filter(x->x≠0,seed_vec)
    chk_data = Dict{String,Any}(
        "bin_data" => bin_data,
        "generations" => generations,
        "bin_num" => bin_num,
        "params" => params,
        "G_tuple" => G_tuple,
        "zeroth" => zeroth_momentum,
        "fitness" => fitness,
        "seeds" => seeds
    )
    if fit_config !== nothing
        chk_data["fit_config"] = fit_config
        chk_data["fit_diagnostics"] = fit_diagnostics
    end
    if genome_bins !== nothing
        chk_data["moment_genomes"] = genome_bins
    end
    FileIO.save(file,chk_data)
end # save_checkpoint()

function validate_checkpoint_path(output_file, checkpoint_file)
    (output_file === nothing || checkpoint_file === nothing) && return nothing
    output_path = abspath(output_file)
    checkpoint_path = abspath(checkpoint_file)
    same_path = output_path == checkpoint_path ||
        (ispath(output_path) && ispath(checkpoint_path) && Base.samefile(output_path, checkpoint_path)) ||
        (basename(output_path) == basename(checkpoint_path) &&
         isdir(dirname(output_path)) && isdir(dirname(checkpoint_path)) &&
         Base.samefile(dirname(output_path), dirname(checkpoint_path)))
    same_path && throw(ArgumentError("output_file and checkpoint_file must be different files"))
    return nothing
end
