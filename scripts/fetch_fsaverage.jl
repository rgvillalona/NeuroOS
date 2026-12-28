# SPDX-License-Identifier: AGPL-3.0-or-later
# Download the FreeSurfer fsaverage template files that simulate.jl reads (from the OpenNeuro
# ds000248 derivatives) and check each against its SHA-256 checksum.
#
# Usage: julia --project=. scripts/fetch_fsaverage.jl [data/fsaverage]
#
# A file that is already present with the right checksum is kept. A missing or corrupt file is
# downloaded to a temporary name, checked and then moved into place; after one failed retry the
# script stops and names the file.

using Downloads
using SHA

const BASE_URL = "https://s3.amazonaws.com/openneuro.org/ds000248/derivatives/freesurfer/subjects/fsaverage/"

const TEMPLATE_FILES = [
    "surf/lh.white"               => "c80741da738b70bc0ab1e0dcd6e8eec3d3d9f22af5812c38120a8ce4fb9fa7d3",
    "surf/rh.white"               => "4e6e74efbd851e3b23a943c28b062acb3395341ac02156a4d1078d735b55e295",
    "surf/lh.pial"                => "9cb004f61a2eeb977b1b595ad6de6656afdfc1f37ade0c00a8dde91e990a0f29",
    "surf/rh.pial"                => "4f752701f74c1626ee3b6239046b9aa793ca4e87c6ae9a6b74a233c04e651212",
    "surf/lh.inflated"            => "ce534434e04bf5cc7de314cad411ea723a34a92c748d0397b08ffa2385d111b2",
    "surf/rh.inflated"            => "63572d5f4ce9dec4466b38aa4ca40d0be1457a14584efdb76adcfb370fb24240",
    "surf/lh.sphere"              => "fddcf0eeecc6e0f62142164f7c0ac24fda1f0be8cb653d3f037970184c5ba98f",
    "label/lh.aparc.annot"        => "39b1acde9a32b4227631eb51cbcd8dff84e2138c57bf9f96d74026f2c17f1480",
    "label/rh.aparc.annot"        => "6a326aed325d313e6e0d10f67630efcd8d3b8343c50d3e108e005f626614badb",
    "bem/inner_skull.surf"        => "42d40682b5bce1cb41ea551d819b1290a905667fa97dae75c07642ccb86460f9",
    "bem/outer_skull.surf"        => "c1b10c1e6ba4a46bf3540684d15a129071916bd366a7a012d0baa398421696d4",
    "bem/outer_skin.surf"         => "a66fcfdf3fb4bef0c5cbf546ca9161459474fb37a25af7129e285fdb7707d736",
    "bem/fsaverage-fiducials.fif" => "0043895fd3167871a947a43019228ee30060c0335967df63f571c0e71bf344a3",
]

sha256_file(path) = open(io -> bytes2hex(sha256(io)), path)

function fetch_one(dest::AbstractString, rel::AbstractString, hash::AbstractString; base::AbstractString=BASE_URL)
    path = joinpath(dest, split(rel, '/')...)
    if isfile(path) && sha256_file(path) == hash
        println("$rel: already present, checksum OK")
        return :present
    end
    mkpath(dirname(path))
    tmp = path * ".part"
    for attempt in 1:2
        try
            Downloads.download(base * rel, tmp)
            if sha256_file(tmp) == hash
                mv(tmp, path; force=true)
                println("$rel: downloaded, checksum OK")
                return :downloaded
            end
            println("$rel: checksum mismatch on attempt $attempt")
        catch err
            println("$rel: download failed on attempt $attempt ($(sprint(showerror, err)))")
        finally
            isfile(tmp) && rm(tmp)
        end
    end
    error("could not fetch $rel with the expected checksum; check the network connection and rerun")
end

function main(args)
    dest = isempty(args) ? joinpath("data", "fsaverage") : args[1]
    for (rel, hash) in TEMPLATE_FILES
        fetch_one(dest, rel, hash)
    end
    println("all $(length(TEMPLATE_FILES)) template files are present in $dest")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
