# The TAP server's registered endpoint uses HTTP.
const LESIA_URL = "http://voparis-tap-planeto.obspm.fr/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT%20%2A%20FROM%20tnosarecool.epn_core%20WHERE%20instrument_host_name%3D%27Herschel%27"
const SBNAF_URL = "https://ird.konkoly.hu/data/public.csv"
const PART_XV_URL = "https://arxiv.org/html/2002.12712v3"
const SBNAF_REFERENCES = Set(split("D14 F13 FT20 K13 L10 L13 L16 LIM10 M10 M19A MM12 P12 P15 SS12 SS17 V12 V14 V18"))

const LESIA_COLUMNS = (:granule_uid, :obs_id, :target_name, :alt_target_name,
    :instrument_host_name, :instrument_name, :time_min, :time_max, :spectral_range_min,
    :spectral_range_max, :phase_min, :phase_max, :target_distance_min, :target_distance_max,
    :sun_distance_min, :sun_distance_max, :flux, :flux_sigma_plus, :flux_sigma_minus,
    :color_indicator, :bib_reference, :comment)

const SBNAF_COLUMNS = (:naifid, :targetname, :alt_target_name, :observatory_project,
    :instrument_detector, :observation_IDs, :observation_mid_time, :band_filter,
    :reference_wavelengths_micron, :heliocentric_distance_r, :obscentric_distance_delta,
    :phase_angle_alpha, :calibrated_inband_flux_Jy, :inband_flux_error_Jy,
    :colour_correction_factor, :colour_corrected_flux_density, :absolute_flux_error,
    :documents_references, :quality_flags, :comments_remarks)

function catalog_cache()
    local_cache = joinpath(dirname(@__DIR__), "data", "tnos-are-cool")
    return isdir(local_cache) ? local_cache : joinpath(first(DEPOT_PATH), "herschel", "tnos-are-cool")
end

function catalog_spec(source)
    source === :lesia && return ("lesia.csv", LESIA_URL, LESIA_COLUMNS)
    source === :sbnaf && return ("sbnaf.csv", SBNAF_URL, SBNAF_COLUMNS)
    source === :part_xv && return ("part-xv.html", PART_XV_URL, ())
    throw(ArgumentError("catalog source must be :lesia, :sbnaf, or :part_xv"))
end

function catalog_csv(path, columns)
    rows = CSV.Rows(path; select=collect(columns), types=String, stripwhitespace=true, strict=true)
    names = CSV.Tables.schema(rows).names
    absent = setdiff(columns, names)
    isempty(absent) || error("catalog $(basename(path)) is missing columns: $(join(absent, ", "))")
    return rows
end

"""
    download_tno_fluxes(source=:lesia; cache_dir, refresh=false, input=nothing)

Cache one public flux catalog and return its local path. Use `:lesia` for the
project TAP table, `:sbnaf` for the SBNAF export, or `:part_xv` for the Part XV
author table. An existing file
is reused unless `refresh=true`. Supply `input` to seed the cache from a local
source file. The default cache lives under the first Julia depot, or uses an
existing `data/tnos-are-cool` directory in the package checkout.
"""
function download_tno_fluxes(source=:lesia; cache_dir=catalog_cache(), refresh=false, input=nothing)
    filename, url, columns = catalog_spec(source)
    destination = joinpath(cache_dir, filename)
    isfile(destination) && !refresh && isnothing(input) && return destination
    mkpath(cache_dir)
    mktemp(cache_dir) do path, io
        close(io)
        isnothing(input) ? Downloads.download(url, path; timeout=180) : cp(input, path; force=true)
        rows = source === :part_xv ? part_xv_rows(path) : catalog_csv(path, columns)
        isempty(rows) && error("the $source flux catalog is empty")
        # The temporary file is on the same filesystem as the cache entry.
        Base.Filesystem.rename(path, destination)
    end
    return destination
end

catalog_number(x) = ismissing(x) ? missing : something(tryparse(Float64, x), missing)

function catalog_geometry(r, Δ, α)
    any(ismissing, (r, Δ, α)) && return missing
    return Geometry(r, Δ, abs(α))
end

function lesia_row(row)
    v = catalog_number(row.flux)
    plus = catalog_number(row.flux_sigma_plus)
    minus = abs(catalog_number(row.flux_sigma_minus))
    r = (catalog_number(row.sun_distance_min) + catalog_number(row.sun_distance_max)) / (2aum / 1000)
    Δ = (catalog_number(row.target_distance_min) + catalog_number(row.target_distance_max)) / (2aum / 1000)
    α = (catalog_number(row.phase_min) + catalog_number(row.phase_max)) / 2
    frequency = (catalog_number(row.spectral_range_min) + catalog_number(row.spectral_range_max)) / 2
    limit = !ismissing(v) && ismissing(plus) && ismissing(minus)
    return (; source=:lesia, target=row.target_name, aliases=row.alt_target_name,
            instrument=row.instrument_name, id=row.granule_uid, reference=row.bib_reference,
            jd=(catalog_number(row.time_min) + catalog_number(row.time_max))/2,
            wavelength=c * 1e6 / frequency, geometry=catalog_geometry(r, Δ, α),
            flux_mjy=v, sigma_plus_mjy=plus, sigma_minus_mjy=minus, upper_limit=limit,
            limit_sigma=limit ? 1 : missing, color_corrected=row.color_indicator == "1", raw=NamedTuple(row))
end

function sbnaf_row(row)
    r = catalog_number(row.heliocentric_distance_r)
    Δ = catalog_number(row.obscentric_distance_delta)
    α = catalog_number(row.phase_angle_alpha)
    remarks = lowercase(coalesce(row.comments_remarks, ""))
    return (; source=:sbnaf, target=row.targetname, aliases=row.alt_target_name,
            instrument=row.instrument_detector, id=row.observation_IDs, reference=row.documents_references,
            jd=catalog_number(row.observation_mid_time), wavelength=catalog_number(row.reference_wavelengths_micron),
            geometry=catalog_geometry(r, Δ, α),
            flux_mjy=missing, sigma_plus_mjy=missing, sigma_minus_mjy=missing,
            upper_limit=occursin(r"upper[- ]limit", remarks), limit_sigma=missing,
            color_corrected=missing, raw=NamedTuple(row))
end

function target_matches(row, target)
    isnothing(target) && return true
    designation = lowercase(strip(string(target), [' ', '(', ')', '[', ']']))
    names = split(lowercase(coalesce(row.aliases, "")), '#')
    return designation == lowercase(row.target) || designation in names
end

"""
    tno_fluxes([target]; source=:all, instrument=nothing, cache_dir, offline=false)

Return published Herschel flux rows and provenance. Filter by target name or
catalog alias, and optionally by `"PACS"` or `"SPIRE"`. Valid sources are
`:lesia`, `:sbnaf`, `:part_xv`, and `:all`. A missing cache is downloaded on demand unless
`offline=true`. Rows from separate releases, bands, and OBSIDs are kept as published.

LESIA and Part XV supply fluxes in mJy. For SBNAF, consult the `raw`
columns and original papers for units, upper limits and combined observations.
See the data guide for the SBNAF unit discrepancy.
"""
function tno_fluxes(target=nothing; source=:all, instrument=nothing,
                    cache_dir=catalog_cache(), offline=false)
    sources = source === :all ? (:lesia, :part_xv, :sbnaf) : (source,)
    results = NamedTuple[]
    for catalog in sources
        catalog in (:sbnaf, :part_xv) && instrument !== nothing && uppercase(instrument) == "SPIRE" && continue
        filename, _, columns = catalog_spec(catalog)
        path = joinpath(cache_dir, filename)
        if !isfile(path)
            offline && throw(ArgumentError("flux catalog is absent from the offline cache: $path"))
            path = download_tno_fluxes(catalog; cache_dir)
        end
        if catalog === :part_xv
            append!(results, (row for row in part_xv_rows(path)
                              if target_matches(row, target) && (instrument === nothing || uppercase(instrument) == "PACS")))
            continue
        end
        for raw in catalog_csv(path, columns)
            if catalog === :lesia
                raw.instrument_host_name === missing && continue
                raw.instrument_host_name == "Herschel" || continue
                row = lesia_row(raw)
            else
                isequal(raw.observatory_project, "HSO") && isequal(raw.instrument_detector, "PACS") || continue
                coalesce(raw.documents_references, "") in SBNAF_REFERENCES || continue
                row = sbnaf_row(raw)
            end
            target_matches(row, target) || continue
            instrument === nothing || uppercase(row.instrument) == uppercase(instrument) || continue
            push!(results, row)
        end
    end
    return results
end
