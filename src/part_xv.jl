# Table 1 reports one flux per band for each pair of PACS visits. The
# occasional third line lists an older visit with no flux in this reduction.
function part_xv_rows(path)
    document = EzXML.readhtml(path; noerror=true, nowarning=true)
    table = EzXML.findfirst("//figure[@id='S2.T1']/table | //div[@id='annex']//table[thead/tr/th='OBSID']", document)
    table === nothing && error("Part XV PACS table was not found")
    # The arXiv rendering includes the original TeX in MathML annotations.
    foreach(EzXML.unlink!, EzXML.findall(".//annotation", table))
    visits = [[join(split(EzXML.nodecontent(cell)), " ") for cell in EzXML.findall("./td", row)]
              for row in EzXML.findall("./tbody/tr", table)]

    results = NamedTuple[]
    for (i, first_visit) in enumerate(visits)
        length(first_visit) == 11 && !isempty(first_visit[1]) &&
            occursin(r"^\d{10}/", first_visit[3]) || continue
        second_visit = visits[i + 1]
        length(second_visit) >= 8 && isempty(second_visit[1]) ||
            error("Part XV is missing the second visit for $(first_visit[1])")
        designation = replace(first_visit[1], r"\s*(?:\(\*+\)|\*+)$" => "")
        designation_parts = match(r"^\((\d+)\)\s*(.+)$", designation)
        target = isnothing(designation_parts) ? String(designation) : String(designation_parts[2])
        aliases = isnothing(designation_parts) ? "" : String(designation_parts[1])
        first_weight, second_weight = parse.(Float64, (first_visit[4], second_visit[4]))
        midpoint(j) = (first_weight * parse(Float64, first_visit[j]) +
                       second_weight * parse(Float64, second_visit[j])) / (first_weight + second_weight)
        geometry = Geometry(midpoint(6), midpoint(7), midpoint(8))
        id = replace(join((first_visit[3], second_visit[3]), "; "), '…' => "...")
        for (λ, photometry) in zip((70.0, 100.0, 160.0), first_visit[9:11])
            value, err, limit = part_xv_photometry(photometry)
            push!(results, (; source=:part_xv, target, aliases, instrument="PACS", id,
                            reference="2020A&A...638A..23F", jd=midpoint(5), wavelength=λ, geometry,
                            flux_mjy=value, sigma_plus_mjy=err, sigma_minus_mjy=err,
                            upper_limit=limit, limit_sigma=limit ? 2 : missing, color_corrected=false,
                            raw=(; photometry, first_visit=Tuple(first_visit[3:8]),
                                 second_visit=Tuple(second_visit[3:8]))))
        end
    end
    return results
end

function part_xv_photometry(text)
    text in ("", "–", "—", "-") && return (missing, missing, false)
    if startswith(text, "<")
        value = parse(Float64, strip(chop(text; head=1, tail=0)))
        return (value, value / 2, true)
    end
    value, err = parse.(Float64, strip.(split(text, '±')))
    return (value, err, false)
end
