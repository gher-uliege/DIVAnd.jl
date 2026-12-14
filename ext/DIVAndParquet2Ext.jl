module DIVAndParquet2Ext

using DIVAnd
using Dates
import Parquet2
import DIVAnd: loadobs


function DIVAnd.loadobs(::Type{T},ds::Parquet2.Dataset,varname;
                 qv_flags = [DIVAnd.ODVspreadsheet.GOOD_VALUE,
                             DIVAnd.ODVspreadsheet.PROBABLY_GOOD_VALUE],
                 qv_varnames = [varname * "_qc", "depth_qc"],
                 local_cdi_id = "unknown",
                 ) where T

    load(name,good) = coalesce.(Parquet2.load(ds, name)[good],T(NaN))


    # load only "good" valyes as defined by qv_flags and qv_varnames
    # default check is done only on the variable varname and depth
    # other variables do not have QC labels in example data file.
    good = trues(Parquet2.ntablerows(ds))

    for qv_varname in qv_varnames
        v_qc = Parquet2.load(ds, qv_varname)
        good .= .!ismissing.(v_qc) .&& (in.(v_qc,Ref(qv_flags)) .&& good)
    end

    @info "good values of $varname" sum(good)

    lon = load("longitude",good)
    lat = load("latitude",good)
    depth = load("depth",good)
    time = convert(Array{DateTime},Parquet2.load(ds, "time")[good])

    # v = @time coalesce.(Parquet2.load(ds, varname)[good],T(NaN));
    # #  4.727169 seconds (659.78 k allocations: 4.076 GiB, 14.04% gc time)


    # v2 = @time load(varname)[good];
    # #  5.345628 seconds (659.78 k allocations: 4.627 GiB, 7.09% gc time)

    value = load(varname,good);
    #  4.360465 seconds (659.78 k allocations: 4.076 GiB, 8.56% gc time)

    edmo_code = Parquet2.load(ds, "edmo_code")[good]
    obsid = string.(edmo_code,'-',local_cdi_id)

    return value, lon, lat, depth, time, obsid
end

end
