function JLD2_to_Zarr(fileName::String,fileLocation::String)

    filePath = joinpath(fileLocation,fileName)
    fileExist = isfile(filePath)

    @assert fileExist "File does not exist"

    println("Loading old JLD2 file")

    j = jldopen(filePath,"r")
    Parameters = j["Parameters"]
    JLD2CorrectedGainMatrix3 = j["CorrectedGainMatrix3"];
    JLD2CorrectedGainMatrix4 = j["CorrectedGainMatrix4"];
    JLD2CorrectedLossMatrix1 = j["CorrectedLossMatrix1"];
    #JLD2CorrectedLossMatrix2 = f["CorrectedLossMatrix2"];
    JLD2GainMatrix3 = j["GainMatrix3"];
    JLD2GainMatrix4 = j["GainMatrix4"];
    JLD2LossMatrix1 = j["LossMatrix1"];
    #JLD2LossMatrix2 = f["LossMatrix2"]; 
    JLD2GainWeights3 = j["GainWeights3"];
    JLD2GainWeights4 = j["GainWeights4"];
    JLD2LossTally = j["LossTally"];
    close(j)

    println("Creating new Zarr store")

    (name1,name2,name3,name4,mu1,mu2,mu3,mu4,p1_low,p1_up,p1_grid,p1_num,u1_grid,u1_num,h1_grid,h1_num,p2_low,p2_up,p2_grid,p2_num,u2_grid,u2_num,h2_grid,h2_num,p3_low,p3_up,p3_grid,p3_num,u3_grid,u3_num,h3_grid,h3_num,p4_low,p4_up,p4_grid,p4_num,u4_grid,u4_num,h4_grid,h4_num) = Parameters

    ZarrfileName = BinaryFileName(Parameters::Tuple{String,String,String,String,Float64,Float64,Float64,Float64, Float64,Float64,String,Int64,String,Int64,String,Int64, Float64,Float64,String,Int64,String,Int64,String,Int64, Float64,Float64,String,Int64,String,Int64,String,Int64, Float64,Float64,String,Int64,String,Int64,String,Int64})

    ZarrFilePath = joinpath(fileLocation,ZarrfileName)
    store = Zarr.DirectoryStore(ZarrFilePath)
    f = zgroup(store)

    println("Creating Zarr folder structure for matrices")

    zcreate(Float32,f,"GainWeights3",p3_num+2,u3_num,h3_num,p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(p3_num+2,u3_num,h3_num,1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));
    zcreate(Float32,f,"GainMatrix3",p3_num+2,u3_num,h3_num,p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(p3_num+2,u3_num,h3_num,1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));
    zcreate(Float32,f,"GainWeights4",p4_num+2,u4_num,h4_num,p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(p4_num+2,u4_num,h4_num,1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));
    zcreate(Float32,f,"GainMatrix4",p4_num+2,u4_num,h4_num,p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(p4_num+2,u4_num,h4_num,1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));
    zcreate(UInt32,f,"LossTally",p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(1,u1_num,h1_num,1,u2_num,h2_num),fill_value=UInt32(0));
    zcreate(Float32,f,"LossMatrix",p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));
    zcreate(Float32,f,"CorrectedGainMatrix3",p3_num+2,u3_num,h3_num,p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(p3_num+2,u3_num,h3_num,1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));
    zcreate(Float32,f,"CorrectedGainMatrix4",p4_num+2,u4_num,h4_num,p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(p4_num+2,u4_num,h4_num,1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));
    zcreate(Float32,f,"CorrectedLossMatrix",p1_num,u1_num,h1_num,p2_num,u2_num,h2_num,chunks=(1,u1_num,h1_num,1,u2_num,h2_num),fill_value=Float32(0));

    println("Transferring JLD2 matrices to Zarr format")

    ZarrGainWeights3 = f["GainWeights3"];
    ZarrGainMatrix3 = f["GainMatrix3"];
    ZarrGainWeights4 = f["GainWeights4"];
    ZarrGainMatrix4 = f["GainMatrix4"];
    ZarrLossTally = f["LossTally"];
    ZarrLossMatrix = f["LossMatrix"];

    ZarrCorrectedGainMatrix3 = f["CorrectedGainMatrix3"];
    ZarrCorrectedGainMatrix4 = f["CorrectedGainMatrix4"];
    ZarrCorrectedLossMatrix = f["CorrectedLossMatrix"];

    ZarrGainWeights3 .= JLD2GainWeights3
    ZarrGainWeights4 .= JLD2GainWeights4
    ZarrGainMatrix3  .= JLD2GainMatrix3
    ZarrGainMatrix4  .= JLD2GainMatrix4
    ZarrLossTally    .= JLD2LossTally 
    ZarrLossMatrix   .= JLD2LossMatrix1 

    ZarrCorrectedGainMatrix3 .= JLD2CorrectedGainMatrix3
    ZarrCorrectedGainMatrix4 .= JLD2CorrectedGainMatrix4 
    ZarrCorrectedLossMatrix  .= JLD2CorrectedLossMatrix1

    jldopen(joinpath(ZarrFilePath,"data.jld2"),"w") do f # creates file and overwrites previous file if one existed
        write(f,"Parameters",Parameters)
    end
 
end