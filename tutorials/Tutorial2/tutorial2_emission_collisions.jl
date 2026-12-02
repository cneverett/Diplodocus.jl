using Diplodocus

name1 = "Ele"
name2 = "Ele"
name3 = "Pho"
type = "Sync"

p_low_Ele = -5.0
p_up_Ele = 4.0
p_grid_Ele = "l"
p_num_Ele = 144
u_grid_Ele = "u"
u_num_Ele = 1
h_grid_Ele = "u"
h_num_Ele = 1

p_low_Pho = -18.0
p_up_Pho = 4.0
p_grid_Pho = "l"
p_num_Pho = 352
u_grid_Pho = "u"
u_num_Pho = 1
h_grid_Pho = "u"
h_num_Pho = 1

Ext_sample::Vector{Float64} = [1e-3];

numLoss = 256
numGain = 256
numThreads = Threads.nthreads()

scale = 0.0:0.1:0.0

fileLocation = joinpath(pwd(),"Data","Tutorial2")

Ext = 0.0;
for (Ext_idx) in eachindex(Ext_sample)
    Ext = Ext_sample[Ext_idx]
    println("Running for Ext = $Ext, iteration $Ext_idx out of $(length(Ext_sample))")
    (Setup,fileName) = UserEmissionParameters(Ext)
    EmissionInteractionIntegration(Setup)
end

Ext = Ext_sample[1] # for example
(Setup,fileName) = UserEmissionParameters(Ext);
Output = EmissionFileLoad_Matrix(fileLocation,fileName);
InteractiveEmissionGainLossPlot(Output)
