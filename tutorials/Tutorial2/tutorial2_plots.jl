using Diplodocus

fileName = "tutorial2_output.jld2"
fileLocation = joinpath(pwd(),"Data","Tutorial2")
(PhaseSpace,sol) = SolutionFileLoad(fileLocation,fileName);

PDisPlot = MomentumDistributionPlot0D(Static(),PhaseSpace,sol,["Ele","Pho"];step=1,wide=true,order=2,plot_limits=(-15,5,6,14))
DiplodocusPlots.save("Tutorial2_PDisPlot.svg",PDisPlot)

EngDenPlot = EnergyDensityPlot0D(Static(),PhaseSpace,sol2,"All";legend_pos=:rc)
DiplodocusPlots.save("Tutorial2_EngDenPlot.svg",EngDenPlot)
