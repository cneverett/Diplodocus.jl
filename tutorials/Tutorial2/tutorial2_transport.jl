using Diplodocus

Precision::DataType = Float32
Backend::AbstractBackend = CPUBackend()

CHAR_length::Float64 = 1e14 # m = 1e16 cm

metric::AbstractMetric = Minkowski()
coordinates::AbstractCoordinates = Spherical(xp_BC=Escape())
tetrad::AbstractTetrad = UniformElectromagneticFieldTetrad(B0=1e-3,E0=0.0)

x_grid::AbstractSpacetimeGrid = UniformGrid(1.0,0.0,1)
y_grid::AbstractSpacetimeGrid = UniformGrid(pi,0.0,1)
z_grid::AbstractSpacetimeGrid = UniformGrid(2pi,0.0,1)

name_list::Vector{String} = ["Ele","Pho"];

px_up_list::Vector{Float64} = [4.0,4.0]
px_low_list::Vector{Float64} = [-5.0,-18.0]
px_grid_list::Vector{String} = ["l","l"]
px_num_list::Vector{Int64} = [144,352]

py_up_list::Vector{Float64} = [1.0,1.0]
py_low_list::Vector{Float64} = [-1.0,-1.0]
py_grid_list::Vector{String} = ["u","u"]
py_num_list::Vector{Int64} = [1,1]

pz_up_list::Vector{Float64} = [2.0*pi,2.0*pi]
pz_low_list::Vector{Float64} = [0.0,0.0]
pz_grid_list::Vector{String} = ["u","u"]
pz_num_list::Vector{Int64} = [1,1]

PhaseSpace = PhaseSpaceStruct()

Binary_list::Vector{BinaryInteraction} = [BinaryInteraction("Ele","Pho","Ele","Pho")]
Binary_Domain = InclusiveDomainMask(PhaseSpace)

B_sampled::Vector{Float64} = [1e-3];
Sync_Domain = InclusiveDomainMask(PhaseSpace);
Emission_list::Vector{EmissiveInteraction} = [EmissiveInteraction(name1="Ele",name2="Ele",name3="Pho",EmiName="Sync",Ext_sampled=B_sampled,mode=Iso(),Force=true,Domain=Sync_Domain)]

Forces_list::Vector{AbstractForce} = []

DataDirectory = joinpath(pwd(),"Data","Tutorial2")

BinM = BuildBinaryMatrices(PhaseSpace,Binary_list,Binary_Domain,DataDirectory;Bin_corrected=true,Bin_sparse=true);

EmiM = BuildEmissionMatrices(PhaseSpace,Emission_list,DataDirectory,BinM;Emi_corrected=true);

FluxM = BuildFluxMatrices(PhaseSpace,Forces_list);

Initial = InitialiseInitialCondition(PhaseSpace)
Injection = InitialiseInjectionCondition(PhaseSpace)

InjectionPowerLawExpDecay!(Injection,PhaseSpace,"Ele",2.0,10^1.9,10^2.1;num_Inj=1.0,rate_Inj=1.0)

compactness = Compactness(Injection,PhaseSpace,"Ele")
Injection /= compactness

method = ExponentialRosenbrockEulerKrylovStruct(PhaseSpace,Initial,Injection,BinM,EmiM,FluxM;mB=128)

dt_initial::Float64 = 1.0
t_save::Vector{Float64} = range(0.0,1e1,length=11)

fileName = "tutorial2_output.jld2"
fileLocation = joinpath(pwd(),"Data","Tutorial2")

sol = Solve(method,dt_initial,t_save;fileName=fileName,fileLocation=fileLocation,progress=true,Verbose=2);
