using Diplodocus

Precision::DataType = Float32
Backend::AbstractBackend = CPUBackend()

CHAR_number_density::Float64 = 1.0 # m^-3
CHAR_time = 1.0 / DiplodocusTransport.CONST_σT / DiplodocusTransport.CONST_c / CHAR_number_density # s

metric::AbstractMetric = Minkowski()
coordinates::AbstractCoordinates = Cartesian()
tetrad::AbstractTetrad = StationaryObserverTetrad()

x_grid::AbstractSpacetimeGrid = UniformGrid(0.5,-0.5,1)
y_grid::AbstractSpacetimeGrid = UniformGrid(0.5,-0.5,1)
z_grid::AbstractSpacetimeGrid = UniformGrid(0.5,-0.5,1)

name_list::Vector{String} = ["Sph",];

px_up_list::Vector{Float64} = [4.0,]
px_low_list::Vector{Float64} = [-5.0,]
px_grid_list::Vector{String} = ["l",]
px_num_list::Vector{Int64} = [72,]

py_up_list::Vector{Float64} = [1.0,]
py_low_list::Vector{Float64} = [-1.0,]
py_grid_list::Vector{String} = ["u",]
py_num_list::Vector{Int64} = [9,]

pz_up_list::Vector{Float64} = [2.0*pi,]
pz_low_list::Vector{Float64} = [0.0,]
pz_grid_list::Vector{String} = ["u",]
pz_num_list::Vector{Int64} = [1,]

PhaseSpace = PhaseSpaceStruct()

Binary_list::Vector{BinaryInteraction} = [BinaryInteraction("Sph","Sph","Sph","Sph")]
Binary_Domain = InclusiveDomainMask(PhaseSpace)

Emission_list::Vector{EmissiveInteraction} = []
Forces_list::Vector{AbstractForce} = []

DataDirectory = joinpath(pwd(),"Data","Tutorial1")

BinM = BuildBinaryMatrices(PhaseSpace,Binary_list,Binary_Domain,DataDirectory;Bin_corrected=true,Bin_sparse=false);

EmiM = BuildEmissionMatrices(PhaseSpace,Emission_list,DataDirectory,BinM;Emi_corrected=true); #jl

FluxM = BuildFluxMatrices(PhaseSpace,Forces_list);

Initial = InitialiseInitialCondition(PhaseSpace)
Injection = InitialiseInjectionCondition(PhaseSpace)

InitialConstant!(Initial,PhaseSpace,"Sph",pmin=10.0,pmax=13.0,umin=-0.11,umax=0.11,hmin=0.0,hmax=2.0,num_Init=1.0)

dt_initial::Float64 = 1.0
t_save::Vector{Float64} = range(0.0,1e3,length=1001)

method = ForwardEulerStruct(PhaseSpace,Initial,Injection,BinM,EmiM,FluxM)

fileName = "tutorial1_output.jld2"
fileLocation = joinpath(pwd(),"Data","Tutorial1")

sol = Solve(method,dt_initial,t_save;fileName=fileName,fileLocation=fileLocation,progress=true,Verbose=2);
