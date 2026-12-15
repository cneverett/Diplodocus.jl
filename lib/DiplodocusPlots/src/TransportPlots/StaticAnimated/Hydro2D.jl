"""
    BulkGammaPlot2D(type,PhaseSpace,sol,species,coordinates,surface,time_idx;...)

Returns a density plot of the bulk gamma of a `species` at a given `time_idx` on a 2D surface of spatial `coordinates` (These coordinates may or may not be the same coordinates used in a simulation). The surface is selected using the tuple `surface`, where the first entry indicates the surface e.g. `"xy"`, `"yz"` or `"xz"` and the second entry is an index defining the coordinate index of the coordinate remaining constant.

Arguments:
- `type::PlotType` determines the type of plot to generate, it can be either `Static` or `Animated`.
- `PhaseSpace::PhaseSpaceStruct` is the structure containing the phase space information of the simulation.
- `sol::OutputStruct` is the solution object containing the distribution function of all particles and time stepping information of the simulation. 
- `species::String` is the abbreviated three letter name of the particle species to plot.
- `coordinates::AbstractCoordinates` is the coordinate system for the plot to use (may or may not be the same as the simulation coordinates e.g. a simulation run in paraboloidal coordinates may be plotted in cylindrical coordinates).
- `surface::Tuple{String,Int64}` the first entry is a string that defines which 2D coordinates are being plotted while the third defines the index of the third coordinate that remains constant on this surface.

Common keyword arguments: 
- `theme=DiplodocusDark()`: the colour theme to use for the plot, can be either `DiplodocusDark()` for dark mode or `DiplodocusLight()` for light mode.
- `plot_limits=(nothing,nothing)`: the limits of the x and y axes, default sets the limits automatically based on the data.
- `wide=false`: if `true`, the plot is generated in a wide format (double column 8:3 aspect ratio), if `false` (single column 4:3 aspect ratio).
- `x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}")`: A tuple to set the scale of the x axis. The first entry is the scale factor from code units and the second is a LaTeX string to be plotted as the x axis units.
- `y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}")`: A tuple to set the scale of the y axis. The first entry is the scale factor from code units and the second is a LaTeX string to be plotted as the y axis units.
- `gamma_sign::Bool=true`: If `true`, the output values will be signed based on the sign of the local momentum space `z` velocity.
- `gamma_z::Bool=false`: If `true`, only the component of the bulk gamma with respect to the global coordinate `z` direction will be plotted. 
- `obs_frame::Bool=false`: If `true` the anisotropy of the local momentum distribution is ignored and the bulk velocity of the local observer frame itself if plotted.
"""
function BulkGammaPlot2D(type::Static,PhaseSpace::PhaseSpaceStruct,sol::OutputStruct,species::String,coordinates::AbstractCoordinates,surface::Tuple{String,Int64},time_idx::Int64;fig=nothing,theme=DiplodocusDark(),title=nothing,TimeUnits::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),wide=false,plot_limits=(nothing,nothing),gamma_sign::Bool=true,gamma_z::Bool=false,obs_frame::Bool=false,figsize::Tuple{Int64,Int64}=(576,216),x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"))

    surface_string = surface[1]
    surface_index = surface[2]

    CairoMakie.activate!(inline=true) # plot in vs code window

    with_theme(theme) do

    name_list = PhaseSpace.name_list
    Momentum = PhaseSpace.Momentum
    Spacetime = PhaseSpace.Spacetime
    Grids = PhaseSpace.Grids
    metric = Spacetime.metric
    sim_coordinates = Spacetime.coordinates
    tetrad = Spacetime.tetrad
    mx_sim = Grids.mx
    my_sim = Grids.my
    mz_sim = Grids.mz
    xr_sim = Grids.xr
    yr_sim = Grids.yr
    zr_sim = Grids.zr

    x_units_scale = x_units[1]
    x_units_string = x_units[2]
    y_units_scale = y_units[1]
    y_units_string = y_units[2]

    if wide
        fig = Figure(size=figsize) # double column 8:3 aspect ratio
    else
        fig = Figure() # default single column 4:3 aspect ratio
    end

    xlab, ylab, nx_dir, ny_dir = SimToPlotGrid(PhaseSpace,surface,coordinates,sim_coordinates;x_units=x_units_string,y_units=y_units_string) 

    ax = Axis(fig[1,1],xlabel=xlab,ylabel=ylab,aspect=DataAspect())
    ax.limits = plot_limits

    Gamma = zeros(Float64,nx_dir,ny_dir)
    x_points = zeros(Float64,nx_dir,ny_dir)
    y_points = zeros(Float64,nx_dir,ny_dir)

    species_index = findfirst(x->x==species,name_list)

    e_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    e_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    pos_sim::MVector{4,Float64} = zeros(Float64,4)
    pos_plot::MVector{4,Float64} = zeros(Float64,4)
    g::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)

    Uₐ::Vector{Float64} = [-1.0,0.0,0.0,0.0] # static observer

    t = sol.t[time_idx]

    pos_sim[1] = t

    for x_plot_idx in 1:nx_dir, y_plot_idx in 1:ny_dir

        (x,y,z) = PlotIndexTransform2D!(x_plot_idx,y_plot_idx,surface,sim_coordinates,coordinates)

        # TODO: add sub sampling of plot points
        pos_sim[2] = mx_sim[x]
        pos_sim[3] = my_sim[y]
        pos_sim[4] = mz_sim[z]

        MetricComponents!(pos_sim,g,metric,sim_coordinates)

        CoordinateTransform!(pos_sim,pos_plot,sim_coordinates,coordinates)

        InverseTetradComponents!(pos_sim,inve_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_sim,e_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_plot,e_plot,metric,coordinates,StationaryObserverTetrad())
        InverseTetradComponents!(pos_plot,inve_plot,metric,coordinates,StationaryObserverTetrad())

        Nᵃ_sim = Float64.(FourFlow(sol.f[time_idx],PhaseSpace,species_index;x_idx=x,y_idx=y,z_idx=z))
        if obs_frame     
            Nᵃ_sim = Float64[1.0,0.0,0.0,0.0]  # for testing
        end
        n = ScalarNumberDensity(Nᵃ_sim,Uₐ)

        if n != 0.0
            Vᵇ = HydroFourVelocity(Nᵃ_sim)
            CoordinateBasisTransform!(e_sim' * Vᵇ,Vᵇ,pos_sim,sim_coordinates,coordinates)
            Vᵃ = inve_plot' * Vᵇ # transform to stationary tetrad frame
            if gamma_z # static observed z component of bulk gamma
                if gamma_sign
                    βz = Vᵃ[4]/Vᵃ[1]
                    Γ = 1/sqrt(1 - βz^2) * sign(Vᵃ[4]) # bulk gamma with sign of velocity to distinguish inflow vs outflow
                else
                    βz = Vᵃ[4]/Vᵃ[1]
                    Γ = 1/sqrt(1 - βz^2) # bulk gamma without sign, so all flow contributes positively
                end
            else
                if gamma_sign
                    Γ = (-transpose(Uₐ) * Vᵃ) * sign(Vᵃ[4]) # bulk gamma with sign of velocity to distinguish inflow vs outflow
                else
                    Γ = -transpose(Uₐ) * Vᵃ # bulk gamma without sign, so all flow contributes positively
                end
            end
        else
            Γ = NaN
        end

        println("Γ = $Γ at (x,y,z) = ($x,$y,$z)")

        Gamma[x_plot_idx,y_plot_idx] += Γ
        if surface_string == "xy"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[2]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[3]
        elseif surface_string == "yz"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[3]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[4]
        elseif surface_string == "xz"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[2]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[4]
        end

    end

    # scale x and y points 
    x_points .*= x_units_scale 
    y_points .*= y_units_scale

    #hm = heatmap!(ax,xr_dir,yr_dir,Gamma,colormap=theme.colormap_var)  
    hm = voronoiplot!(ax,x_points,y_points,Gamma,colormap=theme.colormap_var,show_generators=false,strokewidth=0.0)       

    t_unit_string = TimeUnits[2]
    t_unit_scale = TimeUnits[1]

    Colorbar(fig[1,2],hm,label= gamma_z ? L"$\Gamma_z\,$" : L"$\Gamma\,$")

    end # with_theme

    return fig

end

"""
    HydroZVelocityPlot2D(type,sol,PhaseSpace,species,coordinates,surface,time_idx;...)

Returns a density plot of the local momentum space z component of the bulk velocity of a `species` at a given `time_idx` on a 2D surface of spatial `coordinates` (These coordinates may or may not be the same coordinates used in a simulation). The surface is selected using the tuple `surface`, where the first entry indicates the surface e.g. `"xy"`, `"yz"` or `"xz"` and the second entry is an index defining the coordinate index of the coordinate remaining constant.

Arguments:
- `type::PlotType` determines the type of plot to generate, it can be either `Static` or `Animated`.
- `PhaseSpace::PhaseSpaceStruct` is the structure containing the phase space information of the simulation.
- `sol::OutputStruct` is the solution object containing the distribution function of all particles and time stepping information of the simulation. 
- `species::String` is the abbreviated three letter name of the particle species to plot.
- `coordinates::AbstractCoordinates` is the coordinate system for the plot to use (may or may not be the same as the simulation coordinates e.g. a simulation run in paraboloidal coordinates may be plotted in cylindrical coordinates).
- `surface::Tuple{String,Int64}` the first entry is a string that defines which 2D coordinates are being plotted while the third defines the index of the third coordinate that remains constant on this surface.

Common keyword arguments: 
- `theme=DiplodocusDark()`: the colour theme to use for the plot, can be either `DiplodocusDark()` for dark mode or `DiplodocusLight()` for light mode.
- `plot_limits=(nothing,nothing)`: the limits of the x and y axes, default sets the limits automatically based on the data.
- `wide=false`: if `true`, the plot is generated in a wide format (double column 8:3 aspect ratio), if `false` (single column 4:3 aspect ratio).
- `x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}")`: A tuple to set the scale of the x axis. The first entry is the scale factor from code units and the second is a LaTeX string to be plotted as the x axis units.
- `y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}")`: A tuple to set the scale of the y axis. The first entry is the scale factor from code units and the second is a LaTeX string to be plotted as the y axis units.
"""
function HydroZVelocityPlot2D(type::Static,sol::OutputStruct,PhaseSpace::PhaseSpaceStruct,species::String,coordinates::AbstractCoordinates,surface::Tuple{String,Int64},time_idx::Int64;fig=nothing,theme=DiplodocusDark(),title=nothing,TimeUnits::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),wide=false,plot_limits=(nothing,nothing),x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"))

    surface_string = surface[1]
    surface_index = surface[2]

    CairoMakie.activate!(inline=true) # plot in vs code window

    with_theme(theme) do

    name_list = PhaseSpace.name_list
    Momentum = PhaseSpace.Momentum
    Spacetime = PhaseSpace.Spacetime
    Grids = PhaseSpace.Grids
    metric = Spacetime.metric
    sim_coordinates = Spacetime.coordinates
    tetrad = Spacetime.tetrad
    mx_sim = Grids.mx
    my_sim = Grids.my
    mz_sim = Grids.mz
    xr_sim = Grids.xr
    yr_sim = Grids.yr
    zr_sim = Grids.zr

    x_units_scale = x_units[1]
    x_units_string = x_units[2]
    y_units_scale = y_units[1]
    y_units_string = y_units[2]

    if wide
        fig = Figure(size=(576,216)) # double column 8:3 aspect ratio
    else
        fig = Figure() # default single column 4:3 aspect ratio
    end

    xlab, ylab, nx_dir, ny_dir = SimToPlotGrid(PhaseSpace,surface,coordinates,sim_coordinates;x_units=x_units_string,y_units=y_units_string) 

    ax = Axis(fig[1,1],xlabel=xlab,ylabel=ylab,aspect=DataAspect())
    ax.limits = plot_limits

    Vz = zeros(Float64,nx_dir,ny_dir)
    x_points = zeros(Float64,nx_dir,ny_dir)
    y_points = zeros(Float64,nx_dir,ny_dir)

    species_index = findfirst(x->x==species,name_list)

    e_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    e_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    pos_sim::MVector{4,Float64} = zeros(Float64,4)
    pos_plot::MVector{4,Float64} = zeros(Float64,4)
    g::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)

    Uₐ::Vector{Float64} = [-1.0,0.0,0.0,0.0] # static observer

    t = sol.t[time_idx]

    pos_sim[1] = t

    for x_plot_idx in 1:nx_dir, y_plot_idx in 1:ny_dir

        (x,y,z) = PlotIndexTransform2D!(x_plot_idx,y_plot_idx,surface,sim_coordinates,coordinates)

        # TODO: add sub sampling of plot points
        pos_sim[2] = mx_sim[x]
        pos_sim[3] = my_sim[y]
        pos_sim[4] = mz_sim[z]

        MetricComponents!(pos_sim,g,metric,sim_coordinates)

        CoordinateTransform!(pos_sim,pos_plot,sim_coordinates,coordinates)

        InverseTetradComponents!(pos_sim,inve_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_sim,e_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_plot,e_plot,metric,coordinates,StationaryObserverTetrad())
        InverseTetradComponents!(pos_plot,inve_plot,metric,coordinates,StationaryObserverTetrad())

        Nᵃ_sim = DiplodocusTransport.FourFlow(sol.f[time_idx],PhaseSpace,species_index;x_idx=x,y_idx=y,z_idx=z)   
        n = ScalarNumberDensity(Nᵃ_sim,Uₐ)

        if n != 0.0
            Vᵇ = HydroFourVelocity(Nᵃ_sim)
            CoordinateBasisTransform!(e_sim' * Vᵇ,Vᵇ,pos_sim,sim_coordinates,coordinates)
            Vᵃ = inve_plot' * Vᵇ # transform to stationary tetrad frame
        end

        Vz_local = Vᵃ[4]/Vᵃ[1]

        println("Vz_local = $Vz_local at (x,y,z) = ($x,$y,$z)")

        Vz[x_plot_idx,y_plot_idx] += Vz_local
        if surface_string == "xy"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[2]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[3]
        elseif surface_string == "yz"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[3]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[4]
        elseif surface_string == "xz"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[2]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[4]
        end

    end

    replace!(Vz,0.0=>NaN)

    # scale x and y points 
    x_points .*= x_units_scale 
    y_points .*= y_units_scale

    hm = voronoiplot!(ax,x_points,y_points,Vz,colormap=theme.colormap_var,show_generators=false,strokewidth=0.0)      


    Colorbar(fig[1,2],hm,label=L"$v_z\,$")

    end # with_theme

    return fig

end

"""
    MomentumZFluxPlot2D(type,sol,PhaseSpace,species,coordinates,surface,time_idx;...)

Returns a density plot of the local momentum space z component of the bulk momentum (the T04 component of the stress energy tensor) of a `species` at a given `time_idx` on a 2D surface of spatial `coordinates` (These coordinates may or may not be the same coordinates used in a simulation). The surface is selected using the tuple `surface`, where the first entry indicates the surface e.g. `"xy"`, `"yz"` or `"xz"` and the second entry is an index defining the coordinate index of the coordinate remaining constant.

Arguments:
- `type::PlotType` determines the type of plot to generate, it can be either `Static` or `Animated`.
- `PhaseSpace::PhaseSpaceStruct` is the structure containing the phase space information of the simulation.
- `sol::OutputStruct` is the solution object containing the distribution function of all particles and time stepping information of the simulation. 
- `species::String` is the abbreviated three letter name of the particle species to plot.
- `coordinates::AbstractCoordinates` is the coordinate system for the plot to use (may or may not be the same as the simulation coordinates e.g. a simulation run in paraboloidal coordinates may be plotted in cylindrical coordinates).
- `surface::Tuple{String,Int64}` the first entry is a string that defines which 2D coordinates are being plotted while the third defines the index of the third coordinate that remains constant on this surface.

Common keyword arguments: 
- `theme=DiplodocusDark()`: the colour theme to use for the plot, can be either `DiplodocusDark()` for dark mode or `DiplodocusLight()` for light mode.
- `plot_limits=(nothing,nothing)`: the limits of the x and y axes, default sets the limits automatically based on the data.
- `wide=false`: if `true`, the plot is generated in a wide format (double column 8:3 aspect ratio), if `false` (single column 4:3 aspect ratio).
- `x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}")`: A tuple to set the scale of the x axis. The first entry is the scale factor from code units and the second is a LaTeX string to be plotted as the x axis units.
- `y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}")`: A tuple to set the scale of the y axis. The first entry is the scale factor from code units and the second is a LaTeX string to be plotted as the y axis units.
"""
function MomentumZFluxPlot2D(type::Static,sol::OutputStruct,PhaseSpace::PhaseSpaceStruct,species::String,coordinates::AbstractCoordinates,surface::Tuple{String,Int64},time_idx::Int64;fig=nothing,theme=DiplodocusDark(),title=nothing,TimeUnits::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),wide=false,plot_limits=(nothing,nothing),x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"))

    surface_string = surface[1]
    surface_index = surface[2]

    CairoMakie.activate!(inline=true) # plot in vs code window

    with_theme(theme) do

    name_list = PhaseSpace.name_list
    Momentum = PhaseSpace.Momentum
    Spacetime = PhaseSpace.Spacetime
    Grids = PhaseSpace.Grids
    metric = Spacetime.metric
    sim_coordinates = Spacetime.coordinates
    tetrad = Spacetime.tetrad
    mx_sim = Grids.mx
    my_sim = Grids.my
    mz_sim = Grids.mz
    xr_sim = Grids.xr
    yr_sim = Grids.yr
    zr_sim = Grids.zr
    
    x_units_scale = x_units[1]
    x_units_string = x_units[2]
    y_units_scale = y_units[1]
    y_units_string = y_units[2]

    if wide
        fig = Figure(size=(576,216)) # double column 8:3 aspect ratio
    else
        fig = Figure() # default single column 4:3 aspect ratio
    end

    xlab, ylab, nx_dir, ny_dir = SimToPlotGrid(PhaseSpace,surface,coordinates,sim_coordinates;x_units=x_units_string,y_units=y_units_string) 

    ax = Axis(fig[1,1],xlabel=xlab,ylabel=ylab,aspect=DataAspect())
    ax.limits = plot_limits

    Pz = zeros(Float64,nx_dir,ny_dir)
    x_points = zeros(Float64,nx_dir,ny_dir)
    y_points = zeros(Float64,nx_dir,ny_dir)

    species_index = findfirst(x->x==species,name_list)

    e_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    e_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    pos_sim::MVector{4,Float64} = zeros(Float64,4)
    pos_plot::MVector{4,Float64} = zeros(Float64,4)
    g::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)

    Uₐ::Vector{Float64} = [-1.0,0.0,0.0,0.0] # static observer

    t = sol.t[time_idx]

    pos_sim[1] = t

    for x_plot_idx in 1:nx_dir, y_plot_idx in 1:ny_dir

        (x,y,z) = PlotIndexTransform2D!(x_plot_idx,y_plot_idx,surface,sim_coordinates,coordinates)

        # TODO: add sub sampling of plot points
        pos_sim[2] = mx_sim[x]
        pos_sim[3] = my_sim[y]
        pos_sim[4] = mz_sim[z]

        MetricComponents!(pos_sim,g,metric,sim_coordinates)

        CoordinateTransform!(pos_sim,pos_plot,sim_coordinates,coordinates)

        InverseTetradComponents!(pos_sim,inve_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_sim,e_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_plot,e_plot,metric,coordinates,StationaryObserverTetrad())
        InverseTetradComponents!(pos_plot,inve_plot,metric,coordinates,StationaryObserverTetrad())

        Nᵃ_sim = DiplodocusTransport.FourFlow(sol.f[time_idx],PhaseSpace,species_index;x_idx=x,y_idx=y,z_idx=z)   
        n = ScalarNumberDensity(Nᵃ_sim,Uₐ)

        Tab = DiplodocusTransport.StressEnergyTensor(sol.f[i],PhaseSpace,species_index;x_idx=x,y_idx=y,z_idx=z)

        Pz_local = Tab[1,4]

        println("Pz_local = $Pz_local at (x,y,z) = ($x,$y,$z)")

        Pz[x_plot_idx,y_plot_idx] += Pz_local
        if surface_string == "xy"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[2]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[3]
        elseif surface_string == "yz"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[3]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[4]
        elseif surface_string == "xz"
            x_points[x_plot_idx,y_plot_idx] = pos_plot[2]
            y_points[x_plot_idx,y_plot_idx] = pos_plot[4]
        end

    end

    replace!(Pz,0.0=>NaN)

    # scale x and y points 
    x_points .*= x_units_scale 
    y_points .*= y_units_scale

    hm = voronoiplot!(ax,x_points,y_points,Pz,colormap=theme.colormap_var,show_generators=false,strokewidth=0.0)      

    Colorbar(fig[1,2],hm,label=L"$P_z (T^{04})\,$")

    end # with_theme

    return fig

end