"""
    NumberDensityPlot2D(type,PhaseSpace,sol,species,coordinates,surface,time_idx;...)

Returns a density plot of the number density of a `species` at a given `time_idx` on a 2D surface of spatial `coordinates` (These coordinates may or may not be the same coordinates used in a simulation). The surface is selected using the tuple `surface`, where the first entry indicates the surface e.g. `"xy"`, `"yz"` or `"xz"` and the second entry is an index defining the coordinate index of the coordinate remaining constant.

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
- `log_num_dens=false`: If `true` the Log10 of the number density will be plotted. 
- `comoving::Bool=false`: If `true` then the co-moving number density is plotted as measured by the simulation observer frame and not a global static frame.
- `NumDenUnits::Tuple{Float64,String}=(1.0,"\\text{Code Units}")`: A scale factor and LaTeX string with which to scale the number density and dictate its units. 
"""
function NumberDensityPlot2D(type::Static,PhaseSpace::PhaseSpaceStruct,sol::OutputStruct,species::String,coordinates::AbstractCoordinates,surface::Tuple{String,Int64};time_idx::Int64=1,fig=nothing,theme=DiplodocusDark(),title=nothing,NumDenUnits::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),wide=false,plot_limits=(nothing,nothing),log_num_dens=false,figsize::Tuple{Int64,Int64}=(576,216),comoving::Bool=false,x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"))

    CairoMakie.activate!(inline=true) # plot in vs code window

    with_theme(theme) do

    surface_string = surface[1]
    surface_index = surface[2]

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

    numden_unit_string = NumDenUnits[2]
    numden_unit_scale = NumDenUnits[1]

    if wide
        fig = Figure(size=figsize) # double column 8:3 aspect ratio
    else
        fig = Figure() # default single column 4:3 aspect ratio
    end

    xlab, ylab, nx_dir, ny_dir = SimToPlotGrid(PhaseSpace,surface,coordinates,sim_coordinates;x_units=x_units_string,y_units=y_units_string) 

    ax = Axis(fig[1,1],xlabel=xlab,ylabel=ylab,aspect=DataAspect())
    ax.limits = plot_limits

    num = zeros(Float64,nx_dir,ny_dir)
    x_points = zeros(Float64,nx_dir,ny_dir)
    y_points = zeros(Float64,nx_dir,ny_dir)

    species_index = findfirst(x->x==species,name_list)

    e_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    e_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    pos_sim::MVector{4,Float64} = zeros(Float64,4)
    pos_plot::MVector{4,Float64} = zeros(Float64,4)

    Uₐ::Vector{Float64} = [-1.0,0.0,0.0,0.0] # static observer

    t = sol.t[time_idx]

    pos_sim[1] = t

    for x_plot_idx in 1:nx_dir, y_plot_idx in 1:ny_dir

        (x,y,z) = PlotIndexTransform2D!(x_plot_idx,y_plot_idx,surface,sim_coordinates,coordinates)

        # TODO: add sub sampling of plot points
        pos_sim[2] = mx_sim[x]
        pos_sim[3] = my_sim[y]
        pos_sim[4] = mz_sim[z]

        CoordinateTransform!(pos_sim,pos_plot,sim_coordinates,coordinates)

        Nᵇ = Float64.(FourFlow(sol.f[time_idx],PhaseSpace,species_index;x_idx=x,y_idx=y,z_idx=z))

        if comoving 

            num_den = ScalarNumberDensity(Nᵇ,Uₐ)

        else

            InverseTetradComponents!(pos_sim,inve_sim,metric,sim_coordinates,tetrad)
            TetradComponents!(pos_sim,e_sim,metric,sim_coordinates,tetrad)
            TetradComponents!(pos_plot,e_plot,metric,coordinates,StationaryObserverTetrad())
            InverseTetradComponents!(pos_plot,inve_plot,metric,coordinates,StationaryObserverTetrad())

            CoordinateBasisTransform!(e_sim' * Nᵇ,Nᵇ,pos_sim,sim_coordinates,coordinates) # transform vector from one coordinate basis to another 
            Nᵃ = inve_plot' * Nᵇ # transform to stationary tetrad frame
            num_den = ScalarNumberDensity(Nᵃ,Uₐ) * numden_unit_scale # convert to specified units

        end

        num[x_plot_idx,y_plot_idx] += num_den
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

    replace!(num,0.0=>NaN)

    if log_num_dens
        num = log10.(num)
        replace!(num, -Inf => NaN)
    end

    # scale x and y points 
    x_points .*= x_units_scale 
    y_points .*= y_units_scale

    #hm = heatmap!(ax,xr_dir,yr_dir,num,colormap=theme.colormap_var) 
    hm = voronoiplot!(ax,x_points,y_points,num,colormap=theme.colormap_var,show_generators=false,strokewidth=0.1)       

    z_lab = log_num_dens ? L"\log_{10}\left(n\, \left[ %$(numden_unit_string)\right] \right)" : L"n\, \left[ %$(numden_unit_string) \right]"

    Colorbar(fig[1,2],hm,label=z_lab,tellheight=false,tellwidth=false)

    #resize_to_layout!(fig)

    return fig

    end # with_theme

end

function NumberDensityPlot2D(type::Animated,PhaseSpace::PhaseSpaceStruct,sol::OutputStruct,species::String,coordinates::AbstractCoordinates,surface::Tuple{String,Int64};theme=DiplodocusDark(),title=nothing,NumDenUnits::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),wide=false,plot_limits=(nothing,nothing),framerate::Int64=12,filename="NumberDensity2D.mp4",figure=nothing,log_num_dens=false,figsize::Tuple{Int64,Int64}=(576,216),x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"))

    CairoMakie.activate!(inline=true) # plot in vs code window

    with_theme(theme) do

    surface_string = surface[1]
    surface_index = surface[2]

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

    numden_unit_string = NumDenUnits[2]
    numden_unit_scale = NumDenUnits[1]

    xlab, ylab, nx_dir, ny_dir = SimToPlotGrid(PhaseSpace,surface,coordinates,sim_coordinates;x_units=x_units_string,y_units=y_units_string) 

    if isnothing(figure)
        time_idx = Observable(1) # index of the current time step
        t = @lift(sol.t[$time_idx])
        if wide
            fig = Figure(size=figsize)
        else
            fig = Figure()
        end
        #fig = Figure(size =(3.25inch,3.25inch)) # 1:1 aspect ratio
        ax = Axis(fig[1,1],xlabel=xlab,ylabel=ylab,aspect=DataAspect())
    else
        fig, time_idx = figure # use the provided figure and time index
        ax = Axis(fig,xlabel=xlab,ylabel=ylab,aspect=DataAspect())
    end

    ax.limits = plot_limits

    num = zeros(Float64,nx_dir,ny_dir)
    x_points = zeros(Float64,nx_dir,ny_dir)
    y_points = zeros(Float64,nx_dir,ny_dir)

    species_index = findfirst(x->x==species,name_list)

    e_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    e_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    pos_sim::MVector{4,Float64} = zeros(Float64,4)
    pos_plot::MVector{4,Float64} = zeros(Float64,4)

    Uₐ::Vector{Float64} = [-1.0,0.0,0.0,0.0] # static observer

    t = sol.t[1]
    pos_sim[1] = t

    # setup grid of x, y points (only once since the grid is static)
    for x_plot_idx in 1:nx_dir, y_plot_idx in 1:ny_dir

        (x,y,z) = PlotIndexTransform2D!(x_plot_idx,y_plot_idx,surface,sim_coordinates,coordinates)

        # TODO: add sub sampling of plot points
        pos_sim[2] = mx_sim[x]
        pos_sim[3] = my_sim[y]
        pos_sim[4] = mz_sim[z]

        CoordinateTransform!(pos_sim,pos_plot,sim_coordinates,coordinates)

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

   # compute number density at each point
    num = @lift begin
        num = zeros(Float64,nx_dir,ny_dir)
        for x_plot_idx in 1:nx_dir, y_plot_idx in 1:ny_dir

            (x,y,z) = PlotIndexTransform2D!(x_plot_idx,y_plot_idx,surface,sim_coordinates,coordinates)

            # TODO: add sub sampling of plot points
            pos_sim[2] = mx_sim[x]
            pos_sim[3] = my_sim[y]
            pos_sim[4] = mz_sim[z]

            CoordinateTransform!(pos_sim,pos_plot,sim_coordinates,coordinates)

            InverseTetradComponents!(pos_sim,inve_sim,metric,sim_coordinates,tetrad)
            TetradComponents!(pos_sim,e_sim,metric,sim_coordinates,tetrad)
            TetradComponents!(pos_plot,e_plot,metric,coordinates,StationaryObserverTetrad())
            InverseTetradComponents!(pos_plot,inve_plot,metric,coordinates,StationaryObserverTetrad())

            Nᵇ = Float64.(FourFlow(sol.f[$time_idx],PhaseSpace,species_index;x_idx=x,y_idx=y,z_idx=z))
            CoordinateTransform!(e_sim' * Nᵇ,Nᵇ,sim_coordinates,coordinates) # transform vector from one coordinate basis to another 
            Nᵃ = inve_plot' * Nᵇ # transform to stationary tetrad frame
            num_den = ScalarNumberDensity(Nᵃ,Uₐ) * numden_unit_scale # convert to specified units

            num[x_plot_idx,y_plot_idx] += num_den

        end

        if log_num_dens
            num = log10.(num)
            replace!(num, -Inf => NaN)
        end 
        #replace!(num,0.0=>NaN)

        num
    end

    # scale x and y points 
    x_points .*= x_units_scale 
    y_points .*= y_units_scale

    #hm = heatmap!(ax,xr_dir,yr_dir,num,colormap=theme.colormap_var)   
    hm = voronoiplot!(ax,x_points,y_points,num,colormap=theme.colormap_var,show_generators=false,strokewidth=0.1,nan_color=:transparent)      

    z_lab = log_num_dens ? L"\log_{10}\left(n\, \left[ %$(numden_unit_string)\right] \right)" : L"n\, \left[ %$(numden_unit_string) \right]"
    Colorbar(fig[1,2],hm,label=z_lab)

    if !isnothing(filename)
        # recording the animation
        time_idxs = 1:length(sol.t)
        record(fig,filename,time_idxs,framerate=framerate,backend=CairoMakie) do frame
            print("generating frame: $frame \r")
            time_idx[] = frame
        end
    end

    end # with_theme

end

"""
    GJMultiplicityPlot2D(type,PhaseSpace,sol,species,coordinates,surface,time_idx;...)

Returns a density plot of the ration (multiplicity) between the number density of a `species` at a given `time_idx` and the Goldreich-Julian number density (calculated assuming a paraboloidal force-free field structure), on a 2D surface of spatial `coordinates` (These coordinates may or may not be the same coordinates used in a simulation). The surface is selected using the tuple `surface`, where the first entry indicates the surface e.g. `"xy"`, `"yz"` or `"xz"` and the second entry is an index defining the coordinate index of the coordinate remaining constant.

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
- `log_multi=false`: If `true` the Log10 of the multiplicity will be plotted. 
- `max_multi::Union{Noting,Float64}=nothing`: If not `nothing` then this sets the upper bound on the multiplicity plotted.
"""
function GJMultiplicityPlot2D(type::Static,PhaseSpace::PhaseSpaceStruct,sol::OutputStruct,species::String,coordinates::AbstractCoordinates,surface::Tuple{String,Int64};time_idx::Int64=1,fig=nothing,theme=DiplodocusDark(),title=nothing,wide=false,plot_limits=(nothing,nothing),log_multi=false,figsize::Tuple{Int64,Int64}=(576,216),max_multi::Union{Nothing,Float64}=nothing,x_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"),y_units::Tuple{Float64,String}=(1.0,"\\text{Code Units}"))

    @assert PhaseSpace.Spacetime.tetrad isa DiplodocusTransport.ParabolicForceFreeFieldTetrad "GJMultiplicityPlot2D only works with a ParabolicForceFreeFieldTetrad"

    CairoMakie.activate!(inline=true) # plot in vs code window

    with_theme(theme) do

    surface_string = surface[1]
    surface_index = surface[2]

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

    multi = zeros(Float64,nx_dir,ny_dir)
    x_points = zeros(Float64,nx_dir,ny_dir)
    y_points = zeros(Float64,nx_dir,ny_dir)

    species_index = findfirst(x->x==species,name_list)

    e_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_plot::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    e_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    inve_sim::MMatrix{4,4,Float64,16} = zeros(Float64,4,4)
    pos_sim::MVector{4,Float64} = zeros(Float64,4)
    pos_plot::MVector{4,Float64} = zeros(Float64,4)

    Uₐ::Vector{Float64} = [-1.0,0.0,0.0,0.0] # static observer

    t = sol.t[time_idx]

    pos_sim[1] = t

    for x_plot_idx in 1:nx_dir, y_plot_idx in 1:ny_dir

        (x,y,z) = PlotIndexTransform2D!(x_plot_idx,y_plot_idx,surface,sim_coordinates,coordinates)

        # TODO: add sub sampling of plot points
        pos_sim[2] = mx_sim[x]
        pos_sim[3] = my_sim[y]
        pos_sim[4] = mz_sim[z]

        CoordinateTransform!(pos_sim,pos_plot,sim_coordinates,coordinates)

        Nᵇ = Float64.(FourFlow(sol.f[time_idx],PhaseSpace,species_index;x_idx=x,y_idx=y,z_idx=z))

        InverseTetradComponents!(pos_sim,inve_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_sim,e_sim,metric,sim_coordinates,tetrad)
        TetradComponents!(pos_plot,e_plot,metric,coordinates,StationaryObserverTetrad())
        InverseTetradComponents!(pos_plot,inve_plot,metric,coordinates,StationaryObserverTetrad())

        CoordinateBasisTransform!(e_sim' * Nᵇ,Nᵇ,pos_sim,sim_coordinates,coordinates) # transform vector from one coordinate basis to another 
        Nᵃ = inve_plot' * Nᵇ # transform to stationary tetrad frame
        num = ScalarNumberDensity(Nᵃ,Uₐ)

        Ω = PhaseSpace.Spacetime.tetrad.Ω
        B0 = PhaseSpace.Spacetime.tetrad.B0
        # need to calculate Bϕ 
        u = pos_sim[3]
        v = pos_sim[4]
        if u^2-v^2 > 0 # z > 0
            ρ0 = v^2
            ΩF = Ω(ρ0)
            num_GJ = 2*DiplodocusTransport.CONST_ε0*B0*ΩF / ((u^2+v^2)*(1+(v^2*ΩF)^2)^(3/2)) * (1/PhaseSpace.Characteristic.CHAR_time) / DiplodocusTransport.CONST_q # Goldreich-Julian number density in SI units
        else
            ρ0 = u^2
            ΩF = Ω(ρ0)
            num_GJ = 2*DiplodocusTransport.CONST_ε0*B0*ΩF / ((u^2+v^2)*(1+(u^2*ΩF)^2)^(3/2)) * (1/PhaseSpace.Characteristic.CHAR_time) / DiplodocusTransport.CONST_q # Goldreich-Julian number density in SI units
        end
        num_GJ /= PhaseSpace.Characteristic.CHAR_number_density # convert to code units
        num_GJ = abs(num_GJ) # ensure positive number density

        println("num = $(num), num_GJ = $(num_GJ), ΩF = $(ΩF), $u, $v, $(u*v), $(PhaseSpace.Grids.B_field[x,y,z])")

        multi_local = num_GJ == 0 ? NaN : num / num_GJ

        # filter out points outside of plot limits
        inside_plot = true 
        if plot_limits[1] != nothing && plot_limits[2] != nothing
            buff_x = (plot_limits[1][2] - plot_limits[1][1]) * 0.25
            buff_y = (plot_limits[2][2] - plot_limits[2][1]) * 0.25
            x_plot_max = plot_limits[1][2] + buff_x
            x_plot_min = plot_limits[1][1] - buff_x
            y_plot_max = plot_limits[2][2] + buff_y
            y_plot_min = plot_limits[2][1] - buff_y
            if surface_string == "xy"
                if pos_plot[2] < x_plot_min || pos_plot[2] > x_plot_max || pos_plot[3] < y_plot_min || pos_plot[3] > y_plot_max
                    inside_plot = false
                end
            elseif surface_string == "yz"
                if pos_plot[3] < x_plot_min || pos_plot[3] > x_plot_max || pos_plot[4] < y_plot_min || pos_plot[4] > y_plot_max
                    inside_plot = false
                end
            elseif surface_string == "xz"
                if pos_plot[2] < x_plot_min || pos_plot[2] > x_plot_max || pos_plot[4] < y_plot_min || pos_plot[4] > y_plot_max
                    inside_plot = false
                end
            end
        end

        multi[x_plot_idx,y_plot_idx] += inside_plot ? multi_local : 0.0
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

    replace!(multi,0.0=>NaN)

    if log_multi
        multi = log10.(multi)
        replace!(multi, -Inf => NaN)
        max = maximum(x for x in multi if !isnan(x))
        min = minimum(x for x in multi if !isnan(x))
        if isnothing(max_multi)
            col_range = (min,max)
        else
            col_range = (min,log10(max_multi))
        end
    else 
        max = maximum(x for x in multi if !isnan(x))
        min = minimum(x for x in multi if !isnan(x))
        if isnothing(max_multi)
            col_range = (min,max)
        else
            col_range = (min,max_multi)
        end
    end

    # scale x and y points 
    x_points .*= x_units_scale 
    y_points .*= y_units_scale
    
    #hm = heatmap!(ax,xr_dir,yr_dir,num,colormap=theme.colormap_var)
    if isnothing(max_multi)
        hm = voronoiplot!(ax,x_points,y_points,multi,colormap=theme.colormap_var,show_generators=false,strokewidth=0.1) 
    else 
        hm = voronoiplot!(ax,x_points,y_points,multi,colormap=theme.colormap_var,colorrange=col_range,show_generators=false,strokewidth=0.1,highclip=theme.colormap_var[][1.0])  
    end     

    z_lab = log_multi ? L"\log_{10}\left(n/n_\text{GJ}\right)" : L"n/n_\text{GJ}"

    Colorbar(fig[1,2],hm,label=z_lab)

    return fig

    end # with_theme

end
