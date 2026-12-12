mutable struct GainCorrectionStruct <: Function 

    CorrType::Int64 
    Indistinguishable_12::Bool

    E1_d::Vector{Float64}
    E2_d::Vector{Float64}
    E3_d::Vector{Float64}
    E4_d::Vector{Float64}

    high_inds3::Vector{Int64}
    high_inds4::Vector{Int64}

    # for spectrum filters which keeps Float32 precision
    tmpvec3::Vector{Float32}
    tmpvec4::Vector{Float32}

    # for correction which upgrades to Float64 precision
    tmpsortvec3::Vector{Float64}
    tmpsortvec4::Vector{Float64}

    tmpsortvec3_reshape::Array{Float64,3}
    tmpsortvec4_reshape::Array{Float64,3}

    cart_inds3::Vector{CartesianIndex{3}}
    cart_inds4::Vector{CartesianIndex{3}}

    size3::Int64
    size4::Int64

    function GainCorrectionStruct(Parameters::Tuple{String, String, String, String, Float64, Float64, Float64, Float64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64})

        (name1,name2,name3,name4,m1,m2,m3,m4,p1_low,p1_up,p1_grid,p1_num,u1_grid,u1_num,h1_grid,h1_num,p2_low,p2_up,p2_grid,p2_num,u2_grid,u2_num,h2_grid,h2_num,p3_low,p3_up,p3_grid,p3_num,u3_grid,u3_num,h3_grid,h3_num,p4_low,p4_up,p4_grid,p4_num,u4_grid,u4_num,h4_grid,h4_num) = Parameters

        if (name1 == name3) && (name2 == name4) && (name1 != name2)
            CorrType = 1
        else
            CorrType = 2
        end

        Indistinguishable_12::Bool = name1 == name2

        # underflow and overflow bins are taken to have size 0 -> p1_r[1] and p1_r[end] -> 2*p1_r[end] respectively

            p1_r = bounds(p1_low,p1_up,p1_num,p1_grid);
            p1_d = deltaVector(p1_r);

            p2_r = bounds(p2_low,p2_up,p2_num,p2_grid);
            p2_d = deltaVector(p2_r);

            p3_r = bounds(p3_low,p3_up,p3_num,p3_grid);
            p3_r = [0.0 ; p3_r ; 2*p3_r[end]];
            p3_d = deltaVector(p3_r);

            p4_r = bounds(p4_low,p4_up,p4_num,p4_grid);
            p4_r = [0.0 ; p4_r ; 2*p4_r[end]];
            p4_d = deltaVector(p4_r);

            E1_Δ = deltaEVector(p1_r,m1);
            E1_d = E1_Δ ./ p1_d

            E2_Δ = deltaEVector(p2_r,m2);
            E2_d = E2_Δ ./ p2_d

            E3_Δ = deltaEVector(p3_r,m3);
            E3_d = E3_Δ ./ p3_d

            E4_Δ = deltaEVector(p4_r,m4);
            E4_d = E4_Δ ./ p4_d

        size3 = (p3_num+2)*u3_num*h3_num
        size4 = (p4_num+2)*u4_num*h4_num

        high_inds3 = zeros(Int64,size3)
        high_inds4 = zeros(Int64,size4)

        tmpvec3 = zeros(Float32,(p3_num+2))
        tmpvec4 = zeros(Float32,(p4_num+2))

        tmpsortvec3 = zeros(Float64,size3)
        tmpsortvec4 = zeros(Float64,size4)

        tmpsortvec3_reshape = reshape(tmpsortvec3,((p3_num+2),u3_num,h3_num))
        tmpsortvec4_reshape = reshape(tmpsortvec4,((p4_num+2),u4_num,h4_num))

        cart_inds3 = Vector{CartesianIndex{3}}(undef,size3)
        cart_inds4 = Vector{CartesianIndex{3}}(undef,size4)

        # build struct 

        self = new()
        self.CorrType = CorrType
        self.Indistinguishable_12 = Indistinguishable_12
        self.E1_d = E1_d
        self.E2_d = E2_d
        self.E3_d = E3_d
        self.E4_d = E4_d
        self.high_inds3 = high_inds3
        self.high_inds4 = high_inds4
        self.tmpvec3 = tmpvec3
        self.tmpvec4 = tmpvec4

        self.tmpsortvec3 = tmpsortvec3
        self.tmpsortvec4 = tmpsortvec4
        self.tmpsortvec3_reshape = tmpsortvec3_reshape
        self.tmpsortvec4_reshape = tmpsortvec4_reshape

        self.cart_inds3 = cart_inds3
        self.cart_inds4 = cart_inds4

        self.size3 = size3
        self.size4 = size4

        return self

    end

end 

# ================== chunked version ================== #

"""
    GainCorrectionChunk!(Parameters,GainMatrix3,GainMatrix4,LossMatrix1,LossMatrix2)

MC sampling introduces noise that can lead to poor number and energy conservation. `GainCorrection` provides a corrective step to ensure number and energy conservation to numerical precision. If there is no GainMatrix element then the value of the LossMatrix is applied to the same bin as the input state (if they are identical particles); if not identical particles if there is no GainMatrix element then the value of the LossMatrix is set to zero to ensure particle conservation (with good MC sampling this should rarely occur).
This version corrects the input arrays `GainMatrix3`, `GainMatrix4`, and `LossMatrix` in place.
"""
function GainCorrectionChunk!(Parameters::Tuple{String, String, String, String, Float64, Float64, Float64, Float64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64}, GainMatrix3::AbstractArray{Float32, 7}, GainMatrix4::AbstractArray{Float32, 7}, LossMatrix::AbstractArray{Float32, 4},p1::Int64,p2::Int64,GainCorrectionTmp::GainCorrectionStruct)

    
    #= Different possible combinations of identical and different particles that affect how to apply conservation corrections:

        1. name1=name3 != name2=name4 (1 and 3 identical, 2 and 4 identical)
            3 parameters needed:
                alpha: consv. num for 1 and 3
                beta: consv. num for 2 and 4
                gamma: consv. energy for all
            In this setup gain of n3 or n4 could be zero from MC, so have to be careful when applying correction    
        2. all other combinations:
            2 parameters needed:
                alpha: consv. num for all
                beta: consv. energy for all

    =#

    #(name1,name2,name3,name4,m1,m2,m3,m4,p1_low,p1_up,p1_grid,p1_num,u1_grid,u1_num,h1_grid,h1_num,p2_low,p2_up,p2_grid,p2_num,u2_grid,u2_num,h2_grid,h2_num,p3_low,p3_up,p3_grid,p3_num,u3_grid,u3_num,h3_grid,h3_num,p4_low,p4_up,p4_grid,p4_num,u4_grid,u4_num,h4_grid,h4_num) = Parameters

    m1 = Parameters[5]
    m2 = Parameters[6]

    tol = Float64.(eps(Float32)) # tolerance for how low the gain terms can be compared to the loss terms, if less than this tolerance then the gain terms are set to zero and not included in the correction calculation.

    CorrType = GainCorrectionTmp.CorrType
    Indistinguishable_12 = GainCorrectionTmp.Indistinguishable_12

    E1_d = GainCorrectionTmp.E1_d
    E2_d = GainCorrectionTmp.E2_d
    E3_d = GainCorrectionTmp.E3_d
    E4_d = GainCorrectionTmp.E4_d

    high_inds3 = GainCorrectionTmp.high_inds3
    high_inds4 = GainCorrectionTmp.high_inds4
    tmpvec3 = GainCorrectionTmp.tmpvec3
    tmpvec4 = GainCorrectionTmp.tmpvec4
    tmpsortvec3 = GainCorrectionTmp.tmpsortvec3
    tmpsortvec4 = GainCorrectionTmp.tmpsortvec4
    tmpsortvec3_reshape = GainCorrectionTmp.tmpsortvec3_reshape
    tmpsortvec4_reshape = GainCorrectionTmp.tmpsortvec4_reshape
    cart_inds3 = GainCorrectionTmp.cart_inds3
    cart_inds4 = GainCorrectionTmp.cart_inds4
    size3 = GainCorrectionTmp.size3
    size4 = GainCorrectionTmp.size4

    num_wrong::Int64 = 0
    num_right::Int64 = 0
    #cart_inds3 = CartesianIndices(@view(GainMatrix3[:,:,:,1,1,1,1]))[high_inds3]
    #cart_inds4 = CartesianIndices(@view(GainMatrix4[:,:,:,1,1,1,1]))[high_inds4]

    LossSumN1::Float64 = 0.0
    LossSumN2::Float64 = 0.0
    LossSumE1::Float64 = 0.0
    LossSumE2::Float64 = 0.0

    for h2 in axes(GainMatrix3,7), u2 in axes(GainMatrix3,6), h1 in axes(GainMatrix3,5), u1 in axes(GainMatrix3,4)

        # generate filtered gain matrices to smooth out spectrum
        GainMatrix3Filtered = @view(GainMatrix3[:,:,:,u1,h1,u2,h2])
        GainMatrix4Filtered = @view(GainMatrix4[:,:,:,u1,h1,u2,h2])

        # Apply filters
        for u3 in axes(GainMatrix3,2), h3 in axes(GainMatrix3,3) 
            # fixes points that are break monotonically increasing regions
            fix_monotone_center_log!(@view(GainMatrix3Filtered[:,u3,h3]),tmpvec3) 
        end
        for u4 in axes(GainMatrix4,2), h4 in axes(GainMatrix4,3) 
            # fixes points that are break monotonically increasing regions
            fix_monotone_center_log!(@view(GainMatrix4Filtered[:,u4,h4]),tmpvec4) 
        end

        tmpsortvec3_reshape .= E3_d .* GainMatrix3Filtered
        tmpsortvec4_reshape .= E4_d .* GainMatrix4Filtered

        # sort by highest energy contents
        partialsortperm_no_view!(high_inds3,tmpsortvec3, 1:size3; rev=true)
        #cart_inds3 .= CartesianIndices(GainMatrix3Filtered)[high_inds3]
        ci3 = CartesianIndices(GainMatrix3Filtered)
        for i in eachindex(high_inds3)
            cart_inds3[i] = ci3[high_inds3[i]]
        end

        partialsortperm_no_view!(high_inds4,tmpsortvec4, 1:size4; rev=true)
        #cart_inds4 .= CartesianIndices(GainMatrix4Filtered)[high_inds4]
        ci4 = CartesianIndices(GainMatrix4Filtered)
        for i in eachindex(high_inds4)
            cart_inds4[i] = ci4[high_inds4[i]]
        end

        LossSumN1 = Float64(LossMatrix[u1,h1,u2,h2])
        if !Indistinguishable_12
            LossSumN2 = Float64(LossMatrix[u1,h1,u2,h2])
        else
            LossSumN2 = 0e0
        end
        if !Indistinguishable_12 # LossMatrix2 is non-zero
            LossSumE1 = Float64(LossMatrix[u1,h1,u2,h2])*E1_d[p1]
            LossSumE2 = Float64(LossMatrix[u1,h1,u2,h2])*E2_d[p2]
        else
            LossSumE1 = Float64(LossMatrix[u1,h1,u2,h2])*(E1_d[p1]+E2_d[p2])/2e0
            LossSumE2 = 0e0#LossMatrix1[u1,h1,u2,h2]*(E1_d[p1]+E2_d[p2])/2
        end

        if LossSumN1 + LossSumN2 == 0e0
            # no loss term so no interaction at these incoming states

            num_right += 1

            continue
        end
        
        wrong::Bool = true
        nonzero_gain::Bool = true
        max_high_bins::Int64 = 0
        Gain3False::Bool = false
        Gain4False::Bool = false

        p1Big::Bool = false
        p2Big::Bool = false

        p3_offset = length(axes(GainMatrix3,1))
        p4_offset = length(axes(GainMatrix4,1))

        high_3_range::Int64 = 1
        high_4_range::Int64 = 1

        if E1_d[p1] > E2_d[p2] && m1 > m2
            p1Big = true
        elseif E2_d[p2] > E1_d[p1] && m2 > m1
            p2Big = true
        end

        #cart_inds3 = CartesianIndices(GainMatrix3Filtered)[(1)]
        #cart_inds4 = CartesianIndices(GainMatrix4Filtered)[(1)]

        GainSumN31::Float64 = 0e0
        GainSumN32::Float64 = 0e0
        GainSumN41::Float64 = 0e0
        GainSumN42::Float64 = 0e0
        GainSumE31::Float64 = 0e0
        GainSumE32::Float64 = 0e0
        GainSumE41::Float64 = 0e0
        GainSumE42::Float64 = 0e0

        GainN1::Float64 = 0e0
        GainN2::Float64 = 0e0
        GainE1::Float64 = 0e0
        GainE2::Float64 = 0e0
        LossN::Float64 = 0e0
        LossE::Float64 = 0e0

        tmpN::Float64 = 0e0
        tmpE::Float64 = 0e0

        a1::Float64 = 0e0
        b1::Float64 = 0e0
        a2::Float64 = 0e0
        b2::Float64 = 0e0
        c1::Float64 = 0e0
        d1::Float64 = 0e0
        c2::Float64 = 0e0
        d2::Float64 = 0e0
        ac1::Float64 = 0e0
        bd1::Float64 = 0e0
        ac2::Float64 = 0e0
        bd2::Float64 = 0e0
        e1::Float64 = 0e0
        e2::Float64 = 0e0
        f::Float64 = 0e0
        L::Float64 = 0e0
        LE::Float64 = 0e0
        alpha1::Float64 = 0e0
        alpha2::Float64 = 0e0
        beta::Float64 = 0e0
        a::Float64 = 0e0
        b::Float64 = 0e0
        c::Float64 = 0e0
        d::Float64 = 0e0
        ac::Float64 = 0e0
        bd::Float64 = 0e0
        e::Float64 = 0e0

        while wrong && nonzero_gain

            GainSumN31 = zero(Float64)
            GainSumN32 = zero(Float64)
            GainSumN41 = zero(Float64)
            GainSumN42 = zero(Float64)
            GainSumE31 = zero(Float64)
            GainSumE32 = zero(Float64)
            GainSumE41 = zero(Float64)
            GainSumE42 = zero(Float64)

            #println("max_high_bins = $max_high_bins")
            
            # search approach is to first find the bin with the highest GainMatrix value 
            high_bins = 0
            searching = true
            #p3_offset = length(axes(GainMatrix3,1))
            
            # sort bins by highest energy contents
            #partialsortperm!(high_inds3,reshape(E3_d .* GainMatrix3Filtered,((p3_num+2)*u3_num*h3_num)), 1:min(max_high_bins+1,size(GainMatrix3,1)); rev=true)

            # get range of indices for the highest bins
            high_3_range = min(max_high_bins+1,size(GainMatrix3,1))
            high_4_range = min(max_high_bins+1,size(GainMatrix4,1))
            #cart_inds3 = CartesianIndices(GainMatrix3Filtered)[high_inds3]

            #println("high_inds3 = $high_inds3")
            #println("cart_inds3 = $cart_inds3")

            for p3 in axes(GainMatrix3,1), u3 in axes(GainMatrix3,2), h3 in axes(GainMatrix3,3) 
                # remove small rates (both in number and energy) to avoid numerical issues and reduce array size in the correction step
                if GainMatrix3Filtered[p3,u3,h3] < tol * (LossSumN1+LossSumN2) && GainMatrix3Filtered[p3,u3,h3]*E3_d[p3] < tol * (LossSumE1+LossSumE2)
                    GainMatrix3Filtered[p3,u3,h3] = zero(eltype(GainMatrix3Filtered)) # remove small values
                    continue
                else 
                    tmpN = Float64(GainMatrix3Filtered[p3,u3,h3])
                    tmpE = Float64(GainMatrix3Filtered[p3,u3,h3])*E3_d[p3]
                end
                if !p2Big && CartesianIndex(p3, u3, h3) in @view(cart_inds3[1:high_3_range])
                    GainSumN32 += tmpN
                    GainSumE32 += tmpE
                else
                    GainSumN31 += tmpN
                    GainSumE31 += tmpE
                end
            end

            #partialsortperm!(high_inds4,reshape(E4_d .* GainMatrix4Filtered,((p4_num+2)*u4_num*h4_num)), 1:min(max_high_bins+1,size(GainMatrix4,1)); rev=true)
            #cart_inds4 = CartesianIndices(GainMatrix4Filtered)[high_inds4]

            for p4 in axes(GainMatrix4,1), u4 in axes(GainMatrix4,2), h4 in axes(GainMatrix4,3) 
                # remove small rates (both in number and energy) to avoid numerical issues and reduce array size in the correction step
                if GainMatrix4Filtered[p4,u4,h4] < tol * (LossSumN1+LossSumN2) && GainMatrix4Filtered[p4,u4,h4]*E4_d[p4] < tol * (LossSumE1+LossSumE2)
                    GainMatrix4Filtered[p4,u4,h4] = zero(eltype(GainMatrix4Filtered)) # remove small values
                    continue
                else
                    tmpN = Float64(GainMatrix4Filtered[p4,u4,h4])
                    tmpE = Float64(GainMatrix4Filtered[p4,u4,h4])*E4_d[p4]
                end
                if !p1Big && CartesianIndex(p4, u4, h4) in @view(cart_inds4[1:high_4_range])
                    GainSumN42 += tmpN
                    GainSumE42 += tmpE
                else
                    GainSumN41 += tmpN
                    GainSumE41 += tmpE
                end
            end

            if CorrType == 1 

                a1 = GainSumN31
                b1 = GainSumN32

                a2 = GainSumN41
                b2 = GainSumN42

                ac1 = GainSumE31
                c1 = ac1 != 0.0 ? GainSumE31/GainSumN31 : 0.0
                bd1 = GainSumE32
                d1 = bd1 != 0.0 ? GainSumE32/GainSumN32 : 0.0

                ac2 = GainSumE41
                c2 = ac2 != 0.0 ? GainSumE41/GainSumN41 : 0.0
                bd2 = GainSumE42
                d2 = bd2 != 0.0 ? GainSumE42/GainSumN42 : 0.0
                
                if (a1+b1 == 0e0 || (max_high_bins==0 && a1==0.0 && b1!=0.0))# There is not gain term produced by MC or only a single bin
                    ##println("here")
                    #c1 = p2Big ? E3_d[p1] : E3_d[p1-1]
                    #d1 = p2Big ? E3_d[p1+1] : E3_d[p1]
                    # underflow bins adds 1 to value of p3 index compared to p1 index for same energy bin.
                    c1 = (E2_d[p2] > E1_d[p1] && m2 > m1)#=p2Big=# ? E3_d[p1+1] : E3_d[p1]
                    d1 = (E2_d[p2] > E1_d[p1] && m2 > m1)#=p2Big=# ? E3_d[p1+2] : E3_d[p1+1]
                    L = LossSumN1
                    LE = LossSumE1+LossSumE2
                    e2 = a2 + b2 - LossSumN2
                    #c2 = GainSumE41/GainSumN41

                    a1 = ((ac2-c2*e2)+(d1*L-LE))/(d1-c1)
                    b1 = L-a1
                    ac1 = a1*c1
                    bd1 = b1*d1

                    Gain3False = true
                end

                if (a2+b2 == 0e0 || (max_high_bins==0 && a2==0e0 && b2!=0e0))# There is not gain term produced by MC or only a single bin
                    #println("there")
                    #c2 = p1Big ? E4_d[p2] : E4_d[p2-1]
                    #d2 = p1Big ? E4_d[p2+1] : E4_d[p2]
                    # underflow bins adds 1 to value of p4 index compared to p2 index for same energy bin.
                    c2 = (E1_d[p1] > E2_d[p2] && m1 > m2)#=p1Big=# ? E4_d[p2+1] : E4_d[p2]
                    d2 = (E1_d[p1] > E2_d[p2] && m1 > m2)#=p1Big=##=p1Big=# ? E4_d[p2+2] : E4_d[p2+1]
                    L = LossSumN2
                    LE = LossSumE2 + LossSumE1
                    e1 = a1 + b1 - LossSumN1
                    #c1 = GainSumE31/GainSumN31

                    a2 = ((ac1-c1*e1)+(d2*L-LE))/(d2-c2)
                    b2 = L-a2
                    ac2 = a2*c2
                    bd2 = b2*d2
                    Gain4False = true
                end

                e1 = a1 + b1 - LossSumN1
                e2 = a2 + b2 - LossSumN2
                f  = ac1 + bd1 + ac2 + bd2 - LossSumE1 - LossSumE2

                alpha1 = (b2*(d2-c2)*e1+b1*(d1*e1+c2*e2-f))/(a1*(b1*(c1-d1)+b2*(c2-d2))) + 1e0
                alpha2 = (b1*(d1-c1)*e2+b2*(d2*e2+c1*e1-f))/(a2*(b1*(c1-d1)+b2*(c2-d2))) + 1e0
                beta = (f-c1*e1-c2*e2)/(b1*(c1-d1)+b2*(c2-d2)) + 1e0

                if a1 <= 0e0 || a2 <= 0e0 || max_high_bins > max(size(GainMatrix3,1),size(GainMatrix4,1))# loop has not produced any corrected gain terms

                    nonzero_gain = false
                    #println("No valid correction for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2")
                    #println("a1: $a1, b1: $b1, ac1: $ac1, bd1: $bd1, e1: $e1, a2: $a2, b2: $b2, ac2: $ac2, bd2: $bd2, e2: $e2, f: $f, c1: $c1, d1: $d1, c2: $c2, d2: $d2")
                    #println("GainSumN31: $GainSumN31, GainSumN32: $GainSumN32, GainSumN41: $GainSumN41, GainSumN42: $GainSumN42, LossSumN1: $LossSumN1, LossSumN2: $LossSumN2")
                    #println("GainSumE31: $GainSumE31, GainSumE32: $GainSumE32, GainSumE41: $GainSumE41, GainSumE42: $GainSumE42, LossSumE1: $LossSumE1, LossSumE2: $LossSumE2")
                    #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins")
                    alpha1 = 0e0
                    alpha2 = 0e0
                    beta = 0e0
                    LossMatrix[u1,h1,u2,h2] = 0f0

                    num_wrong += 1

                    continue

                end

                if isnan(alpha1) || isnan(alpha2) || isnan(beta)
                    @warn "NaN encountered for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2"
                    #println("a1: $a1, b1: $b1, ac1: $ac1, bd1: $bd1, e1: $e1, a2: $a2, b2: $b2, ac2: $ac2, bd2: $bd2, e2: $e2, f: $f, c1: $c1, d1: $d1, c2: $c2, d2: $d2")
                    #println("GainSumN31: $GainSumN31, GainSumN32: $GainSumN32, GainSumN41: $GainSumN41, GainSumN42: $GainSumN42")
                    #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta")
                    nonzero_gain = false

                    # set this bin to zero to be safe
                    alpha1 = 0e0
                    alpha2 = 0e0
                    beta = 0e0
                    LossMatrix[u1,h1,u2,h2] = 0f0

                    num_wrong += 1

                    continue

                end

                if  alpha1 < 0e0 || alpha2 < 0e0 || beta < 0e0

                    #println("p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2")
                    #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")

                    max_high_bins += 1

                    continue # redo calculation
                else
                    #println("p1=$p1,p2=$p2")
                    #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")
                    #println("new gain1 = $(a1*alpha1+b1*beta), new gain2 = $(a2*alpha2+b2*beta), new gain = $((a1*alpha1+b1*beta)+(a2*alpha2+b2*beta)), Loss = $(LossSumN1+LossSumN2), err = $((a1*alpha1+b1*beta)+(a2*alpha2+b2*beta)- (LossSumN1+LossSumN2)), L1 = $LossSumN1, L2 = $LossSumN2")
                    wrong = false
                    num_right += 1
                end

            elseif CorrType == 2

                GainN1 = GainSumN31 + GainSumN41
                GainE1 = GainSumE31 + GainSumE41
                GainN2 = GainSumN32 + GainSumN42
                GainE2 = GainSumE32 + GainSumE42
                LossN = LossSumN1 + LossSumN2
                LossE = LossSumE1 + LossSumE2

                a = GainN1
                if a == 0e0 || max_high_bins > max(size(GainMatrix3,1),size(GainMatrix4,1))# loop has not produced any gain terms
                    nonzero_gain = false
                    @warn "No valid correction for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2"

                    alpha1 = 0e0
                    alpha2 = 0e0
                    beta = 0e0
                    LossMatrix[u1,h1,u2,h2] = 0f0

                    num_wrong += 1
                    
                    continue
                end

                ac = GainE1
                c = GainE1/GainN1

                b = GainN2
                bd = GainE2
                d = GainE2/GainN2

                e = a+b-LossN
                f = ac+bd-LossE

                if isapprox(c,d)
                    # In this case deltaE is the approx the same for all bins involved, so energy is approx conserved if number is conserved so only one equation and one parameter needed which we take scales b
                    #alpha = -e/(a+b) + 1
                    #beta = alpha
                    beta = -e/b + 1e0
                    alpha = 1e0
                else
                    alpha = (e*d-f)/(ac-a*d) + 1e0
                    beta = (e*c-f)/(bd-b*c) + 1e0
                end

                if isnan(alpha) || isnan(beta)
                    @warn "NaN encountered for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2"
                    #println("a: $a, b: $b, ac: $ac, bd: $bd, e: $e, f: $f, c: $c, d: $d")
                    #println("$(a+b-LossN), $(ac+bd-LossE)")
                    #println("LossE/LossN: $(LossE/LossN), bd/b: $(bd/b), ac/a: $(ac/a)")
                    nonzero_gain = false
                    # set this bin to zero to be safe
                    alpha1 = 0e0
                    alpha2 = 0e0
                    beta = 0e0
                    LossMatrix[u1,h1,u2,h2] = 0f0

                    continue
                end

                if alpha < 0e0 || beta < 0e0

                    #println("alpha: $alpha, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")

                    max_high_bins += 1

                    continue # redo calculation
                else
                    #println("p1=$p1,p2=$p2")
                    #println("alpha: $alpha, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")
                    wrong = false
                    num_right += 1
                    alpha1 = alpha
                    alpha2 = alpha
                end

            end # if CorrType

        end # while

        if Gain3False 
            # underflow bins adds 1 to value of p3 index compared to p1 index for same energy bin.
            GainMatrix3[p1+1+1,u1,h1,u1,h1,u2,h2] = Float32(p2Big * b1 * beta)
            GainMatrix3[p1+1,u1,h1,u1,h1,u2,h2] = Float32(p2Big ? a1 * alpha1 : b1 * beta)
            GainMatrix3[p1-1+1,u1,h1,u1,h1,u2,h2] = Float32(!p2Big * a1 * alpha1)
        else
            for p3 in axes(GainMatrix3,1)
                for u3 in axes(GainMatrix3,2), h3 in axes(GainMatrix3,3) 
                    if !p2Big && CartesianIndex(p3, u3, h3) in @view(cart_inds3[1:high_3_range]) 
                        #if GainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] > tol * LossSumN1
                            GainMatrix3[p3,u3,h3,u1,h1,u2,h2] *= Float32(beta)
                        #else
                        #    CorrectedGainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    else
                        #if GainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] > tol * LossSumN1
                            GainMatrix3[p3,u3,h3,u1,h1,u2,h2] *= Float32(alpha1)
                        #else
                        #    CorrectedGainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    end
                end
            end
        end

        if Gain4False 
            # underflow bins adds 1 to value of p4 index compared to p2 index for same energy bin.
            GainMatrix4[p2+1+1,u2,h2,u1,h1,u2,h2] = Float32(p1Big * b2 * beta)
            GainMatrix4[p2+1,u2,h2,u1,h1,u2,h2] = Float32(p1Big ? a2 * alpha2 : b2 * beta)
            GainMatrix4[p2-1+1,u2,h2,u1,h1,u2,h2] = Float32(!p1Big * a2 * alpha2)
        else
            for p4 in axes(GainMatrix4,1)
                for u4 in axes(GainMatrix4,2), h4 in axes(GainMatrix4,3) 
                    if !p1Big && CartesianIndex(p4, u4, h4) in @view(cart_inds4[1:high_4_range])
                        #if GainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] > tol * LossSumN2
                            GainMatrix4[p4,u4,h4,u1,h1,u2,h2] *= Float32(beta)
                        #else
                        #    CorrectedGainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    else
                        #if GainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] > tol * LossSumN2
                            GainMatrix4[p4,u4,h4,u1,h1,u2,h2] *= Float32(alpha2)
                        #else
                        #    CorrectedGainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    end
                end
            end
        end

        # check correction has worked for this bin

        #num_check = sum( @view(GainMatrix3[:,:,:,u1,h1,u2,h2])) + sum(@view(GainMatrix4[:,:,:,u1,h1,u2,h2])) - 2*LossMatrix[u1,h1,u2,h2]

        #eng_check = sum(E3_d .* @view(GainMatrix3[:,:,:,u1,h1,u2,h2])) + sum(E4_d .* @view(GainMatrix4[:,:,:,u1,h1,u2,h2])) - E1_d[p1] * LossMatrix[u1,h1,u2,h2] - E2_d[p2] * LossMatrix[u1,h1,u2,h2]

        #if !isapprox(num_check,0e0,atol=10sqrt(eps(Float32))) || !isapprox(eng_check,0e0,atol=10sqrt(eps(Float32)))
        #    println("Correction failed for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2, Number check: $num_check, Energy check: $eng_check")
        #    println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins")
        #    println("a1: $a1, b1: $b1, ac1: $ac1, bd1: $bd1, e1: $e1, a2: $a2, b2: $b2, ac2: $ac2, bd2: $bd2, e2: $e2, f: $f, c1: $c1, d1: $d1, c2: $c2, d2: $d2")
        #end

        #println("p1=$p1,p2=$p2,u1=$u1,u2=$u2,h1=$h1, h2=$h2")

        #println("$(sum(CorrectedGainMatrix3[:,:,:,p1,u1,h1,p2,u2,h2])) , $(sum(CorrectedGainMatrix4[:,:,:,p1,u1,h1,p2,u2,h2])) , $(CorrectedLossMatrix1[p1,u1,h1,p2,u2,h2]) , $(CorrectedLossMatrix2[p2,u2,h2,p1,u1,h1])")

    end
    #println("Number of bins that couldn't be corrected = $num_wrong")
    #println("Number of bins corrected = $num_right")

    #return nothing #CorrectedGainMatrix3, CorrectedGainMatrix4, CorrectedLossMatrix1, CorrectedLossMatrix2

end


"""
    partialsortperm_no_view!(ix, v, k; by=identity, lt=isless, rev=false)

Like [`partialsortperm!`](@ref), but returns nothing.
"""
function partialsortperm_no_view!(ix::AbstractVector{<:Integer}, v::AbstractVector,k::Union{Integer, OrdinalRange};lt::Function=isless,by::Function=identity,rev::Union{Bool,Nothing}=nothing,order::Base.Ordering=Base.Forward,initialized::Bool=false)

    if axes(ix,1) != axes(v,1)
        throw(ArgumentError("The index vector is used as scratch space and must have the " * "same length/indices as the source vector, $(axes(ix,1)) != $(axes(v,1))"))
    end
    @inbounds for i in eachindex(ix)
        ix[i] = i
    end

    # do partial quicksort
    Base.Sort._sort!(ix, Base.Sort.InitialOptimizations(Base.Sort.ScratchQuickSort(k)), Base.Sort.Perm(Base.Sort.ord(lt, by, rev, order), v), (;))

    return nothing
end


######## New Method (Experimental) ########################## 

mutable struct GainCorrectionStruct_Experimental <: Function

    CorrType::Int64
    Indistinguishable_12::Bool

    E1_d::Vector{Float64}
    E2_d::Vector{Float64}
    E3_d::Vector{Float64}
    E4_d::Vector{Float64}
    Pz1_d::Matrix{Float64}
    Pz2_d::Matrix{Float64}
    Pz3_d::Matrix{Float64}
    Pz4_d::Matrix{Float64}

    # Spectrum smoothing and correction workspace, reused for every chunk.
    tmpvec3::Vector{Float32}
    tmpvec4::Vector{Float32}
    free3::Array{Bool,3}
    free4::Array{Bool,3}
    corrected3::Array{Float32,3}
    corrected4::Array{Float32,3}
    M::Matrix{Float64}
    R::Matrix{Float64}
    target::Vector{Float64}
    scale::Vector{Float64}
    theta::Vector{Float64}
    y::Vector{Float64}
    row::Vector{Float64}

    function GainCorrectionStruct_Experimental(Parameters::Tuple{String, String, String, String, Float64, Float64, Float64, Float64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64})

        (name1,name2,name3,name4,m1,m2,m3,m4,p1_low,p1_up,p1_grid,p1_num,u1_grid,u1_num,h1_grid,h1_num,p2_low,p2_up,p2_grid,p2_num,u2_grid,u2_num,h2_grid,h2_num,p3_low,p3_up,p3_grid,p3_num,u3_grid,u3_num,h3_grid,h3_num,p4_low,p4_up,p4_grid,p4_num,u4_grid,u4_num,h4_grid,h4_num) = Parameters

        if (name1 == name3) && (name2 == name4) && (name1 != name2)
            CorrType = 1
        else
            CorrType = 2
        end

        Indistinguishable_12::Bool = name1 == name2

        # Outgoing underflow/overflow bins span 0 -> p_r[1] and p_r[end] -> 2*p_r[end].
        # Incoming grids have no underflow/overflow bins, as in the original code.

            p1_r = bounds(p1_low,p1_up,p1_num,p1_grid);
            p1_d = deltaVector(p1_r);

            p2_r = bounds(p2_low,p2_up,p2_num,p2_grid);
            p2_d = deltaVector(p2_r);

            p3_r = bounds(p3_low,p3_up,p3_num,p3_grid);
            p3_r = [0.0 ; p3_r ; 2*p3_r[end]];
            p3_d = deltaVector(p3_r);

            p4_r = bounds(p4_low,p4_up,p4_num,p4_grid);
            p4_r = [0.0 ; p4_r ; 2*p4_r[end]];
            p4_d = deltaVector(p4_r);

            E1_Δ = deltaEVector(p1_r,m1);
            E1_d = E1_Δ ./ p1_d

            E2_Δ = deltaEVector(p2_r,m2);
            E2_d = E2_Δ ./ p2_d

            E3_Δ = deltaEVector(p3_r,m3);
            E3_d = E3_Δ ./ p3_d

            E4_Δ = deltaEVector(p4_r,m4);
            E4_d = E4_Δ ./ p4_d

        u1_r = bounds(-1.0,1.0,u1_num,u1_grid)
        u1_d = deltaVector(u1_r)
        Pz1_Δ = deltaPzMatrix(p1_r,u1_r)
        Pz1_d = Pz1_Δ ./ (p1_d * transpose(u1_d))

        u2_r = bounds(-1.0,1.0,u2_num,u2_grid)
        u2_d = deltaVector(u2_r)
        Pz2_Δ = deltaPzMatrix(p2_r,u2_r)
        Pz2_d = Pz2_Δ ./ (p2_d * transpose(u2_d))

        u3_r = bounds(-1.0,1.0,u3_num,u3_grid)
        u3_d = deltaVector(u3_r)
        Pz3_Δ = deltaPzMatrix(p3_r,u3_r)
        Pz3_d = Pz3_Δ ./ (p3_d * transpose(u3_d))

        u4_r = bounds(-1.0,1.0,u4_num,u4_grid)
        u4_d = deltaVector(u4_r)
        Pz4_Δ = deltaPzMatrix(p4_r,u4_r)
        Pz4_d = Pz4_Δ ./ (p4_d * transpose(u4_d))

        n = CorrType == 1 ? 4 : 3
        self = new()
        self.CorrType = CorrType
        self.Indistinguishable_12 = Indistinguishable_12
        self.E1_d = E1_d
        self.E2_d = E2_d
        self.E3_d = E3_d
        self.E4_d = E4_d
        self.Pz1_d = Pz1_d
        self.Pz2_d = Pz2_d
        self.Pz3_d = Pz3_d
        self.Pz4_d = Pz4_d
        self.tmpvec3 = zeros(Float32,p3_num+2)
        self.free3 = fill(false,p3_num+2,u3_num,h3_num)
        self.corrected3 = zeros(Float32,p3_num+2,u3_num,h3_num)
        self.tmpvec4 = zeros(Float32,p4_num+2)
        self.free4 = fill(false,p4_num+2,u4_num,h4_num)
        self.corrected4 = zeros(Float32,p4_num+2,u4_num,h4_num)
        self.M = zeros(Float64,n,n)
        self.R = zeros(Float64,n,n)
        self.target = zeros(Float64,n)
        self.scale = zeros(Float64,n)
        self.theta = zeros(Float64,n)
        self.y = zeros(Float64,n)
        self.row = zeros(Float64,n)
        return self
    end
end

# Small in-place solve; theta is expressed in the equilibrated basis.
function _gc_chol!(t,m)
    A=t.M
    @inbounds for j in 1:m
        for k in 1:j-1
            v=A[k,j]
            for l in 1:k-1
                v-=A[l,k]*A[l,j]
            end
            A[k,j]=v/A[k,k]
        end
        d=A[j,j]
        for l in 1:j-1
            d-=A[l,j]^2
        end
        d>1e-8 && isfinite(d) || return false
        A[j,j]=sqrt(d)
    end
    @inbounds for j in 1:m
        v=t.target[j]/t.scale[j]
        for k in 1:j-1
            v-=A[k,j]*t.y[k]
        end
        t.y[j]=v/A[j,j]
    end
    @inbounds for j in m:-1:1
        v=t.y[j]
        for k in j+1:m
            v-=A[j,k]*t.theta[k]
        end
        t.theta[j]=v/A[j,j]
    end
    return true
end

# Accumulate one row of the weighted constraint matrix into a small QR
# factor, without constructing the full matrix. Used only on fallback.
@inline function _gc_qr_row!(R,row,n)
    for j in 1:n
        a = R[j,j]
        b = row[j]
        b == 0.0 && continue
        r = hypot(a,b)
        c = a/r
        sn = b/r
        R[j,j] = r
        for k in j+1:n
            v = R[j,k]
            w = row[k]
            R[j,k] = c*v + sn*w
            row[k] = -sn*v + c*w
        end
    end
end

# Only this rare fallback allocates a small SVD.
function _gc_svd!(t,n)
    F = svd(t.R;full=false)
    cutoff = n*eps(Float64)*F.S[1]
    for j in 1:n
        v = 0.0
        for k in 1:n
            v += F.Vt[j,k]*(t.target[k]/t.scale[k])
        end
        t.y[j] = F.S[j] > cutoff ? (v/F.S[j])/F.S[j] : 0.0
    end
    for k in 1:n
        v = 0.0
        for j in 1:n
            v += F.Vt[j,k]*t.y[j]
        end
        t.theta[k] = v
    end
end

@inline function _gc_reconstruct_sparse!(GainMatrixFiltered,E_d,Pz_d,p,u,h,Loss,GainDeltaE,GainDeltaPz,tol)

    # momentum location (staggered by 1 for underflow)
    p_centre = p+1
    # neighbour p cell to add gain to (below if other particle gains energy and above if it looses)
    p_neighbour = GainDeltaE < 0e0 ? p_centre-1 : p_centre+1

    DeltaE = E_d[p_neighbour]-E_d[p_centre]
    DeltaPz = Pz_d[p_neighbour,u]-Pz_d[p_centre,u]

    DeltaE != 0e0 || return false

    a = GainDeltaE/DeltaE

    isfinite(a) && a >= 0e0 && a <= Loss || return false

    # Keep a small positive radial gain at the endpoints.
    MinGain = 16tol*Loss
    a = clamp(a,MinGain,Loss-MinGain)

    # Momentum transfer remaining after radial reconstruction.
    ResidualPz = GainDeltaPz-a*DeltaPz

    LowerAngular = u > first(axes(GainMatrixFiltered,2)) # TODO: replace with u_num or 1
    UpperAngular = u < last(axes(GainMatrixFiltered,2)) # TODO: replace with u_num or 1

    DeltaPzLower = LowerAngular ? Pz_d[p_centre,u-1]-Pz_d[p_centre,u] : 0e0
    DeltaPzUpper = UpperAngular ? Pz_d[p_centre,u+1]-Pz_d[p_centre,u] : 0e0

    # Initialise both available angular neighbours.
    AvailableGain = Loss-a
    NumAngular = Int(LowerAngular)+Int(UpperAngular)

    AngularSeed = NumAngular > 0 ? min(max(MinGain,0.01*a),AvailableGain/(2*NumAngular)) : 0e0

    c = LowerAngular ? AngularSeed : 0e0
    d = UpperAngular ? AngularSeed : 0e0

    ResidualPz -= c*DeltaPzLower+d*DeltaPzUpper

    # Remaining gain available for angular redistribution.
    AvailableGain -= c+d
    AvailableGain = max(0e0,AvailableGain-AngularSeed)

    if ResidualPz < 0e0 && DeltaPzLower < 0e0
        c += min(ResidualPz/DeltaPzLower,AvailableGain)
    elseif ResidualPz > 0e0 && DeltaPzUpper > 0e0
        d += min(ResidualPz/DeltaPzUpper,AvailableGain)
    end

    b = Loss-a-c-d

    isfinite(b) && b >= 0e0 || return false

    fill!(GainMatrixFiltered,0f0)

    GainMatrixFiltered[p_neighbour,u,h] = Float32(a)
    GainMatrixFiltered[p_centre,u,h] = Float32(b)

    if LowerAngular
        GainMatrixFiltered[p_centre,u-1,h] = Float32(c)
    end

    if UpperAngular
        GainMatrixFiltered[p_centre,u+1,h] = Float32(d)
    end

    return true

end

# Fold artificial angular neighbours back into the incoming radial cell.
# Only call for a spectrum successfully replaced by _gc_reconstruct_sparse!.
@inline function _gc_remove_angular_seed!(GainMatrixFiltered,p,u,h)
    p_centre = p+1
    b = Float64(GainMatrixFiltered[p_centre,u,h])
    if u > first(axes(GainMatrixFiltered,2))
        b += Float64(GainMatrixFiltered[p_centre,u-1,h])
        GainMatrixFiltered[p_centre,u-1,h] = 0f0
    end
    if u < last(axes(GainMatrixFiltered,2))
        b += Float64(GainMatrixFiltered[p_centre,u+1,h])
        GainMatrixFiltered[p_centre,u+1,h] = 0f0
    end
    GainMatrixFiltered[p_centre,u,h] = Float32(b)
    return nothing
end

# ================== chunked version ================== #

"""
    GainCorrectionChunk!(Parameters,GainMatrix3,GainMatrix4,LossMatrix,p1,p2,GainCorrectionTmp)

Smooth and prune the MC spectra, then enforce number, total energy and
longitudinal momentum by a q=1 weighted correction. Negative trial cells
are permanently excluded from subsequent passes. The retained original
smoothed and pruned gains are the reference for every pass.
"""
function GainCorrectionChunk_Experimental!(Parameters::Tuple{String, String, String, String, Float64, Float64, Float64, Float64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64}, GainMatrix3::AbstractArray{Float32, 7}, GainMatrix4::AbstractArray{Float32, 7}, LossMatrix::AbstractArray{Float32, 4},p1::Int64,p2::Int64,GainCorrectionTmp::GainCorrectionStruct_Experimental;report::Bool=false, smooth::Bool=true, on_failure::Symbol=:error, maxpasses::Int=0, solve_rtol::Float64=128eps(Float64), storage_rtol::Float64=128Float64(eps(Float32)),energy_only_fallback::Bool=true,verbous_output::Bool=false)

    m1 = Parameters[5]
    m2 = Parameters[6]

    on_failure in (:error,:zero) || throw(ArgumentError("invalid on_failure"))
    maxpasses >= 0 || throw(ArgumentError("negative maxpasses"))
    solve_rtol > 0 && storage_rtol > 0 || throw(ArgumentError("invalid tolerance"))
    tol = 1e-16
    CorrType = GainCorrectionTmp.CorrType
    Indistinguishable_12 = GainCorrectionTmp.Indistinguishable_12
    n = CorrType == 1 ? 4 : 3
    E1_d = GainCorrectionTmp.E1_d
    E2_d = GainCorrectionTmp.E2_d
    E3_d = GainCorrectionTmp.E3_d
    E4_d = GainCorrectionTmp.E4_d
    Pz1_d = GainCorrectionTmp.Pz1_d
    Pz2_d = GainCorrectionTmp.Pz2_d
    Pz3_d = GainCorrectionTmp.Pz3_d
    Pz4_d = GainCorrectionTmp.Pz4_d
    tmpvec3 = GainCorrectionTmp.tmpvec3
    tmpvec4 = GainCorrectionTmp.tmpvec4
    free3 = GainCorrectionTmp.free3
    free4 = GainCorrectionTmp.free4
    corrected3 = GainCorrectionTmp.corrected3
    corrected4 = GainCorrectionTmp.corrected4
    M = GainCorrectionTmp.M
    R = GainCorrectionTmp.R
    target = GainCorrectionTmp.target
    scale = GainCorrectionTmp.scale
    theta = GainCorrectionTmp.theta
    row = GainCorrectionTmp.row

    size(GainMatrix3)[1:3] == size(free3) || throw(DimensionMismatch("gain 3 workspace"))
    size(GainMatrix4)[1:3] == size(free4) || throw(DimensionMismatch("gain 4 workspace"))
    for d in 4:7
        axes(GainMatrix3,d) == axes(GainMatrix4,d) == axes(LossMatrix,d-3) ||
            throw(DimensionMismatch("incoming axes"))
    end

    num_right = num_wrong = num_zero = num_support = num_removed = 0
    num_svd_fallbacks = max_passes_used = 0
    max_weighted_rms = max_fractional_change = max_removed_gain_fraction = 0.0
    total_loss = removed_loss = 0.0
    num_energy_only = 0
    energy_only_loss = energy_only_Pz_error = energy_only_abs_Pz_error = max_energy_only_Pz_error = 0.0

    for h2 in axes(GainMatrix3,7), u2 in axes(GainMatrix3,6), h1 in axes(GainMatrix3,5), u1 in axes(GainMatrix3,4)

        GainMatrix3Filtered = @view(GainMatrix3[:,:,:,u1,h1,u2,h2])
        GainMatrix4Filtered = @view(GainMatrix4[:,:,:,u1,h1,u2,h2])

        # Apply the original spectrum filters directly to the gain views.
        if smooth
            for u3 in axes(GainMatrix3,2), h3 in axes(GainMatrix3,3)
                fix_monotone_center_log!(@view(GainMatrix3Filtered[:,u3,h3]),tmpvec3)
            end
            for u4 in axes(GainMatrix4,2), h4 in axes(GainMatrix4,3)
                fix_monotone_center_log!(@view(GainMatrix4Filtered[:,u4,h4]),tmpvec4)
            end
        end

        Loss = Float64(LossMatrix[u1,h1,u2,h2])
        isfinite(Loss) && Loss >= 0 || error("Invalid loss coefficient")
        if !Indistinguishable_12
            LossSumN1 = Loss
            LossSumN2 = Loss
            LossSumE1 = Loss * E1_d[p1]
            LossSumE2 = Loss * E2_d[p2]
            LossSumPz1 = Loss * Pz1_d[p1,u1]
            LossSumPz2 = Loss * Pz2_d[p2,u2]
        else
            LossSumN1 = Loss
            LossSumN2 = 0.0
            LossSumE1 = Loss * (E1_d[p1]+E2_d[p2])/2
            LossSumE2 = 0.0
            LossSumPz1 = Loss * (Pz1_d[p1,u1]+Pz2_d[p2,u2])/2
            LossSumPz2 = 0.0
        end
        LossN = LossSumN1 + LossSumN2
        LossE = LossSumE1 + LossSumE2
        LossPz = LossSumPz1 + LossSumPz2
        # Use an unsigned incoming momentum scale, not net momentum.
        LossPzScale = LossN*(abs(Pz1_d[p1,u1])+abs(Pz2_d[p2,u2]))/2
        total_loss += LossN
        if LossN == 0.0
            # As before, zero loss must correspond to zero gain.
            all(iszero,GainMatrix3Filtered) && all(iszero,GainMatrix4Filtered) ||
                error("Nonzero gain with zero loss at p1=$p1,p2=$p2,u1=$u1,u2=$u2,h1=$h1,h2=$h2")
            num_zero += 1
            continue
        end

        Reconstructed3 = Reconstructed4 = false
        if CorrType == 1
            # Identify spectra containing zero or one gain cell.
            Gain3False = count(>(0f0),GainMatrix3Filtered) <= 1
            Gain4False = count(>(0f0),GainMatrix4Filtered) <= 1
            if Gain3False && !Gain4False
                # Estimate energy transfer to particle 4,
                # accounting for its number normalisation.
                GainSumN4 = 0e0
                GainDeltaE4 = 0e0
                GainDeltaPz4 = 0e0
                for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
                    tmpN = Float64(GainMatrix4Filtered[p4,u4,h4])
                    GainSumN4 += tmpN
                    GainDeltaE4 += tmpN*(E4_d[p4]-E2_d[p2])
                    GainDeltaPz4 += tmpN*(Pz4_d[p4,u4]-Pz2_d[p2,u2])
                end

                if GainSumN4 > 0e0
                    GainDeltaE4 *= LossSumN2/GainSumN4
                    GainDeltaPz4 *= LossSumN2/GainSumN4
                    # adds new gains
                    Reconstructed3 = _gc_reconstruct_sparse!(GainMatrix3Filtered,E3_d,Pz3_d,p1,u1,h1,LossSumN1,-GainDeltaE4,-GainDeltaPz4,tol)
                end
            elseif Gain4False && !Gain3False
                # Estimate energy transfer to particle 3,
                # accounting for its number normalisation.
                GainSumN3 = 0e0
                GainDeltaE3 = 0e0
                GainDeltaPz3 = 0e0
                for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
                    tmpN = Float64(GainMatrix3Filtered[p3,u3,h3])
                    GainSumN3 += tmpN
                    GainDeltaE3 += tmpN*(E3_d[p3]-E1_d[p1])
                    GainDeltaPz3 += tmpN*(Pz3_d[p3,u3]-Pz1_d[p1,u1])
                end
                if GainSumN3 > 0e0
                    GainDeltaE3 *= LossSumN1/GainSumN3
                    GainDeltaPz3 *= LossSumN1/GainSumN3
                    # add new gains
                    Reconstructed4 = _gc_reconstruct_sparse!(GainMatrix4Filtered,E4_d,Pz4_d,p2,u2,h2,LossSumN2,-GainDeltaE3,-GainDeltaPz3,tol)
                end
            end
        end

        # Prune only when all three contributions are negligible.
        # Non-strict comparisons allow a zero momentum threshold.
        GainSumN3 = GainSumE3 = GainSumPz3 = 0.0
        for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
            tmpN = Float64(GainMatrix3Filtered[p3,u3,h3])
            tmpE = tmpN*E3_d[p3]
            tmpPz = tmpN*Pz3_d[p3,u3]
            if tmpN <= tol*LossN && tmpE <= tol*LossE && abs(tmpPz) <= tol*LossPzScale
                GainMatrix3Filtered[p3,u3,h3] = 0f0
                free3[p3,u3,h3] = false
            else
                free3[p3,u3,h3] = true
                num_support += 1
                GainSumN3 += tmpN
                GainSumE3 += tmpE
                GainSumPz3 += tmpPz
            end
        end

        GainSumN4 = GainSumE4 = GainSumPz4 = 0.0
        for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
            tmpN = Float64(GainMatrix4Filtered[p4,u4,h4])
            tmpE = tmpN*E4_d[p4]
            tmpPz = tmpN*Pz4_d[p4,u4]
            if tmpN <= tol*LossN && tmpE <= tol*LossE && abs(tmpPz) <= tol*LossPzScale
                GainMatrix4Filtered[p4,u4,h4] = 0f0
                free4[p4,u4,h4] = false
            else
                free4[p4,u4,h4] = true
                num_support += 1
                GainSumN4 += tmpN
                GainSumE4 += tmpE
                GainSumPz4 += tmpPz
            end
        end

        # Reference values are fixed throughout the removal iterations.
        # Separate references are allowed when separate numbers are conserved.
        nonzero_gain = GainSumN3+GainSumN4 > 0.0 && (CorrType != 1 || (GainSumN3 > 0.0 && GainSumN4 > 0.0))
        limit = maxpasses == 0 ? length(free3)+length(free4)+1 : maxpasses
        Eref3 = Eref4 = Pzref3 = Pzref4 = 0.0
        if nonzero_gain
            if CorrType == 1
                Eref3 = GainSumE3/GainSumN3
                Eref4 = GainSumE4/GainSumN4
                Pzref3 = GainSumPz3/GainSumN3
                Pzref4 = GainSumPz4/GainSumN4
                target[1] = LossSumN1/LossN
                target[2] = LossSumN2/LossN
            else
                Eref3 = Eref4 = (GainSumE3+GainSumE4)/(GainSumN3+GainSumN4)
                Pzref3 = Pzref4 = (GainSumPz3+GainSumPz4)/(GainSumN3+GainSumN4)
                target[1] = 1.0
            end
            # Subtract reference before summing the incident moments.
            target[n-1] = ((E1_d[p1]-Eref3)+(E2_d[p2]-Eref4))/2
            target[n] = ((Pz1_d[p1,u1]-Pzref3)+(Pz2_d[p2,u2]-Pzref4))/2
        end

        MinTolE = 128eps(Float64)*(abs(E1_d[p1])+abs(E2_d[p2])+abs(Eref3)+abs(Eref4))/2
        MinTolPz = 128eps(Float64)*(abs(Pz1_d[p1,u1])+abs(Pz2_d[p2,u2])+abs(Pzref3)+abs(Pzref4))/2

        wrong = true
        pass = 0
        ConservePz = true
        CenterPz3 = CenterPz4 = 0.0
        OriginalTargetPz = nonzero_gain ? target[n] : 0.0
        # If CorrType == 1 then first try correction with Pz and then without if fails to find correction
        for CorrectionAttempt in 1:(CorrType == 1 && energy_only_fallback ? 2 : 1)

            ConservePz = CorrectionAttempt == 1

            if !ConservePz
                # Remove only artificial angular support; keep radial recoil.
                # Folding into the central cell preserves number and energy
                # before Float32 rounding, since all these cells share p.
                if Reconstructed3
                    _gc_remove_angular_seed!(GainMatrix3Filtered,p1,u1,h1)
                end
                if Reconstructed4
                    _gc_remove_angular_seed!(GainMatrix4Filtered,p2,u2,h2)
                end
                free3 .= GainMatrix3Filtered .> 0f0
                free4 .= GainMatrix4Filtered .> 0f0
                nonzero_gain = any(free3) && any(free4)
            end

            target[n] = ConservePz ? OriginalTargetPz : 0e0

            wrong = true
            pass = 0

            while wrong && nonzero_gain && pass < limit
                pass += 1
                # Explicit moments over the remaining free cells, normalised
                # by LossN. The original gain values are not rescaled in place.
                GainSumN3 = GainSumE3 = GainSumPz3 = 0.0
                GainSumEE3 = GainSumEPz3 = GainSumPzPz3 = 0.0
                for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
                    free3[p3,u3,h3] || continue
                    tmpN = Float64(GainMatrix3Filtered[p3,u3,h3])/LossN
                    e = E3_d[p3]-Eref3
                    z = Pz3_d[p3,u3]-Pzref3
                    GainSumN3 += tmpN
                    GainSumE3 += tmpN*e
                    GainSumPz3 += tmpN*z
                    GainSumEE3 += tmpN*e*e
                    GainSumEPz3 += tmpN*e*z
                    GainSumPzPz3 += tmpN*z*z
                end

                GainSumN4 = GainSumE4 = GainSumPz4 = 0.0
                GainSumEE4 = GainSumEPz4 = GainSumPzPz4 = 0.0
                for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
                    free4[p4,u4,h4] || continue
                    tmpN = Float64(GainMatrix4Filtered[p4,u4,h4])/LossN
                    e = E4_d[p4]-Eref4
                    z = Pz4_d[p4,u4]-Pzref4
                    GainSumN4 += tmpN
                    GainSumE4 += tmpN*e
                    GainSumPz4 += tmpN*z
                    GainSumEE4 += tmpN*e*e
                    GainSumEPz4 += tmpN*e*z
                    GainSumPzPz4 += tmpN*z*z
                end

                fill!(M,0.0)
                if CorrType == 1
                    M[1,1] = GainSumN3
                    M[2,2] = GainSumN4
                    M[1,3] = GainSumE3
                    M[2,3] = GainSumE4
                    M[1,4] = GainSumPz3
                    M[2,4] = GainSumPz4
                else
                    M[1,1] = GainSumN3+GainSumN4
                    M[1,2] = GainSumE3+GainSumE4
                    M[1,3] = GainSumPz3+GainSumPz4
                end
                M[n-1,n-1] = GainSumEE3+GainSumEE4
                M[n-1,n] = GainSumEPz3+GainSumEPz4
                M[n,n] = GainSumPzPz3+GainSumPzPz4
                if !ConservePz
                    for j in 1:n-1
                        M[j,n] = 0e0
                        M[n,j] = 0e0
                    end
                    M[n,n] = 1e0
                    target[n] = 0e0
                end

                # Equilibrate the small system before the in-place solve.
                for j in 1:n
                    d = sqrt(M[j,j])
                    scale[j] = d > 0.0 ? d : 1.0
                end
                for j in 1:n, k in 1:j
                    M[k,j] = (M[k,j]/scale[k])/scale[j]
                end

                alpha1 = alpha2 = beta = gamma = 0.0
                solved = _gc_chol!(GainCorrectionTmp,n)
                # First try Cholesky; if inaccurate or singular use QR/SVD.
                for attempt in 1:2
                    if attempt == 2
                        num_svd_fallbacks += 1
                        fill!(R,0.0)
                        for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
                            free3[p3,u3,h3] || continue
                            sg = sqrt(Float64(GainMatrix3Filtered[p3,u3,h3])/LossN)
                            fill!(row,0.0)
                            j = 1
                            row[j] = sg/scale[j]
                            row[n-1] = sg*(E3_d[p3]-Eref3)/scale[n-1]
                            row[n] = ConservePz ? sg*(Pz3_d[p3,u3]-Pzref3)/scale[n] : 0e0
                            _gc_qr_row!(R,row,n)
                        end
                        for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
                            free4[p4,u4,h4] || continue
                            sg = sqrt(Float64(GainMatrix4Filtered[p4,u4,h4])/LossN)
                            fill!(row,0.0)
                            j = CorrType == 1 ? 2 : 1
                            row[j] = sg/scale[j]
                            row[n-1] = sg*(E4_d[p4]-Eref4)/scale[n-1]
                            row[n] = ConservePz ? sg*(Pz4_d[p4,u4]-Pzref4)/scale[n] : 0e0
                            _gc_qr_row!(R,row,n)
                        end
                        if !ConservePz
                            fill!(row,0e0)
                            row[n] = 1e0
                            _gc_qr_row!(R,row,n)
                        end
                        _gc_svd!(GainCorrectionTmp,n)
                        solved = true
                    end
                    solved || continue
                    # Convert the equilibrated solution to physical coefficients.
                    alpha1 = theta[1]/scale[1]
                    alpha2 = CorrType == 1 ? theta[2]/scale[2] : alpha1
                    beta = theta[n-1]/scale[n-1]
                    gamma = ConservePz ? theta[n]/scale[n] : 0.0
                    # Verify signed trial moments before excluding negative cells.
                    TrialN3 = TrialE3 = TrialPz3 = 0.0
                    AbsN3 = AbsE3 = AbsPz3 = 0.0
                    for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
                        free3[p3,u3,h3] || continue
                        e = E3_d[p3]-Eref3
                        z = Pz3_d[p3,u3]-Pzref3
                        factor = alpha1+beta*e+gamma*z
                        x = Float64(GainMatrix3Filtered[p3,u3,h3])/LossN*factor
                        TrialN3 += x
                        TrialE3 += x*e
                        TrialPz3 += x*z
                        AbsN3 += abs(x)
                        AbsE3 += abs(x*e)
                        AbsPz3 += abs(x*z)
                    end
                    TrialN4 = TrialE4 = TrialPz4 = 0.0
                    AbsN4 = AbsE4 = AbsPz4 = 0.0
                    for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
                        free4[p4,u4,h4] || continue
                        e = E4_d[p4]-Eref4
                        z = Pz4_d[p4,u4]-Pzref4
                        factor = alpha2+beta*e+gamma*z
                        x = Float64(GainMatrix4Filtered[p4,u4,h4])/LossN*factor
                        TrialN4 += x
                        TrialE4 += x*e
                        TrialPz4 += x*z
                        AbsN4 += abs(x)
                        AbsE4 += abs(x*e)
                        AbsPz4 += abs(x*z)
                    end
                    if CorrType == 1
                        ErrorN3 = abs(TrialN3-target[1])
                        ErrorN4 = abs(TrialN4-target[2])

                        TolN3 = solve_rtol*(AbsN3+abs(target[1]))
                        TolN4 = solve_rtol*(AbsN4+abs(target[2]))

                        NumberSolved = ErrorN3 <= TolN3 && ErrorN4 <= TolN4
                    else
                        ErrorN = abs(TrialN3+TrialN4-target[1])
                        TolN = solve_rtol*(AbsN3+AbsN4+abs(target[1]))

                        NumberSolved = ErrorN <= TolN
                    end
                    ErrorE = abs(TrialE3+TrialE4-target[n-1])
                    ErrorPz = abs(TrialPz3+TrialPz4-OriginalTargetPz)

                    TolE = max(MinTolE,solve_rtol*(AbsE3+AbsE4+abs(target[n-1])))
                    TolPz = max(MinTolPz,solve_rtol*(AbsPz3+AbsPz4+abs(OriginalTargetPz)))

                    EnergySolved = ErrorE <= TolE
                    PzSolved = !ConservePz || ErrorPz <= TolPz

                    FiniteSolved = isfinite(alpha1) && isfinite(alpha2) && isfinite(beta) && isfinite(gamma) &&isfinite(AbsN3+AbsN4+AbsE3+AbsE4+AbsPz3+AbsPz4)

                    solved = NumberSolved && EnergySolved && PzSolved && FiniteSolved

                    if !solved && attempt == 2 && verbous_output

                        @warn "Linear correction failed p1=$p1,p2=$p2,u1=$u1,u2=$u2,h1=$h1,h2=$h2, pass=$pass"

                        @show ConservePz NumberSolved
                        if CorrType == 1
                            @show ErrorN3 ErrorN4 TolN3 TolN4
                        else
                            @show ErrorN TolN
                        end
                        @show EnergySolved ErrorE TolE
                        @show PzSolved ErrorPz TolPz
                        @show FiniteSolved

                        @show alpha1 alpha2 beta gamma
                        @show count(identity,free3)
                        @show count(identity,free4)

                        @show E1_d[p1] E2_d[p2]
                        @show Pz1_d[p1,u1]/E1_d[p1]
                        @show Pz2_d[p2,u2]/E2_d[p2]
                        if gamma != 0.0
                            @show -beta/gamma
                        end

                    end
                    solved && break
                end
                if !solved
                    nonzero_gain = false
                    break
                end

                # Remove negative trial cells, keeping the original gains in
                # the views until a complete, verified correction is available.
                negative_found = false
                valid_storage = true
                for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
                    corrected3[p3,u3,h3] = 0f0
                    free3[p3,u3,h3] || continue
                    factor = alpha1+beta*(E3_d[p3]-Eref3)+gamma*(Pz3_d[p3,u3]-Pzref3)
                    if factor < 0.0
                        free3[p3,u3,h3] = false
                        negative_found = true
                    else
                        x = Float64(GainMatrix3Filtered[p3,u3,h3])*factor
                        if !isfinite(x) || x > floatmax(Float32)
                            valid_storage = false
                        else
                            corrected3[p3,u3,h3] = Float32(x)
                        end
                    end
                end
                for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
                    corrected4[p4,u4,h4] = 0f0
                    free4[p4,u4,h4] || continue
                    factor = alpha2+beta*(E4_d[p4]-Eref4)+gamma*(Pz4_d[p4,u4]-Pzref4)
                    if factor < 0.0
                        free4[p4,u4,h4] = false
                        negative_found = true
                    else
                        x = Float64(GainMatrix4Filtered[p4,u4,h4])*factor
                        if !isfinite(x) || x > floatmax(Float32)
                            valid_storage = false
                        else
                            corrected4[p4,u4,h4] = Float32(x)
                        end
                    end
                end
                negative_found && continue
                valid_storage || break

                # Verify the rounded Float32 coefficients, including original
                # total energy and momentum, not just the centred moments.
                GainSumN3 = GainSumE3 = GainSumPz3 = 0.0
                CenterE3 = CenterPz3 = AbsE3 = AbsPz3 = AbsRawPz3 = 0.0
                for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
                    tmpN = Float64(corrected3[p3,u3,h3])/LossN
                    tmpE = tmpN*E3_d[p3]
                    tmpPz = tmpN*Pz3_d[p3,u3]
                    e = tmpN*(E3_d[p3]-Eref3)
                    z = tmpN*(Pz3_d[p3,u3]-Pzref3)
                    GainSumN3 += tmpN
                    GainSumE3 += tmpE
                    GainSumPz3 += tmpPz
                    CenterE3 += e
                    CenterPz3 += z
                    AbsE3 += abs(e)
                    AbsPz3 += abs(z)
                    AbsRawPz3 += abs(tmpPz)
                end
                GainSumN4 = GainSumE4 = GainSumPz4 = 0.0
                CenterE4 = CenterPz4 = AbsE4 = AbsPz4 = AbsRawPz4 = 0.0
                for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
                    tmpN = Float64(corrected4[p4,u4,h4])/LossN
                    tmpE = tmpN*E4_d[p4]
                    tmpPz = tmpN*Pz4_d[p4,u4]
                    e = tmpN*(E4_d[p4]-Eref4)
                    z = tmpN*(Pz4_d[p4,u4]-Pzref4)
                    GainSumN4 += tmpN
                    GainSumE4 += tmpE
                    GainSumPz4 += tmpPz
                    CenterE4 += e
                    CenterPz4 += z
                    AbsE4 += abs(e)
                    AbsPz4 += abs(z)
                    AbsRawPz4 += abs(tmpPz)
                end

                if CorrType == 1
                    ErrorN3 = abs(GainSumN3-target[1])
                    ErrorN4 = abs(GainSumN4-target[2])

                    TolN3 = storage_rtol*(GainSumN3+abs(target[1]))
                    TolN4 = storage_rtol*(GainSumN4+abs(target[2]))

                    NumberOk = ErrorN3 <= TolN3 && ErrorN4 <= TolN4
                else
                    ErrorN = abs(GainSumN3+GainSumN4-1.0)
                    TolN = storage_rtol*(GainSumN3+GainSumN4+1.0)

                    NumberOk = ErrorN <= TolN
                end
                ErrorE = abs(CenterE3+CenterE4-target[n-1])
                ErrorPz = abs(CenterPz3+CenterPz4-OriginalTargetPz)

                TolE = max(MinTolE,storage_rtol*(AbsE3+AbsE4+abs(target[n-1])))
                TolPz = max(MinTolPz,storage_rtol*(AbsPz3+AbsPz4+abs(OriginalTargetPz)))

                EnergyOk = ErrorE <= TolE
                PzOk = !ConservePz || ErrorPz <= TolPz

                RawEnergyOk = abs(GainSumE3+GainSumE4-LossE/LossN) <= storage_rtol*(GainSumE3+GainSumE4+abs(LossE/LossN))
                RawPzOk = abs(GainSumPz3+GainSumPz4-LossPz/LossN) <= storage_rtol*(AbsRawPz3+AbsRawPz4+abs(LossPz/LossN))

                OtherOk = RawEnergyOk && (!ConservePz || RawPzOk) 

                ok = NumberOk && EnergyOk && PzOk && OtherOk

                if !ok && verbous_output
                    @warn "Storage correction failed p1=$p1,p2=$p2,u1=$u1,u2=$u2,h1=$h1,h2=$h2, pass=$pass"

                    @show ConservePz NumberOk
                    @show EnergyOk ErrorE TolE
                    @show PzOk ErrorPz TolPz
                    @show OtherOk
                end

                wrong = !ok
                break
            end

            if !wrong
                if !ConservePz
                    # Recover the raw momentum defect using centred moments and number residuals.
                    PzResidual = LossN*((CenterPz3+CenterPz4-OriginalTargetPz)+Pzref3*(GainSumN3-target[1])+Pzref4*(GainSumN4-target[2]))
                    num_energy_only += 1
                    energy_only_loss += LossN
                    energy_only_Pz_error += PzResidual
                    energy_only_abs_Pz_error += abs(PzResidual)
                    max_energy_only_Pz_error = max(max_energy_only_Pz_error,abs(PzResidual))
                end
                break
            end

        end # CorrectionAttempt loop

        if wrong
            num_wrong += 1
            if on_failure == :error
                @warn "No valid q=1 correction for p1=$p1,p2=$p2,u1=$u1,u2=$u2,h1=$h1,h2=$h2"
            end
            fill!(GainMatrix3Filtered,0f0)
            fill!(GainMatrix4Filtered,0f0)
            LossMatrix[u1,h1,u2,h2] = 0f0
            removed_loss += LossN
            continue
        end

        num_right += 1
        max_passes_used = max(max_passes_used,pass)
        if report
            ss = gg = gone = 0.0
            for h3 in axes(GainMatrix3,3), u3 in axes(GainMatrix3,2), p3 in axes(GainMatrix3,1)
                g = Float64(GainMatrix3Filtered[p3,u3,h3])/LossN
                g > 0.0 || continue
                x = Float64(corrected3[p3,u3,h3])/LossN
                f = x/g-1.0
                ss += g*f*f
                gg += g
                max_fractional_change = max(max_fractional_change,abs(f))
                if x == 0.0
                    gone += g
                    num_removed += 1
                end
            end
            for h4 in axes(GainMatrix4,3), u4 in axes(GainMatrix4,2), p4 in axes(GainMatrix4,1)
                g = Float64(GainMatrix4Filtered[p4,u4,h4])/LossN
                g > 0.0 || continue
                x = Float64(corrected4[p4,u4,h4])/LossN
                f = x/g-1.0
                ss += g*f*f
                gg += g
                max_fractional_change = max(max_fractional_change,abs(f))
                if x == 0.0
                    gone += g
                    num_removed += 1
                end
            end
            max_weighted_rms = max(max_weighted_rms,sqrt(ss/gg))
            max_removed_gain_fraction = max(max_removed_gain_fraction,gone/gg)
        end
        copyto!(GainMatrix3Filtered,corrected3)
        copyto!(GainMatrix4Filtered,corrected4)
    end
    return report ? (num_right=num_right,num_wrong=num_wrong,num_zero=num_zero,
        num_support=num_support,num_removed=num_removed,max_passes_used=max_passes_used,
        num_svd_fallbacks=num_svd_fallbacks,max_weighted_rms=max_weighted_rms,
        max_fractional_change=max_fractional_change,max_removed_gain_fraction=max_removed_gain_fraction,
        total_loss=total_loss,removed_loss=removed_loss,
        removed_loss_fraction=total_loss>0 ? removed_loss/total_loss : 0.0, num_energy_only=num_energy_only, energy_only_loss=energy_only_loss, energy_only_loss_fraction=total_loss>0 ? energy_only_loss/total_loss : 0.0, energy_only_Pz_error=energy_only_Pz_error, energy_only_abs_Pz_error=energy_only_abs_Pz_error, max_energy_only_Pz_error=max_energy_only_Pz_error) : nothing
end


###### LEGACY CODE BELOW, NOT USED ANYMORE BUT KEPT FOR REFERENCE ######

#=

"""
    GainCorrection(Parameters,GainMatrix3,GainMatrix4,LossMatrix1,LossMatrix2)

MC sampling introduces noise that can lead to poor number and energy conservation. `GainCorrection` provides a corrective step to ensure number and energy conservation to numerical precision. If there is no GainMatrix element then the value of the LossMatrix is applied to the same bin as the input state (if they are identical particles); if not identical particles if there is no GainMatrix element then the value of the LossMatrix is set to zero to ensure particle conservation (with good MC sampling this should rarely occur).
"""
function GainCorrection(Parameters::Tuple{String, String, String, String, Float64, Float64, Float64, Float64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64, Float64, Float64, String, Int64, String, Int64, String, Int64}, GainMatrix3::Array{Float64, 9}, GainMatrix4::Array{Float64, 9}, LossMatrix1::Array{Float64, 6}, LossMatrix2::Array{Float64, 6})

    
    #= Different possible combinations of identical and different particles that affect how to apply conservation corrections:

        1. n1=n3 != n2=n4 (1 and 3 identical, 2 and 4 identical)
            3 parameters needed:
                alpha: consv. num for 1 and 3
                beta: consv. num for 2 and 4
                gamma: consv. energy for all
            In this setup gain of n3 or n4 could be zero from MC, so have to be careful when applying correction    
        2. all other combinations:
            2 parameters needed:
                alpha: consv. num for all
                beta: consv. energy for all

    =#

    (name1,name2,name3,name4,m1,m2,m3,m4,p1_low,p1_up,p1_grid,p1_num,u1_grid,u1_num,h1_grid,h1_num,p2_low,p2_up,p2_grid,p2_num,u2_grid,u2_num,h2_grid,h2_num,p3_low,p3_up,p3_grid,p3_num,u3_grid,u3_num,h3_grid,h3_num,p4_low,p4_up,p4_grid,p4_num,u4_grid,u4_num,h4_grid,h4_num) = Parameters

    tol = sqrt(eps(Float64)) # tolerance for how low the gain terms can be compared to the loss terms, if less than this tolerance then the gain terms are set to zero and not included in the correction calculation.

    if (name1 == name3) && (name2 == name4) && (name1 != name2)
        CorrType = 1
    else
        CorrType = 2
    end

    CorrectedGainMatrix3 = similar(GainMatrix3)
    CorrectedGainMatrix4 = similar(GainMatrix4)
    CorrectedLossMatrix1 = similar(LossMatrix1)
    CorrectedLossMatrix2 = similar(LossMatrix2)
    fill!(CorrectedGainMatrix3,Float64(0))
    fill!(CorrectedGainMatrix4,Float64(0))
    CorrectedLossMatrix1 .= LossMatrix1
    CorrectedLossMatrix2 .= LossMatrix2

    # underflow and overflow bins are taken to have size 0 -> p1_r[1] and p1_r[end] -> 2*p1_r[end] respectively

    p1_r = bounds(p1_low,p1_up,p1_num,p1_grid);
    p1_d = deltaVector(p1_r);
    u1_r = bounds(-1.0,1.0,u1_num,u1_grid);
    u1_d = deltaVector(u1_r);

    p2_r = bounds(p2_low,p2_up,p2_num,p2_grid);
    p2_d = deltaVector(p2_r);
    u2_r = bounds(-1.0,1.0,u2_num,u2_grid);
    u2_d = deltaVector(u2_r);

    p3_r = bounds(p3_low,p3_up,p3_num,p3_grid);
    p3_r = [0.0 ; p3_r ; 2*p3_r[end]];
    p3_d = deltaVector(p3_r);
    u3_r = bounds(-1.0,1.0,u3_num,u3_grid);
    u3_d = deltaVector(u3_r);

    p4_r = bounds(p4_low,p4_up,p4_num,p4_grid);
    p4_r = [0.0 ; p4_r ; 2*p4_r[end]];
    p4_d = deltaVector(p4_r);
    u4_r = bounds(-1.0,1.0,u4_num,u4_grid);
    u4_d = deltaVector(u4_r);

    E1_Δ = deltaEVector(p1_r,m1);
    E1_d = E1_Δ ./ p1_d

    E2_Δ = deltaEVector(p2_r,m2);
    E2_d = E2_Δ ./ p2_d

    E3_Δ = deltaEVector(p3_r,m3);
    E3_d = E3_Δ ./ p3_d

    E4_Δ = deltaEVector(p4_r,m4);
    E4_d = E4_Δ ./ p4_d

    num_wrong = 0
    num_right = 0

    Threads.@threads for idx in CartesianIndices((axes(GainMatrix3,4),axes(GainMatrix3,5),axes(GainMatrix3,6),axes(GainMatrix3,7),axes(GainMatrix3,8),axes(GainMatrix3,9)))

        p1, u1, h1, p2, u2, h2 = Tuple(idx)

        println("Correcting p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2 on thread $(Threads.threadid())")

        GainMatrix3Filtered = zeros(size(GainMatrix3)[1:3])
        GainMatrix4Filtered = zeros(size(GainMatrix4)[1:3])

        GainMatrix3Filtered .= @view(GainMatrix3[:,:,:,p1,u1,h1,p2,u2,h2])
        GainMatrix4Filtered .= @view(GainMatrix4[:,:,:,p1,u1,h1,p2,u2,h2])
        
        LossSumN1 = LossMatrix1[p1,u1,h1,p2,u2,h2]
        LossSumN2 = LossMatrix2[p2,u2,h2,p1,u1,h1]
        if name1 != name2 # Indistinguishable_12==false so LossMatrix2 is non-zero
            LossSumE1 = LossMatrix1[p1,u1,h1,p2,u2,h2]*E1_d[p1]
            LossSumE2 = LossMatrix2[p2,u2,h2,p1,u1,h1]*E2_d[p2]
        else
            LossSumE1 = LossMatrix1[p1,u1,h1,p2,u2,h2]*(E1_d[p1]+E2_d[p2])/2
            LossSumE2 = 0.0#LossMatrix1[p1,u1,h1,p2,u2,h2]*(E1_d[p1]+E2_d[p2])/2
        end

        if LossSumN1 + LossSumN2 == 0e0
            # no loss term so no interaction at these incoming states

            num_right += 1

            continue
        end
        
        wrong = true
        nonzero_gain = true
        max_high_bins = 0
        Gain3False = false
        Gain4False = false

        alpha1 = 0.0
        alpha2 = 0.0
        beta = 0.0

        a1 = 0.0
        b1 = 0.0
        a2 = 0.0
        b2 = 0.0

        p1Big = false
        p2Big = false

        p3_offset = length(axes(GainMatrix3,1))
        p4_offset = length(axes(GainMatrix4,1))

        #=if E1_d[p1] > 1e0*E2_d[p2] && m1 > m2
            p1Big = true
        elseif E2_d[p2] > 1e0*E1_d[p1] && m2 > m1
            p2Big = true
        end=#

        cart_inds3 = CartesianIndices(@view(GainMatrix3[:,:,:,p1,u1,h1,p2,u2,h2]))[(1)]
        cart_inds4 = CartesianIndices(@view(GainMatrix4[:,:,:,p1,u1,h1,p2,u2,h2]))[(1)]

        while wrong && nonzero_gain

            GainSumN31 = zero(Float64)
            GainSumN32 = zero(Float64)
            GainSumN41 = zero(Float64)
            GainSumN42 = zero(Float64)
            GainSumE31 = zero(Float64)
            GainSumE32 = zero(Float64)
            GainSumE41 = zero(Float64)
            GainSumE42 = zero(Float64)
            
            # search approach is to first find the bin with the highest GainMatrix value 
            high_bins = 0
            searching = true
            p3_offset = length(axes(GainMatrix3,1))

            # Apply filters
            for u3 in axes(GainMatrix3,2), h3 in axes(GainMatrix3,3) 
                # fixes points that are break monotonically increasing regions
                fix_monotone_center_log!(@view(GainMatrix3Filtered[:,u3,h3])) 
            end
            
            high_inds3 = partialsortperm(reshape(E3_d .* GainMatrix3Filtered,((p3_num+2)*u3_num*h3_num)), 1:min(max_high_bins+1,size(GainMatrix3,1)); rev=true)
            cart_inds3 = CartesianIndices(GainMatrix3Filtered)[high_inds3]

            for p3 in axes(GainMatrix3,1), u3 in axes(GainMatrix3,2), h3 in axes(GainMatrix3,3) 
                #if GainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] > tol * LossSumN1 # DONT add tolerance as it cuts low gain terms at low energy that might be needed for Graph Laplacian structure
                    tmpN = GainMatrix3Filtered[p3,u3,h3]
                    tmpE = GainMatrix3Filtered[p3,u3,h3]*E3_d[p3]
                #else 
                #    continue
                #end
                if !p2Big && CartesianIndex(p3, u3, h3) in cart_inds3
                    GainSumN32 += tmpN
                    GainSumE32 += tmpE
                else
                    GainSumN31 += tmpN
                    GainSumE31 += tmpE
                end
            end

            # Apply filters
            for u4 in axes(GainMatrix4,2), h4 in axes(GainMatrix4,3) 
                # fixes points that are break monotonically increasing regions
                fix_monotone_center_log!(@view(GainMatrix4Filtered[:,u4,h4])) 
            end

            high_inds4 = partialsortperm(reshape(E4_d .* GainMatrix4Filtered,((p4_num+2)*u4_num*h4_num)), 1:min(max_high_bins+1,size(GainMatrix4,1)); rev=true)
            cart_inds4 = CartesianIndices(GainMatrix4Filtered)[high_inds4]

            for p4 in axes(GainMatrix4,1), u4 in axes(GainMatrix4,2), h4 in axes(GainMatrix4,3) 
                #if GainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] > tol * LossSumN2 # DONT add tolerance as it cuts low gain terms at low energy that might be needed for Graph Laplacian structure
                    tmpN = GainMatrix4Filtered[p4,u4,h4]
                    tmpE = GainMatrix4Filtered[p4,u4,h4]*E4_d[p4]
                #else
                #    continue
                #end
                if !p1Big && CartesianIndex(p4, u4, h4) in cart_inds4
                    GainSumN42 += tmpN
                    GainSumE42 += tmpE
                else
                    GainSumN41 += tmpN
                    GainSumE41 += tmpE
                end
            end

            if CorrType == 1 

                a1 = GainSumN31
                b1 = GainSumN32

                a2 = GainSumN41
                b2 = GainSumN42

                ac1 = GainSumE31
                c1 = ac1 != 0.0 ? GainSumE31/GainSumN31 : 0.0
                bd1 = GainSumE32
                d1 = bd1 != 0.0 ? GainSumE32/GainSumN32 : 0.0

                ac2 = GainSumE41
                c2 = ac2 != 0.0 ? GainSumE41/GainSumN41 : 0.0
                bd2 = GainSumE42
                d2 = bd2 != 0.0 ? GainSumE42/GainSumN42 : 0.0
                
                if (a1+b1 == 0e0 || (max_high_bins==0 && a1==0.0 && b1!=0.0))# There is not gain term produced by MC or only a single bin
                    #c1 = p2Big ? E3_d[p1] : E3_d[p1-1]
                    #d1 = p2Big ? E3_d[p1+1] : E3_d[p1]
                    # underflow bins adds 1 to value of p3 index compared to p1 index for same energy bin.
                    c1 = p2Big ? E3_d[p1+1] : E3_d[p1]
                    d1 = p2Big ? E3_d[p1+2] : E3_d[p1+1]
                    L = LossSumN1
                    LE = LossSumE1+LossSumE2
                    e2 = a2 + b2 - LossSumN2
                    #c2 = GainSumE41/GainSumN41

                    a1 = ((ac2-c2*e2)+(d1*L-LE))/(d1-c1)
                    b1 = L-a1
                    ac1 = a1*c1
                    bd1 = b1*d1

                    Gain3False = true
                end

                if (a2+b2 == 0e0 || (max_high_bins==0 && a2==0.0 && b2!=0.0))# There is not gain term produced by MC or only a single bin
                    #c2 = p1Big ? E4_d[p2] : E4_d[p2-1]
                    #d2 = p1Big ? E4_d[p2+1] : E4_d[p2]
                    # underflow bins adds 1 to value of p4 index compared to p2 index for same energy bin.
                    c2 = p1Big ? E4_d[p2+1] : E4_d[p2]
                    d2 = p1Big ? E4_d[p2+2] : E4_d[p2+1]
                    L = LossSumN2
                    LE = LossSumE2 + LossSumE1
                    e1 = a1 + b1 - LossSumN1
                    #c1 = GainSumE31/GainSumN31

                    a2 = ((ac1-c1*e1)+(d2*L-LE))/(d2-c2)
                    b2 = L-a2
                    ac2 = a2*c2
                    bd2 = b2*d2
                    Gain4False = true
                end

                e1 = a1 + b1 - LossSumN1
                e2 = a2 + b2 - LossSumN2
                f  = ac1 + bd1 + ac2 + bd2 - LossSumE1 - LossSumE2

                alpha1 = (b2*(d2-c2)*e1+b1*(d1*e1+c2*e2-f))/(a1*(b1*(c1-d1)+b2*(c2-d2))) + 1
                alpha2 = (b1*(d1-c1)*e2+b2*(d2*e2+c1*e1-f))/(a2*(b1*(c1-d1)+b2*(c2-d2))) + 1
                beta = (f-c1*e1-c2*e2)/(b1*(c1-d1)+b2*(c2-d2)) + 1

                if a1 <= 0e0 || a2 <= 0e0 || max_high_bins > max(size(GainMatrix3,1),size(GainMatrix4,1))# loop has not produced any corrected gain terms

                    nonzero_gain = false
                    #println("No valid correction for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2")
                    #println("a1: $a1, b1: $b1, ac1: $ac1, bd1: $bd1, e1: $e1, a2: $a2, b2: $b2, ac2: $ac2, bd2: $bd2, e2: $e2, f: $f, c1: $c1, d1: $d1, c2: $c2, d2: $d2")
                    #println("GainSumN31: $GainSumN31, GainSumN32: $GainSumN32, GainSumN41: $GainSumN41, GainSumN42: $GainSumN42, LossSumN1: $LossSumN1, LossSumN2: $LossSumN2")
                    #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins")
                    alpha1 = 0.0
                    alpha2 = 0.0
                    beta = 0.0
                    CorrectedLossMatrix1[p1,u1,h1,p2,u2,h2] = 0e0
                    CorrectedLossMatrix2[p2,u2,h2,p1,u1,h1] = 0e0

                    num_wrong += 1

                    continue

                end

                if isnan(alpha1) || isnan(alpha2) || isnan(beta)
                    println("NaN encountered for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2")
                    println("a1: $a1, b1: $b1, ac1: $ac1, bd1: $bd1, e1: $e1, a2: $a2, b2: $b2, ac2: $ac2, bd2: $bd2, e2: $e2, f: $f, c1: $c1, d1: $d1, c2: $c2, d2: $d2")
                    println("GainSumN31: $GainSumN31, GainSumN32: $GainSumN32, GainSumN41: $GainSumN41, GainSumN42: $GainSumN42")
                    #println("$(a+b-LossN), $(ac+bd-LossE)")
                    #println("LossE/LossN: $(LossE/LossN), bd/b: $(bd/b), ac/a: $(ac/a)")
                end

                if  alpha1 < 0e0 || alpha2 < 0e0 || beta < 0e0

                    #println("p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2")
                    #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")

                    max_high_bins += 1

                    continue # redo calculation
                else
                    #println("p1=$p1,p2=$p2")
                    #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")
                    #println("new gain1 = $(a1*alpha1+b1*beta), new gain2 = $(a2*alpha2+b2*beta), new gain = $((a1*alpha1+b1*beta)+(a2*alpha2+b2*beta)), Loss = $(LossSumN1+LossSumN2), err = $((a1*alpha1+b1*beta)+(a2*alpha2+b2*beta)- (LossSumN1+LossSumN2)), L1 = $LossSumN1, L2 = $LossSumN2")
                    wrong = false
                    num_right += 1
                end

            elseif CorrType == 2

                GainN1 = GainSumN31 + GainSumN41
                GainE1 = GainSumE31 + GainSumE41
                GainN2 = GainSumN32 + GainSumN42
                GainE2 = GainSumE32 + GainSumE42
                LossN = LossSumN1 + LossSumN2
                LossE = LossSumE1 + LossSumE2

                a = GainN1
                if a == 0e0 || max_high_bins > max(size(GainMatrix3,1),size(GainMatrix4,1))# loop has not produced any gain terms
                    nonzero_gain = false
                    println("No valid correction for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2")

                    alpha1 = 0.0
                    alpha2 = 0.0
                    beta = 0.0
                    CorrectedLossMatrix1[p1,u1,h1,p2,u2,h2] = 0e0
                    CorrectedLossMatrix2[p2,u2,h2,p1,u1,h1] = 0e0

                    num_wrong += 1
                    
                    continue
                end

                ac = GainE1
                c = GainE1/GainN1

                b = GainN2
                bd = GainE2
                d = GainE2/GainN2

                e = a+b-LossN
                f = ac+bd-LossE

                if isapprox(c,d)
                    # In this case deltaE is the approx the same for all bins involved, so energy is approx conserved if number is conserved so only one equation and one parameter needed which we take scales b
                    #alpha = -e/(a+b) + 1
                    #beta = alpha
                    beta = -e/b +1
                    alpha = 1.0
                else
                    alpha = (e*d-f)/(ac-a*d)+1
                    beta = (e*c-f)/(bd-b*c)+1
                end

                if isnan(alpha) || isnan(beta)
                    println("NaN encountered for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2")
                    println("a: $a, b: $b, ac: $ac, bd: $bd, e: $e, f: $f, c: $c, d: $d")
                    println("$(a+b-LossN), $(ac+bd-LossE)")
                    println("LossE/LossN: $(LossE/LossN), bd/b: $(bd/b), ac/a: $(ac/a)")
                end

                if alpha < 0e0 || beta < 0e0

                    #println("alpha: $alpha, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")

                    max_high_bins += 1

                    continue # redo calculation
                else
                    #println("p1=$p1,p2=$p2")
                    #println("alpha: $alpha, beta: $beta, max_high_bins: $max_high_bins, p3_offset: $p3_offset, p4_offset: $p4_offset")
                    wrong = false
                    num_right += 1
                    alpha1 = alpha
                    alpha2 = alpha
                end

            end # if CorrType



        end # while

        if Gain3False 
            # underflow bins adds 1 to value of p3 index compared to p1 index for same energy bin.
            CorrectedGainMatrix3[p1+1+1,u1,h1,p1,u1,h1,p2,u2,h2] = p2Big * b1 * beta
            CorrectedGainMatrix3[p1+1,u1,h1,p1,u1,h1,p2,u2,h2] = p2Big ? a1 * alpha1 : b1 * beta
            CorrectedGainMatrix3[p1-1+1,u1,h1,p1,u1,h1,p2,u2,h2] = !p2Big * a1 * alpha1  
        else
            for p3 in axes(GainMatrix3,1)
                for u3 in axes(GainMatrix3,2), h3 in axes(GainMatrix3,3) 
                    if CartesianIndex(p3, u3, h3) in cart_inds3 && !p2Big
                        #if GainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] > tol * LossSumN1
                            CorrectedGainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] = GainMatrix3Filtered[p3,u3,h3] * beta
                        #else
                        #    CorrectedGainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    else
                        #if GainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] > tol * LossSumN1
                            CorrectedGainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] = GainMatrix3Filtered[p3,u3,h3] * alpha1
                        #else
                        #    CorrectedGainMatrix3[p3,u3,h3,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    end
                end
            end
        end

        if Gain4False 
            # underflow bins adds 1 to value of p4 index compared to p2 index for same energy bin.
            CorrectedGainMatrix4[p2+1+1,u2,h2,p1,u1,h1,p2,u2,h2] = p1Big * b2 * beta
            CorrectedGainMatrix4[p2+1,u2,h2,p1,u1,h1,p2,u2,h2] = p1Big ? a2 * alpha2 : b2 * beta
            CorrectedGainMatrix4[p2-1+1,u2,h2,p1,u1,h1,p2,u2,h2] = !p1Big * a2 * alpha2
        else
            for p4 in axes(GainMatrix4,1)
                for u4 in axes(GainMatrix4,2), h4 in axes(GainMatrix4,3) 
                    if CartesianIndex(p4, u4, h4) in cart_inds4 && !p1Big
                        #if GainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] > tol * LossSumN2
                            CorrectedGainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] = GainMatrix4Filtered[p4,u4,h4] * beta
                        #else
                        #    CorrectedGainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    else
                        #if GainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] > tol * LossSumN2
                            CorrectedGainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] = GainMatrix4Filtered[p4,u4,h4] * alpha2
                        #else
                        #    CorrectedGainMatrix4[p4,u4,h4,p1,u1,h1,p2,u2,h2] = 0.0
                        #end
                    end
                end
            end
        end

        # check correction has worked for this bin

        num_check = sum( @view(CorrectedGainMatrix3[:,:,:,p1,u1,h1,p2,u2,h2])) + sum(@view(CorrectedGainMatrix4[:,:,:,p1,u1,h1,p2,u2,h2])) - CorrectedLossMatrix1[p1,u1,h1,p2,u2,h2] - CorrectedLossMatrix2[p2,u2,h2,p1,u1,h1]

        eng_check = sum(E3_d .* @view(CorrectedGainMatrix3[:,:,:,p1,u1,h1,p2,u2,h2])) + sum(E4_d .* @view(CorrectedGainMatrix4[:,:,:,p1,u1,h1,p2,u2,h2])) - E1_d[p1] * CorrectedLossMatrix1[p1,u1,h1,p2,u2,h2] - E2_d[p2] * CorrectedLossMatrix2[p2,u2,h2,p1,u1,h1]

        #=if !isapprox(num_check,0e0,atol=10sqrt(eps(Float64))) || !isapprox(eng_check,0e0,atol=10sqrt(eps(Float64)))
            println("Correction failed for p1=$p1,p2=$p2, u1=$u1, u2=$u2, h1=$h1, h2=$h2, Number check: $num_check, Energy check: $eng_check")
            #println("alpha1: $alpha1, alpha2: $alpha2, beta: $beta, max_high_bins: $max_high_bins")
            #println("a1: $a1, b1: $b1, ac1: $ac1, bd1: $bd1, e1: $e1, a2: $a2, b2: $b2, ac2: $ac2, bd2: $bd2, e2: $e2, f: $f, c1: $c1, d1: $d1, c2: $c2, d2: $d2")
        end=#

        #println("p1=$p1,p2=$p2,u1=$u1,u2=$u2,h1=$h1, h2=$h2")

        #println("$(sum(CorrectedGainMatrix3[:,:,:,p1,u1,h1,p2,u2,h2])) , $(sum(CorrectedGainMatrix4[:,:,:,p1,u1,h1,p2,u2,h2])) , $(CorrectedLossMatrix1[p1,u1,h1,p2,u2,h2]) , $(CorrectedLossMatrix2[p2,u2,h2,p1,u1,h1])")

    end
    println("Number of bins that couldn't be corrected = $num_wrong")
    println("Number of bins corrected = $num_right")

    return CorrectedGainMatrix3, CorrectedGainMatrix4, CorrectedLossMatrix1, CorrectedLossMatrix2

end


=#