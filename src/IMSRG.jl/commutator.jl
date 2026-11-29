"""
    OpCommutator!(X::Op,Y::Op,ret::Op,HFobj,Chan1b,Chan2bD,dictMono,d6j_lj,PandyaObj,to) where{Op <: Operator}

overwrite `ret` operator by the commutator ``[X,Y]``
"""
function OpCommutator!(X::Op,Y::Op,ret::Op,HFobj::HamiltonianNormalOrdered,Chan1b::chan1b,Chan2bD::chan2bD,dictMono,d6j_lj,PandyaObj::PandyaObject,to) where{Op <: Operator}
    Chan2b = Chan2bD.Chan2b
    if X.hermite[1] && Y.hermite[1]; ret.hermite[1]=false; ret.antihermite[1]=true
    elseif X.hermite[1] && Y.antihermite[1]; ret.hermite[1]=true;ret.antihermite[1]=false
    elseif X.antihermite[1] && Y.hermite[1]; ret.hermite[1]=true;ret.antihermite[1]=false;
    else ret.hermite[1] = false;end
    ## zero-body pieces
    if !ret.antihermite[1]
        comm110ss!(X,Y,ret,HFobj)
        comm220ss!(X,Y,ret,HFobj,Chan2b)
    end
    ## one-body pieces    
    @timeit to "comm111" comm111ss!(X,Y,ret)
    @timeit to "comm121" comm121ss!(X,Y,ret,HFobj,Chan1b,dictMono,PandyaObj)
    @timeit to "comm221" comm221ss!(X,Y,ret,HFobj,Chan1b,Chan2bD,PandyaObj,to)

    ## two-body pieces
    @timeit to "comm122" comm122ss!(X,Y,ret,Chan2b,PandyaObj,to)
    @timeit to "comm222pphh" comm222_pphh_ss!(X,Y,ret,HFobj,Chan2bD,PandyaObj,to)
    @timeit to "comm222ph" comm222ph_ss!(X,Y,ret,HFobj,Chan2bD,d6j_lj,PandyaObj,to)
    return nothing
end


"""
    Bernoulli_number(k::Int64)::Float64

Return the k-th Bernoulli number. Some special cases are listed below 
- B(0) = 1
- B(1) = -1/2. In some literature, B(1) = 1/2.
- B(2) = 1/6
- B(2n+1) = 0 (for n >=1)

For others, see the references [A000367](https://oeis.org/A000367) and [A002445](https://oeis.org/A002445).
"""
function Bernoulli_number(k::Int64)::Float64
    @assert k >=0 "Domain error on Bernoulli_number(k) k<0"
    if k == 0; return 1.0; end
    if k == 1; return -1/2; end
    if k >= 3 && k%2 == 1; return 0.0; end
    if k > 35
        @warn "Domein error for Bernoulli_number(k=$k). It returs 0, inaccurate for even input"
    end

	nume = (1, -1, 1, -1, 5, -691, 7, -3617, 43867, -174611, 854513, -236364091, 8553103, -23749461029, 8615841276005, -7709321041217, 2577687858367, -26315271553053477373, 2929993913841559, -261082718496449122051)
    deno = (6, 30, 42, 30, 66, 2730, 6, 510, 798, 330, 138, 2730, 6, 870, 14322, 510, 6, 1919190, 6, 13530, 1806, 690, 282, 46410, 66, 1590, 798, 870, 354, 56786730, 6, 510, 64722, 30, 4686, 140100870, 6, 30, 3318, 230010, 498, 3404310, 6, 61410, 272118, 1410, 6, 4501770, 6, 33330, 4326, 1590, 642, 209191710, 1518, 1671270, 42)
    n = div(k,2)
    return Float64(nume[n]/deno[n]) 
end

const berfac = [Float64(Bernoulli_number(k)/factorial(big(k))) for k = collect(1:35)]


"""
    BCH_Product(X::Op,Y::Op,Z::Op,tmpOp::Op,Nested::Op,ncomm::Vector{Int64},norms::Vector{Float64},Chan1b::chan1b,Chan2bD::chan2bD,HFobj::HamiltonianNormalOrdered,dictMono,d6j_lj,PandyaObj::PandyaObject,to;tol=1.e-4) where Op <:Operator

returns ``Z``  to satisfy: ``e^Z = e^X e^Y``.

``Z`` is calculated with Baker–Campbell–Hausdorff (BCH) formula:
``Z = X + Y + \\sum^{\\infty}_{k=1} ad^{(k)}_\\Omega(\\eta)``
``Z = X + Y + 1/2[X, Y]  + 1/12 [X,[X,Y]] + 1/12 [Y,[Y,X]] -1/24 [Y,[X,[X,Y]]] -1/720 [Y,[Y,[Y,[Y,X]]]] -1/720 [X,[X,[X,[X,Y]]]] +...``

For IMSRG flow of ``H(s)``, ``X=\\eta(s) ds``, ``Y=\\Omega(s)``, and ``Z=\\Omega(s+ds)``
"""
function BCH_Product(X::Op,Y::Op,Z::Op,tmpOp::Op,Nested::Op,ncomm::Vector{Int64},norms::Vector{Float64},Chan1b::chan1b,Chan2bD::chan2bD,HFobj::HamiltonianNormalOrdered,
                     dictMono,d6j_lj,PandyaObj::PandyaObject,to;tol=1.e-4,verbose=false) where Op <:Operator
    Nested.hermite[1] = true; Nested.antihermite[1]=false    
    Chan2b = Chan2bD.Chan2b
    p_sps = HFobj.modelspace.p_sps; n_sps = HFobj.modelspace.n_sps
    ## clear old history
    aOp!(tmpOp,0.0); aOp!(Nested,0.0)
    ## comm0 term: X+Y -> Z
    Ncomm = 0
    aOp1_p_bOp2_Op3!(X,Y,Z,1.0,1.0,0.0)
    ## comm1 term: 1/2[X,Y] * 2
    ## norm check to determine whther to go further or not
    Ncomm +=1
    @timeit to "comm." OpCommutator!(Y,X,Nested,HFobj,Chan1b,Chan2bD,dictMono,d6j_lj,PandyaObj,to)
    nx  = getNorm(X,p_sps,n_sps,Chan2b)
    sqrt(getNorm1b(X.onebody,p_sps,n_sps)^2 + getNorm2b(X.twobody,Chan2b)^2)
    norm1b = getNorm1b(Nested.onebody,p_sps,n_sps)
    norm2b = getNorm2b(Nested.twobody,Chan2b)
    nxy = sqrt(norm1b^2+norm2b^2)

    if nxy *nx > tol
        Ncomm += 1
        aOp!(tmpOp,0.0)
        @timeit to "comm." OpCommutator!(Nested,X,tmpOp,HFobj,Chan1b,Chan2bD,dictMono,d6j_lj,PandyaObj,to)
        aOp1_p_bOp2!(tmpOp,Z,1.0/12.0,1.0)
    end
    k=1
    while getNorm(Nested,p_sps,n_sps,Chan2b) > tol
        if k<=2 || k % 2 == 0
            aOp1_p_bOp2!(Nested,Z,berfac[k],1.0)
        end
        aOp!(tmpOp,0.0)
        @timeit to "comm." OpCommutator!(Y,Nested,tmpOp,HFobj,Chan1b,Chan2bD,dictMono,d6j_lj,PandyaObj,to)
        aOp1_p_bOp2!(tmpOp,Nested,1.0,0.0)
        Ncomm += 1
        k +=1
        if k > 35
            @warn "warning! iteration exceeds 35 in BCH_Product. results may be inaccurate..."
            break
        end
    end
    # if verbose
    #     println("$Ncomm times commuatator is needed in BCH_Product w/ tol = $tol ")
    # end
    ### update norms for Omega(s+1)
    ncomm[1] += Ncomm
    norms[1] = getNorm1b(Z.onebody,p_sps,n_sps)
    norms[2] = getNorm2b(Z.twobody,Chan2b)
    return nothing
end

"""
    BCH_Transform(Omega,O0,Os,tOp,Nested,ncomm,norms,Chan1b,Chan2bD,HFobj,dictMono,d6j_lj,PandyaObj,to;tol=1.e-9,maxit=50,verbose=false)

Update ``Os`` via ``e^ABe^{-A} =B+[A,B]+1/2![A,[A,B]]+1/3![A,[A,[A,B]]]+...``
Note that ``Os,tOp,Nested`` are set zero.
- `Omega`: ``\\Omega(s+ds)``
- `O0`: ``O(s=0)``
- `Os`: ``O(s+ds)``
"""
function BCH_Transform(Omega::Op,O0::Op,Os::Op,tOp::Op,Nested::Op,ncomm,norms,Chan1b::chan1b,Chan2bD::chan2bD,HFobj::HamiltonianNormalOrdered,
                       dictMono,d6j_lj,PandyaObj::PandyaObject,to;tol=1.e-9,maxit=100,verbose=false) where Op<:Operator
    if Omega.hermite[1] && O0.hermite[1]
        tOp.hermite[1]=false; tOp.antihermite[1]=true
    elseif Omega.hermite[1] && O0.antihermite[1]
        tOp.hermite[1]=true;  tOp.antihermite[1]=false
    elseif Omega.antihermite[1] && O0.hermite[1]
        tOp.hermite[1]=true;  tOp.antihermite[1]=false
    else
        tOp.hermite[1] = false
    end
    Nested.hermite[1] = tOp.hermite[1]; Nested.antihermite[1] = tOp.antihermite[1]
    MS = HFobj.modelspace; p_sps = MS.p_sps; n_sps = MS.n_sps
    Chan2b = Chan2bD.Chan2b

    aOp!(Os,0.0); aOp!(tOp,0.0); aOp!(Nested,0.0)
    aOp1_p_bOp2!(O0,Nested,1.0,0.0) # O0 -> Nested (B)
    aOp1_p_bOp2!(Nested,Os,1.0,0.0) # Os = O0　(first term)

    nx = getNorm(O0,p_sps,n_sps,Chan2b)
    ny = getNorm(Omega,p_sps,n_sps,Chan2b)
    epsilon = nx * exp(-2*ny) * tol / (2*ny)
    factor_kth = 1.0

    epsilon = tol
    for iter=1:maxit
        aOp!(tOp,0.0)
        factor_kth /= iter
        @timeit to "comm." OpCommutator!(Omega,Nested,tOp,HFobj,Chan1b,Chan2bD,dictMono,d6j_lj,PandyaObj,to)
        ncomm[1] += 1
        aOp1_p_bOp2!(tOp,Nested,1.0,0.0)
        aOp1_p_bOp2!(Nested,Os,factor_kth,1.0)
        epsilon *= iter+1
        normNest = getNorm(Nested,p_sps,n_sps,Chan2b)
        if verbose
            println("iter $iter E $(Os.zerobody[1])")
        end
        if normNest < epsilon;
            #if verbose;println("BCHTrans converged at iter $iter under epsilon $epsilon");end
            break
        end
        if iter == maxit
            println("BCH transform didn't converge after $iter iteration")
        end
    end
    return nothing
end

function comm110ss!(X::Op,Y::Op,ret::Op,HFobj::HamiltonianNormalOrdered) where {Op<:Operator}
    if X.hermite[1] && Y.hermite[1]; return nothing;end
    if X.antihermite[1] && Y.antihermite[1]; return nothing;end
    Z0 = ret.zerobody; x1bs = X.onebody; y1bs = Y.onebody
    sps = HFobj.modelspace.sps; holes = HFobj.modelspace.holes
    for pn = 1:2
        x1b = x1bs[pn]; y1b = y1bs[pn]
        xyyx = x1b*y1b - y1b*x1b
        for hole in holes[pn]
            ja = sps[hole].j
            hidx = div(hole,2) + hole%2
            Z0[1] += (ja+1) * sps[hole].occ[1] * xyyx[hidx,hidx]
        end
    end
    return nothing
end

"""
    comm220ss!(X::Op,Y::Op,Z::Op,HFobj::HamiltonianNormalOrdered,Chan2b::Vector{chan2b}) where Op<:Operator

``[X_2,Y_2]_0 = 2 \\sum_{J}(2J+1) \\mathrm{Tr}(X_{hh'pp'}  Y_{pp'hh'}) ``
"""
function comm220ss!(X::Op,Y::Op,Z::Op,HFobj::HamiltonianNormalOrdered,Chan2b::Vector{chan2b}) where Op<:Operator
    sps = HFobj.modelspace.sps
    x2bs = X.twobody; y2bs = Y.twobody
    for ch in eachindex(x2bs)
        x2b = x2bs[ch]; y2b = y2bs[ch]; tbc = Chan2b[ch]
        J = tbc.J; kets = tbc.kets
        NJ = 2*J+1
        zsum = 0.0
        for ib in eachindex(kets)
            a,b = kets[ib]
            na = sps[a].occ[1]; nb = sps[b].occ[1]
            if na * nb == 0.0; continue;end
            for ik in eachindex(kets)
                c,d = kets[ik]
                nc = sps[c].occ[1]; nd = sps[d].occ[1]
                zsum += (x2b[ib,ik]*y2b[ik,ib]-y2b[ib,ik]*x2b[ik,ib])*na*nb *(1-nc)*(1-nd)
            end
        end
        Z.zerobody[1] += NJ * zsum
    end
    return nothing
end

"""
    comm111ss!(X,Y,ret;inifac=1.0)

returns ``[X_1,Y_1]``
"""
function comm111ss!(X::Op,Y::Op,ret::Op;inifac=1.0) where Op<:Operator
    m1bs = ret.onebody; x1bs = X.onebody; y1bs = Y.onebody
    for pn = 1:2
        m1b = m1bs[pn]; x1b = x1bs[pn]; y1b = y1bs[pn]
        BLAS.gemm!('N','N',1.0,x1b,y1b,inifac,m1b)
        BLAS.gemm!('N','N',-1.0,y1b,x1b,1.0,m1b)
    end
    return nothing
end

"""
    comm121ss!(X,Y,ret,HFobj,Chan1b,Chan2b,dictMono,PandyaObj)

returns ``[X_1,Y_2] - [Y_1,X_2]``, whose elements are given as

`` [X_1,Y_2]_{ij} = \\frac{1}{2j_i+1}\\sum_{ab} (n_a \\bar{n}_b) \\sum_{J} (2J+1) (X_{ab} Y^J_{biaj} - X_{ba} Y^J_{aibj}) ``
"""
function comm121ss!(X::Op,Y::Op,ret::Op,HFobj::HamiltonianNormalOrdered,Chan1b::chan1b,dictMono,PandyaObj::PandyaObject) where Op <:Operator
    x1bs = X.onebody; y1bs = Y.onebody; m1bs = ret.onebody
    x2bs = X.twobody; y2bs = Y.twobody; hZ = ifelse(ret.hermite[1],1.0,-1.0)
    sps = HFobj.modelspace.sps
    keys6j = PandyaObj.keys6j
    dim1b = size(x1bs[1])[1]
    for pn = 1:2
        y1b = y1bs[pn]; m1b = m1bs[pn]
        chan1bs = Chan1b.chs1b[pn]
        imin = ifelse(pn==1,1,2)
        imax = ifelse(pn==1,2*dim1b-1,2*dim1b)
        for i = imin:2:imax
            tkey = keys6j[threadid()]
            tkey = @view tkey[1:4]
            idx_i = div(i,2) + i%2
            jdeno = 1.0/(sps[i].j+1.0)
            js = chan1bs[i]
            for j in js
                idx_j = div(j,2) + j%2
                x1y2 = y1x2 = 0.0
                for pn_ab = 1:2
                    Tz = 0
                    if pn == pn_ab ==1; Tz = -2;end
                    if pn == pn_ab ==2; Tz =  2;end
                    x1b = x1bs[pn_ab]; y1b = y1bs[pn_ab]
                    targetDict = dictMono[2+div(Tz,2)]
                    chan1bs_ab = Chan1b.chs1b[pn_ab]
                    amin = ifelse(pn_ab==1,1,2)
                    amax = ifelse(pn_ab==1,2*dim1b-1,2*dim1b)
                    for a = amin:2:amax
                        oa = sps[a]; na = oa.occ[1]; idx_a = div(a,2)+a%2
                        nonzero_bs = chan1bs_ab[a]
                        for b in nonzero_bs
                            ob = sps[b]; nb = ob.occ[1]; idx_b = div(b,2)+b%2
                            #if na + nb != 1; continue;end
                            if (na * nb != 0.0 || na + nb == 0.0); continue;end # for fractional
                            nab = na * (1-nb)
                            if !(x1b[idx_a,idx_b] ==0.0 && x1b[idx_b,idx_a] ==0.0)
                                x1y2 += jdeno * nab* single_121(a,b,i,j,x1b,y2bs,sps,tkey,targetDict)
                            end
                            if !(y1b[idx_a,idx_b] ==0.0 && y1b[idx_b,idx_a] ==0.0)
                                y1x2 += jdeno * nab* single_121(a,b,i,j,y1b,x2bs,sps,tkey,targetDict)
                            end
                        end
                    end
                end
                m1b[idx_i,idx_j] += x1y2 -y1x2
                if idx_i != idx_j; m1b[idx_j,idx_i] = hZ * m1b[idx_i,idx_j];end
            end
        end
    end
    return nothing
end


"""
    single_121(a,b,i,j,o1b,o2bs,sps,key,targetDict;verbose=false)

Function to calculate 121part ``[X_1,Y_2]-[Y_1,X_2]`` for given `i`,`j` and `a`,`b`.

``\\sum_{J} [J]^2 (o_{1,ab}o_{2,biaj} - o_{1,ba}o_{2,aibj})``
"""
function single_121(a,b,i,j,o1b,o2bs,sps,key,targetDict;verbose=false)
    key1 = @view key[1:2]; key2 = @view key[3:4]
    idx_a = div(a,2) + a%2; idx_b = div(b,2) + b%2
    ja = sps[a].j; jb = sps[b].j; ji = sps[i].j; jj = sps[j].j
    ## ajbi term
    r_ajbi = 0.0
    flip_aj = flip_bi = false
    fac_aj = fac_bi = 1.0
    key1[1] = a; key1[2] = j
    if a==j; fac_aj *= sqrt(2.0);end
    if a > j; flip_aj = true;key1[1]=j;key1[2]=a;end
    key2[1] = b; key2[2] = i
    if b==i; fac_bi *= sqrt(2.0);end
    if b > i; flip_bi = true;key2[1]=i;key2[2]=b;end
    fac = fac_aj * fac_bi
    for tmp_ket in targetDict[key1].vals
        ch,i_aj,J = tmp_ket
        o2b = o2bs[ch]; NJ = (2*J+1)
        phase_aj = ifelse(flip_aj, (-1)^(div(ja+jj,2)+J+1), 1)
        for tmp_bra in targetDict[key2].vals
            ch_bra,i_bi,Jbra = tmp_bra
            if ch_bra != ch;continue;end
            phase_bi = ifelse(flip_bi, (-1)^(div(jb+ji,2)+Jbra+1),1)
            tmp = fac * NJ * phase_aj * phase_bi * o1b[idx_a,idx_b] *o2b[i_bi,i_aj]
            r_ajbi += tmp
        end
    end
    ## aibj term
    r_aibj = 0.0
    flip_ai = flip_bj = false
    fac_ai = fac_bj = 1.0
    key1[1] = a; key1[2] = i
    if a==i; fac_ai *= sqrt(2.0);end
    if a>i; flip_ai = true;key1[1]=i;key1[2]=a;end
    key2[1] = b; key2[2] = j
    if b==j; fac_bj *= sqrt(2.0);end
    if b >j; flip_bj = true;key2[1]=j;key2[2]=b;end
    fac = fac_ai * fac_bj
    for tmp_ket in targetDict[key1].vals
        ch,i_ai,J = tmp_ket
        o2b = o2bs[ch]; NJ = (2*J+1)
        phase_ai = ifelse(flip_ai, (-1)^(div(ja+ji,2)+J+1), 1)
        for tmp_bra in targetDict[key2].vals
            ch_bra,i_bj,Jbra = tmp_bra
            if ch_bra != ch;continue;end
            phase_bj = ifelse(flip_bj, (-1)^(div(jb+jj,2)+Jbra+1),1)
            r_aibj += fac * NJ * phase_ai * phase_bj * o1b[idx_b,idx_a] *o2b[i_ai,i_bj]
        end
    end
    return r_ajbi - r_aibj
end

function mul_dvec_mat!(dim,B,A,C)
    @inbounds @simd for j = 1:dim
        dest = @view C[:,j]
        Avec = @view A[:,j]
        dest .= B .* Avec
    end
    return nothing
end

"""
    comm221ss!(X::Op,Y::Op,ret::Op,HFobj::HamiltonianNormalOrdered,Chan1b::chan1b,Chan2bD::chan2bD,PandyaObj::PandyaObject) where Op<:Operator

returns ``[X_2,Y_2]_1 - [Y_2,X_2]_1``, whose elements are given as

``[X_2,Y_2]_{ij} = 1/(2[j_i]) \\sum_{abc}\\sum_{J}[J](n'_an'_bn_c-n_an_bn'_c)(X_{2,ciab}Y_{2,abcj}-Y_{2,ciab}X_{2,abcj})``
"""
function comm221ss!(X::Op,Y::Op,ret::Op,HFobj::HamiltonianNormalOrdered,Chan1b::chan1b,Chan2bD::chan2bD,PandyaObj::PandyaObject,to) where Op<:Operator
    # Only the elements XY[(c,i),(c,j)] of the channel products enter, so each orbit c
    # needs the rows and columns of the kets that contain it. The weight n_a n_b is
    # needed when c is not full and (1-n_a)(1-n_b) only when c is occupied.
    Chan2b = Chan2bD.Chan2b
    vecs_nab = PandyaObj.vecs_nab
    vecs_nab_bar = PandyaObj.vecs_nab_bar
    tMats = PandyaObj.tMat
    hZ = ifelse(ret.hermite[1],1.0,-1.0)
    x2bs = X.twobody; y2bs = Y.twobody; m1bs = ret.onebody
    sps = HFobj.modelspace.sps
    dim1b = size(m1bs[1])[1]
    norb = length(sps)
    nch = length(Chan2b)
    if length(PandyaObj.copy_1bmat) != 2nch
        resize!(PandyaObj.copy_1bmat,2nch)
        for i in 1:2nch;PandyaObj.copy_1bmat[i]=zeros(dim1b,dim1b);end
    end
    for M in PandyaObj.copy_1bmat;fill!(M,0.);end
    _foreach_imsrg_channel(Chan2b) do ch, slot
        @inbounds begin
            tbc = Chan2b[ch]; nket = tbc.nkets
            if nket == 0; return;end
            J = tbc.J; tkets = tbc.kets
            x2 = x2bs[ch]; y2 = y2bs[ch]
            NJ = 2.0*J+1.0
            # kets containing each orbit: positions start[c]:start[c+1]-1 of members
            start = zeros(Int,norb+1)
            for (a,b) in tkets; start[a+1]+=1; a!=b && (start[b+1]+=1); end
            start[1]=1; for c in 1:norb; start[c+1]+=start[c]; end
            members = Vector{Int}(undef,start[end]-1); fillpos = copy(start)
            for (k,(a,b)) in enumerate(tkets)
                members[fillpos[a]]=k; fillpos[a]+=1
                a!=b && (members[fillpos[b]]=k; fillpos[b]+=1)
            end
            hole = [k for k in 1:nket if !iszero(vecs_nab[ch][k])]
            part = [k for k in 1:nket if !iszero(vecs_nab_bar[ch][k])]
            buf = vec(tMats[slot])
            for c = 1:norb
                S = view(members,start[c]:start[c+1]-1); m = length(S)
                m == 0 && continue
                oc = sps[c]; jc = oc.j; nc = oc.occ[1]; nbar_c = 1-nc
                # B = nbar_c*X[S,:]*diag(nab)*Y[:,S] + nc*X[S,:]*diag(nab_bar)*Y[:,S]
                B = reshape(view(buf,1:m*m),m,m); fill!(B,0.0)
                off = m*m
                for (w,act,f) in ((vecs_nab[ch],hole,nbar_c),(vecs_nab_bar[ch],part,nc))
                    (iszero(f) || isempty(act)) && continue
                    na = length(act)
                    L = reshape(view(buf,off+1:off+m*na),m,na)
                    R = reshape(view(buf,off+m*na+1:off+2*m*na),na,m)
                    for (t,a) in enumerate(act), (p,k) in enumerate(S)
                        L[p,t] = x2[k,a]
                    end
                    for (p,k) in enumerate(S), (t,a) in enumerate(act)
                        R[t,p] = f*w[a]*y2[a,k]
                    end
                    BLAS.gemm!('N','N',1.0,L,R,1.0,B)
                end
                for p in 1:m
                    kp = S[p]; a,b = tkets[kp]; i = ifelse(a==c,b,a)
                    oi = sps[i]; ji = oi.j
                    pn_ij = 2 - i%2; idx_i = div(i,2)+i%2
                    tmat = PandyaObj.copy_1bmat[(pn_ij-1)*nch+ch]
                    jdeno = 1.0/(ji+1)
                    sqfac_ci = ifelse(c==i,sqrt(2.0),1.0)
                    phase_ci = ifelse(c>i,ifelse((div(ji+jc,2)+J+1)%2==1,-1.0,1.0),1.0)
                    for q in 1:m
                        kq = S[q]; a2,b2 = tkets[kq]; j = ifelse(a2==c,b2,a2)
                        oj = sps[j]
                        (j>=i && oj.l==oi.l && oj.j==ji && oj.tz==oi.tz) || continue
                        idx_j = div(j,2)+j%2
                        sqfac_cj = ifelse(c==j,sqrt(2.0),1.0)
                        phase_cj = ifelse(c>j,ifelse((div(oj.j+jc,2)+J+1)%2==1,-1.0,1.0),1.0)
                        v = B[p,q] + hZ*B[q,p]
                        tmat[idx_i,idx_j] += phase_ci * phase_cj * NJ * sqfac_ci*sqfac_cj * jdeno * v
                        if idx_i != idx_j; tmat[idx_j,idx_i] = hZ * tmat[idx_i,idx_j];end
                    end
                end
            end
        end
    end
    for i = 1:2*nch
        pn_ij = ifelse(i<=nch,1,2)
        t1b = m1bs[pn_ij]
        axpy!(1.0,PandyaObj.copy_1bmat[i],t1b)
    end
    return nothing
end

# Each worker owns its scratch slot even if its task migrates to another
# thread. Dispatch large channels first, then take the next available one;
# contiguous channel ranges can differ greatly in dense-matrix work.
function _foreach_imsrg_channel(f::F, channels) where F
    order = sortperm(channels; by=ch -> ch.nkets, rev=true)
    nworkers = min(Threads.nthreads(:default), length(order))
    if nworkers <= 1
        for ch in order
            f(ch, 1)
        end
        return nothing
    end
    next = Threads.Atomic{Int}(1)
    @sync for slot in 1:nworkers
        Threads.@spawn begin
            while true
                i = Threads.atomic_add!(next, 1)
                i > length(order) && break
                f(order[i], slot)
            end
        end
    end
    return nothing
end

# f(task, slot) over 1:ntasks with dynamic assignment; slot indexes per-worker scratch.
function _foreach_imsrg_task(f::F, ntasks) where F
    nworkers = min(Threads.nthreads(:default), ntasks)
    if nworkers <= 1
        for t in 1:ntasks
            f(t, 1)
        end
        return nothing
    end
    next = Threads.Atomic{Int}(1)
    @sync for slot in 1:nworkers
        Threads.@spawn begin
            while true
                t = Threads.atomic_add!(next, 1)
                t > ntasks && break
                f(t, slot)
            end
        end
    end
    return nothing
end

function comm222ph_ss!(X::Op,Y::Op,ret::Op,HFobj::HamiltonianNormalOrdered,Chan2bD::chan2bD,d6j_lj,PandyaObj::PandyaObject,to) where Op<:Operator
    hy = ifelse(Y.hermite[1],1.0,-1.0)
    hz = ifelse(ret.hermite[1],1.0,-1.0)
    MS = HFobj.modelspace; sps = MS.sps
    numbers = PandyaObj.numbers
    Chan2b_Pandya = PandyaObj.Chan2b
    phkets = PandyaObj.phkets
    PhaseMats = PandyaObj.PhaseMats
    Zbars = PandyaObj.Zbars; XYbars = PandyaObj.XYbars
    @timeit to "Pandya loop" _foreach_imsrg_channel(Chan2b_Pandya) do ich, slot
        @inbounds begin
            ch_cc,nKets_cc,nhh,nph = numbers[ich]
            nph_kets = nhh + nph
            if nKets_cc * nph_kets == 0; return; end
            tbc_cc = Chan2b_Pandya[ich]
            Zbar = Zbars[ich] #; Zbar .= 0.0
        
            Xbar_ph = @view XYbars[slot][1][1:nKets_cc,1:2*nph_kets]
            Ybar_ph = @view XYbars[slot][2][1:2*nph_kets,1:nKets_cc]
            Xbar_ph .= 0.0; Ybar_ph .= 0.0
        
            if isempty(PandyaObj.forward_plans)
                DoPandyaTransformation(X, Xbar_ph, tbc_cc, Chan2bD, HFobj, nph_kets, d6j_lj, to, "T")
                DoPandyaTransformation(Y, Ybar_ph, tbc_cc, Chan2bD, HFobj, nph_kets, d6j_lj, to, "N")
            else
                apply_forward_pandya!(X,Y,Xbar_ph,Ybar_ph,PandyaObj.forward_plans[ich])
            end

            phase = PhaseMats[ich]
            Zleft  = @view Zbar[:,1:nKets_cc]
            Zright = @view Zbar[:,nKets_cc+1:2*nKets_cc]
            tmpMat = PandyaObj.tMat[slot]
            if phase isa AbstractVector
                calcZbar!(Xbar_ph,Ybar_ph,phase,phkets[ich],tmpMat,hy,nph_kets,nKets_cc,Zleft,Zright,hz)
            else
                # Compatibility with utilities constructed with dense phases.
                fill!(phase,1.0)
                for (i,(a,b)) in enumerate(tbc_cc.kets)
                    iseven(div(sps[a].j+sps[b].j,2)) || continue
                    view(phase,i,:) .*= -1.0
                    view(phase,:,i) .*= -1.0
                end
                calcZbar!(Xbar_ph,Ybar_ph,phase,view(phase,phkets[ich],:),tmpMat,hy,nph_kets,nKets_cc,Zleft,Zright,hz)
            end
        end
    end
    @timeit to "AddInv" AddInvPandya!(Zbars,ret,Chan2bD,d6j_lj,PandyaObj,sps,to)
    return nothing
end

"""
Function to store `d6j_lj` needed in IMSRGflow.
Note that the manipulations in this function are meaningless.
"""
function def_d6j_lj_by_run!(X::Op,Y::Op,HFobj::HamiltonianNormalOrdered,Chan2bD::chan2bD,d6j_lj,PandyaObj::PandyaObject,to) where Op<:Operator
    MS = HFobj.modelspace; sps = MS.sps
    numbers = PandyaObj.numbers
    Chan2b_Pandya = PandyaObj.Chan2b
    XYbars = PandyaObj.XYbars
    for ich in eachindex(Chan2b_Pandya)
        ch_cc,nKets_cc,nhh,nph = numbers[ich]
        nph_kets = nhh + nph
        if nKets_cc * nph_kets == 0; continue; end
        tbc_cc = Chan2b_Pandya[ich]
        Xbar_ph = @view XYbars[1][1][1:nKets_cc,1:2*nph_kets]
        Ybar_ph = @view XYbars[1][2][1:2*nph_kets,1:nKets_cc]        
        DoPandyaTransformation(X, Xbar_ph, tbc_cc, Chan2bD, HFobj, nph_kets, d6j_lj, to, "T";def_mode=true)
        DoPandyaTransformation(Y, Ybar_ph, tbc_cc, Chan2bD, HFobj, nph_kets, d6j_lj, to, "N";def_mode=true)
    end
    Chan2b =Chan2bD.Chan2b
    numbers_addinv = PandyaObj.numbers_addinv
    for ich in eachindex(numbers_addinv)
        ch = numbers_addinv[ich][1]
        tbc = Chan2b[ch];  nKets = tbc.nkets
        if nKets == 0;continue;end
        tkets = tbc.kets; J = tbc.J
        for ibra in eachindex(tkets)
            i,j = tkets[ibra]
            ji = sps[i].j; jj = sps[j].j
            for iket = ibra:nKets
                k,l = tkets[iket]
                jk = sps[k].j; jl = sps[l].j
                Jpmin = max( abs(div(ji-jl,2)), abs(div(jj-jk,2)))
                Jpmax = min( div(ji+jl,2), div(jj+jk,2))
                for Jpr = Jpmin:Jpmax
                    call_d6j_defbyrun(ji,jj,J*2,jk,jl,Jpr*2,d6j_lj;def_mode=true)
                end
                Jpmin = max( abs(div(ji-jk,2)), abs(div(jj-jl,2)))
                Jpmax = min( div(ji+jk,2), div(jj+jl,2))
                for Jpr = Jpmin:Jpmax
                    call_d6j_defbyrun(ji,jj,J*2,jl,jk,Jpr*2,d6j_lj;def_mode=true)
                end
            end
        end
    end
    if isempty(PandyaObj.inverse_plan)
        @timeit to "inverse Pandya plan" push!(PandyaObj.inverse_plan,
            prep_inverse_pandya(Chan2bD,d6j_lj,PandyaObj,sps))
    end
    if isempty(PandyaObj.forward_plans)
        @timeit to "forward Pandya plans" for ich in eachindex(Chan2b_Pandya)
            _,_,nhh,nph = numbers[ich]
            push!(PandyaObj.forward_plans,prep_forward_pandya(Chan2b_Pandya[ich],Chan2bD,HFobj,nhh+nph,d6j_lj))
        end
    end
    return nothing
end


"""
    calcZbar!(Xbar,Ybar,PhaseMat,PhaseMatY,tmpMat,hy,nph_kets,nKets_cc,Zlefthalf,Zrighthalf,hz)

- `Xbar`: (`nKets_cc`, 2*`nph_kets`) matrix or SubArray
- `Ybar`: (2*`nph_kets`,`nKets_cc`) matrix or SubArray
- `PhaseMatY`: (`nph_kets`,`nKets_cc`) matrix or SubArray
- `Zbar`: (`nKets_cc`, 2*`nKets_cc`) matrix or SubArray
"""
function calcZbar!(Xbar,Ybar,PhaseMat,PhaseMatY,tmpMat,hy,nph_kets,nKets_cc,Zlefthalf,Zrighthalf,hz)
    BLAS.gemm!('N','N',1.0,Xbar,Ybar,0.0,Zlefthalf)
    ru = @view Ybar[nph_kets+1:2*nph_kets,:]
    rl = @view Ybar[1:nph_kets,:]
    upper = @view tmpMat[1:nph_kets,1:nKets_cc]; upper .= (ru .* PhaseMatY)
    lower = @view tmpMat[nph_kets+1:2*nph_kets,1:nKets_cc]; lower .= (rl .* PhaseMatY)
    tmpMatr = @view tmpMat[1:2*nph_kets,1:nKets_cc]
    BLAS.gemm!('N','N',hy,Xbar,tmpMatr,0.0,Zrighthalf)
    tM = @view tmpMat[1:nKets_cc,1:nKets_cc];
    tM .= Zrighthalf' .* PhaseMat; Zrighthalf .+= tM
    tM .= 0.0; axpy!(hz,Zlefthalf',tM); Zlefthalf .+= tM
    return nothing
end

# Factorized phases and an in-place symmetric/antisymmetric combination avoid
# a dense phase table and the full temporary copies of both Zbar halves.
function calcZbar!(Xbar,Ybar,phase::AbstractVector,phidx::AbstractVector,tmpMat,hy,nph,n,Zleft,Zright,hz)
    BLAS.gemm!('N','N',1.0,Xbar,Ybar,0.0,Zleft)
    transformed = @view tmpMat[1:2*nph,1:n]
    @inbounds for j in 1:n, i in 1:nph
        sign = phase[phidx[i]]*phase[j]
        transformed[i,j] = Ybar[nph+i,j]*sign
        transformed[nph+i,j] = Ybar[i,j]*sign
    end
    BLAS.gemm!('N','N',hy,Xbar,transformed,0.0,Zright)
    @inbounds for j in 1:n, i in 1:j
        a,b = Zright[i,j],Zright[j,i]
        sign = phase[i]*phase[j]
        Zright[i,j] = a + sign*b
        Zright[j,i] = b + sign*a
        a,b = Zleft[i,j],Zleft[j,i]
        Zleft[i,j] = a + hz*b
        Zleft[j,i] = b + hz*a
    end
    return nothing
end

function AddInvPandya!(Zbars::Vector{Matrix{Float64}},ret::Operator,Chan2bD::chan2bD,d6j_lj,PandyaObj::PandyaObject,sps,to)
    if !isempty(PandyaObj.inverse_plan)
        return apply_inverse_pandya!(Zbars,ret,PandyaObj.inverse_plan[1],PandyaObj.Pandya3Channels)
    end
    Chan2b =Chan2bD.Chan2b
    Chan2b_Pandya = PandyaObj.Chan2b
    dict_2b_ch = Chan2bD.dict_ch_JPT
    dict_ch2ich = PandyaObj.dict_ch2ich
    numbers_addinv = PandyaObj.numbers_addinv
    tdict_ichidx = PandyaObj.dict_ich_idx_from_ketcc
    hermite = ret.hermite[1]

    PandyaChannels = PandyaObj.Pandya3Channels
    vec = PandyaObj.vec_flat
    idxdict_nth = PandyaObj.idxdict_nth
    if isempty(idxdict_nth) && !isempty(PandyaChannels)
        resize!(vec,length(PandyaChannels))
        for (nth,(ch,ibra,iket)) in enumerate(PandyaChannels)
            idxdict_nth[get_nkey3_u(ch,ibra,iket)] = nth
        end
    end
    fill!(vec,0.0)

    @inbounds @threads for nth in eachindex(PandyaChannels)
        tmp = PandyaChannels[nth]
        ch = tmp[1] 
        ibra = tmp[2]
        iket = tmp[3]
        tbc = Chan2b[ch]
        tkets = tbc.kets; J = tbc.J            
        i,j = tkets[ibra]
        li = sps[i].l; tzi = sps[i].tz
        ji = sps[i].j; jj = sps[j].j
        d_ij = delta(i,j)

        k,l = tkets[iket]
        lk = sps[k].l; jk = sps[k].j; tzk = sps[k].tz
        ll = sps[l].l; jl = sps[l].j; tzl = sps[l].tz
        
        prty_cc = ifelse((li+ll)%2==0,1,-1)
        aTz_cc = abs(tzi+tzl)
        commij = z_from_zbar(aTz_cc,prty_cc,i,j,k,l,ji,jj,J,jk,jl,d6j_lj,dict_ch2ich,dict_2b_ch,tdict_ichidx,Zbars,Chan2b_Pandya,to)
        commji = 0.0
        if k==l
            commji = commij
        elseif i==j
            phase_odd = (div(ji+jj,2)+div(jk+jl,2))%2 == 1
            commji = ifelse(phase_odd,-1.0,1.0) * commij
        else
            prty_cc = ifelse((li+lk)%2==0,1,-1)
            aTz_cc = abs(tzi+tzk)                    
            commji = z_from_zbar(aTz_cc,prty_cc,i,j,l,k,ji,jj,J,jl,jk,d6j_lj,dict_ch2ich,dict_2b_ch,tdict_ichidx,Zbars,Chan2b_Pandya,to)
        end
        if commij == commji == 0.0; continue;end
        d_kl = delta(k,l)
        tnorm = ifelse(d_ij==d_kl, 1.0+d_ij,sqrt(2.0))
        phase_kl = (div(jk+jl,2)-J)%2
        phase = ifelse(phase_kl==1,-1.0,1.0)
        vec[nth] -= (commij - phase * commji) /tnorm
    end

   @inbounds @threads for ich in eachindex(numbers_addinv)
        ch = numbers_addinv[ich][1]
        tbc = Chan2b[ch]; nKets = tbc.nkets
        tkets = tbc.kets       
        Z2b = ret.twobody[ch]

        for ibra in eachindex(tkets)
            ketmin = ifelse(hermite,ibra,ibra+1)
            for iket = ketmin:nKets
                v = vec[idxdict_nth[get_nkey3_u(ch,ibra,iket)]]
                Z2b[ibra,iket] += v
                if hermite
                    Z2b[iket,ibra] = Z2b[ibra,iket] 
                elseif iket != ibra
                    Z2b[iket,ibra] = -Z2b[ibra,iket]
                end
            end
        end
    end    
    return nothing
end

function append_inverse_pandya_row!(channels,indices,weights,a,b,c,d,J,sps,Chan2bD,d6j_lj,PandyaObj)
    ja,jb,jc,jd = sps[a].j,sps[b].j,sps[c].j,sps[d].j
    aTz = abs(sps[a].tz+sps[d].tz)
    parity = iseven(sps[a].l+sps[d].l) ? 1 : -1
    flipad,flipcb = a>d,c>b
    keyad = get_nkey2_u(min(a,d),max(a,d))
    keycb = get_nkey2_u(min(c,b),max(c,b))
    divval = div(ja+jd,2)
    for Jp in max(abs(div(ja-jd,2)),abs(div(jb-jc,2))):min(divval,div(jc+jb,2))
        sixj = call_d6j_defined(ja,jb,2*J,jc,jd,2*Jp,d6j_lj)
        abs(sixj)<1.e-8 && continue
        ich = PandyaObj.dict_ch2ich[Chan2bD.dict_ch_JPT[get_nkey3_JPT(aTz,parity,Jp)].Vch]
        n = PandyaObj.Chan2b[ich].nkets
        lookup = PandyaObj.dict_ich_idx_from_ketcc[ich]
        row = lookup[keyad]
        col = lookup[keycb] + (flipcb ? n : 0)
        phase = flipad && isodd(divval+Jp+1) ? -1.0 : 1.0
        # Preserve the multiplication order used by z_from_zbar.
        _push_pandya_term!(channels,indices,weights,ich,row+(col-1)*n,hahat(Jp)*phase*sixj)
    end
    return nothing
end

function prep_inverse_pandya(Chan2bD,d6j_lj,PandyaObj,sps;compact=true)
    maxindex = maximum(length, PandyaObj.Zbars;init=0)
    C,I = _pandya_index_types(length(PandyaObj.Zbars),maxindex)
    return prep_inverse_pandya(Chan2bD,d6j_lj,PandyaObj,sps,C,I;compact=compact)
end

# Count candidate J terms without evaluating 6j symbols. Some vanish and are
# skipped, so this is an upper bound that avoids growing multi-GB vectors.
function inverse_pandya_term_bound(Chan2bD,targets,sps)
    count = 0
    for (ch,ibra,iket) in targets
        kets = Chan2bD.Chan2b[ch].kets
        i,j = kets[ibra]; k,l = kets[iket]
        ji,jj,jk,jl = sps[i].j,sps[j].j,sps[k].j,sps[l].j
        count += max(0,min(div(ji+jl,2),div(jj+jk,2))-max(div(abs(ji-jl),2),div(abs(jj-jk),2))+1)
        if i!=j && k!=l
            count += max(0,min(div(ji+jk,2),div(jj+jl,2))-max(div(abs(ji-jk),2),div(abs(jj-jl),2))+1)
        end
    end
    return count
end

function prep_inverse_pandya(Chan2bD,d6j_lj,PandyaObj,sps,::Type{C},::Type{I};compact=true) where {C<:Integer,I<:Integer}
    weights = _pandya_term_builder(length(PandyaObj.Zbars),maximum(length,PandyaObj.Zbars;init=0),compact)
    return _prep_inverse_pandya(Chan2bD,d6j_lj,PandyaObj,sps,C,I,weights)
end

function _prep_inverse_pandya(Chan2bD,d6j_lj,PandyaObj,sps,::Type{C},::Type{I},weights::W) where {C<:Integer,I<:Integer,W}
    ntargets = length(PandyaObj.Pandya3Channels)
    nterms = inverse_pandya_term_bound(Chan2bD,PandyaObj.Pandya3Channels,sps)
    offsets = Int[1]
    channels,indices = C[],I[]
    exchange = Int8[]
    phases,norms = Float64[],Float64[]
    sizehint!(offsets,2*ntargets+1)
    if weights isa Vector
        sizehint!(channels,nterms);sizehint!(indices,nterms)
    end
    sizehint!(weights,nterms)
    sizehint!(exchange,ntargets);sizehint!(phases,ntargets);sizehint!(norms,ntargets)
    for (ch,ibra,iket) in PandyaObj.Pandya3Channels
        tbc = Chan2bD.Chan2b[ch]
        i,j = tbc.kets[ibra]
        k,l = tbc.kets[iket]
        append_inverse_pandya_row!(channels,indices,weights,i,j,k,l,tbc.J,sps,Chan2bD,d6j_lj,PandyaObj)
        push!(offsets,length(weights)+1)
        mode = if k==l
            Int8(1)
        elseif i==j
            Int8(iseven(div(sps[i].j+sps[j].j,2)+div(sps[k].j+sps[l].j,2)) ? 1 : -1)
        else
            append_inverse_pandya_row!(channels,indices,weights,i,j,l,k,tbc.J,sps,Chan2bD,d6j_lj,PandyaObj)
            Int8(0)
        end
        push!(offsets,length(weights)+1)
        push!(exchange,mode)
        push!(phases,iseven(div(sps[k].j+sps[l].j,2)-tbc.J) ? 1.0 : -1.0)
        push!(norms,(i==j)==(k==l) ? 1.0+delta(i,j) : sqrt(2.0))
    end
    terms = _finish_pandya_terms(channels,indices,weights)
    order = _inverse_pandya_order(offsets,terms[1],terms[2],PandyaObj.Zbars)
    storage = terms[3] isa PackedWeights ? (terms[3].terms,) : terms
    _permute_pandya_rows!(offsets,order,storage...)
    return InversePandyaPlan(offsets,terms...,exchange,phases,norms,order,zeros(length(offsets)-1))
end

# Store the rows in evaluation order; offsets then refer to positions in `order`.
function _permute_pandya_rows!(offsets,order,storage...)
    moved = Vector{Int}(undef,length(offsets)); moved[1] = 1
    for (t,r) in enumerate(order); moved[t+1] = moved[t]+offsets[r+1]-offsets[r]; end
    for v in storage
        w = similar(v)
        for (t,r) in enumerate(order)
            n = offsets[r+1]-offsets[r]
            n > 0 && copyto!(w,moved[t],v,offsets[r],n)
        end
        copyto!(v,w)
    end
    copyto!(offsets,moved)
    return nothing
end

# Rows by the Zbar column, then row, of their first term; empty rows last.
# Offsets here are still by row.
function _inverse_pandya_order(offsets,channels,indices,Zbars)
    nrow = length(offsets)-1
    base = zeros(Int,length(Zbars)+1)
    for (c,Z) in enumerate(Zbars); base[c+1] = base[c]+size(Z,2); end
    keys = Vector{UInt64}(undef,nrow)
    @inbounds for r in 1:nrow
        o = offsets[r]
        keys[r] = if o==offsets[r+1]
            typemax(UInt64)
        else
            ch = Int(channels[o]); n = size(Zbars[ch],1); i = Int(indices[o])-1
            UInt64(base[ch]+div(i,n))<<32 | UInt64(rem(i,n))
        end
    end
    return Vector{Int32}(sortperm(keys))
end

@inline function inverse_pandya_sum(plan::InversePandyaPlan,row,Zbars)
    z = 0.0
    @inbounds for n in plan.offsets[row]:plan.offsets[row+1]-1
        ch,idx,w = _pandya_term(plan,n)
        z -= w*Zbars[ch][idx]
    end
    return z
end

function apply_inverse_pandya!(Zbars,ret,plan::InversePandyaPlan,targets)
    hermite = ret.hermite[1]
    values = plan.values; order = plan.order
    # Row sums in plan order: each thread takes a contiguous run of rows that
    # read neighbouring Zbar columns.
    @inbounds @threads for t in eachindex(order)
        values[order[t]] = inverse_pandya_sum(plan,t,Zbars)
    end
    # Each task owns both matrix elements of one distinct bra/ket pair.
    # No shared reduction or thread-indexed scratch buffer is needed.
    @inbounds @threads for nth in eachindex(targets)
        ch,ibra,iket = targets[nth]
        !hermite && ibra==iket && continue
        commij = values[2*nth-1]
        mode = plan.exchange[nth]
        commji = mode==0 ? values[2*nth] : mode*commij
        v = -(commij-plan.phases[nth]*commji)/plan.norms[nth]
        mat = ret.twobody[ch]
        mat[ibra,iket] += v
        mat[iket,ibra] = hermite ? mat[ibra,iket] : -mat[ibra,iket]
    end
    return nothing
end

function z_from_zbar(aTz_cc::I,prty_cc::I,a::I,b::I,c::I,d::I,ja::I,jb::I,J::I,jc::I,jd::I,d6j_lj,
                     dict_ch2ich,dict_2b_ch,tdict_ichidx,Zbars,Chan2b_Pandya,to) where I <:Int64
    z = 0.0
    J2 = J *2
    flipad = ifelse(a>d,true,false); divval = div(ja+jd,2) 
    flipcb = ifelse(c>b,true,false)
    nkey_ad = get_nkey2_u(a,d); if flipad; nkey_ad = get_nkey2_u(d,a);end
    nkey_cb = get_nkey2_u(c,b); if flipcb; nkey_cb = get_nkey2_u(b,c);end
    Jpmin = max( abs(div(ja-jd,2)), abs(div(jb-jc,2)))
    Jpmax = min( divval, div(jc+jb,2))
    for Jpr = Jpmin:Jpmax
        sixj = call_d6j_defined(ja,jb,J2,jc,jd,Jpr*2,d6j_lj)
        if abs(sixj) < 1.e-8; continue;end
        ich_cc = dict_ch2ich[ dict_2b_ch[get_nkey3_JPT(aTz_cc,prty_cc,Jpr)].Vch ]
        nketcc = Chan2b_Pandya[ich_cc].nkets
        tdict_cc = tdict_ichidx[ich_cc]
        idx_ad = tdict_cc[nkey_ad]
        idx_cb = tdict_cc[nkey_cb] + ifelse(flipcb,nketcc,0)
        phasead = (divval+Jpr+1)%2
        phaseval = ifelse(flipad && phasead==1, -1.0,1.0)
        z -= hahat(Jpr) *phaseval * sixj * Zbars[ich_cc][idx_ad,idx_cb] 
    end
    return z
end

function prep122(HFobj::HamiltonianNormalOrdered,Chan1b::chan1b,Chan2bD::chan2bD)
    Chan2b = Chan2bD.Chan2b
    idx_dict = Chan2bD.dict_idx_from_chket
    MS = HFobj.modelspace; sps = MS.sps
    nch = length(Chan2b)
    tkey = zeros(Int64,2)
    util122 = [ single_util122[] for ch=1:nch]
    for ch = 1:nch
        tbc = Chan2b[ch]
        J = tbc.J; tkets = tbc.kets; dim = tbc.nkets
        targetDict = idx_dict[ch]
        @inbounds for idx_ij = 1:dim
            i,j = tkets[idx_ij]
            pn_i = 2-i%2; pn_j = 2-j%2
            ji = sps[i].j; jj = sps[j].j
            phaseij = (-1)^(div(ji+jj,2)+J+1)
            ind1_ia = Int64[]; ind1_ja = Int64[ ]
            ind2_ai = Int64[]; ind2_aj = Int64[ ]
            factor_ia = Float64[]; factor_ja = Float64[]
            for a in Chan1b.chs1b_redundant[pn_i][i]
                if a <= j;tkey[1] = a; tkey[2] = j
                else;tkey[1] = j; tkey[2] = a; end
                ind2 = get(targetDict,tkey,0)
                if ind2 == 0;continue;end
                idx_a = div(a,2)+a%2
                push!(ind1_ia,idx_a); push!(ind2_aj,ind2)
                ### just in case...
                phaseaj = (-1)^(div(sps[a].j+jj,2)+J+1)
                @assert phaseaj == phaseij "phasej must be identicall with phaseij"
                #### 
                tfac = ifelse(a>j,1.0*phaseij,1.0) * ifelse(a==j,sqrt(2.0),1.0)
                push!(factor_ia, tfac)
            end
            if i!=j
                for a in Chan1b.chs1b_redundant[pn_j][j]
                    if a <= i
                        tkey[1] = a; tkey[2] = i
                    else
                        tkey[1] = i; tkey[2] = a
                    end
                    ind2 = get(targetDict,tkey,0)
                    if ind2==0;continue;end
                    idx_a = div(a,2)+a%2
                    push!(ind1_ja,idx_a)
                    push!(ind2_ai,ind2)
                    ### just in case...
                    phaseai = (-1)^(div(sps[a].j+ji,2)+J+1)
                    @assert phaseai == phaseij "phaseai != phaseij"
                    ###
                    tfac = ifelse(i>a,1.0*phaseij,1.0) * ifelse(i==a,sqrt(2.0),1.0)
                    push!(factor_ja,tfac)
                end
            end
            if i==j
                factor_ia ./= sqrt(2.0)
                factor_ja ./= sqrt(2.0)
            end
            ind2s = vcat(ind2_aj,ind2_ai)
            dimia = length(factor_ia); dimja = length(factor_ja)
            mia = zeros(Float64,dimia,dimia); for i=1:dimia; mia[i,i] = factor_ia[i];end
            mja = zeros(Float64,dimja,dimja); for i=1:dimja; mja[i,i] = factor_ja[i];end
            push!(util122[ch],single_util122(ind1_ia,ind1_ja,ind2s,mia,mja))
        end
    end
    return util122
end
# W[:,ij] = sum_t cy_t Y2[:,ab_t] + cx_t X2[:,ab_t] over the kets ab_t that differ from
# ij by one orbit (util122); Z2 -= W + hZ*W^T. A task fills a block of rows of W
# for every column, so the row blocks of X2 and Y2 stay in cache, and large
# channels spread over workers. W and the coefficients live in one buffer per
# model space; the coefficients are formed once per column.
const _COMM122_W = Ref{Any}(nothing)
const _COMM122_ROWS = Ref(64)
function _comm122_buffers(Chan2b,util122)
    c = _COMM122_W[]
    if c === nothing || c[1] !== Chan2b
        offsets = [cumsum([0;[length(u.ind2s) for u in util122[ch]]]) for ch in eachindex(Chan2b)]
        c = (Chan2b,[zeros(ch.nkets,ch.nkets) for ch in Chan2b],offsets,
            [zeros(o[end]) for o in offsets],[zeros(o[end]) for o in offsets])
        _COMM122_W[] = c
    end
    return c[2],c[3],c[4],c[5]
end
function comm122ss!(X::Op,Y::Op,ret::Op,Chan2b::Vector{chan2b},PandyaObj::PandyaObject,to) where Op<:Operator
    hZ = ifelse(ret.hermite[1],1.0,-1.0)
    x1 = X.onebody; x2bs = X.twobody
    y1 = Y.onebody; y2bs = Y.twobody; m2bs = ret.twobody
    util122 = PandyaObj.util122
    W,offsets,CY,CX = _comm122_buffers(Chan2b,util122)
    rows = _COMM122_ROWS[]
    tasks = NTuple{2,Int}[]
    for ch in sortperm(Chan2b;by=c->c.nkets,rev=true), r0 in 1:rows:Chan2b[ch].nkets
        push!(tasks,(ch,r0))
    end
    # cy = s*[F_ia x1_i; F_ja x1_j], cx = -s*[F_ia y1_i; F_ja y1_j], s = 2 for i==j
    _foreach_imsrg_task(length(tasks)) do t, slot
        @inbounds begin
            ch,c0 = tasks[t]
            tkets = Chan2b[ch].kets; dim = Chan2b[ch].nkets
            off = offsets[ch]; cy = CY[ch]; cx = CX[ch]
            for idx_ij in c0:min(c0+rows-1,dim)
                i,j = tkets[idx_ij]
                idx_i = div(i,2)+i%2; pn_i = 2-i%2
                idx_j = div(j,2)+j%2; pn_j = 2-j%2
                util = util122[ch][idx_ij]
                s = ifelse(i==j,2.0,1.0); o = off[idx_ij]
                for (F,ind,pn,idx,o2) in ((util.factor_ia,util.ind1_ia,pn_i,idx_i,o),
                                         (util.factor_ja,util.ind1_ja,pn_j,idx_j,o+length(util.ind1_ia)))
                    for n in axes(F,1)
                        vx = 0.0; vy = 0.0
                        for (m,a) in enumerate(ind)
                            vx += F[n,m]*x1[pn][a,idx]; vy += F[n,m]*y1[pn][a,idx]
                        end
                        cy[o2+n] = s*vx; cx[o2+n] = -s*vy
                    end
                end
            end
        end
    end
    _foreach_imsrg_task(length(tasks)) do t, slot
        @inbounds begin
            ch,r0 = tasks[t]
            x2 = x2bs[ch]; y2 = y2bs[ch]; w = W[ch]
            dim = Chan2b[ch].nkets; r1 = min(r0+rows-1,dim)
            off = offsets[ch]; cy = CY[ch]; cx = CX[ch]; utils = util122[ch]
            for idx_ij in 1:dim
                idxs = utils[idx_ij].ind2s; o = off[idx_ij]
                @simd for r in r0:r1; w[r,idx_ij] = 0.0; end
                for n in eachindex(idxs)
                    a = idxs[n]; c1 = cy[o+n]; c2 = cx[o+n]
                    @simd for r in r0:r1
                        w[r,idx_ij] += c1*y2[r,a] + c2*x2[r,a]
                    end
                end
            end
        end
    end
# Z2 -= W + hZ*W^T by column blocks; a task owns its columns of Z2.
    _foreach_imsrg_task(length(tasks)) do t, slot
        @inbounds begin
            ch,c0 = tasks[t]
            w = W[ch]; z2 = m2bs[ch]; dim = Chan2b[ch].nkets
            c1 = min(c0+rows-1,dim)
            for r0 in 1:rows:dim
                r1 = min(r0+rows-1,dim)
                for c in c0:c1
                    @simd for r in r0:r1
                        z2[r,c] -= w[r,c] + hZ*w[c,r]
                    end
                end
            end
        end
    end
    return nothing
end

function comm222_pphh_ss!(X::Op,Y::Op,ret::Op,HFobj::HamiltonianNormalOrdered,Chan2bD::chan2bD,PandyaObj::PandyaObject,to) where Op<:Operator
    # D_ab = (1-na)*(1-nb) - na*nb combines the pp, ph and hh pieces.
    # For real (anti-)Hermitian X,Y, Y*D*X = hX*hY*transpose(X*D*Y).
    # Large channels are split into tiles (I,J), I<=J, so that one channel does
    # not serialize the product: a task forms P_IJ = X[I,:]*D*Y[:,J] and P_JI.
    hz = X.hermite[1] == Y.hermite[1] ? -1.0 : 1.0
    Chan2b = Chan2bD.Chan2b
    tasks = _pphh_tiles(Chan2b)
    _foreach_imsrg_task(length(tasks)) do t, slot
        ch,I0,I1,J0,J1 = tasks[t]
        n = Chan2b[ch].nkets
        nab,nbar = PandyaObj.vecs_nab[ch],PandyaObj.vecs_nab_bar[ch]
        x = X.twobody[ch]; y = Y.twobody[ch]; z = ret.twobody[ch]
        buf = vec(PandyaObj.tMat[slot])
        bi = I1-I0+1; bj = J1-J0+1
        YJ = reshape(view(buf,1:n*bj),n,bj)
        PIJ = reshape(view(buf,n*bj+1:n*bj+bi*bj),bi,bj)
        @inbounds for c in 1:bj, a in 1:n; YJ[a,c] = (nbar[a]-nab[a])*y[a,J0+c-1]; end
        BLAS.gemm!('N','N',1.0,view(x,I0:I1,:),YJ,0.0,PIJ)
        if I0 == J0
            @inbounds for j in 1:bj
                @simd for i in 1:bi
                    z[I0+i-1,J0+j-1] += PIJ[i,j] + hz*PIJ[j,i]
                end
            end
        else
            off = n*bj+bi*bj
            YI = reshape(view(buf,off+1:off+n*bi),n,bi)
            PJI = reshape(view(buf,off+n*bi+1:off+n*bi+bj*bi),bj,bi)
            @inbounds for c in 1:bi, a in 1:n; YI[a,c] = (nbar[a]-nab[a])*y[a,I0+c-1]; end
            BLAS.gemm!('N','N',1.0,view(x,J0:J1,:),YI,0.0,PJI)
            @inbounds for j in 1:bj
                @simd for i in 1:bi
                    z[I0+i-1,J0+j-1] += PIJ[i,j] + hz*PJI[j,i]
                end
            end
            @inbounds for j in 1:bi
                @simd for i in 1:bj
                    z[J0+i-1,I0+j-1] += PJI[i,j] + hz*PIJ[j,i]
                end
            end
        end
    end
    return nothing
end
const _PPHH_TILE = Ref(512)
# (channel, rows I0:I1, columns J0:J1) with I0<=J0, largest work first.
function _pphh_tiles(Chan2b)
    tasks = NTuple{5,Int}[]; cost = Float64[]
    b = _PPHH_TILE[]
    for (ch,tbc) in enumerate(Chan2b)
        n = tbc.nkets
        n == 0 && continue
        starts = 1:b:n
        for (p,I0) in enumerate(starts), J0 in starts[p:end]
            I1 = min(I0+b-1,n); J1 = min(J0+b-1,n)
            push!(tasks,(ch,I0,I1,J0,J1)); push!(cost,n*(I1-I0+1)*(J1-J0+1)*(I0==J0 ? 1 : 2))
        end
    end
    return tasks[sortperm(cost;rev=true)]
end

