    ! Called once per block, with setPointers(nn,1,1) active. Keep the
    ! extended cell ranges (including corner halos) separate from the node
    ! ranges used by wallIntegrationFace for the physical surface.
    subroutine bc_setup(nn)
        use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
        use constants
        use blockPointers, only: w, p, rlv, BCData, BCType, BCFaceID, nBocos, nViscBocos, nDom
        use flowVarRefState, only: viscous, gammaInf, pInfCorr, wInf
        use inputPhysics, only: gammaConstant, cpModel
        use inputDiscretization, only: viscWallBCTreatment, eulerWallBCTreatment
        use utils, only: terminate
        implicit none
        integer(kind=intType), intent(in) :: nn
        interface
            subroutine adf_resident_bc(blk, nblocks, count, meta, vectors, params, state, pressure, viscosity) bind(C)
                import :: c_int, c_double, c_ptr
                integer(c_int), value :: blk, nblocks, count
                integer(c_int), intent(in) :: meta(*)
                real(c_double), intent(in) :: vectors(*), params(*)
                type(c_ptr), value :: state, pressure, viscosity
            end subroutine
        end interface
        integer(c_int) :: meta(10,nBocos), count, m, i, j, pos, kindBC
        real(c_double), allocatable :: vectors(:,:)
        real(c_double) :: params(9)
        type(c_ptr) :: mu

        if (cpModel /= cpConstant) call terminate('bc_setup','CUDA BC requires constant cp')
        params(1:3) = wInf(ivx:ivz)
        params(4) = sqrt(gammaInf * pInfCorr * (one / wInf(irho)))
        params(5) = wInf(irho)**gammaInf / pInfCorr
        params(6) = gammaInf - one
        params(7) = one / params(6)
        params(8) = one / (gammaConstant - one)
        params(9) = merge(one, zero, viscWallBCTreatment == constantPressure)

        pos = 0
        do m = 1, nBocos
            pos = pos + (BCData(m)%icEnd - BCData(m)%icBeg + 1) * (BCData(m)%jcEnd - BCData(m)%jcBeg + 1)
        end do
        allocate(vectors(4,max(1,pos)))
        pos = 0
        count = 0
        do m = 1, nBocos
            select case (BCType(m))
            case (Symm)
                kindBC = 1
            case (NSWallAdiabatic)
                if (m > nViscBocos) call terminate('bc_setup','Invalid viscous boundary ordering')
                kindBC = 2
            case (EulerWall)
                if (viscous .or. eulerWallBCTreatment/=constantPressure) &
                    call terminate('bc_setup','Static Euler walls require constant pressure extrapolation')
                kindBC = 5
            case (FarField)
                kindBC = 3
            case (Extrap)
                kindBC = 4
            case (OversetOuterBound, B2BMatch, BCNull)
                cycle
            case default
                call terminate('bc_setup','Unsupported flow boundary in resident CUDA mode')
            end select
            count = count + 1
            associate (bc => BCData(m))
                meta(:,count) = [kindBC, BCFaceID(m), bc%icBeg, bc%icEnd, bc%jcBeg, bc%jcEnd, &
                                 bc%inBeg+1, bc%inEnd, bc%jnBeg+1, bc%jnEnd]
                do j = bc%jcBeg, bc%jcEnd
                    do i = bc%icBeg, bc%icEnd
                        pos = pos + 1
                        vectors(:,pos) = zero
                        if (kindBC == 1 .or. kindBC == 3 .or. kindBC == 5) vectors(1:3,pos) = bc%norm(i,j,:)
                        if (kindBC == 2) vectors(1:3,pos) = bc%uSlip(i,j,:)
                        if (kindBC == 3) vectors(4,pos) = bc%rface(i,j)
                    end do
                end do
            end associate
        end do
        mu=c_null_ptr
        if (viscous) mu=c_loc(rlv)
        call adf_resident_bc(nn, nDom, count, meta, vectors, params, c_loc(w), c_loc(p), mu)
        deallocate(vectors)
    end subroutine bc_setup
