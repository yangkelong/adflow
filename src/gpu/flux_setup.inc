    ! Called once per resident block, with setPointers already established.
    subroutine flux_setup(nn)
        use iso_c_binding, only: c_loc, c_ptr, c_null_ptr, c_int, c_double
        use constants, only: intType, realType, eps, dissScalar, noPrecond, steady, SlidingInterface, &
                             iMin,iMax,jMin,jMax,kMin,kMax,NSWallAdiabatic,NSWallIsoThermal,one,zero
        use blockPointers, only: nx,ny,nz,porI,porJ,porK,BCType,nBocos,BCData,BCFaceID, &
                                 mgLevel,addGridVelocities,blockIsMoving,nViscBocos,viscSubface, &
                                 viscIminPointer,viscImaxPointer,viscJminPointer,viscJmaxPointer, &
                                 viscKminPointer,viscKmaxPointer
        use flowVarRefState, only: gammaInf,pInfCorr,rhoInf,viscous,eddyModel,pInf,pRef,LRef
        use inputDiscretization, only: vis2,vis4,adis,dirScaling,acousticScaleFactor,spaceDiscr,precond,lumpedDiss
        use inputIteration, only: useDissContinuation
        use inputPhysics, only: prandtl,prandtlTurb,wallFunctions,useQCR,equationMode,pointRef
        use utils, only: terminate,isWallType
        implicit none
        interface
            subroutine register_flux(block,pi,pj,pk,nside,index,dest,isVisc,isEddy,scale,c2,c4,slim,plim,clim, &
                                     acoustic,exponent,tiny,pr,prt) bind(C,name="adf_register_flux")
                use iso_c_binding, only: c_int,c_double,c_ptr
                integer(c_int), value :: block,nside,isVisc,isEddy,scale
                type(c_ptr), value :: pi,pj,pk
                integer(c_int), intent(in) :: index(*)
                type(c_ptr), intent(in) :: dest(*)
                real(c_double), value :: c2,c4,slim,plim,clim,acoustic,exponent,tiny,pr,prt
            end subroutine register_flux
            subroutine register_wall(block,count,meta,ref) bind(C,name="p0_register_wall")
                use iso_c_binding, only: c_int,c_double
                integer(c_int), value :: block,count
                integer(c_int), intent(in) :: meta(*)
                real(c_double), intent(in) :: ref(*)
            end subroutine register_wall
        end interface
        integer(kind=intType), intent(in) :: nn
        integer(kind=intType) :: nside,nsurface,side,active,nwall,m,i,j,at,stress
        integer(kind=intType), allocatable :: wallMap(:)
        integer(c_int), allocatable :: wallMeta(:)
        type(c_ptr), allocatable :: targets(:,:)
        real(kind=realType) :: slim,plim,clim
        real(c_double) :: wallRef(5)

        if (mgLevel /= 1 .or. addGridVelocities .or. blockIsMoving .or. equationMode /= steady .or. &
            spaceDiscr /= dissScalar .or. precond /= noPrecond .or. useDissContinuation .or. lumpedDiss) then
            call terminate("flux_setup","Resident CUDA requires steady static-grid scalar JST without continuation or lumping.")
        end if
        if (viscous .and. (wallFunctions .or. useQCR)) &
            call terminate("flux_setup","Resident CUDA does not support wall functions or QCR.")
        if (any(BCType(1:nBocos) == SlidingInterface)) &
            call terminate("flux_setup","Resident CUDA does not support sliding interfaces.")

        plim = 0.001_realType * pInfCorr
        slim = plim
        if (viscous) slim = plim / (rhoInf**gammaInf)
        clim = 0.000001_realType * gammaInf * pInfCorr / rhoInf

        nside = 0
        nsurface = 2*(ny*nz+nx*nz+nx*ny)
        if (viscous .and. nViscBocos > 0) nside = nsurface
        allocate(wallMap(max(1,nside)),targets(9,max(1,nside)))
        allocate(wallMeta(6*max(1,nsurface)))
        wallMap = -1
        targets = c_null_ptr
        if (nside > 0) then
            side = 0
            active = 0
            call register_side(viscIminPointer)
            call register_side(viscImaxPointer)
            call register_side(viscJminPointer)
            call register_side(viscJmaxPointer)
            call register_side(viscKminPointer)
            call register_side(viscKmaxPointer)
        end if
        call register_flux(nn,c_loc(porI),c_loc(porJ),c_loc(porK),nside,wallMap,targets, &
                           merge(1,0,viscous),merge(1,0,eddyModel),merge(1,0,dirScaling), &
                           vis2,vis4,slim,plim,clim,acousticScaleFactor,adis,eps,prandtl,prandtlTurb)

        nwall = 0
        do m=1,nBocos
            if (.not. isWallType(BCType(m))) cycle
            do j=BCData(m)%jnBeg+1,BCData(m)%jnEnd
                do i=BCData(m)%inBeg+1,BCData(m)%inEnd
                    nwall = nwall+1
                    at = 6*(nwall-1)
                    stress = -1
                    if (BCType(m) == NSWallAdiabatic .or. BCType(m) == NSWallIsoThermal) then
                        select case (BCFaceID(m))
                        case (iMin)
                            side = (i-2)+ny*(j-2)+1
                        case (iMax)
                            side = ny*nz+(i-2)+ny*(j-2)+1
                        case (jMin)
                            side = 2*ny*nz+(i-2)+nx*(j-2)+1
                        case (jMax)
                            side = 2*ny*nz+nx*nz+(i-2)+nx*(j-2)+1
                        case (kMin)
                            side = 2*(ny*nz+nx*nz)+(i-2)+nx*(j-2)+1
                        case (kMax)
                            side = 2*(ny*nz+nx*nz)+nx*ny+(i-2)+nx*(j-2)+1
                        end select
                        if (nside > 0) stress = wallMap(side)
                    end if
                    wallMeta(at+1) = BCFaceID(m)
                    wallMeta(at+2) = i
                    wallMeta(at+3) = j
                    wallMeta(at+4) = stress
                    wallMeta(at+5) = max(BCData(m)%iblank(i,j),0)
                    wallMeta(at+6) = BCData(m)%famID
                end do
            end do
        end do
        wallRef = [pInf,pRef,LRef*pointRef(1),LRef*pointRef(2),LRef*pointRef(3)]
        call register_wall(nn,nwall,wallMeta,wallRef)
    contains
        subroutine register_side(faceMap)
            integer(kind=intType), intent(in) :: faceMap(2:,2:)
            integer(kind=intType) :: a,b,sub,l
            do b=2,ubound(faceMap,2)
                do a=2,ubound(faceMap,1)
                    side=side+1
                    sub=faceMap(a,b)
                    if (sub <= 0) cycle
                    wallMap(side)=active
                    active=active+1
                    do l=1,6
                        targets(l,active)=c_loc(viscSubface(sub)%tau(a,b,l))
                    end do
                    do l=1,3
                        targets(l+6,active)=c_loc(viscSubface(sub)%q(a,b,l))
                    end do
                end do
            end do
        end subroutine register_side
    end subroutine flux_setup
