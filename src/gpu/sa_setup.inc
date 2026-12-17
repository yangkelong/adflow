    ! Called once per fine-grid block with setPointers(nn,1,1) active.
    ! The steady, static SA boundary coefficients are taken directly from
    ! ADflow. Overset/interface right-hand sides remain time-dependent.
    subroutine sa_setup(nn)
        use iso_c_binding, only: c_double, c_int
        use constants
        use blockPointers, only: sectionID, addGridVelocities, nBocos, BCFaceID, BCType, BCData, &
                                 bmti1, bmti2, bmtj1, bmtj2, bmtk1, bmtk2, &
                                 bvti1, bvti2, bvtj1, bvtj2, bvtk1, bvtk2
        use flowVarRefState, only: timeRef, nt1, nt2
        use inputDiscretization, only: orderTurb, approxSA
        use inputPhysics, only: turbProd, useft2SA, wallFunctions, useRotationSA, turbModel, equationMode
        use inputIteration, only: turbRelax, alfaTurb
        use iteration, only: groundLevel
        use paramTurb
        use section, only: sections
        use turbBCRoutines, only: bcTurbTreatment
        use utils, only: terminate
        implicit none
        integer(kind=intType), intent(in) :: nn
        type, bind(C) :: SAParams
            integer(c_int) :: strainProd, ft2, approx, order2
            real(c_double) :: cv13, kar2Inv, cw36, cb3Inv, cb1, cb2, cw1, cw2, ct3, ct4
            real(c_double) :: omega(3), diagFactor, updateFactor
        end type
        interface
            subroutine adflow_resident_sa_setup(domain, params, nface, faces, coeff) bind(C)
                import :: c_int, c_double, SAParams
                integer(c_int), value :: domain, nface
                type(SAParams), intent(in) :: params
                integer(c_int), intent(in) :: faces(*)
                real(c_double), intent(in) :: coeff(*)
            end subroutine
        end interface
        type(SAParams) :: params
        integer(c_int) :: faces(7,nBocos)
        real(c_double), allocatable :: coeff(:,:)
        real(realType), pointer :: mat(:,:), vec(:,:)
        integer :: f,i,j,nrow,wall,iface

        if (turbModel/=spalartAllmaras .or. equationMode/=steady .or. nt1/=itu1 .or. nt2/=itu1 .or. &
            addGridVelocities .or. wallFunctions .or. useRotationSA .or. &
            (turbProd/=vorticity .and. turbProd/=strain)) &
            call terminate("sa_setup","Resident SA requires steady, static, wall-resolved Spalart-Allmaras")

        params = SAParams(merge(1,0,turbProd==strain), merge(1,0,useft2SA), merge(1,0,approxSA), &
                          merge(1,0,groundLevel==1 .and. orderTurb==secondOrder), &
                          rsaCv1**3, one/(rsaK**2), rsaCw3**6, one/rsaCb3, &
                          rsaCb1, rsaCb2, rsaCw1, rsaCw2, rsaCt3, rsaCt4, &
                          timeRef * sections(sectionID)%rotRate(1:3), one, one)
        if (turbRelax==turbRelaxImplicit) params%diagFactor=one+(one-alfaTurb)/alfaTurb
        if (turbRelax==turbRelaxExplicit) params%updateFactor=alfaTurb

        call bcTurbTreatment
        nrow=0
        do f=1,nBocos
            wall=0
            iface=0
            select case(BCType(f))
            case (NSWallAdiabatic, NSWallIsothermal)
                wall=1
            case (SlidingInterface, OversetOuterBound, DomainInterfaceAll, DomainInterfaceRhoUVW, &
                  DomainInterfaceP, DomainInterfaceRho, DomainInterfaceTotal)
                iface=1
            case (Symm, SymmPolar, EulerWall, FarField, Extrap, B2BMatch, BCNull)
                continue
            case default
                call terminate("sa_setup","Unsupported resident SA boundary condition")
            end select
            associate (b=>BCData(f))
                faces(:,f)=[BCFaceID(f),b%icBeg,b%icEnd,b%jcBeg,b%jcEnd,wall,iface]
                nrow=nrow+(b%icEnd-b%icBeg+1)*(b%jcEnd-b%jcBeg+1)
            end associate
        end do
        allocate(coeff(2,nrow))
        nrow=0
        do f=1,nBocos
            select case (BCFaceID(f))
            case (iMin)
                mat=>bmti1(:,:,itu1,itu1)
                vec=>bvti1(:,:,itu1)
            case (iMax)
                mat=>bmti2(:,:,itu1,itu1)
                vec=>bvti2(:,:,itu1)
            case (jMin)
                mat=>bmtj1(:,:,itu1,itu1)
                vec=>bvtj1(:,:,itu1)
            case (jMax)
                mat=>bmtj2(:,:,itu1,itu1)
                vec=>bvtj2(:,:,itu1)
            case (kMin)
                mat=>bmtk1(:,:,itu1,itu1)
                vec=>bvtk1(:,:,itu1)
            case (kMax)
                mat=>bmtk2(:,:,itu1,itu1)
                vec=>bvtk2(:,:,itu1)
            end select
            do j=BCData(f)%jcBeg,BCData(f)%jcEnd
                do i=BCData(f)%icBeg,BCData(f)%icEnd
                    nrow=nrow+1
                    coeff(:,nrow)=[mat(i,j),vec(i,j)]
                end do
            end do
        end do
        call adflow_resident_sa_setup(nn,params,nBocos,faces,coeff)
    end subroutine sa_setup
