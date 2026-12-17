    subroutine begin_resident()
        use blockPointers
        use constants
        use flowVarRefState
        use inputPhysics
        use inputIteration
        use inputDiscretization, only: orderTurb
        use iteration
        use oversetData, only: oversetPresent
        use externalDCI, only: dciActive, registerMultiMaps
        use utils, only: setPointers, terminate
        use iso_c_binding, only: c_loc, c_ptr, c_null_ptr
        implicit none
        type(c_ptr) :: lam,eddy,distance
        integer :: nn,f,faceKind,nface
        integer, allocatable :: meta(:,:)
        interface
            subroutine rs_begin(nb,eta,dis,coeff,over) bind(C,name='rs_begin')
                use iso_c_binding
                integer(c_int),value :: nb,over
                real(c_double),intent(in) :: eta(*),dis(*),coeff(*)
            end subroutine
            subroutine rs_block(b,mx,my,mz,u,pr,rr,ff,gm,ml,me,dt,rr1,rr2,rr3,a1,a2,a3,pos,volume,vref,dist,mask) &
                bind(C,name='rs_block')
                use iso_c_binding
                integer(c_int),value :: b,mx,my,mz
                type(c_ptr),value :: u,pr,rr,ff,gm,ml,me,dt,rr1,rr2,rr3,a1,a2,a3,pos,volume,vref,dist,mask
            end subroutine
            subroutine p1_sst_setup(nb,nface,meta,params) bind(C,name='p1_sst_setup')
                use iso_c_binding
                integer(c_int),value :: nb,nface
                integer(c_int) :: meta(*)
                real(c_double),intent(in) :: params(*)
            end subroutine
            subroutine rs_ready() bind(C,name='rs_ready')
            end subroutine
        end interface
        if ((oversetPresent.and..not.dciActive) .or. nDom<1 .or. groundLevel/=1 .or. nRKStages/=5 .or. &
            nSubIterTurb/=1 .or. exchangePressureEarly .or. (nw<5.or.nw>7) .or. nwf/=5 .or. cpModel/=cpConstant) &
            call terminate("resident","P1 requires a static laminar/SA/SST single grid")
        if (.not.viscous .or. (nw==7.and.turbModel/=menterSST) .or. (dciActive.and.nw/=6)) &
            call terminate("P1","Expected viscous flow. DCI currently requires SA")
        call rs_begin(nDom,etaRK,cdisRK,[CFL,gammaConstant,rhoInf,pInfCorr,RGas,muSuthDim/muRef, &
                      TSuthDim/Tref,SSuthDim/Tref,turbResScale(1),(wInf(irhoE)+pInfCorr)/rhoInf, &
                      real(nw,realType),turbResScale(2)], &
                      merge(1,0,dciActive))
        do nn=1,nDom
            call setPointers(nn,1,1)
            if (min(nx,ny,nz)<1 .or. nOrphans/=0 .or. addGridVelocities .or. blockIsMoving) &
                call terminate("resident","Expected stationary 3-D B2B mesh with zero orphans")
            lam=c_loc(rlv)
            eddy=c_null_ptr
            distance=c_null_ptr
            if (nw>=6) then
                eddy=c_loc(rev)
                distance=c_loc(d2wall)
            end if
            call rs_block(nn,nx,ny,nz,c_loc(w),c_loc(p),c_loc(dw),c_loc(fw),c_loc(gamma),lam,eddy, &
                     c_loc(dtl),c_loc(radI),c_loc(radJ),c_loc(radK),c_loc(si),c_loc(sj),c_loc(sk),c_loc(x), &
                     c_loc(vol),c_loc(volRef),distance,c_loc(iblank))
            call flux_setup(nn)
            if (nw==6) call sa_setup(nn)
            if (nw==7) then
                allocate(meta(6,max(1,nBocos)))
                nface=0
                do f=1,nBocos
                    select case(BCType(f))
                    case(Symm)
                        faceKind=1
                    case(NSWallAdiabatic)
                        faceKind=2
                    case(FarField)
                        faceKind=3
                    case(Extrap)
                        faceKind=4
                    case(B2BMatch,BCNull)
                        cycle
                    case default
                        call terminate("P1","Unsupported SST face")
                    end select
                    nface=nface+1
                    associate(b=>BCData(f))
                        meta(:,nface)=[BCFaceID(f),b%icBeg,b%icEnd,b%jcBeg,b%jcEnd,faceKind]
                    end associate
                end do
                call p1_sst_setup(nn,nface,meta,[wInf(6),wInf(7),pklim,wInf(2:4), &
                    merge(one,zero,turbProd==vorticity),merge(one,zero,orderTurb==secondOrder), &
                    merge(one+(one-alfaTurb)/alfaTurb,one,turbRelax==turbRelaxImplicit), &
                    merge(alfaTurb,one,turbRelax==turbRelaxExplicit)])
                deallocate(meta)
            end if
            call bc_setup(nn)
        end do
        call registerMultiMaps()
        call rs_ready()
        allocate(residentMonitors(10,nDom))
        residentRunning=.true.
    end subroutine

    subroutine resident_cycle()
        use utils, only: terminate
        implicit none
        call terminate("P0","Only the dedicated loop may advance resident fields")
    end subroutine

    subroutine download_resident(last)
        implicit none
        logical, intent(in) :: last
        interface
            subroutine rs_output(final) bind(C,name='rs_output')
                use iso_c_binding
                integer(c_int), value :: final
            end subroutine
        end interface
        if (.not.residentRunning) return
        call rs_output(merge(1,0,last))
        if (last) then
            deallocate(residentMonitors)
            residentRunning=.false.
        end if
    end subroutine
