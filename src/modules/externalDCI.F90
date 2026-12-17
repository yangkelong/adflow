! Static, single-host DCI for the real, single-grid primal solver.
! Tables are sorted by peer and original DCI row, independent of partition.
module externalDCI
    use constants
    implicit none
    logical, save :: dciActive = .false.
    ! load, native assembly, donor search, flood, exchange, test, explicit cut
    integer(kind=intType), save :: dciCounts(7) = 0, dciVars(24) = 0
    integer(kind=intType), allocatable, save :: srcCell(:,:), dstCell(:,:)
    integer(kind=intType), allocatable, save :: ns(:), nr(:), ds(:), dr(:)
    real(kind=realType), allocatable, save :: tx(:), rx(:)

    ! A static table contains coordinates, never the addresses of the
    ! current variables. The probe, RK and SA each bind different fields.
    type, private :: transferPlan
        integer(kind=intType), allocatable :: reads(:,:), writes(:,:), route(:,:)
    end type
    type(transferPlan), save, private :: plans(0:2) ! DCI, first halo, both halos
    real(kind=realType), allocatable, save, private :: gpuTx(:), gpuRx(:)
    private :: buildPlan, transferLocal
integer, allocatable, save, private :: mgSendCounts(:,:), mgRecvCounts(:,:)
integer, allocatable, save, private :: mgSendDispls(:,:), mgRecvDispls(:,:)
integer, save, private :: mgRemoteSend(0:2) = 0, mgRemoteRecv(0:2) = 0
integer, save, private :: mgCommSize = 0
logical, save, private :: mgMapsRegistered = .false.
integer, parameter, private :: mgP0Info = -101, mgP0Handle = -102, mgP0Barrier = -103
integer, parameter, private :: mgP0Reduce = -104, mgP0ReduceSize = -105, mgP0MapInfo = -106
private :: mgBuildHaloMap, mgBuildDCIMap, mgMakeLocalPairs, mgCheckPeriodic
private :: mgSetRoutes, mgValidateCounts, mgSubmitMap, mgCount, mgExchange, mgP0Control

contains
    subroutine installDCI(src, dst, sends, recvs)
        use communication, only: nProc
        integer(kind=intType), intent(in) :: src(:,:), dst(:,:), sends(:), recvs(:)
        integer :: p
        srcCell = src
        dstCell = dst
        ns = sends
        nr = recvs
        allocate(ds(nProc),dr(nProc))
        ds(1)=0
        dr(1)=0
        do p=2,nProc
            ds(p)=ds(p-1)+ns(p-1)
            dr(p)=dr(p-1)+nr(p-1)
        end do
        allocate(tx(24*max(1,sum(ns))),rx(24*max(1,size(dst,2))))
        dciActive=.true.
        dciCounts(1)=dciCounts(1)+1
    end subroutine installDCI

subroutine registerMultiMaps()
    use communication, only: myID, nProc
    use utils, only: terminate
    implicit none

    ! rs_begin drops the previous device state before each new solver call.
    if (mgMapsRegistered) then
        deallocate(mgSendCounts, mgRecvCounts, mgSendDispls, mgRecvDispls)
        mgMapsRegistered = .false.
    end if
    if (nProc < 1 .or. myID < 0 .or. myID >= nProc) &
        call terminate("registerMultiMaps", "Invalid MPI communicator state")

    allocate(mgSendCounts(0:2,nProc), mgRecvCounts(0:2,nProc))
    allocate(mgSendDispls(0:2,nProc), mgRecvDispls(0:2,nProc))
    mgSendCounts = 0
    mgRecvCounts = 0
    mgSendDispls = 0
    mgRecvDispls = 0
    mgCommSize = nProc

    call mgBuildHaloMap()
    call mgBuildDCIMap()
    mgMapsRegistered = .true.
end subroutine registerMultiMaps

subroutine mgBuildHaloMap()
    use iso_c_binding, only: c_int
    use communication, only: commPatternCell_2nd, internalCell_2nd, myID, nProc
    use utils, only: terminate
    implicit none

    integer(kind=intType), allocatable :: rawSrc(:,:), rawDst(:,:)
    integer(c_int), allocatable :: localSrc(:,:), localDst(:,:)
    integer(c_int), allocatable :: mapSrc(:,:), mapDst(:,:)
    integer :: ncopy, nlocal, nSend, nRecv, nRouteSend, nRouteRecv
    integer :: p, route, m, row, count

    if (.not.allocated(commPatternCell_2nd) .or. .not.allocated(internalCell_2nd)) &
        call terminate("registerMultiMaps", "Second halo patterns are not initialized")
    if (size(commPatternCell_2nd) < 1 .or. size(internalCell_2nd) < 1) &
        call terminate("registerMultiMaps", "Missing second halo level one")

    associate (comm => commPatternCell_2nd(1), internal => internalCell_2nd(1))
        call mgCheckPeriodic(comm, internal)

        ncopy = mgCount(internal%ncopy)
        if (ncopy > 0) then
            if (.not.associated(internal%donorBlock) .or. &
                .not.associated(internal%donorIndices) .or. &
                .not.associated(internal%haloBlock) .or. &
                .not.associated(internal%haloIndices)) &
                call terminate("registerMultiMaps", "Incomplete local halo table")
            if (size(internal%donorBlock) < ncopy .or. &
                size(internal%haloBlock) < ncopy .or. &
                size(internal%donorIndices,1) < ncopy .or. &
                size(internal%haloIndices,1) < ncopy .or. &
                size(internal%donorIndices,2) < 3 .or. &
                size(internal%haloIndices,2) < 3) &
                call terminate("registerMultiMaps", "Invalid local halo dimensions")
        end if

        allocate(rawSrc(4,ncopy), rawDst(4,ncopy))
        do m = 1, ncopy
            rawSrc(1,m) = internal%donorBlock(m)
            rawSrc(2:4,m) = internal%donorIndices(m,1:3)
            rawDst(1,m) = internal%haloBlock(m)
            rawDst(2:4,m) = internal%haloIndices(m,1:3)
        end do
        call mgMakeLocalPairs(rawSrc, rawDst, .true., localSrc, localDst, nlocal)

        if (comm%nProcSend < 0_intType .or. comm%nProcRecv < 0_intType .or. &
            comm%nProcSend > nProc-1 .or. comm%nProcRecv > nProc-1) &
            call terminate("registerMultiMaps", "Invalid halo peer count")
        nRouteSend = int(comm%nProcSend)
        nRouteRecv = int(comm%nProcRecv)

        if (.not.associated(comm%indexSendProc) .or. &
            .not.associated(comm%indexRecvProc)) &
            call terminate("registerMultiMaps", "Missing halo peer indices")
        if (size(comm%indexSendProc) /= nProc .or. &
            size(comm%indexRecvProc) /= nProc .or. &
            lbound(comm%indexSendProc,1) /= 0 .or. &
            lbound(comm%indexRecvProc,1) /= 0) &
            call terminate("registerMultiMaps", "Invalid halo peer index dimensions")

        if (nRouteSend > 0) then
            if (.not.associated(comm%sendProc) .or. &
                .not.associated(comm%nsend) .or. &
                .not.associated(comm%sendList)) &
                call terminate("registerMultiMaps", "Incomplete halo send routes")
            if (size(comm%sendProc) < nRouteSend .or. &
                size(comm%nsend) < nRouteSend .or. &
                size(comm%sendList) < nRouteSend) &
                call terminate("registerMultiMaps", "Invalid halo send dimensions")
        end if
        if (nRouteRecv > 0) then
            if (.not.associated(comm%recvProc) .or. &
                .not.associated(comm%nrecv) .or. &
                .not.associated(comm%recvList)) &
                call terminate("registerMultiMaps", "Incomplete halo receive routes")
            if (size(comm%recvProc) < nRouteRecv .or. &
                size(comm%nrecv) < nRouteRecv .or. &
                size(comm%recvList) < nRouteRecv) &
                call terminate("registerMultiMaps", "Invalid halo receive dimensions")
        end if

        do route = 1, nRouteSend
            p = comm%sendProc(route)
            if (p < 0 .or. p >= nProc .or. p == myID) &
                call terminate("registerMultiMaps", "Invalid halo send peer")
            if (comm%indexSendProc(p) /= route) &
                call terminate("registerMultiMaps", "Inconsistent halo send peer index")
            count = mgCount(comm%nsend(route))
            if (count > 0) then
                if (.not.associated(comm%sendList(route)%block) .or. &
                    .not.associated(comm%sendList(route)%indices)) &
                    call terminate("registerMultiMaps", "Incomplete halo send list")
                if (size(comm%sendList(route)%block) < count .or. &
                    size(comm%sendList(route)%indices,1) < count .or. &
                    size(comm%sendList(route)%indices,2) < 3) &
                    call terminate("registerMultiMaps", "Invalid halo send list dimensions")
            end if
        end do
        do route = 1, nRouteRecv
            p = comm%recvProc(route)
            if (p < 0 .or. p >= nProc .or. p == myID) &
                call terminate("registerMultiMaps", "Invalid halo receive peer")
            if (comm%indexRecvProc(p) /= route) &
                call terminate("registerMultiMaps", "Inconsistent halo receive peer index")
            count = mgCount(comm%nrecv(route))
            if (count > 0) then
                if (.not.associated(comm%recvList(route)%block) .or. &
                    .not.associated(comm%recvList(route)%indices)) &
                    call terminate("registerMultiMaps", "Incomplete halo receive list")
                if (size(comm%recvList(route)%block) < count .or. &
                    size(comm%recvList(route)%indices,1) < count .or. &
                    size(comm%recvList(route)%indices,2) < 3) &
                    call terminate("registerMultiMaps", "Invalid halo receive list dimensions")
            end if
        end do

        do p = 0, nProc-1
            route = comm%indexSendProc(p)
            if (route == 0) cycle
            if (route < 0 .or. route > nRouteSend) &
                call terminate("registerMultiMaps", "Invalid halo send route")
            if (comm%sendProc(route) /= p) &
                call terminate("registerMultiMaps", "Mismatched halo send route")
            mgSendCounts(2,p+1) = mgCount(comm%nsend(route))
        end do
        do p = 0, nProc-1
            route = comm%indexRecvProc(p)
            if (route == 0) cycle
            if (route < 0 .or. route > nRouteRecv) &
                call terminate("registerMultiMaps", "Invalid halo receive route")
            if (comm%recvProc(route) /= p) &
                call terminate("registerMultiMaps", "Mismatched halo receive route")
            mgRecvCounts(2,p+1) = mgCount(comm%nrecv(route))
        end do
        call mgSetRoutes(2)
        nSend = mgRemoteSend(2)
        nRecv = mgRemoteRecv(2)

        if (nSend > huge(nlocal)-nlocal .or. nRecv > huge(nlocal)-nlocal) &
            call terminate("registerMultiMaps", "Halo map is too large")
        allocate(mapSrc(4,max(1,nlocal+nSend)))
        allocate(mapDst(4,max(1,nlocal+nRecv)))
        mapSrc = 0_c_int
        mapDst = 0_c_int
        if (nlocal > 0) then
            mapSrc(:,1:nlocal) = localSrc
            mapDst(:,1:nlocal) = localDst
        end if

        row = 0
        do p = 0, nProc-1
            route = comm%indexSendProc(p)
            if (route == 0) cycle
            do m = 1, mgSendCounts(2,p+1)
                row = row + 1
                mapSrc(1,nlocal+row) = int(comm%sendList(route)%block(m),c_int)
                mapSrc(2:4,nlocal+row) = int(comm%sendList(route)%indices(m,1:3),c_int)
            end do
        end do
        if (row /= nSend) call terminate("registerMultiMaps", "Halo send row mismatch")

        row = 0
        do p = 0, nProc-1
            route = comm%indexRecvProc(p)
            if (route == 0) cycle
            do m = 1, mgRecvCounts(2,p+1)
                row = row + 1
                mapDst(1,nlocal+row) = int(comm%recvList(route)%block(m),c_int)
                mapDst(2:4,nlocal+row) = int(comm%recvList(route)%indices(m,1:3),c_int)
            end do
        end do
        if (row /= nRecv) call terminate("registerMultiMaps", "Halo receive row mismatch")
    end associate

    call mgSubmitMap(2, nlocal, nSend, nRecv, mapSrc, mapDst)
end subroutine mgBuildHaloMap

subroutine mgBuildDCIMap()
    use iso_c_binding, only: c_int
    use communication, only: nProc
    use oversetData, only: oversetPresent
    use utils, only: terminate
    implicit none

    integer(kind=intType), allocatable :: rawSrc(:,:), rawDst(:,:)
    integer(c_int), allocatable :: localSrc(:,:), localDst(:,:)
    integer(c_int), allocatable :: mapSrc(:,:), mapDst(:,:)
    integer :: nlocal, nSend, nRecv, nRawSrc, nRawDst, p, m

    if (.not.dciActive) then
        if (oversetPresent) call terminate("registerMultiMaps", "Overset requires an active DCI map")
        allocate(mapSrc(4,1), mapDst(4,1))
        mapSrc = 0_c_int
        mapDst = 0_c_int
        call mgSubmitMap(0, 0, 0, 0, mapSrc, mapDst)
        return
    end if
    if (.not.allocated(srcCell) .or. .not.allocated(dstCell) .or. &
        .not.allocated(ns) .or. .not.allocated(nr) .or. &
        .not.allocated(ds) .or. .not.allocated(dr)) &
        call terminate("registerMultiMaps", "DCI tables are not initialized")
    if (size(srcCell,1) /= 4 .or. size(dstCell,1) /= 4 .or. &
        size(ns) /= nProc .or. size(nr) /= nProc .or. &
        size(ds) /= nProc .or. size(dr) /= nProc) &
        call terminate("registerMultiMaps", "Invalid DCI table dimensions")

    do p = 1, nProc
        mgSendCounts(0,p) = mgCount(ns(p))
        mgRecvCounts(0,p) = mgCount(nr(p))
    end do
    call mgSetRoutes(0)
    do p = 1, nProc
        if (ds(p) /= mgSendDispls(0,p) .or. dr(p) /= mgRecvDispls(0,p)) &
            call terminate("registerMultiMaps", "Inconsistent DCI displacements")
    end do

    nSend = mgRemoteSend(0)
    nRecv = mgRemoteRecv(0)
    if (nSend > size(srcCell,2) .or. nRecv > size(dstCell,2)) &
        call terminate("registerMultiMaps", "DCI remote rows exceed native tables")
    nRawSrc = size(srcCell,2) - nSend
    nRawDst = size(dstCell,2) - nRecv
    if (nRawSrc /= nRawDst) &
        call terminate("registerMultiMaps", "DCI local donor/receptor mismatch")

    allocate(rawSrc(4,nRawSrc), rawDst(4,nRawDst))
    do m = 1, nRawSrc
        rawSrc(:,m) = srcCell(:,nSend+m)
        rawDst(:,m) = dstCell(:,nRecv+m)
    end do
    call mgMakeLocalPairs(rawSrc, rawDst, .false., localSrc, localDst, nlocal)

    if (nSend > huge(nlocal)-nlocal .or. nRecv > huge(nlocal)-nlocal) &
        call terminate("registerMultiMaps", "DCI map is too large")
    allocate(mapSrc(4,max(1,nlocal+nSend)))
    allocate(mapDst(4,max(1,nlocal+nRecv)))
    mapSrc = 0_c_int
    mapDst = 0_c_int
    if (nlocal > 0) then
        mapSrc(:,1:nlocal) = localSrc
        mapDst(:,1:nlocal) = localDst
    end if
    do m = 1, nSend
        mapSrc(:,nlocal+m) = int(srcCell(:,m),c_int)
    end do
    do m = 1, nRecv
        mapDst(:,nlocal+m) = int(dstCell(:,m),c_int)
    end do

    call mgSubmitMap(0, nlocal, nSend, nRecv, mapSrc, mapDst)
end subroutine mgBuildDCIMap

subroutine mgMakeLocalPairs(rawSrc, rawDst, ordered, src, dst, nlocal)
    use iso_c_binding, only: c_int
    use utils, only: terminate
    implicit none

    integer(kind=intType), intent(in) :: rawSrc(:,:), rawDst(:,:)
    logical, intent(in) :: ordered
    integer(c_int), allocatable, intent(out) :: src(:,:), dst(:,:)
    integer, intent(out) :: nlocal
    type(transferPlan) :: plan
    integer :: m, readSlot, writeSlot

    if (size(rawSrc,1) /= 4 .or. size(rawDst,1) /= 4 .or. &
        size(rawSrc,2) /= size(rawDst,2)) &
        call terminate("registerMultiMaps", "Invalid local transfer table")
    call buildPlan(plan, rawSrc, rawDst, ordered)

    nlocal = size(plan%route,2)
    if (size(plan%route,1) /= 2 .or. size(plan%writes,2) /= nlocal) &
        call terminate("registerMultiMaps", "Invalid local transfer plan")
    allocate(src(4,nlocal), dst(4,nlocal))
    do m = 1, nlocal
        readSlot = int(plan%route(1,m)) + 1
        writeSlot = int(plan%route(2,m)) + 1
        if (readSlot < 1 .or. readSlot > size(plan%reads,2) .or. &
            writeSlot < 1 .or. writeSlot > size(plan%writes,2)) &
            call terminate("registerMultiMaps", "Invalid local transfer route")
        src(1,m) = int(plan%reads(1,readSlot),c_int)
        src(2:4,m) = int(plan%reads(2:4,readSlot)-1_intType,c_int)
        dst(1,m) = int(plan%writes(1,writeSlot),c_int)
        dst(2:4,m) = int(plan%writes(2:4,writeSlot)-1_intType,c_int)
    end do
end subroutine mgMakeLocalPairs

subroutine mgCheckPeriodic(comm, internal)
    use communication, only: commType, internalCommType
    use utils, only: terminate
    implicit none

    type(commType), intent(in) :: comm
    type(internalCommType), intent(in) :: internal
    real(kind=realType) :: identity(3,3)
    integer :: p

    identity = zero
    identity(1,1) = one
    identity(2,2) = one
    identity(3,3) = one

    if (comm%nPeriodic < 0_intType .or. internal%nPeriodic < 0_intType) &
        call terminate("registerMultiMaps", "Invalid periodic data count")
    if (comm%nPeriodic > 0_intType) then
        if (.not.associated(comm%periodicData)) &
            call terminate("registerMultiMaps", "Missing external periodic data")
        if (size(comm%periodicData) < comm%nPeriodic) &
            call terminate("registerMultiMaps", "Invalid external periodic data")
        do p = 1, int(comm%nPeriodic)
            if (any(comm%periodicData(p)%rotMatrix /= identity)) &
                call terminate("registerMultiMaps", "Periodic rotation is unsupported")
        end do
    end if
    if (internal%nPeriodic > 0_intType) then
        if (.not.associated(internal%periodicData)) &
            call terminate("registerMultiMaps", "Missing internal periodic data")
        if (size(internal%periodicData) < internal%nPeriodic) &
            call terminate("registerMultiMaps", "Invalid internal periodic data")
        do p = 1, int(internal%nPeriodic)
            if (any(internal%periodicData(p)%rotMatrix /= identity)) &
                call terminate("registerMultiMaps", "Periodic rotation is unsupported")
        end do
    end if
end subroutine mgCheckPeriodic

subroutine mgSetRoutes(kind)
    use communication, only: myID, nProc
    use utils, only: terminate
    implicit none

    integer, intent(in) :: kind
    integer :: p, sendOffset, recvOffset

    if (kind /= 0 .and. kind /= 2) call terminate("registerMultiMaps", "Invalid map kind")
    if (size(mgSendCounts,2) /= nProc .or. size(mgRecvCounts,2) /= nProc) &
        call terminate("registerMultiMaps", "Invalid route table dimensions")
    if (mgSendCounts(kind,myID+1) /= 0 .or. mgRecvCounts(kind,myID+1) /= 0) &
        call terminate("registerMultiMaps", "Self routes must be local rows")

    sendOffset = 0
    recvOffset = 0
    do p = 1, nProc
        if (mgSendCounts(kind,p) < 0 .or. mgRecvCounts(kind,p) < 0) &
            call terminate("registerMultiMaps", "Negative route count")
        mgSendDispls(kind,p) = sendOffset
        mgRecvDispls(kind,p) = recvOffset
        if (mgSendCounts(kind,p) > huge(sendOffset)-sendOffset .or. &
            mgRecvCounts(kind,p) > huge(recvOffset)-recvOffset) &
            call terminate("registerMultiMaps", "Route count overflow")
        sendOffset = sendOffset + mgSendCounts(kind,p)
        recvOffset = recvOffset + mgRecvCounts(kind,p)
    end do
    mgRemoteSend(kind) = sendOffset
    mgRemoteRecv(kind) = recvOffset
end subroutine mgSetRoutes

subroutine mgValidateCounts(kind)
    use communication, only: ADflow_comm_world, nProc
    use utils, only: EChk, terminate
    implicit none

    integer, intent(in) :: kind
    integer, allocatable :: sendCounts(:), recvCounts(:), peerSendCounts(:)
    integer :: ierr, p

    allocate(sendCounts(nProc), recvCounts(nProc), peerSendCounts(nProc))
    sendCounts = mgSendCounts(kind,:)
    recvCounts = mgRecvCounts(kind,:)
    peerSendCounts = 0
    call MPI_Alltoall(sendCounts, 1, mpi_integer, peerSendCounts, 1, mpi_integer, &
                      ADflow_comm_world, ierr)
    call EChk(ierr, __FILE__, __LINE__)
    do p = 1, nProc
        if (peerSendCounts(p) /= recvCounts(p)) &
            call terminate("registerMultiMaps", "Mismatched peer send/receive counts")
    end do
end subroutine mgValidateCounts

subroutine mgSubmitMap(kind, nlocal, nsend, nrecv, src, dst)
    use iso_c_binding, only: c_int, c_funptr, c_funloc
    use utils, only: terminate
    implicit none

    integer, intent(in) :: kind, nlocal, nsend, nrecv
    integer(c_int), intent(in) :: src(:,:), dst(:,:)
    type(c_funptr) :: callback

    interface
        subroutine mg_map(kind, nlocal, nsend, nrecv, src, dst, exchange) &
            bind(C, name="mg_map")
            use iso_c_binding, only: c_int, c_funptr
            integer(c_int), value :: kind, nlocal, nsend, nrecv
            integer(c_int), intent(in) :: src(*), dst(*)
            type(c_funptr), value :: exchange
        end subroutine mg_map
    end interface

    if (kind /= 0 .and. kind /= 2) call terminate("registerMultiMaps", "Invalid map kind")
    if (nlocal < 0 .or. nsend < 0 .or. nrecv < 0) &
        call terminate("registerMultiMaps", "Negative map size")
    if (nsend /= mgRemoteSend(kind) .or. nrecv /= mgRemoteRecv(kind)) &
        call terminate("registerMultiMaps", "Map size disagrees with routes")
    if (nsend > huge(nlocal)-nlocal .or. nrecv > huge(nlocal)-nlocal) &
        call terminate("registerMultiMaps", "Map size overflow")
    if (size(src,1) /= 4 .or. size(dst,1) /= 4 .or. &
        size(src,2) < nlocal+nsend .or. size(dst,2) < nlocal+nrecv) &
        call terminate("registerMultiMaps", "Invalid map array dimensions")
    if (nlocal > huge(0_c_int) .or. nsend > huge(0_c_int) .or. &
        nrecv > huge(0_c_int)) call terminate("registerMultiMaps", "C map size overflow")

    call mgValidateCounts(kind)
    callback = c_funloc(mgExchange)
    call mg_map(int(kind,c_int), int(nlocal,c_int), int(nsend,c_int), &
                int(nrecv,c_int), src, dst, callback)
end subroutine mgSubmitMap

integer function mgCount(value) result(count)
    use utils, only: terminate
    implicit none

    integer(kind=intType), intent(in) :: value

    if (value < 0_intType .or. value > int(huge(0),intType)) &
        call terminate("registerMultiMaps", "Invalid or excessive route count")
    count = int(value)
end function mgCount

subroutine mgExchange(kind, width, tx, rx) bind(C, name="mg_exchange")
    use iso_c_binding, only: c_double, c_int
    use communication, only: ADflow_comm_world, nProc
    use utils, only: EChk, terminate
    implicit none

    integer(c_int), value :: kind, width
    real(c_double), intent(inout) :: tx(*), rx(*)
    integer :: k, w, ierr

    if (kind < 0_c_int) then
        call mgP0Control(kind, width, tx, rx)
        return
    end if
    if (kind == 0_c_int) then
        k = 0
    else if (kind == 2_c_int) then
        k = 2
    else
        call terminate("mg_exchange", "Invalid map kind")
    end if
    if (width < 1_c_int) call terminate("mg_exchange", "Invalid channel count")
    w = int(width)

    if (.not.allocated(mgSendCounts) .or. .not.allocated(mgRecvCounts) .or. &
        .not.allocated(mgSendDispls) .or. .not.allocated(mgRecvDispls)) &
        call terminate("mg_exchange", "Routes are not initialized")
    if (mgCommSize /= nProc .or. size(mgSendCounts,2) /= nProc .or. &
        size(mgRecvCounts,2) /= nProc) &
        call terminate("mg_exchange", "MPI communicator size changed")
    if (mgRemoteSend(k) > 0) then
        if (w > huge(0)/mgRemoteSend(k)) call terminate("mg_exchange", "Send size overflow")
    end if
    if (mgRemoteRecv(k) > 0) then
        if (w > huge(0)/mgRemoteRecv(k)) call terminate("mg_exchange", "Receive size overflow")
    end if

    ! The C callback receives pinned buffers and contiguous FP64 entries.
    ! No pageable intermediate or additional field copy is needed.
    if (realType /= c_double) call terminate("mg_exchange", "FP64 required")
    call MPI_Alltoallv(tx, w*mgSendCounts(k,:), w*mgSendDispls(k,:), adflow_real, &
                       rx, w*mgRecvCounts(k,:), w*mgRecvDispls(k,:), adflow_real, &
                       ADflow_comm_world, ierr)
    call EChk(ierr, __FILE__, __LINE__)
end subroutine mgExchange

subroutine mgP0Control(kind, width, tx, rx)
    use iso_c_binding, only: c_double, c_int
    use communication, only: ADflow_comm_world, myID, nProc
    use utils, only: EChk, terminate
    implicit none

    integer(c_int), value :: kind, width
    real(c_double), intent(inout) :: tx(*), rx(*)
    integer :: ierr, peer, w
    integer :: status(MPI_STATUS_SIZE)

    if (nProc < 1 .or. nProc > 2 .or. myID < 0 .or. myID >= nProc) &
        call terminate("mg_exchange", "P0 transport requires one or two valid MPI ranks")
    if (mgCommSize /= nProc) call terminate("mg_exchange", "MPI communicator size changed")
    w = int(width)

    select case (kind)
    case (mgP0Info)
        if (w /= 3) call terminate("mg_exchange", "Invalid P0 process info width")
        if (realType /= c_double) call terminate("mg_exchange", "FP64 required")
        tx(1) = real(myID,c_double)
        tx(3) = real(nProc,c_double)
        call MPI_Allgather(tx, w, adflow_real, rx, w, adflow_real, ADflow_comm_world, ierr)
        call EChk(ierr, __FILE__, __LINE__)
    case (mgP0Handle)
        if (w <= 0) call terminate("mg_exchange", "Invalid CUDA IPC handle size")
        call MPI_Allgather(tx, w, MPI_BYTE, rx, w, MPI_BYTE, ADflow_comm_world, ierr)
        call EChk(ierr, __FILE__, __LINE__)
    case (mgP0Barrier)
        if (w /= 0) call terminate("mg_exchange", "Invalid P0 barrier width")
        call MPI_Barrier(ADflow_comm_world, ierr)
        call EChk(ierr, __FILE__, __LINE__)
    case (mgP0Reduce)
        if (nProc /= 2 .or. w <= 0) call terminate("mg_exchange", "Invalid staged P0 reduction")
        if (realType /= c_double) call terminate("mg_exchange", "FP64 required")
        peer = 1-myID
        call MPI_Sendrecv(tx, w, adflow_real, peer, 17713, &
                          rx, w, adflow_real, peer, 17713, &
                          ADflow_comm_world, status, ierr)
        call EChk(ierr, __FILE__, __LINE__)
    case (mgP0ReduceSize)
        if (nProc /= 2 .or. w /= 2) call terminate("mg_exchange", "Invalid P0 reduction size")
        if (realType /= c_double) call terminate("mg_exchange", "FP64 required")
        call MPI_Allgather(tx, w, adflow_real, rx, w, adflow_real, ADflow_comm_world, ierr)
        call EChk(ierr, __FILE__, __LINE__)
    case (mgP0MapInfo)
        if (nProc /= 2 .or. w /= 3) call terminate("mg_exchange", "Invalid P0 map info")
        if (realType /= c_double) call terminate("mg_exchange", "FP64 required")
        call MPI_Allgather(tx, w, adflow_real, rx, w, adflow_real, ADflow_comm_world, ierr)
        call EChk(ierr, __FILE__, __LINE__)
    case default
        call terminate("mg_exchange", "Unknown P0 control kind")
    end select
end subroutine mgP0Control

    subroutine exchangeDCI(nvar)
        use block, only: flowDoms
        use communication, only: adflow_comm_world, nProc
        use gpu_bridge, only: gpu_enabled
        use utils, only: EChk, terminate
        integer(kind=intType), intent(in) :: nvar
        integer(kind=intType) :: m, c, b, i, j, k, p
        integer :: ierr
        if (nvar<1.or.nvar>size(dciVars)) call terminate("exchangeDCI","Invalid number of channels")
        dciCounts(5)=dciCounts(5)+1
        dciVars(nvar)=dciVars(nvar)+1
        if (gpu_enabled()/=0 .and. nProc==1 .and. sum(ns)==0 .and. sum(nr)==0) then
            if (size(srcCell,2)/=size(dstCell,2)) call terminate("exchangeDCI","Expected one host per receptor")
            if (size(dstCell,2)==0) return
            if (.not.allocated(plans(0)%route)) call buildPlan(plans(0),srcCell,dstCell,.false.)
            call transferLocal(0,nvar)
            return
        end if
        ! realCommVars uses lower bound one for the block's zero-based halo array.
        do m=1,sum(ns)
            b=srcCell(1,m)
            i=srcCell(2,m)+1
            j=srcCell(3,m)+1
            k=srcCell(4,m)+1
            do c=1,nvar
                tx(nvar*(m-1)+c)=flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)
            end do
        end do
        ! Self entries are last and are copied locally (no MPI self message).
        do m=1,size(dstCell,2)-sum(nr)
            p=sum(ns)+m
            b=srcCell(1,p)
            i=srcCell(2,p)+1
            j=srcCell(3,p)+1
            k=srcCell(4,p)+1
            do c=1,nvar
                rx(nvar*(sum(nr)+m-1)+c)=flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)
            end do
        end do
        call MPI_Alltoallv(tx,nvar*ns,nvar*ds,adflow_real,rx,nvar*nr,nvar*dr,adflow_real,adflow_comm_world,ierr)
        call EChk(ierr,__FILE__,__LINE__)
        do m=1,size(dstCell,2)
            b=dstCell(1,m)
            i=dstCell(2,m)+1
            j=dstCell(3,m)+1
            k=dstCell(4,m)+1
            do c=1,nvar
                flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)=rx(nvar*(m-1)+c)
            end do
        end do
    end subroutine exchangeDCI

    logical function gpuCellHalo(nvar,level,sps,internal)
        use gpu_bridge, only: gpu_enabled
        use communication, only: nProc, internalCommType, internalCell_1st, internalCell_2nd
        integer(kind=intType), intent(in) :: nvar,level,sps
        type(internalCommType), intent(in) :: internal
        integer(kind=intType), allocatable :: src(:,:),dst(:,:)
        integer :: kindId,n,d

        gpuCellHalo=.false.
        if (gpu_enabled()==0 .or. .not.dciActive .or. nProc/=1 .or. level/=1 .or. sps/=1) return
        n=internal%ncopy
        if (n<=0 .or. nvar<=0) return
        if (associated(internal%donorBlock,internalCell_1st(level)%donorBlock)) then
            kindId=1
        else if (associated(internal%donorBlock,internalCell_2nd(level)%donorBlock)) then
            kindId=2
        else
            return
        end if
        if (.not.allocated(plans(kindId)%route)) then
            allocate(src(4,n),dst(4,n))
            src(1,:)=internal%donorBlock(1:n)
            dst(1,:)=internal%haloBlock(1:n)
            do d=1,3
                src(1+d,:)=internal%donorIndices(1:n,d)
                dst(1+d,:)=internal%haloIndices(1:n,d)
            end do
            call buildPlan(plans(kindId),src,dst,.true.)
        end if
        call transferLocal(kindId,nvar)
        gpuCellHalo=.true.
    end function gpuCellHalo

    subroutine buildPlan(plan,src,dst,ordered)
        use block, only: flowDoms,nDom
        use utils, only: terminate
        type(transferPlan), intent(out) :: plan
        integer(kind=intType), intent(in) :: src(:,:),dst(:,:)
        logical, intent(in) :: ordered
        integer, allocatable :: lastWrite(:),readSlot(:),writeSlot(:),origin(:)
        integer :: base(nDom+1),b,i,j,k,m,key,r,nread,nwrite,n

        ! Flat keys include two halo layers and are used only at setup.
        base(1)=0
        do b=1,nDom
            associate (blk=>flowDoms(b,1,1))
                base(b+1)=base(b)+(blk%ib+1)*(blk%jb+1)*(blk%kb+1)
            end associate
        end do
        n=size(src,2)
        allocate(lastWrite(base(nDom+1)),readSlot(base(nDom+1)),writeSlot(n),origin(n))
        lastWrite=0
        readSlot=0
        writeSlot=0
        do m=1,n
            key=cellKey(src(:,m))
            origin(m)=key
            ! CPU halo copies are sequential. A later row may read an
            ! earlier write. DCI instead snapshots all donors up front.
            if (ordered .and. lastWrite(key)>0) origin(m)=origin(lastWrite(key))
            lastWrite(cellKey(dst(:,m)))=m
        end do
        ! Resolve repeated destinations before the GPU scatter, so each
        ! output is written once. Stage each distinct source only once.
        do key=1,size(lastWrite)
            r=lastWrite(key)
            if (r>0) readSlot(origin(r))=1
        end do
        allocate(plan%reads(4,count(readSlot>0)),plan%writes(4,count(lastWrite>0)))
        nread=0
        nwrite=0
        do b=1,nDom
            key=base(b)
            do k=1,flowDoms(b,1,1)%kb+1
                do j=1,flowDoms(b,1,1)%jb+1
                    do i=1,flowDoms(b,1,1)%ib+1
                        key=key+1
                        if (readSlot(key)>0) then
                            nread=nread+1
                            readSlot(key)=nread
                            plan%reads(:,nread)=[b,i,j,k]
                        end if
                        r=lastWrite(key)
                        if (r>0) then
                            nwrite=nwrite+1
                            writeSlot(r)=nwrite
                            plan%writes(:,nwrite)=[b,i,j,k]
                        end if
                    end do
                end do
            end do
        end do
        allocate(plan%route(2,nwrite))
        r=0
        do m=1,n
            if (writeSlot(m)==0) cycle
            r=r+1
            plan%route(:,r)=[readSlot(origin(m))-1,writeSlot(m)-1]
        end do
    contains
        integer function cellKey(cell)
            integer(kind=intType), intent(in) :: cell(4)
            integer :: blockId
            blockId=cell(1)
            if (blockId<1 .or. blockId>nDom) call terminate("buildPlan","Invalid local block")
            associate (blk=>flowDoms(blockId,1,1))
                if (any(cell(2:4)<0) .or. any(cell(2:4)>[blk%ib,blk%jb,blk%kb])) &
                    call terminate("buildPlan","Invalid local cell")
                cellKey=base(blockId)+1+cell(2)+(blk%ib+1)*(cell(3)+(blk%jb+1)*cell(4))
            end associate
        end function
    end subroutine buildPlan

    subroutine transferLocal(kindId,nvar)
        use iso_c_binding, only: c_double,c_int
        use block, only: flowDoms
        integer(kind=intType), intent(in) :: kindId,nvar
        integer :: nread,nwrite,b,i,j,k,c,m
        interface
            subroutine adflow_gpu_exchange(stage,channels,nin,nout,route,src,dst) bind(C)
                import :: c_int,c_double
                integer(c_int), value :: stage,channels,nin,nout
                integer(c_int), intent(in) :: route(*)
                real(c_double), intent(in) :: src(*)
                real(c_double), intent(out) :: dst(*)
            end subroutine
        end interface
        associate (plan=>plans(kindId))
            nread=size(plan%reads,2)
            nwrite=size(plan%writes,2)
            if (allocated(gpuTx)) then
                if (size(gpuTx)<nread*nvar) deallocate(gpuTx)
            end if
            if (allocated(gpuRx)) then
                if (size(gpuRx)<nwrite*nvar) deallocate(gpuRx)
            end if
            if (.not.allocated(gpuTx)) allocate(gpuTx(nread*nvar))
            if (.not.allocated(gpuRx)) allocate(gpuRx(nwrite*nvar))
            do m=1,nread
                b=plan%reads(1,m)
                i=plan%reads(2,m)
                j=plan%reads(3,m)
                k=plan%reads(4,m)
                do c=1,nvar
                    gpuTx(nvar*(m-1)+c)=flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)
                end do
            end do
            call adflow_gpu_exchange(kindId,nvar,nread,nwrite,plan%route,gpuTx,gpuRx)
            do m=1,nwrite
                b=plan%writes(1,m)
                i=plan%writes(2,m)
                j=plan%writes(3,m)
                k=plan%writes(4,m)
                do c=1,nvar
                    flowDoms(b,1,1)%realCommVars(c)%var(i,j,k)=gpuRx(nvar*(m-1)+c)
                end do
            end do
        end associate
    end subroutine transferLocal
end module externalDCI
