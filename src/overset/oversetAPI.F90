module oversetAPI
    use externalDCI, only: dciCounts
    !       computeOversetInterpolation is the top level routine that
    !       implements the implicit hole cutting method for determing
    !       overset grid connectivitiies. It operates on a given multigrid
    !       level and spectral instance
    !       本模块实现隐式挖洞（Implicit Hole Cutting, IHC）算法，
    !       用于确定重叠网格（overset grid）的连通性。核心子程序 oversetComm
    !       在指定的多重网格层级和谱方法实例上运行，完成 donor-receiver 搜索、
    !       质量评估、 flooding 迭代以及最终的通信结构建立。
contains
    subroutine oversetComm(level, firstTime, coarseLevel, closedFamList)
        ! oversetComm 是 overset 模块的主入口子程序。
        ! 负责协调整个 IHC 流程，包括：
        !   1. 初始化 stencils
        !   2. 计算各 block 的轴对齐包围盒（AABB）并全局广播
        !   3. 构建全局稀疏重叠矩阵（overlap matrix）
        !   4. 负载均衡与通信模式确定
        !   5. 非阻塞 MPI 发送/接收 oBlock（ADT 树）和 oFringe（搜索点）
        !   6. 执行 donor 搜索（fringeSearch）
        !   7. 隐式挖洞迭代：确定 receiver、flooding、标记 donor
        !   8. 建立最终的 overset 通信结构
        !   9. 检查 orphan 并设置 fail 标志

        use constants
        use communication, only: adflow_comm_world, sendRequests, &
                                 recvRequests, sendBuffer, recvBuffer, commPatternCell_2nd, &
                                 internalCell_2nd, sendBufferSize, recvBufferSize, myid, &
                                 nProc
        use blockPointers, only: flowDoms, nDom, fringeType, fringes, &
                                 il, jl, kl, ie, je, ke, x, nx, ny, nz, iBlank, globalCell, ib, jb, kb, nDonors, &
                                 vol, fringePtr, forcedRecv, status, nbkglobal, si, sj, sk
        use oversetData, only: CSRMatrix, oversetBlock, oversetFringe, &
                               oversetWall, nClusters, cumDomProc, localWallFringes, nDomTotal, &
                               nLocalWallFringe, clusterWalls, oversetPresent, nDomProc, &
                               overlapMatrix, tmpFringePtr, oversetTimes
        use cgnsGrid, only: cgnsDoms
        use stencils, only: N_visc_drdw, visc_drdw_stencil
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use adtBuild, only: destroySerialQuad
        use inputOverset, onlY: useoversetLoadBalance, overlapFactor, nRefine, backgroundVolScale, &
                                useOversetWallScaling
        use utils, only: EChk, setPointers, setBufferSizes, terminate, returnFail, mynorm2
        use surfaceFamilies, only: BCFamGroups
        use kdtree2_module, onlY: kdtree2_create, kdtree2destroy
        use oversetInitialization, only: initializeOBlock, initializeOFringes, initializeStatus, &
                                         reInitializeStatus
        use oversetCommUtilities, only: recvOBlock, recvOFringe, getCommPattern, getOSurfCommPattern, &
                                        emptyOversetComm, exchangeStatusTranspose, exchangeStatus, oversetLoadBalance, &
                                        exchangeFringes, sendOFringe, sendOBlock, setupFringeGlobalInd, &
                                        getFringeReturnSizes
        use oversetUtilities, only: isCompute, checkOverset, irregularCellCorrection, &
                                    fringeReduction, transposeOverlap, setIBlankArray, &
                                    deallocateOFringes, deallocateoBlocks, &
                                    deallocateOSurfs, deallocateCSRMatrix, &
                                    setIsCompute, getWorkArray, flagForcedRecv, &
                                    qsortFringeType, isReceiver, setIsReceiver, &
                                    addToFringeList, printOverlapMatrix, &
                                    tic, toc, unwindIndex, windIndex, isFloodSeed, &
                                    isFlooded, wallsOnBlock
        use oversetPackingRoutines, only: packOFringe, packOBlock, unpackOFringe, unpackOBlock, &
                                          getOFringeBufferSizes, getOBlockBufferSizes, getOSurfBufferSizes
        implicit none

        ! Input Parameters
        integer(kind=intType), intent(in) :: level          ! 多重网格级别
        logical :: firstTime, coarseLevel
        integer(kind=intType) :: sps
        integer(kind=intType), intent(in) :: closedFamList(:)

        ! Local Variables
        integer(kind=intType) :: i, ii, j, jj, k, kk, i_stencil, curI, curJ, curK, mInt
        integer(kind=intType) :: m, iSize, iStart, iEnd, index, rSize, iFringe
        integer(kind=intType) :: iDom, jDom, iDim, nReal, iCol
        integer(kind=intType) :: nn, mm, n, ierr, iProc, iRefine
        integer(kind=intType) :: iWork, nWork, nLocalFringe, totalOrphans
        integer(kind=intType) :: myBlock, myINdex, dIndex, donorBlock, donorProc, absDBlock
        real(kind=realType) :: startTime, endTime, curQuality, aspect(3), fact
        logical :: localChanged, globalChanged, wallsPresent

        type(CSRMatrix), pointer :: overlap
        type(CSRMatrix) :: overlapTranspose

        integer(kind=intType), dimension(:), allocatable :: cumFringeRecv, fringeRecvSizes
        integer(kind=intType), dimension(:, :), allocatable :: work, tmpInt2D
        integer(kind=intType), dimension(:), pointer :: wallFamList
        real(kind=realType), dimension(:), allocatable :: tmpReal
        real(kind=realType), dimension(:, :), allocatable :: xMin, xMax

        logical, dimension(:), allocatable :: oBlockReady, oFringeReady

        type(oversetBlock), dimension(:), allocatable :: oBlocks
        type(oversetFringe), dimension(:), allocatable :: oFringes
        type(oversetWall), pointer :: wall
        type(fringeType), dimension(:), allocatable :: localFringes
        type(fringeType) :: fringe

        ! MPI/Communication related
        integer mpiStatus(MPI_STATUS_SIZE)
        integer(kind=intType) :: MAGIC, source, tag, sendCount, recvCount
        integer(kind=intType) :: nOFringeSend, nOFringeRecv
        integer(kind=intType) :: nOBlockSend, nOBlockRecv
        integer(kind=intType) :: nOSurfSend, nOSurfRecv
        logical :: flag, invalid

        integer(kind=intType), dimension(:, :), allocatable :: oBlockSendList, oBlockRecvList
        integer(kind=intType), dimension(:, :), allocatable :: oFringeSendList, oFringeRecvList
        integer(kind=intType), dimension(:, :), allocatable :: bufSizes, recvInfo
        integer(kind=intType), dimension(:), allocatable :: intRecvBuf
        real(kind=realType), dimension(:), allocatable :: realRecvBuf

        ! -----------------------------------------------------------------
        ! Step 1: Initializaion: Make sure the stencils are initialized.
        ! 步骤1：初始化。确保插值模板（stencils）已初始化。
        ! -----------------------------------------------------------------

        dciCounts(2)=dciCounts(2)+1
        call initialize_stencils()

        ! -----------------------------------------------------------------
        ! Step 2: Communicate the block size info to everyone. Also generate
        ! cumDomProc which is the cumulative form. This will make our lives
        ! easier a little later on with indexing. (Routine below)
        ! 步骤2：将各 block 的尺寸信息广播到所有进程。
        ! 同时生成 cumDomProc（累积索引数组），便于后续全局索引计算。
        ! -----------------------------------------------------------------

        ! If there is not overset meshes present, just make an empty comm
        ! structure and call it a day.
        ! 若无 overset 网格存在，仅创建空的通信结构并直接返回。
        if (.not. oversetPresent) then
            do sps = 1, nTimeIntervalsSpectral
                call emptyOversetComm(level, sps)

                do nn = 1, nDom
                    flowDoms(nn, level, sps)%nOrphans = 0
                    if (.not. associated(flowDoms(nn, level, sps)%iblank)) then
                        i = flowDoms(nn, level, sps)%ib
                        j = flowDoms(nn, level, sps)%jb
                        k = flowDoms(nn, level, sps)%kb

                        allocate (flowDoms(nn, level, sps)%iblank(0:i, 0:j, 0:k))
                        flowDoms(nn, level, sps)%iblank = 1
                    end if
                    do mm = 1, flowDoms(nn, level, sps)%nBocos
                        flowDoms(nn, level, sps)%BCData(mm)%iblank = 1
                    end do
                end do
            end do
            return
        end if

        ! Determine the magic number which is actually the same as
        ! nDomTotal. nDomTotal is guaranteed to be greater than or equal to
        ! nProc. This will be used to space out tags on communications to
        ! make sure they do not overlap.
        ! 计算 magic number，它实际上等于 nDomTotal。nDomTotal 保证大于等于 nProc。
        ! 该值用于在通信中分隔标签（tag），确保不同通信的标签不会重叠。
        MAGIC = nDomTotal

        ! Zero out all the timers
        ! 重置所有计时器为零
        oversetTimes = zero

        call MPI_barrier(adflow_comm_world, ierr)
        call tic(iTotal)
        ! Master SPS loop
        ! 主 SPS（谱方法）循环，用于处理多重网格/谱层。
        spectralLoop: do sps = 1, nTimeIntervalsSpectral

            ! Set a pointer to make the code easier to read
            ! 设置指针指向当前多重网格层级和谱实例的重叠矩阵，便于后续代码阅读。
            overlap => overlapMatrix(level, sps)

            ! -----------------------------------------------------------------
            ! Step 4: Compute the 3D axis oriented bounding boxes for each block
            ! and communicate then to everyone. Also determine communicate the
            ! minimum volume for each block to everyone.  (Routine below)
            ! 步骤4：计算每个 block 的 3D 轴对齐包围盒（AABB），
            ! 并通过 MPI_Allgatherv 广播到所有进程。同时广播每个 block 的最小体积。
            ! 这是后续快速排除无重叠 block 对的关键优化。
            ! -----------------------------------------------------------------

            call tic(iBoundingBox)
            allocate (xMin(3, nDomTotal), xMax(3, nDomTotal))
            call computeDomainBoundingBoxes
            call toc(iBoundingBox)

            ! -----------------------------------------------------------------
            ! Step 8: Build a global sparse matrix representation of the overlap
            ! matrix.  Every processor will have the same sparse matrix
            ! representation when it is finished. (Routine below)
            ! 步骤8：构建全局稀疏重叠矩阵（CSR 格式）。
            ! 该矩阵的每一行代表一个 block（receiver），每一列代表可能与之重叠的
            ! block（donor）。矩阵元素表示搜索成本或实际耗时。所有进程最终持有
            ! 相同的全局矩阵视图，这是负载均衡和通信模式确定的基础。
            ! -----------------------------------------------------------------
            call tic(iBuildOverlap)
            if (firstTime) then
                call deallocateCSRMatrix(overlap)
                call buildGlobalSparseOverlap(overlap)
            end if

            ! -----------------------------------------------------------------
            ! Step 8: This is going to put the number of searches (coordinates)
            ! in for the costs.  Eventually we need to use the previous time,
            ! but that is going to be tricky since the sparsity structure of the
            ! overlap matrix could change....:-(
            ! -----------------------------------------------------------------

            ! Loop over by blocks and the owned cells on my blocks. This will
            ! determine which of my coordinates need to be searched on a
            ! given block.
            ! 遍历本进程拥有的所有 block 及其内部 cell。
            ! 这将确定哪些坐标需要在给定 block 上进行 donor 搜索。

            ! Also, since this is the last of the collective blocking
            ! communication for a while do some of the other collective comm
            ! we need to do as well. Specifically we want to tell all the
            ! processors the size of the int Buffer, real Buffer and the
            ! number of fringes we can expect to receive.
            ! 由于这是此后一段时间内最后一次集体阻塞通信，
            ! 顺便完成其他必需的集体通信。具体而言，需要告知所有进程
            ! 整数缓冲区、实数缓冲区的大小，以及预期接收的 fringe 数量。

            allocate (bufSizes(nDomTotal, 6), tmpInt2D(nDomTotal, 6), &
                      tmpReal(size(overlap%data)))

            wallFamList => BCFamGroups(iBCGroupWalls)%famList
            ! Initialization
            tmpReal = zero
            tmpInt2D = 0
            do nn = 1, nDom
                call setPointers(nn, level, sps)
                iDom = cumDomProc(myid) + nn
                ! ------------------------------
                ! Old Code for setting the data
                ! if (firstTime) then
                !    do jj=overlap%rowPtr(iDom), overlap%rowPtr(iDom+1)-1
                !       tmpReal(jj) = real(nx*ny*nz)
                !    end do
                ! end if
                ! ------------------------------

                ! Sizes
                call getOBlockBufferSizes(il, jl, kl, tmpInt2D(iDom, 1), tmpInt2D(iDom, 2))
                call getOFringeBufferSizes(il, jl, kl, tmpInt2D(iDom, 3), tmpInt2D(iDom, 4))
                call getOSurfBufferSizes(wallFamList, il, jl, kl, tmpInt2D(iDom, 5), tmpInt2D(iDom, 6), .True.)

            end do

            ! Set the tmpReal variable to to be the number of fringes we
            ! need to search for. This is inefficient becuase we loop over
            ! the all the matrix rows:
            ! 将 tmpReal 设为需要搜索的 fringe 数量。
            ! 此实现效率不高，因为需要遍历所有矩阵行。
            if (firstTime) then
                do i = 1, overlap%nrow
                    do jj = overlap%rowPtr(i), overlap%rowPtr(i + 1) - 1
                        iCol = overlap%colInd(jj)
                        if (iCol > cumDomProc(myid) .and. iCol <= cumDomProc(myid + 1)) then
                            nn = iCol - cumDomProc(myid)
                            tmpReal(jj) = &
                                flowDoms(nn, level, sps)%nx * &
                                flowDoms(nn, level, sps)%ny * &
                                flowDoms(nn, level, sps)%nz
                        end if
                    end do
                end do
            end if

            if (.not. firstTime) then
                tmpReal = overlap%data
            end if

            ! Determine the total search costs for each proc and all the bufferSizes
            ! 通过 MPI_Allreduce 汇总所有进程的搜索成本和缓冲区大小。
            call mpi_allreduce(tmpReal, overlap%data, overlap%nnz, adflow_real, MPI_SUM, &
                               adflow_comm_world, ierr)
            call ECHK(ierr, __FILE__, __LINE__)

            call mpi_allreduce(tmpInt2D, bufSizes, 6 * nDomTotal, adflow_integer, MPI_SUM, &
                               adflow_comm_world, ierr)
            call ECHK(ierr, __FILE__, __LINE__)

            ! Done with the tmp arrays. This should be the last of the
            ! blocking collectives for a while.
            ! 释放临时数组。此后将进入非阻塞通信阶段。
            deallocate (tmpReal, tmpInt2D)

            ! -----------------------------------------------------------------
            ! Step 8: We are now ready to partiaion and loadbalance the work
            ! based on the costs stored in the overlap matrix. These costs
            ! may be the search estimates from initializeOverlapCosts OR they
            ! may be actual timings from a previous assembly. Also create a
            ! transpose of the matrix which is useful to use for the fringe
            ! sending operation (it is transpose of the block sending)
            ! 步骤8：根据重叠矩阵中存储的搜索成本进行负载均衡分区。
            ! 成本可以是初始化时的搜索点数量估算，也可以是前一次组装时的实际耗时。
            ! 同时创建矩阵的转置，用于确定 fringe 的发送/接收模式
            ! （oBlock 发送的转置即为 oFringe 发送）。
            ! -----------------------------------------------------------------
            useOversetLoadBalance = .False.
            if (useOversetLoadBalance) then
                call oversetLoadBalance(overlap)
            end if
            call transposeOverlap(overlap, overlapTranspose)

            ! -----------------------------------------------------------------
            !  Step 8: Section out just the intersections we have to
            !  do. Essentially this is just the entries in the matrix that we
            !  have been assigned according to assignedProc. This will keep
            !  track of the work we have to do and if it is yet completed or
            !  not. We want this small so we can constantlly loop over it quickly.
            !  步骤8：提取本进程负责的搜索任务（work array）。
            !  每个任务对应重叠矩阵中的一个非零元素（即一对可能重叠的 block）。
            !  work(4,:) 记录完成状态，便于快速轮询检查。
            !  -----------------------------------------------------------------

            call getWorkArray(overlap, work)
            nWork = size(work, 2)

            ! Call the generic routines to determine the send/receive pattern
            ! for oBlock comm and the fringe comm. These are transpose of
            ! each other. Just overestimate the sizes of the lists.
            ! 调用通用例程确定 oBlock 和 fringe 的发送/接收模式。
            ! 两者互为转置关系。此处对列表大小进行高估以确保安全。

            ! For sending, the worse case is sending all my blocks/fringes/walls to
            ! everyone but myself:
            ! 发送的最坏情况：将所有本地 blocks/fringes/walls 发送给除自己外的所有进程。
            ii = nDom * (nProc - 1)
            allocate (oBlockSendList(2, ii), oFringeSendList(2, ii))

            ! For receiving, the worse receive is all the blocks/fringes/wall I
            ! don't already have:
            ! 接收的最坏情况：接收所有本地尚未拥有的 blocks/fringes/walls。
            ii = nDomTotal - nDom
            allocate (oBlockRecvList(2, ii), oFringeRecvList(2, ii))

            call getCommPattern(overlap, oblockSendList, nOblockSend, &
                                oBlockRecvList, nOblockRecv)

            call getCommPattern(overlapTranspose, oFringeSendList, nOFringeSend, &
                                oFringeRecvList, nOFringeRecv)

            ! Done with the transposed matrix
            ! 转置矩阵使用完毕，释放内存。
            call deallocateCSRMatrix(overlapTranspose)

            ! Zero out the overlap data since we will be doing new timings in
            ! doMyWork()
            ! 清零重叠矩阵数据，因为 doMyWork() 将重新记录耗时。
            overlap%data = zero

            ! Allocate the exact space for our send and recv requests. Note
            ! that for the oBlocks, two values are set, real and integer.
            ! 精确分配发送和接收请求数组的空间。
            ! 注意：oBlock 需要同时发送实数和整数两组数据。
            nn = max(2 * nProc, &
                     2 * nOBlockSend + 2 * nOFringeSend, &
                     2 * nOBlockRecv + 2 * nOfringeRecv)
            if (allocated(sendRequests)) then
                deallocate (sendRequests, recvRequests)
            end if

            allocate (sendRequests(nn), recvRequests(nn))
            allocate (recvInfo(2, nn))

            ! On the first pass we need to get an estimate of what is
            ! inside the body and what isn't. This method isn't
            ! perfect; some cells that are actually inside the true
            ! surface won't be flagged, but that's ok.
            ! 首次通过时，需要对洞内的 cell 进行初步估计。
            ! 此估计不完美（某些真实内部 cell 可能未被标记），但在迭代中会修正。
            work(4, :) = 0

            ! -----------------------------------------------------------------
            ! Step 8: Allocation of temporary data structures: oBlocks and fringeList
            !
            ! oBlocks: These contain the AD trees. We allocate the array to
            ! size of the total number of domains (nDomTotal). Firstly, we
            ! just add the range of domains we own (cumDomProc(myid)+1 :
            ! cumDomProc(myid)+nDom). If we need to receive a domain from
            ! another processor, we just put it in the it's global ordering
            ! slot.
            !
            ! fringeList: Similar logic for the fringe list. Allocated to
            ! size nDomTotal, add the fringes we own, and the allocate
            ! additional space for any that we need to receive from other
            ! processors. Note that we have to be really careful with the
            ! fringes: We 'isend' our owned fringes and may modify them
            ! locally as well. The MPI standard says that you cannot modify
            ! the send buffer until the isend completes. This is why we use
            ! the overMPISearchCoord type that sends only 'x', 'origQuality'
            ! and 'isWall'. These are guaranteed not to be changed by the
            ! local process while the send is on-going so we should be
            ! ok. Using the same send buffer multiple times should
            ! technically be ok according to:
            ! http://stackoverflow.com/questions/17074884/ok-to-call-mpi-isend-multiple-times-on-one-buffer
            ! the MPI 2.1 standard allows this to be ok.
            !
            ! Note that oBlocks and fringeList are allocated to size
            ! nDomTotal...which is not technically scalable, but there since
            ! there are only a few scattered variables and no large arrays it
            ! should be ok.
            ! -----------------------------------------------------------------

            allocate (oBlocks(nDomTotal), oFringes(nDomTotal))

            ! Thse variables keep track of if the block/fringes are
            ! ready. Initialized to false and only flipped when we are sure
            ! they are ready to be used.
            ! oBlockReady 和 oFringeReady 跟踪各 block 的数据是否已就绪
            !（接收完成并已解包）。初始为 .False.，就绪后设为 .True.。

            allocate (oBlockReady(nDomTotal), oFringeReady(nDomTotal))
            oBlockReady = .False.
            oFringeReady = .False.

            ! Allocate space for the localWallFringes. localWallFringes keeps
            ! track of donors for cells that are next to a wall. These must
            ! be recorded independently of the actual donors since we don't
            ! actually care what the interpolation stencil is, rather just
            ! who the donor is such that we can use that information for the
            ! flooding process. We arbitrarily set a size here and it will be
            ! automatically expanded as necessary in the fringeSearch
            ! routine.
            ! 分配 localWallFringes 数组，用于记录紧邻壁面的 cell 的 donor。
            ! 这些 donor 在 flooding 过程中用于确定哪些 cell 应被标记为洞（hole）。
            ! 由于我们只关心 donor 的身份而非插值模板，因此独立存储。
            ! 初始大小设为 1000，fringeSearch 会根据需要自动扩容。
            allocate (localWallFringes(1000))
            nLocalWallFringe = 0

            call toc(iBuildOverlap)

            call tic(iBuildClusterWalls)
            allocate (clusterWalls(nClusters))
            call buildClusterWalls(level, sps, .True., clusterWalls, wallFamList, size(wallFamList))
            call toc(iBuildClusterWalls)

            ! Determine the cells that are near wall. We have a special
            ! routine for this.
            ! 确定靠近壁面的 cell。我们有专门的子程序处理此任务。
            call tic(iComputeCellWallPoint)
            call computeCellWallPoint(level, sps, clusterWalls)

            ! We need a couple of extra things that buildCluster wall
            ! doesn't do:
            ! buildClusterWalls 没有完成的几项额外工作：
            do ii = 1, nClusters
                wall => clusterWalls(ii)
                if (wall%nNodes > 0) then
                    wall%tree => kdtree2_create(wall%x(:, 1:wall%nNodes))
                end if

                ! Build the inverse of the connectivity, the nodeToElem array.
                ! 构建连通性的逆映射，即 nodeToElem 数组（节点到单元的映射）。
                allocate (wall%nte(4, wall%nNodes))
                wall%nte = 0
                do i = 1, wall%nCells
                    do j = 1, 4
                        n = wall%conn(j, i)
                        inner: do k = 1, 4
                            if (wall%nte(k, n) == 0) then
                                wall%nte(k, n) = i
                                exit inner
                            end if
                        end do inner
                    end do
                end do
            end do
            call toc(iComputeCellWallPoint)

            ! Flag all the cells that we know are forced receivers.
            ! 标记所有已知的 forced receiver cell。
            call flagForcedRecv()

            ! Initialize the overset-specific data structures for
            ! performing searches.
            ! 初始化本进程拥有的 block 的 ADT 树和搜索点（fringe）数据结构。
            ! 对每个本地 block，调用 initializeOBlock 构建 ADT，调用 initializeOFringes
            ! 提取需要搜索 donor 的网格点坐标。
            do nn = 1, nDom
                call setPointers(nn, level, sps)
                iDom = cumDomProc(myid) + nn

                call tic(iBuildADT)
                call initializeOBlock(oBlocks(iDom), nn, level, sps)
                oBlockReady(iDom) = .True.
                call toc(iBuildADT)

                call tic(iBuildSearchPoints)
                call initializeOFringes(oFringes(iDom), nn, closedFamList)
                oFringeReady(iDom) = .True.
                call toc(iBuildSearchPoints)
            end do

            ! Post all the oBlock/oFringe iSends
            ! 非阻塞发送（MPI_Isend）本进程拥有的 oBlock 和 oFringe 数据
            ! 到其他需要这些数据进行搜索的进程。sendCount 累计发送请求数。
            sendCount = 0
            do jj = 1, nOblockSend
                iProc = oBlockSendList(1, jj)
                iDom = oBlockSendList(2, jj)
                call packOBlock(oBlocks(iDom))
                call sendOBlock(oBlocks(iDom), iDom, iProc, 0, sendCount)
            end do

            do jj = 1, nOFringeSend
                iProc = oFringeSendList(1, jj)
                iDom = oFringeSendList(2, jj)
                call packOFringe(oFringes(iDom))
                call sendOFringe(oFringes(iDom), iDom, iProc, MAGIC, sendCount)
            end do

            ! Post all the oBlock/oFringe receives. Before posting the actual
            ! receive, allocate the receiving buffer.
            ! 非阻塞接收（MPI_Irecv）其他进程发送来的 oBlock 和 oFringe 数据。
            ! 根据之前计算的 bufSizes 分配接收缓冲区。
            recvCount = 0
            do jj = 1, nOBlockRecv
                iProc = oBlockRecvList(1, jj)
                iDom = oBlockRecvList(2, jj)
                call recvOBlock(oBlocks(iDom), iDom, iProc, 0, &
                                bufSizes(iDom, 1), bufSizes(iDom, 2), recvCount, recvInfo)
            end do

            do jj = 1, nOFringeRecv
                iProc = oFringeRecvList(1, jj)
                iDom = oFringeRecvList(2, jj)
                call recvOFringe(oFringes(iDom), iDom, iProc, MAGIC, &
                                 bufSizes(iDom, 3), bufSizes(iDom, 4), recvCount, recvInfo)
            end do

            ! Before we start waiting for the receives to finish, we can see
            ! if we can do any searches with the blocks/fringes we already
            ! have. Call the internal routine for this.
            ! 在阻塞等待接收完成前，先利用本进程已有的 oBlock 和 oFringe
            ! 数据执行 donor 搜索（fringeSearch），以最大化并行效率。
            call doMyWork(flag)

            ! Complete all the recives
            ! 使用 MPI_Waitany 等待任意接收完成，然后立即处理该数据
            ! 并尝试启动更多搜索任务，实现通信与计算的 overlap。
            do i = 1, recvCount

                ! Complete any one of the recv requests
                ! 完成任意一个接收请求。
                call mpi_waitany(recvCount, recvRequests, index, mpiStatus, ierr)
                call ECHK(ierr, __FILE__, __LINE__)

                ! Global domain index of the recv that finished
                ! 获取刚完成的接收对应的全局 domain 索引。
                iDom = recvInfo(1, index)

                ! Check which type of receive just finished and flag them as
                ! being complete.
                ! 检查刚完成的接收类型，并标记对应缓冲区为就绪状态。
                if (recvInfo(2, index) == 1) then
                    oBlocks(iDom)%realBufferReady = .True.
                else if (recvInfo(2, index) == 2) then
                    oBlocks(iDom)%intBufferReady = .True.
                else if (recvInfo(2, index) == 3) then
                    oFringes(iDom)%realBufferReady = .True.
                else if (recvInfo(2, index) == 4) then
                    oFringes(iDOm)%intBufferReady = .True.
                end if

                ! If both int and real buffers are received, we can unpack the
                ! oblock and flag it as ready.
                ! 当整数和实数缓冲区都已接收完毕，解包 oBlock 并标记为就绪。
                if (oBlocks(iDom)%realBufferReady .and. oBlocks(iDom)%intBufferReady .and. &
                    .not. oBlocks(iDom)%allocated) then
                    call unpackOBlock(oBlocks(iDom))
                    oBlockReady(iDom) = .True.
                end if

                ! If both int and real buffers are received, we can unpack the
                ! oFringe and flag it as ready.
                ! 当整数和实数缓冲区都已接收完毕，解包 oFringe 并标记为就绪。
                if (oFringes(iDom)%realBufferReady .and. oFringes(iDom)%intBufferReady .and. &
                    .not. oFringes(iDom)%allocated) then
                    call unpackOFringe(oFringes(iDom))
                    oFringeReady(iDom) = .True.
                end if

                ! Now see if we can do any more of the work, ie the searches.
                ! 检查是否可以执行更多搜索任务。
                call doMyWork(flag)

                ! Sanity check. flag better be true when i=recvCount
                ! 合理性检查：当所有接收都完成时（i=recvCount），flag 必须为真。
                if (i == recvCount .and. .not. flag) then
                    call terminate("computeInterpolationParallel", "Inconsistent Comm pattern detected.")
                end if
            end do

            ! Last thing to do wait for all the sends to finish
            ! 最后一步：等待所有非阻塞发送完成。
            do i = 1, sendCount
                call mpi_waitany(sendCount, sendRequests, index, mpiStatus, ierr)
                call ECHK(ierr, __FILE__, __LINE__)
            end do

            ! We are now completely finished with oBlocks so
            ! delete before we allocate space for all the fringes
            ! oBlock 已使用完毕，释放内存以便为 fringe 数据分配空间。
            call deallocateOBlocks(oBlocks, size(oBlocks))
            deallocate (oBlocks)
            deallocate (oBlockReady, oFringeReady)

            ! Destroy the walls we had made for the surface-overlap
            ! searching.
            ! 销毁为表面重叠搜索创建的壁面数据结构。
            do i = 1, nClusters
                wall => clusterWalls(i)
                call destroySerialQuad(wall%ADT)
                if (wall%nNodes > 0) then
                    call kdtree2destroy(wall%tree)
                end if
                deallocate (wall%x, wall%conn, wall%ind, wall%nte)
            end do
            deallocate (clusterWalls)

            ! -----------------------------------------------------------------
            ! Step 9: Well, all the searches are done, so now we can now send
            ! the fringes back to where they came from.
            ! 步骤9：所有 donor 搜索完成。现在将搜索结果（donor 信息）
            ! 发送回 oFringe 的原始拥有进程，以便在本地更新 fringe 列表。
            ! -----------------------------------------------------------------

            ! We are done with most of the data of the oFringe. Nuke that
            ! right now to save memory. The fringeIntBuffer and
            ! fringeRealBuffer have to stick around a little longer.
            ! oFringe 的大部分数据（坐标、壁面标志等）已不再需要，
            ! 立即释放以节省内存。但 fringeIntBuffer（donor 索引）和
            ! fringeRealBuffer（插值权重）还需保留用于后续通信。
            do iDim = 1, nDomTotal
                if (allocated(oFringes(iDom)%x)) &
                    deallocate (oFringes(iDom)%x)

                if (allocated(oFringes(iDom)%isWall)) &
                    deallocate (oFringes(iDom)%isWall)

                if (allocated(oFringes(iDom)%xSeed)) &
                    deallocate (oFringes(iDom)%xSeed)

                if (allocated(oFringes(iDom)%wallind)) &
                    deallocate (oFringes(iDom)%wallInd)
            end do

            call tic(iFringeProcessing)
            nReal = 4
            mInt = 5
            do iDom = 1, nDomTotal
                if (oFringes(iDom)%allocated) then
                    ! Fringe is allocated so check it
                    ! Fringe 已分配，检查其 donor 数量并设置返回大小。
                    oFringes(iDom)%fringeReturnSize = oFringes(iDom)%nDonor

                    ! Check if this domain is one I own. If so, we just copy
                    ! the the fringes into the block-based list:
                    ! 如果该 oFringe 属于本进程拥有的 block，
                    ! 直接将搜索结果复制到 flowDoms 的 fringes 数组中，
                    ! 无需通过 MPI 发送。

                    nn = iDom - cumDomProc(myid)
                    if (nn >= 1 .and. nn <= nDom) then
                        call setPointers(nn, level, sps)
                        if (associated(flowDoms(nn, level, sps)%fringes)) then
                            deallocate (flowDoms(nn, level, sps)%fringes)
                            deallocate (flowDoms(nn, level, sps)%fringePtr)
                            deallocate (flowDoms(nn, level, sps)%nDonors)
                        end if
                        if (associated(flowDoms(nn, level, sps)%gInd)) then
                            deallocate (flowDoms(nn, level, sps)%gInd)
                        end if

                        ! Estimate about 1 donors for every cell.
                        ! 估计每个单元格大约对应 1 个 donor，据此预分配空间。
                        mm = nx * ny * nz
                        allocate (flowDoms(nn, level, sps)%fringes(mm), &
                                  flowDoms(nn, level, sps)%fringePtr(3, 0:ib, 0:jb, 0:kb), &
                                  flowDoms(nn, level, sps)%nDonors)
                        flowDoms(nn, level, sps)%fringePtr = 0
                        flowDoms(nn, level, sps)%nDonors = 0

                        ! Reset the pointers due to the allocation
                        ! 由于重新分配了内存，重置指针以指向新的数组位置。
                        call setPointers(nn, level, sps)

                        ! Copy over the data from oFringes and then nuke the oFringe
                        ! 将 oFringes 的搜索结果复制到 flowDoms，然后释放 oFringe 内存。
                        do ii = 1, oFringes(iDom)%nDonor
                            ! Reconsitute the fringe itself.
                            ! 从 oFringe 缓冲区中重构 fringe 数据结构。
                            fringe%donorProc = oFringes(iDom)%fringeIntBuffer(1, ii)
                            fringe%donorBlock = oFringes(iDom)%fringeIntBuffer(2, ii)
                            fringe%dIndex = oFringes(iDom)%fringeIntBuffer(3, ii)
                            fringe%myBlock = oFringes(iDom)%fringeIntBuffer(4, ii)
                            fringe%myIndex = oFringes(iDom)%fringeIntBuffer(5, ii)
                            fringe%donorFrac = oFringes(iDom)%fringeRealBuffer(1:3, ii)
                            fringe%quality = oFringes(iDom)%fringeRealBuffer(4, ii)

                            call addToFringeList(flowDoms(nn, level, sps)%fringes, nDonors, &
                                                 fringe)
                        end do
                    end if
                end if
            end do
            call toc(iFringeProcessing)

            ! This will compute the amount to data we expect to receive
            ! back for each OFringe we set out.
            ! 计算每个发送出去的 OFringe 预期返回的数据量。
            call getFringeReturnSizes(oFringeSendList, oFringeRecvList, &
                                      nOFringeSend, nOFringeRecv, oFringes, fringeRecvSizes, cumFringeRecv)

            ! Now alocate the integer and real space. Note we are receiving nReal real
            ! values and mInt int values:
            ! 分配整数和实数接收缓冲区。每个 fringe 接收 nReal 个实数值和 mInt 个整数值。
            ii = cumFringeRecv(nOfringeSend + 1) - 1
            allocate (intRecvBuf(ii * mInt), realRecvBuf(ii * nReal))

            ! We are now ready to actually send and receive our fringes
            ! 准备发送和接收 fringe 搜索结果。
            sendCount = 0
            do jj = 1, nOFringeRecv

                iProc = oFringeRecvList(1, jj)
                iDom = oFringeRecvList(2, jj)
                iSize = oFringes(iDom)%fringeReturnSize
                if (iSize > 0) then
                    tag = iDom + MAGIC
                    sendCount = sendCount + 1
                    call mpi_isend(oFringes(iDom)%fringeRealBuffer, iSize * nReal, adflow_real, &
                                   iproc, tag, adflow_comm_world, sendRequests(sendCount), ierr)
                    call ECHK(ierr, __FILE__, __LINE__)

                    tag = iDom + 2 * MAGIC
                    sendCount = sendCount + 1
                    call mpi_isend(oFringes(iDom)%fringeIntBuffer, iSize * mInt, adflow_integer, &
                                   iproc, tag, adflow_comm_world, sendRequests(sendCount), ierr)
                    call ECHK(ierr, __FILE__, __LINE__)
                end if
            end do

            ! Non-blocking receives
            ! 非阻塞接收 fringe 搜索结果。
            recvCount = 0
            do jj = 1, nOfringeSend

                iProc = oFringeSendList(1, jj)
                iDom = oFringeSendList(2, jj)
                iSize = cumFringeRecv(jj + 1) - cumFringeRecv(jj)
                if (iSize > 0) then

                    iStart = (cumFringeRecv(jj) - 1) * nReal + 1
                    tag = iDom + MAGIC
                    recvCount = recvCount + 1
                    call mpi_irecv(realRecvBuf(iStart), iSize * nReal, adflow_real, &
                                   iProc, tag, adflow_comm_world, recvRequests(recvCount), ierr)
                    call ECHK(ierr, __FILE__, __LINE__)
                    recvInfo(:, recvCount) = (/iDom, 1/) ! 1 for real recv

                    iStart = (cumFringeRecv(jj) - 1) * mInt + 1
                    tag = iDom + 2 * MAGIC
                    recvCount = recvCount + 1
                    call mpi_irecv(intRecvBuf(iStart), iSize * mInt, adflow_integer, &
                                   iProc, tag, adflow_comm_world, recvRequests(recvCount), ierr)
                    call ECHK(ierr, __FILE__, __LINE__)
                    recvInfo(:, recvCount) = (/iDom, 2/) ! 2 for int recv
                end if
            end do

            ! Now wait for the sends and receives to finish
            ! 等待所有非阻塞 MPI 发送和接收完成。
            do i = 1, sendCount
                call mpi_waitany(sendCount, sendRequests, index, mpiStatus, ierr)
                call ECHK(ierr, __FILE__, __LINE__)
            end do

            ! With the send finished, we can ditch the oFringe real buffer
            ! that contains the frac and quality. That is no longer needed.
            ! 发送完成后，释放包含插值权重（frac）和质量（quality）的 oFringe 实数缓冲区。
            do iDom = 1, nDom
                if (associated(oFringes(iDom)%fringeRealBuffer)) then
                    deallocate (oFringes(iDom)%fringeRealBuffer)
                end if
            end do

            do i = 1, recvCount
                call mpi_waitany(recvCount, recvRequests, index, mpiStatus, ierr)
                call ECHK(ierr, __FILE__, __LINE__)
            end do

            call tic(iFringeProcessing)

            ! Process the data we just received.
            ! 处理刚接收到的 fringe 搜索结果。
            do kk = 1, nOfringeSend

                ! Local block index of the fringes
                ! 获取 fringe 所属的本地 block 索引。
                iDom = oFringeSendList(2, kk)
                nn = iDom - cumDomProc(myid)

                ! Set the block pointers for the local block we are dealing
                ! with:
                ! 设置当前处理 block 的指针。
                call setPointers(nn, level, sps)

                ! This is the range of fringes that are now ready.
                ! 这是当前已就绪的 fringe 范围。
                do jj = cumFringeRecv(kk), cumFringeRecv(kk + 1) - 1

                    ! Recreate the fringe type
                    ! 从接收缓冲区重构 fringe 数据结构。
                    iStart = mInt * (jj - 1)
                    fringe%donorProc = intRecvBuf(iStart + 1)
                    fringe%donorBlock = intRecvBuf(iStart + 2)
                    fringe%dIndex = intRecvBuf(iStart + 3)
                    fringe%myBlock = intRecvBuf(iStart + 4)
                    fringe%myIndex = intRecvBuf(iStart + 5)
                    iStart = nReal * (jj - 1)
                    fringe%donorFrac = realRecvBuf(iStart + 1:iStart + 3)
                    fringe%quality = realRecvBuf(iStart + 4)

                    ! Add directly to the list.
                    ! 将重构的 fringe 直接添加到 block 的 fringe 列表中。
                    call addToFringeList(flowDoms(nn, level, sps)%fringes, nDonors, fringe)
                end do
            end do

            ! Ditch the temporary receiving memory for reals. We still the
            ! integer receiving buffer for inside the loop.
            ! 释放实数接收缓冲区的临时内存。整数缓冲区在循环内部仍需使用。
            deallocate (realRecvBuf)

            ! Before we start the loop, for each block, we record the total
            ! number of donors, that is the current value of nDonors. This
            ! is necessary because on sebsequent iterations, the
            ! exchangeFringes will have added the extra ones that are
            ! necessary for the local halo cells. So we save the current
            ! value of nDonors so that when we start the loop we reset the
            ! value back this. We also sort the fringes as this only needs
            ! to be completed once.
            ! 在进入隐式挖洞迭代前，保存每个 block 当前找到的 donor 总数
            ! （nDonorsOnOwnedCells）。后续 exchangeFringes 会为 halo cell 添加额外 donor，
            ! 因此每次迭代开始时需重置 nDonors 到此保存值。同时对 fringes 按 receiver
            ! 排序，建立 fringePtr 索引（只需执行一次）。

            do nn = 1, nDom
                call setPointers(nn, level, sps)

                ! First we need to sort the fringes by RECEIVER. That will
                ! put all the cells in order.
                ! 首先按 RECEIVER（接收 cell）对 fringes 排序，使同一 cell 的所有 donor 连续排列。
                call qsortFringeType(fringes, nDonors, sortByReceiver)

                flowDoms(nn, level, sps)%nDonorsOnOwnedCells = flowDoms(nn, level, sps)%nDonors

                ! In this loop we assign the start and end indices for the
                ! fringePtr. This also is invarient of the subsequent
                ! interations. Note that the '1' index is not set, that is
                ! we're not saying which of hte potential frings it could
                ! use, only the range of the potential fringes.
                ! 本循环为 fringePtr 分配起始和结束索引。这在后续迭代中保持不变。
                ! 注意：'1' 索引在此不设置，即不指定具体使用哪个 donor，
                ! 仅确定该 cell 可能拥有的 donor 范围。

                curI = 0
                curJ = 0
                curK = 0

                do ii = 1, nDonors

                    ! fringePtr has the following 3 integers:
                    ! fringePtr 数组包含 3 个整数：

                    ! 1: The actual fringe this cell is using. 0 if it
                    ! doesn't have a fringe
                    ! 1：当前 cell 实际使用的 fringe 索引。0 表示没有 fringe。

                    ! 2: The start index into fringes of all of this cell's
                    ! fringes. 0 if cell has no fringes.
                    ! 2：该 cell 所有候选 fringe 在 fringes 数组中的起始索引。0 表示无候选。

                    ! 3: The end index into fringes of all of this cell's
                    ! fringes. 0 if cell has no fringes.
                    ! 3：该 cell 所有候选 fringe 在 fringes 数组中的结束索引。0 表示无候选。

                    call unwindIndex(fringes(ii)%myIndex, il, jl, kl, i, j, k)
                    ! Set the start and end to the current index
                    ! 设置当前 cell 的 fringe 起始和结束索引。
                    if (curI /= i .or. curJ /= j .or. curK /= k) then

                        fringePtr(2, i, j, k) = ii
                        fringePtr(3, i, j, k) = ii
                        curI = i
                        curJ = j
                        curK = k
                    else
                        ! We have the same i,j,k. Set the end index to ii
                        ! 同一 cell (i,j,k) 的多个 donor，更新结束索引为 ii。
                        fringePtr(3, i, j, k) = ii
                    end if
                end do
            end do

            ! Allocate space for iblankLast which is used to keep track of
            ! the previous iblank values to determine when we can sto pcd the
            ! loop. It is initialized to 1 such that at least 2 iteations
            ! will always be done.
            ! 分配 iBlankLast 用于记录上一次迭代的 iblank 值，
            ! 以判断隐式挖洞迭代是否收敛。初始化为 1 确保至少执行 2 次迭代。
            do nn = 1, nDom
                call setPointers(nn, level, sps)
                ! Note that we only allocate the owned cells since it
                ! sufficient to check just the owned cells for if any one of
                ! them has changed.
                ! 注意：仅分配 owned cell 的内存，因为检查这些 cell 是否变化已足够。
                allocate (flowDoms(nn, level, sps)%iBlankLast(2:il, 2:jl, 2:kl))
                flowDoms(nn, level, sps)%iBlankLast = 1
            end do

            call toc(iFringeProcessing)

            ! Wall donors are now set. So we can do them once before the
            ! loop starts and then ditch the memory. Status must be
            ! initialized first.
            ! 壁面附近的 donor 已确定。在迭代循环开始前先处理一次，
            ! 然后释放 localWallFringes 内存。首先初始化 status 数组并交换 halo。
            call initializeStatus(level, sps)
            call exchangeStatus(level, sps, commPatternCell_2nd, internalCell_2nd)
            call determineDonors(level, sps, localWallFringes, nLocalWallFringe, .True.)

            call toc(iDetermineDonors)
            call exchangeStatusTranspose(level, sps, commPatternCell_2nd, internalCell_2nd)
            call exchangeStatus(level, sps, commPatternCell_2nd, internalCell_2nd)
            deallocate (localWallFringes)

            ! ---------------------------
            ! Start the refinement loop:
            ! 启动隐式挖洞（IHC）迭代循环。每次迭代包括：
            !   1. 重新初始化 status 并交换 halo
            !   2. 根据 quality 选择最佳 donor（隐式挖洞核心）
            !   3. Flooding：从壁面种子点向内传播 hole 标记
            !   4. 确定 donor cell 状态（是否为 compute/receiver/orphan）
            !   5. 标记失效 donor 并更新 fringe quality
            !   6. 不规则 cell 修正
            !   7. 检查 iblank 是否收敛
            ! ---------------------------
            refineLoop: do iRefine = 1, nRefine

                ! re-Initialize the status array.
                ! 重新初始化 status 数组。
                call reInitializeStatus(level, sps)

                ! Exchange the status so that the halos get the right
                ! 交换 status 数组，确保 halo cell 获得正确的状态值。
                call exchangeStatus(level, sps, commPatternCell_2nd, internalCell_2nd)

                call tic(iCheckDonors)
                nLocalFringe = 0
                do nn = 1, nDom
                    call setPointers(nn, level, sps)

                    ! Reset the nDonors to the total number that were found for
                    ! *just* the owned cells.
                    ! 将 nDonors 重置为仅针对 owned cell 找到的 donor 总数。
                    ! 后续 exchangeFringes 会为 halo cell 添加额外 donor，因此需要重置。

                    nDonors = flowDoms(nn, level, sps)%nDonorsOnOwnedCells

                    ! Now we *actually* perform the implicit hole cut. We
                    ! compute our own quality, and then loop over the
                    ! perspective donors and see if we can get one
                    ! better. The purpose of this code is to set the "1"
                    ! index in fringePtr.
                    ! 隐式挖洞（IHC）的核心逻辑：计算当前 cell 的"质量"（quality），
                    ! 然后遍历所有候选 donor，选择质量最好的 donor。如果 donor 的质量
                    ! 优于当前 cell，则将该 cell 标记为 receiver（取消 compute 状态），
                    ! 并在 fringePtr(1,i,j,k) 记录选中的 donor 索引。
                    call wallsOnBlock(wallsPresent)
                    do k = 2, kl
                        do j = 2, jl
                            do i = 2, il
                                ! Reset the pointer to the donor cell.
                                ! 重置 donor 指针为 0，表示当前 cell 尚未选择 donor。
                                fringePtr(1, i, j, k) = 0

                                if (iblank(i, j, k) <= -2) then
                                    ! This is a flooded cell, don't try to get a donor
                                    ! 这是被 flooded 的 cell，跳过 donor 搜索。
                                    cycle
                                end if

                                ! This is my original quality, accounting for
                                ! the overlap factor.
                                ! 计算当前 cell 的原始质量。若 block 包含壁面，
                                ! 则根据 cell 的体积和各方向长宽比计算；否则使用背景网格体积。
                                ! overlapFactor 和 block 优先级（priority）用于调节重叠区域中
                                ! 哪个网格的 cell 应该保留（优先级高的 cell 更难被挖掉）。
                                if (wallsPresent) then
                                    aspect = one
                                    if (useOversetWallScaling) then
                                        if (CGNSDoms(nbkGlobal)%viscousDir(1)) &
                                            aspect(1) = (half * (mynorm2(si(i - 1, j, k, :)) + &
                                                                 mynorm2(si(i, j, k, :)))) / vol(i, j, k)
                                        if (CGNSDoms(nbkGlobal)%viscousDir(2)) &
                                            aspect(2) = (half * (mynorm2(sj(i, j - 1, k, :)) + &
                                                                 mynorm2(sj(i, j, k, :)))) / vol(i, j, k)
                                        if (CGNSDoms(nbkGlobal)%viscousDir(3)) &
                                            aspect(3) = (half * (mynorm2(sk(i, j, k - 1, :)) + &
                                                                 mynorm2(sk(i, j, k, :)))) / vol(i, j, k)
                                    end if
                                    fact = min(aspect(1) * aspect(2) * aspect(3), 100.0_realType)

                                    curQuality = (vol(i, j, k)**third / fact) * overlapFactor
                                else
                                    curQuality = (backGroundVolScale * vol(i, j, k))**third * overlapFactor
                                end if
                                 ! Account for explict priority
                                 ! 考虑显式优先级设置。优先级高的 block 更难被挖掉。
                                 curQuality = curQuality * cgnsDoms(nbkGlobal)%priority

                                ! For forced receivers, they get a large quality
                                ! such that ANY donor is selected.
                                ! 对于 forced receiver（强制接收点，如人工指定的洞边界），
                                ! 将其质量设为一个极大值 large，确保任何 donor 都会被选中，
                                ! 即该 cell 一定会变成 receiver（被挖掉）。
                                if (forcedRecv(i, j, k) > 0) then
                                    curQuality = large
                                end if

                                ! Loop over the potential donors
                                ! 遍历该 cell 的所有候选 donor（由 fringePtr(2:3) 指定范围）。
                                iStart = fringePtr(2, i, j, k)
                                iEnd = fringePtr(3, i, j, k)

                                ! iStart of 0 means no donor:
                                ! iStart 为 0 表示该 cell 没有找到任何候选 donor。
                                if (iStart > 0) then
                                    do ii = iStart, iEnd
                                        if (fringes(ii)%quality < curQuality) then

                                            ! Update the pointer to the fringe we want
                                            ! 更新指针，指向当前选中的最佳 fringe。
                                            fringePtr(1, i, j, k) = ii

                                            ! Update the current quality to the one
                                            ! we just found, in case we have
                                            ! multiple ones to choose from.
                                            ! 更新当前质量为刚找到的 donor 质量，以便在多个候选中继续比较。
                                            curQuality = fringes(ii)%quality

                                            ! Flag this cell as a receiver and remove
                                            ! it's compute status.
                                            ! 将该 cell 标记为 receiver，并取消其 compute 状态。
                                            call setIsReceiver(status(i, j, k), .True.)
                                            call setIsCompute(status(i, j, k), .False.)
                                        end if
                                    end do
                                end if
                            end do
                        end do
                    end do

                    ! Now count up the number of actual fringes we had.
                    ! 统计本次迭代实际找到的 receiver cell（fringe）数量。
                    do k = 2, kl
                        do j = 2, jl
                            do i = 2, il
                                if (isReceiver(status(i, j, k))) then
                                    nLocalFringe = nLocalFringe + 1
                                end if
                            end do
                        end do
                    end do
                end do
                call toc(iCheckDonors)

                ! -------------------------------
                !            Flooding
                ! Flooding（泛洪/蔓延）算法：从壁面附近的种子点（flood seeds）
                ! 开始，向内传播标记，将所有被壁面包围的 cell 标记为 hole（flooded 状态）。
                ! 这是 IHC 中确定洞边界的关键步骤。
                ! -------------------------------
                call tic(iFlooding)
                call floodInteriorCells(level, sps)
                call toc(iFlooding)

                ! ---------------------------------
                ! Determine which cells are donors
                ! 确定哪些 cell 成为 donor。收集所有本地 receiver cell
                ! 对应的 fringe 信息到 localFringes 数组，然后调用 determineDonors
                ! 将这些 donor 需求广播给拥有 donor block 的进程。
                ! ---------------------------------
                allocate (localFringes(nLocalFringe))
                ! Load up the fringes
                ! 将所有 receiver cell 对应的 fringe 加载到 localFringes 数组中。
                nLocalFringe = 0
                do nn = 1, nDom
                    call setPointers(nn, level, sps)
                    do k = 2, kl
                        do j = 2, jl
                            do i = 2, il
                                if (isReceiver(status(i, j, k))) then
                                    nLocalFringe = nLocalFringe + 1
                                    ii = fringePtr(1, i, j, k)
                                    localFringes(nLocalFringe) = fringes(ii)
                                end if
                            end do
                        end do
                    end do
                end do
                call tic(iDetermineDonors)
                call determineDonors(level, sps, localFringes, nLocalFringe, .False.)
                call toc(iDetermineDonors)
                call exchangeStatusTranspose(level, sps, commPatternCell_2nd, internalCell_2nd)
                call exchangeStatus(level, sps, commPatternCell_2nd, internalCell_2nd)
                deallocate (localFringes)

                ! Determine which cells need to be forced receivers. This
                ! may have changed due to flooding.
                ! 重新标记 forced receiver。flooding 后某些 cell 的状态可能改变，
                ! 需要重新识别需要强制变成 receiver 的 cell（例如不规则 cell 修正后的边界）。
                call flagForcedRecv()

                ! Flag cells that are no longer valid donors. This is
                ! slightly tricky: What we do here is
                ! 标记失效 donor。如果 donor cell 或其周围 cell 被 flooded
                ! 或标记为 forced receiver，则该 donor 不再有效。通过将 donorBlock
                ! 设为负值来标记失效，后续会在 receiver 端将该 donor 的 quality 设为极大值
                ! 从而排除选择。

                ! 1. Firstly we go through the oFringes array and mark all
                ! the fringes that are now invalid.

                do iDom = 1, nDomTotal
                    if (oFringes(iDom)%allocated) then
                        do iFringe = 1, oFringes(iDom)%nDonor
                            donorBlock = oFringes(iDom)%fringeIntBuffer(2, iFringe)
                            dIndex = oFringes(iDom)%fringeIntBuffer(3, iFringe)
                            nn = abs(donorBlock)

                            if (nn < 1) then
                                print *, 'donor:', myid, donorBlock, cumDomProc(myID), nn
                                stop
                            end if
                            il = flowDoms(nn, level, sps)%il
                            jl = flowDoms(nn, level, sps)%jl
                            kl = flowDoms(nn, level, sps)%kl

                            call unwindIndex(dIndex, il, jl, kl, i, j, k)

                            ! Check if this is invalid:
                            ! 检查 donor cell 及其邻居是否处于无效状态（flooded/forcedRecv/hole）。
                            invalid = .False.
                            do kk = k, k + 1
                                do jj = j, j + 1
                                    do ii = i, i + 1

                                        if (isFlooded(flowDoms(nn, level, sps)%status(ii, jj, kk)) .or. &
                                            isFloodSeed(flowDoms(nn, level, sps)%status(ii, jj, kk)) .or. &
                                            flowDoms(nn, level, sps)%iblank(ii, jj, kk) == -4 .or. &
                                            flowDoms(nn, level, sps)%forcedRecv(ii, jj, kk) > 0) then
                                            invalid = .True.
                                        end if
                                    end do
                                end do
                            end do

                            if (invalid) then
                                ! Change the donorBlock to be negative if it is
                                ! not already so.  The negative block index
                                ! indicates that this donor is no longer valid.
                                ! 如果 donor 已失效，将其 donorBlock 设为负值标记。
                                ! 负值表示该 donor 不再有效，后续会被排除。
                                if (donorBlock > 0) then
                                    oFringes(iDom)%fringeIntBuffer(2, iFringe) = -donorBlock
                                end if
                            end if
                        end do
                    end if
                end do

                ! 2. We send the fringes back to where they came from like
                ! during the search. The only difference is we don't add
                ! them to the list again, but rather modify what is already there.
                ! 2. 将标记后的 fringes 发送回原始拥有进程。与搜索阶段不同，
                ! 这次不是添加到列表，而是修改列表中已有的条目。

                sendCount = 0
                do jj = 1, nOFringeRecv

                    iProc = oFringeRecvList(1, jj)
                    iDom = oFringeRecvList(2, jj)
                    iSize = oFringes(iDom)%fringeReturnSize
                    if (iSize > 0) then
                        tag = iDom + 2 * MAGIC
                        sendCount = sendCount + 1
                        call mpi_isend(oFringes(iDom)%fringeIntBuffer, iSize * mInt, adflow_integer, &
                                       iproc, tag, adflow_comm_world, sendRequests(sendCount), ierr)
                        call ECHK(ierr, __FILE__, __LINE__)
                    end if
                end do

                ! Non-blocking receives
                ! 非阻塞接收失效 donor 的更新信息。
                recvCount = 0
                do jj = 1, nOfringeSend

                    iProc = oFringeSendList(1, jj)
                    iDom = oFringeSendList(2, jj)
                    iSize = cumFringeRecv(jj + 1) - cumFringeRecv(jj)
                    if (iSize > 0) then

                        iStart = (cumFringeRecv(jj) - 1) * mInt + 1
                        tag = iDom + 2 * MAGIC
                        recvCount = recvCount + 1
                        call mpi_irecv(intRecvBuf(iStart), iSize * mInt, adflow_integer, &
                                       iProc, tag, adflow_comm_world, recvRequests(recvCount), ierr)
                        call ECHK(ierr, __FILE__, __LINE__)
                        recvInfo(:, recvCount) = (/iDom, 2/) ! 2 for int recv
                    end if
                end do

                ! Process any data we can locally while we wait.
                ! 在等待 MPI 通信完成的同时，先处理本地可处理的失效 donor 数据。
                do iDom = 1, nDomTotal
                    if (oFringes(iDom)%allocated) then

                        nn = iDom - cumDomProc(myid)
                        if (nn >= 1 .and. nn <= nDom) then
                            call setPointers(nn, level, sps)

                            do jj = 1, oFringes(iDom)%nDonor

                                donorProc = oFringes(iDom)%fringeIntBuffer(1, jj)
                                donorBlock = oFringes(iDom)%fringeIntBuffer(2, jj)
                                dIndex = oFringes(iDom)%fringeIntBuffer(3, jj)
                                myBlock = oFringes(iDom)%fringeIntBuffer(4, jj)
                                myIndex = oFringes(iDom)%fringeIntBuffer(5, jj)

                                if (donorBlock < 0) then
                                    ! This fringe is no longer valid! Modify this
                                    ! fringe in our list.
                                    ! 该 fringe 已失效！在本地列表中将其标记为无效。
                                    call unwindIndex(myIndex, il, jl, kl, i, j, k)

                                    ! Now loop over the donors this cells has to match
                                    ! up the one that we are dealing with here.
                                    ! 遍历该 cell 的所有候选 donor，找到匹配的失效 donor。

                                    ! Loop over the potential donors.
                                    ! 遍历该单元格的所有候选 donor。
                              ! 遍历该 cell 的所有候选 donor。
                                    iStart = fringePtr(2, i, j, k)
                                    iEnd = fringePtr(3, i, j, k)

                                    do ii = iStart, iEnd
                                        if (fringes(ii)%donorBlock == abs(donorBlock) .and. &
                                            fringes(ii)%dIndex == dIndex) then

                                            ! This is the fringe. Flag as bad.
                                            ! 找到匹配的 donor，将其质量设为极大值以排除选择。
                                            fringes(ii)%quality = 2 * Large
                                        end if
                                    end do
                                end if
                            end do
                        end if
                    end if
                end do

            ! Now wait for the sends and receives to finish
            ! 等待所有非阻塞 MPI 发送和接收完成。
            ! 等待所有非阻塞发送和接收完成。
                do i = 1, sendCount
                    call mpi_waitany(sendCount, sendRequests, index, mpiStatus, ierr)
                    call ECHK(ierr, __FILE__, __LINE__)
                end do

                do i = 1, recvCount
                    call mpi_waitany(recvCount, recvRequests, index, mpiStatus, ierr)
                    call ECHK(ierr, __FILE__, __LINE__)
                end do

                ! Process the data we just received.
                ! 处理刚接收到的失效 donor 更新信息。
                do kk = 1, nOfringeSend

                    ! Local block index of the fringes
                    ! 获取 fringe 所属的本地 block 索引。
                    iDom = oFringeSendList(2, kk)
                    nn = iDom - cumDomProc(myid)

                    ! Set the block pointers for the local block we are dealing
                    ! with:
                    ! 设置当前处理 block 的指针。
                    call setPointers(nn, level, sps)

                    ! This is the range of fringes that are now ready.
                    ! 这是当前已就绪的失效 fringe 范围。
                    do jj = cumFringeRecv(kk), cumFringeRecv(kk + 1) - 1

                        iStart = mInt * (jj - 1)
                        donorProc = intRecvBuf(iStart + 1)
                        donorBlock = intRecvBuf(iStart + 2)
                        dIndex = intRecvBuf(iStart + 3)
                        myBlock = intRecvBuf(iStart + 4)
                        myIndex = intRecvBuf(iStart + 5)

                        if (donorBlock < 0) then
                            ! This fringe is no longer valid! Modify this
                            ! fringe in our list.
                            ! 该 fringe 已失效！在本地列表中将其标记为无效。
                            call unwindIndex(myIndex, il, jl, kl, i, j, k)

                            ! Now loop over the donors this cells has to match
                            ! up the one that we are dealing with here.
                            ! 遍历该 cell 的所有候选 donor，找到匹配的失效 donor。

                            ! Loop over the potential donors.
                            ! 遍历该单元格的所有候选 donor。
                            iStart = fringePtr(2, i, j, k)
                            iEnd = fringePtr(3, i, j, k)

                            if (iStart == 0) then
                                print *, 'Something bad happened. The block does not think'&
                                     &'It has any donors but there is an incoming one.'
                                stop
                            end if

                            do ii = iStart, iEnd
                                if (fringes(ii)%donorProc == donorProc .and. &
                                    fringes(ii)%donorBlock == abs(donorBlock) .and. &
                                    fringes(ii)%dIndex == dIndex) then

                                    ! This is the fringe. Flag as bad.
                                    ! 找到匹配的 donor，将其质量设为极大值以排除选择。
                                    fringes(ii)%quality = 2 * Large
                                end if
                            end do
                        end if
                    end do
                end do

                ! -------------------------------------------------------------

                ! Correct irregular cells
                ! 不规则 cell 修正。检查并修正那些被标记为 receiver 但其邻居
                ! 并非全是 receiver 的 cell，确保洞边界光滑且插值模板完整。
                call irregularCellCorrection(level, sps)

                ! Set UPdate the iblank array.
                ! 根据当前 cell 状态（compute/receiver/orphan）更新 iblank 数组。
                call setIblankArray(level, sps)

                ! -----------------------------------------------------------------
                ! Step 16: The algorithm is now complete. Run the checkOverset
                ! algorithm to verify that we actually have a valid interpolation
                ! 步骤16：算法收敛后，运行 checkOverset 验证插值结构的合法性。
                ! 检查是否存在 orphan（无 donor 的 receiver），并统计总数。
                ! -----------------------------------------------------------------
                call checkOverset(level, sps, totalOrphans, .false.)

                ! Determine if we can exit the loop. To do this we need to
                ! check if *any* of the iblank values has changed on *any*
                ! processor since the last iteration.
                ! 判断迭代是否收敛。通过 MPI_Allreduce 检查所有进程中
                ! 是否有任何 iblank 值发生变化。若全部不变，则退出迭代。
                localChanged = .False.
                do nn = 1, nDom
                    call setPointers(nn, level, sps)
                    do k = 2, kl
                        do j = 2, jl
                            do i = 2, il
                                if (flowDoms(nn, level, sps)%iblankLast(i, j, k) /= iblank(i, j, k)) then
                                    localChanged = .True.
                                end if
                                ! Now save the value
                                ! 保存当前 iblank 值，用于下一次迭代的收敛判断。
                                flowDoms(nn, level, sps)%iblankLast(i, j, k) = iblank(i, j, k)
                            end do
                        end do
                    end do
                end do
                globalChanged = .False.
                call mpi_allreduce(localChanged, globalChanged, 1, mpi_logical, MPI_LOR, &
                                   adflow_comm_world, ierr)
                call ECHK(ierr, __FILE__, __LINE__)

                if (.not. globalChanged) then
                    ! We're done!
                    ! 所有进程的 iblank 均未变化，隐式挖洞迭代已收敛，退出循环。
                    exit refineLoop
                end if

            end do refineLoop

            if (globalChanged) then
                if (myID == 0) then
                    print "(2(A), I4, A)", "Warning: The overset connectivity loop exited ", &
                        "before the connectivity was complete after running: ", nRefine, " iterations."
                    print "(a)", "         Increase the number of iterations by setting nRefine."
                end if
            end if
            ! Final operations after the interpolations have
            ! stabilized. Status must be exchanged due to the last
            ! irregular cell correction.
            ! 最终操作。插值稳定后，再次交换 status 并执行 fringe 缩减
            ! （fringeReduction），移除重复的 donor 并优化通信结构。
            call tic(iFringeReduction)
            call exchangeStatus(level, sps, commPatternCell_2nd, internalCell_2nd)
            call fringeReduction(level, sps)
            call toc(iFringeReduction)

            call exchangeStatus(level, sps, commPatternCell_2nd, internalCell_2nd)
            call exchangeFringes(level, sps, commPatternCell_2nd, internalCell_2nd)

            call tic(iFinalCommStructures)
            ! 建立最终的 overset 通信结构，包括确定每个 block 需要发送/接收的
            ! fringe 数量，分配通信缓冲区，并设置全局索引 gInd。
            call finalOversetCommStructures(level, sps)
            call setIblankArray(level, sps)
            call checkOverset(level, sps, totalOrphans, .True.)

            do nn = 1, nDom
                call setPointers(nn, level, sps)
                allocate (flowDoms(nn, level, sps)%gInd(8, 0:ib, 0:jb, 0:kb))
                flowDoms(nn, level, sps)%gInd = -1
            end do

            ! Setup the buffer sizes
            ! 设置 overset 通信所需的缓冲区大小。
            call setBufferSizes(level, sps, .false., .True.)

            ! Set up the gInd using the final overset comm structure.
            ! 使用最终的 overset 通信结构设置全局索引 gInd。
            call setupFringeGlobalInd(level, sps)

            ! Deallocate some data we no longer need
            ! 释放不再需要的临时数据。
            deallocate (Xmin, Xmax, work)
            do nn = 1, nDom
                deallocate (flowDoms(nn, level, sps)%iBlankLast)
            end do
            call toc(iFinalCommStructures)

            ! Done with the oFringes
            ! 释放 oFringes 及其相关缓冲区。
            call deallocateOFringes(oFringes, size(oFringes))

            ! Ditch the temporary receiving memory and the oFringe array itself.
            ! 释放临时接收缓冲区和 oFringe 数组。
            deallocate (oFringes, fringeRecvSizes, cumFringeRecv, intRecvBuf)

        end do spectralLoop

        ! Add fail flag if we get orphans
        ! 若存在 orphan（无 donor 的 receiver cell），设置 fail 标志。
        if (totalOrphans > 0) then
            if (myID == 0) then
                print *, 'Orphans present in the grid. Setting fail flags to True'
            end if
            call returnFail("oversetComm", "Orphans present in grid.")
            call mpi_barrier(ADflow_comm_world, ierr)
        end if

        ! Free the buffer and make a new one that includes necessary sizes
        ! for the overset comm
        ! 根据最终的 overset 通信结构重新分配 MPI 通信缓冲区。
        deallocate (sendBuffer, recvBuffer)
        allocate (sendBuffer(sendBufferSize), recvBuffer(recvBufferSize))

        call MPI_barrier(adflow_comm_world, ierr)
        call ECHK(ierr, __FILE__, __LINE__)
        call toc(iTotal)

    contains

        subroutine computeDomainBoundingBoxes

            ! 计算每个本地 block 的轴对齐包围盒（AABB），然后通过
            ! MPI_Allgatherv 收集到所有进程，得到全局 xMin/xMax 数组。

            implicit none

            ! Working Variables
            real(kind=realType), dimension(3, nDom) :: xMinLocal, xMaxLocal

            xMinLocal = huge(1.0d0)
            xMaxLocal = -huge(1.0d0)
            do nn = 1, nDom
                call setPointers(nn, level, sps)
                do k = 1, kl
                    do j = 1, jl
                        do i = 1, il
                            do iDim = 1, 3
                                xMinLocal(iDim, nn) = &
                                    min(xMinLocal(iDim, nn), x(i, j, k, iDim))
                                xMaxLocal(iDim, nn) = &
                                    max(xMaxLocal(iDim, nn), x(i, j, k, iDim))
                            end do
                        end do
                    end do
                end do
            end do

            ! Now we can allgather the xMin and xMax  from each
            ! 通过 MPI_Allgatherv 收集每个进程的 xMin 和 xMax 到所有进程。
            ! processor to everyone
            call mpi_allgatherV(xMinLocal, nDom * 3, adflow_real, xMin, 3 * nDomProc, &
                                3 * cumDomProc, adflow_real, adflow_comm_world, ierr)
            call ECHK(ierr, __FILE__, __LINE__)

            call mpi_allgatherV(xMaxLocal, nDom * 3, adflow_real, xMax, 3 * nDomProc, &
                                3 * cumDomProc, adflow_real, adflow_comm_world, ierr)
            call ECHK(ierr, __FILE__, __LINE__)

        end subroutine computeDomainBoundingBoxes

        subroutine buildGLobalSparseOverlap(overlap)

            ! 构建全局稀疏重叠矩阵（CSR 格式）。
            ! 首先通过聚类分析和 AABB 包围盒检查排除不可能重叠的 block 对，
            ! 然后收集所有进程的结果，形成全局一致的稀疏矩阵。

            use oversetData, only: clusters
            implicit none

            ! Input/Output
            type(CSRMatrix), intent(inout) :: overlap

            ! Working
            integer(kind=intType), dimension(:), allocatable :: colIndLocal, rowPtrLocal
            logical, dimension(:, :), allocatable :: localOverlap
            integer(kind=intType) :: nnzLocal
            integer(kind=intType), dimension(:), allocatable :: nnzProc, cumNNzProc

            ! Allocate the space for my processor's compoent of iOverlap. The
            ! number of rows is the number of blocks I own (in my own numbering)
            ! and the coluns are the total number of blocks. It is initialized
            ! to True, and remains that way unless we can conclusively prove the
            ! blocks don't overlap.
            ! 分配本地重叠判断矩阵。行数为本进程拥有的 block 数，列数为
            ! 全局 block 总数。初始假设所有 block 对都可能重叠，然后通过后续检查排除。
            allocate (localOverlap(nDom, nDomTotal))
            localOverlap = .True.

            ! Assume all rows are dense, and decrement when we eliminate an
            ! 假设所有行都是稠密的，每排除一个 block 对就减少 nnzLocal 计数。
            ! entry
            nnzLocal = nDom * nDomTotal

            ! Bounding box check: We will check our *own* blocks against the
            ! bounding boxes for for each domain.  This will fill up the
            ! localOverlapArray and determine nnzLocal -- the number of
            ! non-zero local entries in the global sparse matrix.
            ! AABB 包围盒检查。将本进程的每个 block 与全局所有 block 的
            ! 包围盒进行交集测试。若包围盒不相交，则排除该 block 对（localOverlap=.False.），
            ! 并减少 nnzLocal 计数。

            do nn = 1, nDom
                iDom = cumDomProc(myid) + nn

                ! Now Loop over *all* of the other blocks
                ! 遍历所有其他 block（包括本进程和其他进程的）。
                do jDom = 1, nDomTotal

                    ! We can eliminate some of pairs using the cluser
                    ! analysis. Note that the cluster analysis will take care
                    ! of making sure that a block doesn't interset itself. ie,
                    ! the diagonal of the full matrix must be .False.
                    ! 聚类排除。同一聚类内的 block 已通过 1-to-1 面匹配连接，
                    ! 无需进行 overset 搜索。因此对角线（block 与自身）和同一聚类内的
                    ! block 对均被排除。

                    if (clusters(iDom) == clusters(jDom)) then
                        localOverlap(nn, jDom) = .False.
                        nnzLocal = nnzLocal - 1
                    end if

                    ! Only do the spatial check if we haven't elminated the
                    ! connection through the cluster check
                    ! 若聚类检查未排除，则进行 AABB 包围盒交集测试。
                    ! 若两个 block 的包围盒在任一坐标轴方向无重叠，则排除该 block 对。

                    if (localOverlap(nn, jDom)) then

                        ! Now do the box overlap check
                        ! 执行 AABB 包围盒重叠检查。
                        if ( &
                            xMin(1, iDom) >= xMax(1, jDom) .or. &
                            xMax(1, iDom) <= xMin(1, jDom) .or. &
                            xMin(2, iDom) >= xMax(2, jDom) .or. &
                            xMax(2, iDom) <= xMin(2, jDom) .or. &
                            xMin(3, iDom) >= xMax(3, jDom) .or. &
                            xMax(3, iDom) <= xMin(3, jDom)) then

                            ! These bounding boxes do not intersect.
                            ! 包围盒无交集，排除该 block 对。
                            ! 包围盒无交集，排除该 block 对。
                            localOverlap(nn, jDom) = .False.
                            nnzLocal = nnzLocal - 1
                        end if
                    end if
                end do
            end do

            ! Now, create a sparse matrix representation of the local part
            ! 将本地重叠判断结果转换为 CSR 格式的稀疏矩阵。

            allocate (colIndLocal(nnzLocal), rowPtrLocal(nDom + 1))
            rowPtrLocal(1) = 1
            i = 0
            do nn = 1, nDom
                do jDom = 1, nDomTotal
                    if (localOverlap(nn, jDom)) then
                        i = i + 1
                        colIndLocal(i) = jDom
                    end if
                end do
                rowPtrLocal(nn + 1) = i + 1
            end do

            ! Now we want to assemble the global (sparse!) connectivity
            ! matrix for all processors. This is going to require a little
            ! communication of sizes first followed by the actual data.
            ! 通过 MPI_Allgather 收集所有进程的本地稀疏矩阵信息，
            ! 组装成全局一致的 CSR 矩阵。

            ! Determine distribution of non-zero locations
            ! 确定非零元素在各进程间的分布。
            allocate (nnzProc(nProc), cumNNZProc(0:nProc))
            call mpi_allgather(nnzLocal, 1, adflow_integer, nnzProc, 1, adflow_integer, &
                               adflow_comm_world, ierr)

            overlap%nnz = sum(nnzProc)
            overlap%nRow = nDomTotal
            overlap%nCol = nDomTotal
            overlap%nnzLocal = nnzLocal
            ! We can now know how big the global data will be
            ! 现在可以确定全局 CSR 数据的总大小。
            allocate ( &
                overlap%data(overlap%nnz), &
                overlap%colInd(overlap%nnz), &
                overlap%rowPtr(overlap%nRow + 1), &
                overlap%assignedProc(overlap%nnz))

            overlap%allocated = .True.
            cumNNZProc(0) = 0
            do iProc = 1, nProc
                cumNNZProc(iProc) = cumNNZProc(iProc - 1) + nnzProc(iProc)
            end do

            ! Correct for rowPtrLocal for the cumulative number of nnz up to
            ! 根据本进程之前的累积非零元素数修正 rowPtrLocal。
            ! this proc:
            rowPtrLocal = rowPtrLocal + cumNNZProc(myid)

            ! Gather the column indicies
            ! 收集列索引到全局 CSR 矩阵。
            call mpi_allgatherV(colIndLocal, nnzLocal, adflow_integer, overlap%colInd, &
                                nnzProc, cumNNZProc, adflow_integer, adflow_comm_world, ierr)

            ! Now we gather the rowPtr to everone
            ! 将行指针分发到所有进程。
            overlap%rowPtr(1) = 1
            call mpi_allgatherV(rowPtrLocal(2:nDom), nDom, adflow_integer, &
                                overlap%rowPtr(2:nDomTotal + 1), &
                                nDomProc, cumDomProc, adflow_integer, adflow_comm_world, ierr)

            ! Initialize the assignedProc to the owned rows of a processor
            ! 初始化 assignedProc，表示每个非零元素所属的负责进程。
            do iProc = 0, nProc - 1
                overlap%assignedProc(cumNNZProc(iProc) + 1:cumNNZProc(iProc + 1)) = iProc
            end do

            deallocate (colIndLocal, rowPtrLocal, localOverlap, cumNNzProc)

        end subroutine buildGlobalSparseOverlap

        subroutine doMyWork(flag)

            ! This internal subroutine which may be called repeadly, performs
            ! as many of the searches my processor is responsible for. It
            ! returns true when all the work has been completed.
            ! doMyWork 是核心搜索调度子程序。遍历本进程负责的所有搜索任务，
            ! 检查所需的 oBlock（ADT 树）和 oFringe（搜索点）是否已就绪。
            ! 若就绪则执行 fringeSearch 进行 donor 搜索，并记录耗时。
            ! 当所有任务完成时返回 flag=.True.，否则为 .False.。

            implicit none
            logical, intent(out) :: flag
            integer(kind=intType) :: iDom, jDom, jj

            flag = .True.
            do iWork = 1, nWork

                iDom = work(1, iWork)
                jDom = work(2, iWork)
                jj = work(3, iWork) ! Index from the overlap matrix

                ! Check if I have the oBlock and fringes i need to do this
                ! 检查所需 oBlock 和 oFringe 是否已就绪，且该搜索任务尚未完成。
                ! intersection and I haven't already done it.
                if (oBlockReady(iDom) .and. oFringeReady(jDom) .and. &
                    work(4, iWork) == 0) then

                    startTime = mpi_wtime()

                    call fringeSearch(oBlocks(iDom), oFringes(jDom))
                    endTime = mpi_wtime()
                    overlap%data(jj) = endTime - startTime

                    ! Flag this work as being done:
                    ! 标记该搜索任务已完成。
                    work(4, iWork) = 1
                end if

                ! If any one is not done, flag is flipped to False.
                ! 若仍有任务未完成，将 flag 设为 False。
                if (work(4, iWork) /= 1) then
                    flag = .False.
                end if
            end do

        end subroutine doMyWork

    end subroutine oversetComm

    subroutine writePartitionedMesh(fileName)

        ! This is a debugging routine for writing out meshes *as they are
        ! partioned*. This can be useful for debugging overset issues. Only
        ! the grid coordinates are written...these will have to be post
        ! processed to get connectivity information if the grid is to be
        ! used as input again.
        ! 调试子程序。将当前 MPI 分区后的网格坐标写入 CGNS 文件，
        ! 便于可视化检查 overset 问题和分区边界。

        use constants
        use communication, only: adflow_comm_world, myID, nProc
        use blockPointers, only: il, jl, kl, nx, ny, nz, x, nDom
        use utils, only: EChk, setPointers
        use su_cgns
        implicit none

        character(len=*), intent(in) :: fileName
        integer(kind=intType) :: nDomTotal, iProc, nn, i, j, k, iDim, iDom, ierr, ii
        integer(kind=intType) :: iii, jjj, kkk
        integer(kind=intType) :: bufSize, maxSize, ibufSize, imaxSize
        integer(kind=intType), dimension(3, nDom) :: localDim
        integer(kind=intType), dimension(:), allocatable :: nDomProc, cumDomProc
        integer(kind=intType), dimension(:, :), allocatable :: dims
        real(kind=realType), dimension(:), allocatable :: buffer
        real(kind=realType), dimension(:, :, :, :), allocatable :: xtmp
        integer(kind=intType) :: ier, zoneCOunter, base, zoneID, coordID, cg, zone
        integer(kind=cgsize_t) :: sizes(9)
        integer(kind=intType) :: ifield, iSol
        character(len=40) :: tmpStr, zoneName
        character(len=32) :: coorNames(3)
        integer mpiStatus(MPI_STATUS_SIZE)
        character(len=maxStringLen) :: zoneProcFormat = "(A, I5.5, A, I3.3)"

        coorNames(1) = "CoordinateX"
        coorNames(2) = "CoordinateY"
        coorNames(3) = "CoordinateZ"

        call MPI_BARRIER(adflow_comm_world, ierr)

        ! Gather the dimensions of all blocks to everyone
        ! 收集所有 block 的尺寸到所有进程。
        call mpi_allreduce(nDom, nDomTotal, 1, adflow_integer, MPI_SUM, &
                           adflow_comm_world, ierr)
        call ECHK(ierr, __FILE__, __LINE__)

        ! Store the sizes of the local blocks
        ! 存储本进程本地 block 的尺寸。
        do nn = 1, nDom
            call setPointers(nn, 1, 1)

            ! Store the 'l' sizes for transferring
            ! 存储用于传输的 'l' 方向尺寸。
            localDim(1, nn) = il
            localDim(2, nn) = jl
            localDim(3, nn) = kl
        end do

        ! Allocate the space we need for the numbers and cumulative form
        ! 为数量数组及其累积形式分配空间。
        allocate (nDomProc(0:nProc - 1), cumDomProc(0:nProc), dims(3, nDomTotal))

        ! Receive the number of domains from each proc using an allgather.
        ! 使用 MPI_Allgatherv 接收每个进程的 domain 数量。
        call mpi_allgather(nDom, 1, adflow_integer, nDomProc, 1, adflow_integer, &
                           adflow_comm_world, ierr)
        call ECHK(ierr, __FILE__, __LINE__)

        ! Compute the cumulative format:
        ! 计算累积格式，便于后续分发数据。
        cumDomProc(0) = 0
        do iProc = 1, nProc
            cumDomProc(iProc) = cumDomProc(iProc - 1) + nDomProc(iProc - 1)
        end do

        ! We will also allgather all of the block sizes which will make
        ! 同时收集所有 block 的尺寸，使所有进程都知道正确的数据大小。
        ! things a little easier since everyone will know the proper sizes
        ! for the sends
        call mpi_allgatherV(localDim, nDom * 3, adflow_integer, dims, 3 * nDomProc, &
                            3 * cumDomProc, adflow_integer, adflow_comm_world, ierr)
        call ECHK(ierr, __FILE__, __LINE__)

        maxSize = 0
        do i = 1, nDomTotal
            maxSize = max(maxSize, dims(1, i) * dims(2, i) * dims(3, i) * 3)
        end do

        allocate (buffer(maxSize))

        if (myid == 0) then

            ! Open the CGNS File
            ! 打开 CGNS 文件。
            call cg_open_f(fileName, mode_write, cg, ier)
            base = 1
            call cg_base_write_f(cg, "Base#1", 3, 3, base, ier)

            zoneCounter = 0
            ! Write my own blocks first
            ! 首先写入本进程拥有的 block。
            do nn = 1, nDom
                call setPointers(nn, 1, 1)

                sizes(1) = il
                sizes(2) = jl
                sizes(3) = kl
                sizes(4) = nx
                sizes(5) = ny
                sizes(6) = nz
                sizes(7) = 0
                sizes(8) = 0
                sizes(9) = 0

                zoneCounter = zoneCounter + 1
                write (zonename, zoneProcFormat) 'domain.', zoneCounter, 'proc.', myid

                call cg_zone_write_f(cg, base, zonename, sizes, Structured, zoneID, ier)

                allocate (xtmp(sizes(1), sizes(2), sizes(3), 3))

                do k = 1, kl
                    do j = 1, jl
                        do i = 1, il
                            xtmp(i, j, k, 1:3) = x(i, j, k, 1:3)
                        end do
                    end do
                end do

                do idim = 1, 3
                    call cg_coord_write_f(cg, base, zoneID, realDouble, coorNames(idim), &
                                          xtmp(:, :, :, idim), coordID, ier)
                end do
                deallocate (xtmp)
            end do

            ! Now loop over the remaining blocks...receiving each and writing:
            ! 遍历剩余的 block，接收并写入文件。

            do iProc = 1, nProc - 1
                do nn = 1, nDomProc(iProc)
                    iDom = cumDomProc(iProc) + nn
                    bufSize = dims(1, iDom) * dims(2, iDom) * dims(3, iDom) * 3

                    call MPI_Recv(buffer, bufSize, adflow_real, iProc, iProc, &
                                  adflow_comm_world, mpiStatus, ierr)

                    zoneCounter = zoneCounter + 1
                    write (zonename, zoneProcFormat) 'domain.', zoneCounter, 'proc.', iProc
                    sizes(1) = dims(1, iDom)
                    sizes(2) = dims(2, iDom)
                    sizes(3) = dims(3, iDom)
                    sizes(4) = dims(1, iDom) - 1
                    sizes(5) = dims(2, iDom) - 1
                    sizes(6) = dims(3, iDom) - 1
                    sizes(7) = 0
                    sizes(8) = 0
                    sizes(9) = 0
                    call cg_zone_write_f(cg, base, zonename, sizes, Structured, zoneID, ier)
                    ii = 0
                    allocate (xtmp(sizes(1), sizes(2), sizes(3), 3))
                    do k = 1, sizes(3)
                        do j = 1, sizes(2)
                            do i = 1, sizes(1)
                                xtmp(i, j, k, 1) = buffer(ii + 1)
                                xtmp(i, j, k, 2) = buffer(ii + 2)
                                xtmp(i, j, k, 3) = buffer(ii + 3)
                                ii = ii + 3
                            end do
                        end do
                    end do

                    do idim = 1, 3
                        call cg_coord_write_f(cg, base, zoneID, realDouble, coorNames(idim), &
                                              xtmp(:, :, :, idim), coordID, ier)
                    end do
                    deallocate (xtmp)
                end do
            end do
        else
            ! Pack and send my stuff:
            ! 打包并发送本进程的数据。
            do nn = 1, nDom
                call setPointers(nn, 1, 1)
                ii = 0
                do k = 1, kl
                    do j = 1, jl
                        do i = 1, il
                            do iDim = 1, 3
                                buffer(ii + idim) = x(i, j, k, iDim)
                            end do
                            ii = ii + 3
                        end do
                    end do
                end do

                call mpi_send(buffer, ii, adflow_real, 0, myid, &
                              adflow_comm_world, ierr)
            end do
        end if

        deallocate (buffer, nDomProc, cumDomProc, dims)

    end subroutine writePartitionedMesh

    ! Debugging routine for writing the dual grids along with the volume
    ! 调试子程序：将 dual grid 和体积数据以 CGNS 格式写出。
    ! in CGNS format to help debug.

    subroutine writeDualMesh(fileName)

        ! This is a debugging routine for writing out meshes *as they are
        ! partioned*. This can be useful for debugging overset issues.
        ! 调试子程序。将双网格（dual grid，即 cell 中心网格）的坐标、
        ! 体积和 iblank 值写入 CGNS 文件。与 writePartitionedMesh 不同，此处输出
        ! 的是 cell 中心而非节点坐标，便于检查体积和挖洞结果。
        use constants
        use communication, only: adflow_comm_world, myid, nProc
        use blockPointers, only: ie, je, ke, il, jl, kl, x, globalCell, vol, &
                                 nDom, iblank
        use utils, only: setPointers, EChk
        use su_cgns
        implicit none

        character(len=*), intent(in) :: fileName
        integer(kind=intType) :: nDomTotal, iProc, nn, i, j, k, iDim, iDom, ierr, ii
        integer(kind=intType) :: iii, jjj, kkk
        integer(kind=intType) :: bufSize, maxSize, ibufSize, imaxSize
        integer(kind=intType), dimension(3, nDom) :: localDim
        integer(kind=intType), dimension(:), allocatable :: nDomProc, cumDomProc
        integer(kind=intType), dimension(:, :), allocatable :: dims
        real(kind=realType), dimension(:), allocatable :: buffer
        real(kind=realType), dimension(:, :, :, :), allocatable :: xtmp
        integer(kind=intType) :: ier, zoneCOunter, base, zoneID, coordID, cg, zone
        integer(kind=cgsize_t) :: sizes(9)
        integer(kind=intType) :: ifield, iSol
        character(len=40) :: tmpStr, zoneName
        character(len=32) :: coorNames(3)
        integer mpiStatus(MPI_STATUS_SIZE)
        character(len=maxStringLen) :: zoneFormat = "(A, I5.5)"

        coorNames(1) = "CoordinateX"
        coorNames(2) = "CoordinateY"
        coorNames(3) = "CoordinateZ"

        ! Gather the dimensions of all blocks to everyone
        ! 收集所有 block 的尺寸到所有进程。
        call mpi_allreduce(nDom, nDomTotal, 1, adflow_integer, MPI_SUM, &
                           adflow_comm_world, ierr)
        call ECHK(ierr, __FILE__, __LINE__)

        ! Store the sizes of the local blocks
        ! 存储本进程本地 block 的尺寸。
        do nn = 1, nDom
            call setPointers(nn, 1, 1)
            localDim(1, nn) = ie
            localDim(2, nn) = je
            localDim(3, nn) = ke
        end do

        ! Allocate the space we need for the numbers and cumulative form
        ! 为数量数组及其累积形式分配空间。
        allocate (nDomProc(0:nProc - 1), cumDomProc(0:nProc), dims(3, nDomTotal))

        ! Receive the number of domains from each proc using an allgather.
        ! 使用 MPI_Allgatherv 接收每个进程的 domain 数量。
        call mpi_allgather(nDom, 1, adflow_integer, nDomProc, 1, adflow_integer, &
                           adflow_comm_world, ierr)
        call ECHK(ierr, __FILE__, __LINE__)

        ! Compute the cumulative format:
        ! 计算累积格式，便于后续分发数据。
        cumDomProc(0) = 0
        do iProc = 1, nProc
            cumDomProc(iProc) = cumDomProc(iProc - 1) + nDomProc(iProc - 1)
        end do

        ! We will also allgather all of the block sizes which will make
        ! 同时收集所有 block 的尺寸，使所有进程都知道正确的数据大小。
        ! things a little easier since everyone will know the proper sizes
        ! for the sends
        call mpi_allgatherV(localDim, nDom * 3, adflow_integer, dims, 3 * nDomProc, &
                            3 * cumDomProc, adflow_integer, adflow_comm_world, ierr)
        call ECHK(ierr, __FILE__, __LINE__)

        maxSize = 0
        do i = 1, nDomTotal
            maxSize = max(maxSize, dims(1, i) * dims(2, i) * dims(3, i) * 5)
        end do

        allocate (buffer(maxSize))

        if (myid == 0) then
            call cg_open_f(fileName, mode_write, cg, ier)
            base = 1
            call cg_base_write_f(cg, "Base#1", 3, 3, base, ier)

            zoneCounter = 0
            ! Write my own blocks first
            ! 首先写入本进程拥有的 block。
            do nn = 1, nDom
                call setPointers(nn, 1, 1)

                sizes(1) = ie
                sizes(2) = je
                sizes(3) = ke
                sizes(4) = il
                sizes(5) = jl
                sizes(6) = kl
                sizes(7) = 0
                sizes(8) = 0
                sizes(9) = 0

                zoneCounter = zoneCounter + 1
                write (zonename, zoneFormat) 'domain.', zoneCounter

                call cg_zone_write_f(cg, base, zonename, sizes, Structured, zoneID, ier)

                allocate (xtmp(sizes(1), sizes(2), sizes(3), 5))

                do k = 1, ke
                    do j = 1, je
                        do i = 1, ie
                            xtmp(i, j, k, 1:3) = eighth * ( &
                                                 x(i - 1, j - 1, k - 1, :) + &
                                                 x(i, j - 1, k - 1, :) + &
                                                 x(i - 1, j, k - 1, :) + &
                                                 x(i, j, k - 1, :) + &
                                                 x(i - 1, j - 1, k, :) + &
                                                 x(i, j - 1, k, :) + &
                                                 x(i - 1, j, k, :) + &
                                                 x(i, j, k, :))
                            xtmp(i, j, k, 4) = vol(i, j, k)
                            if (globalCell(i, j, k) >= 0) then
                                xtmp(i, j, k, 5) = dble(iblank(i, j, k))
                            else
                                xtmp(i, j, k, 5) = zero
                            end if
                        end do
                    end do
                end do

                do idim = 1, 3
                    call cg_coord_write_f(cg, base, zoneID, realDouble, coorNames(idim), &
                                          xtmp(:, :, :, idim), coordID, ier)
                end do

                call cg_sol_write_f(cg, base, zoneID, "flowSolution", Vertex, iSol, ier)

                call cg_field_write_f(cg, base, zoneID, iSol, realDouble, "volume", &
                                      xtmp(:, :, :, 4), iField, ier)

                call cg_field_write_f(cg, base, zoneID, iSol, realDouble, "iBlank", &
                                      xtmp(:, :, :, 5), iField, ier)

                deallocate (xtmp)
            end do

            ! Now loop over the remaining blocks...receiving each and writing:
            ! 遍历剩余的 block，接收并写入文件。

            do iProc = 1, nProc - 1
                do nn = 1, nDomProc(iProc)
                    iDom = cumDomProc(iProc) + nn
                    bufSize = dims(1, iDom) * dims(2, iDom) * dims(3, iDom) * 5

                    call MPI_Recv(buffer, bufSize, adflow_real, iProc, iProc, &
                                  adflow_comm_world, mpiStatus, ierr)

                    zoneCounter = zoneCounter + 1
                    write (zonename, zoneFormat) 'domain.', zoneCounter
                    sizes(1) = dims(1, iDom)
                    sizes(2) = dims(2, iDom)
                    sizes(3) = dims(3, iDom)
                    sizes(4) = dims(1, iDom) - 1
                    sizes(5) = dims(2, iDom) - 1
                    sizes(6) = dims(3, iDom) - 1
                    sizes(7) = 0
                    sizes(8) = 0
                    sizes(9) = 0
                    call cg_zone_write_f(cg, base, zonename, sizes, Structured, zoneID, ier)
                    ii = 0
                    allocate (xtmp(sizes(1), sizes(2), sizes(3), 5))
                    do k = 1, sizes(3)
                        do j = 1, sizes(2)
                            do i = 1, sizes(1)
                                xtmp(i, j, k, 1) = buffer(ii + 1)
                                xtmp(i, j, k, 2) = buffer(ii + 2)
                                xtmp(i, j, k, 3) = buffer(ii + 3)
                                xtmp(i, j, k, 4) = buffer(ii + 4)
                                xtmp(i, j, k, 5) = buffer(ii + 5)
                                ii = ii + 5
                            end do
                        end do
                    end do

                    do idim = 1, 3
                        call cg_coord_write_f(cg, base, zoneID, realDouble, coorNames(idim), &
                                              xtmp(:, :, :, idim), coordID, ier)
                    end do

                    call cg_sol_write_f(cg, base, zoneID, "flowSolution", Vertex, iSol, ier)
                    call cg_field_write_f(cg, base, zoneID, iSol, realDouble, "volume", &
                                          xtmp(:, :, :, 4), iField, ier)
                    call cg_field_write_f(cg, base, zoneID, iSol, realDouble, "iBlank", &
                                          xtmp(:, :, :, 5), iField, ier)

                    deallocate (xtmp)
                end do
            end do

        else

            ! Pack and send my stuff:
            ! 打包并发送本进程的数据。
            do nn = 1, nDom
                call setPointers(nn, 1, 1)
                ii = 0
                do k = 1, ke
                    do j = 1, je
                        do i = 1, ie
                            do iDim = 1, 3
                                buffer(ii + idim) = eighth * ( &
                                                    x(i - 1, j - 1, k - 1, idim) + &
                                                    x(i, j - 1, k - 1, idim) + &
                                                    x(i - 1, j, k - 1, idim) + &
                                                    x(i, j, k - 1, idim) + &
                                                    x(i - 1, j - 1, k, idim) + &
                                                    x(i, j - 1, k, idim) + &
                                                    x(i - 1, j, k, idim) + &
                                                    x(i, j, k, idim))
                            end do
                            buffer(ii + 4) = vol(i, j, k)
                            if (globalCell(i, j, k) > 0) then
                                buffer(ii + 5) = dble(iblank(i, j, k))
                            else
                                buffer(ii + 5) = zero
                            end if

                            ii = ii + 5
                        end do
                    end do
                end do

                call mpi_send(buffer, ii, adflow_real, 0, myid, &
                              adflow_comm_world, ierr)
            end do
        end if

        deallocate (buffer, nDomProc, cumDomProc, dims)

    end subroutine writeDualMesh

    !
    !       determineClusters determines which blocks are connected with
    !       1to1 cgns connections. Essentially what we are doing is
    !       identifying the consitutive multiblock meshes that make up
    !       an overset mesh. There should be precisely 1 cluster for a
    !       face mached mesh and 2 or more for a overset mesh
    !
    !       determineClusters 通过 CGNS 的 1-to-1 连接关系识别 block 聚类。
    !       同一聚类内的 block 通过面匹配连接，不同聚类之间通过 overset 连接。
    !       例如：背景网格和机身网格分别属于不同聚类。该信息用于排除同一聚类内
    !       block 之间的重叠搜索（因为它们已经通过 1-to-1 连接耦合）。

    subroutine determineClusters()

        use constants
        use blockPointers, only: nDom, flowDoms
        use cgnsGrid, only: CGNSDoms, cgnsNDom
        use communication, only: adflow_comm_world, myID
        use oversetData, only: clusters, nDomTotal, nClusters, cumDomProc
        implicit none

        ! Working variables
        integer(kind=intType) :: numBlocks, blockID, cgnsBlk, ierr, clusterID
        integer(kind=intType) :: i, nn
        integer(kind=intType), dimension(nDomTotal) :: clustersLocal
        logical :: blocksAvailable

        ! Initialize the cluster of each of the CGNSDoms to 0
        ! 初始化每个 CGNS domain 的 cluster 编号为 0。
        do i = 1, cgnsNDom
            cgnsDoms(i)%cluster = 0
        end do

        ! Allocate clusters (defined in overset)
        ! 分配 clusters 数组（定义在 overset 模块中）。
        allocate (clusters(nDomTotal))

        ! Initialize cluster counter
        ! 初始化 cluster 计数器。
        clusterID = 0

        ! Initialize counter of classified blocks
        ! 初始化已分类 block 的计数器。
        blockID = 0

        ! Initialize variable to state that we have unclassified blocks
        ! 初始化变量，表示仍有未分类的 block。
        blocksAvailable = .True.

        ! Loop until all blocks are checked
        ! 循环直到所有 block 都被检查。
        do while (blocksAvailable)

            ! Find position of the available block
            ! 找到可用 block 的位置。
            blocksAvailable = .false.

            do while ((.not. blocksAvailable) .and. (blockID .lt. cgnsnDom))
                blockID = blockID + 1 ! Increment counter
                if (cgnsDoms(blockID)%cluster == 0) then
                    blocksAvailable = .true.
                end if
            end do

            ! If we have blocks available, we start the search
            ! 若存在可用 block，开始搜索。
            if (blocksAvailable) then
                clusterID = clusterID + 1 ! Increment the running cluser counter
                cgnsDoms(blockID)%cluster = clusterID
                call clusterSearch(blockID)
            end if

        end do

        ! Set the clusters to 0 so we can just all reduce
        ! 将 clusters 清 0，便于后续 AllReduce 汇总。
        clustersLocal = 0

        ! Set the cluster ID for all my blocks:
        ! 为本进程所有 block 设置 cluster ID。
        do nn = 1, nDom
            cgnsBlk = flowDoms(nn, 1, 1)%cgnsBlockID
            clustersLocal(cumDomProc(myid) + nn) = cgnsDoms(cgnsBlk)%cluster
        end do
        call MPI_Allreduce(clustersLocal, clusters, nDomTotal, adflow_integer, MPI_SUM, &
                           adflow_comm_world, ierr)

        ! Finally, set the total number of clusters
        ! 最后设置 cluster 的总数。
        nClusters = clusterID

    contains

        recursive subroutine clusterSearch(blockID)

            ! This is the recursive part of cluster search
            ! 这是 cluster 搜索的递归部分。
            implicit none

            ! Subroutine inputs
            integer(kind=intType), intent(in) :: blockID

            ! Working variables
            integer(kind=intTYpe) :: clusterID, connID, connBlock

            ! Get the cluster ID from the reference block
            ! 从参考 block 获取 cluster ID。
            clusterID = cgnsDoms(blockID)%cluster

            ! Loop over all connections of this block
            ! 遍历该 block 的所有连接。
            do connID = 1, cgnsDoms(blockID)%n1to1

                connBlock = cgnsDoms(blockID)%conn1to1(connID)%donorBlock

                ! Check if connected block is already classified
                ! 检查已连接的 block 是否已被分类。
                if (cgnsDoms(connBlock)%cluster == 0) then
                    cgnsDoms(connBlock)%cluster = clusterID ! Assign block to the same cluster
                    call clusterSearch(connBlock) ! Start search on the new block

                else if (cgnsDoms(connBlock)%cluster .ne. clusterID) then ! Check symmetry
                    print *, 'Non-symmetric connection between CGNS blocks:', blockID, ' and', connBlock
                    stop
                end if
            end do

        end subroutine clusterSearch
    end subroutine determineClusters

    subroutine determineViscousDirs()

        ! Set the viscousDir flags in the CGNS grid based on the CGNS grid
        ! boundary conditions
        ! 根据 CGNS 边界条件设置 viscousDir 标志。
        ! 对于粘性壁面（NSWallAdiabatic/NSWallIsoThermal）或欧拉壁面（EulerWall），
        ! 判断壁面法向对应哪个网格方向（i/j/k），用于后续 overset 质量评估中的
        ! 壁面距离加权计算。
        use constants
        use cgnsGrid, only: CGNSDoms, cgnsNDom
        use communication, only: myid
        implicit none

        ! Working variables
        integer(kind=intType) :: i, j, bc

        do i = 1, cgnsNDom
            do j = 1, cgnsDoms(i)%nBocos
                bc = cgnsDoms(i)%bocoInfo(j)%BCType

                if (bc == NSWallAdiabatic .or. bc == NSWallIsoThermal .or. bc == EulerWall) then

                    if (cgnsDoms(i)%bocoInfo(j)%iBeg == cgnsDoms(i)%bocoInfo(j)%iEnd) &
                        cgnsDoms(i)%viscousDir(1) = .True.

                    if (cgnsDoms(i)%bocoInfo(j)%jBeg == cgnsDoms(i)%bocoInfo(j)%jEnd) &
                        cgnsDoms(i)%viscousDir(2) = .True.

                    if (cgnsDoms(i)%bocoInfo(j)%kBeg == cgnsDoms(i)%bocoInfo(j)%kEnd) &
                        cgnsDoms(i)%viscousDir(3) = .True.
                end if
            end do
        end do
    end subroutine determineViscousDirs

    subroutine setExplicitHoleCut(flag)

        ! This is meant to be the gateway for doing any explict hole
        ! cutting. Right now we have a call-back approach
        ! 显式挖洞（Explicit Hole Cutting）的入口子程序。
        ! 根据 Python 层传入的 flag 数组，将指定 cell 的 iblank 设为 -4（显式洞），
        ! 然后交换 halo 层的 iblank 值，确保边界一致性。

        use constants
        use adjointVars, only: nCellsGlobal
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use blockPointers, only: nDom, il, jl, kl, x, iBlank, flowDoms
        use utils, only: setPointers
        use communication, only: commPatternCell_2nd, internalCell_2nd
        use haloExchange, only: whalo1to1IntGeneric
        use adjointvars, only: nCellsLocal
        implicit none

        ! Input/output
        integer(kind=intType), dimension(:), intent(in) :: flag

        ! Working
        integer(kind=intType) :: i, j, k, ii, nn, sps, level

        dciCounts(7)=dciCounts(7)+1
        level = 1
        ! Set iblank to -4 if the flag is true:
        ! 若 flag 为真，将 iblank 设为 -4（标记为 hole）。
        ii = 0
        do nn = 1, nDom
            do sps = 1, nTimeIntervalsSpectral
                call setPointers(nn, 1, sps)

                do k = 2, kl
                    do j = 2, jl
                        do i = 2, il
                            ii = ii + 1
                            if (flag(ii) /= 0) then
                                iblank(i, j, k) = -4
                            end if
                        end do
                    end do
                end do
            end do
        end do

        do sps = 1, nTimeIntervalsSpectral
            ! Exchange iblanks
            domainLoop: do nn = 1, nDom
                flowDoms(nn, level, sps)%intCommVars(1)%var => &
                    flowDoms(nn, level, sps)%iblank(:, :, :)
            end do domainLoop

            ! Run the generic integer exchange
            ! 执行通用的整数交换通信。
            call wHalo1to1IntGeneric(1, level, sps, commPatternCell_2nd, internalCell_2nd)
        end do

    end subroutine setExplicitHoleCut

    subroutine flagCellsInSurface(pts, npts, conn, nconn, flag, ncell, blockids, nblocks, k_min)

        ! flagCellsInSurface 用于标记位于给定封闭曲面内部的 cell。
        ! 常用于螺旋桨或运动部件的显式挖洞：将部件表面网格投影到背景网格上，
        ! 标记所有内部 cell 为洞。算法通过 ADT（Alternating Digital Tree）
        ! 最近点搜索和法向点积测试判断 cell 是否在曲面内部。

        use constants
        use communication, only: myID
        use adtBuild, only: buildSerialQuad, destroySerialQuad
        use adtLocalSearch, only: minDistanceTreeSearchSinglePoint
        use ADTUtils, only: stack
        use ADTData
        use blockPointers, only: x, il, jl, kl, nDom, iBlank, vol, nbkGlobal, kBegOr
        use adjointVars, only: nCellsLocal
        use utils, only: setPointers, EChk, mynorm2
        use sorting, only: famInList
        implicit none

        ! Input/Output
        integer(kind=intType), intent(in) :: npts, nconn, ncell, nblocks
        real(kind=realType), intent(in), dimension(3, npts) :: pts
        integer(kind=intType), intent(in), dimension(4, nconn) :: conn
        integer(kind=intType), intent(inout), dimension(ncell) :: flag
        integer(kind=intType), intent(in), dimension(nblocks) :: blockids
        integer(kind=intType), intent(in) :: k_min

        ! Working variables
        integer(kind=intType) :: i, j, k, l, nn, iDim, cellID, intInfo(3), sps, level, iii, ierr
        integer(kind=intType) :: iblock, cell_counter, k_cgns
        real(kind=realType) :: dStar, frac, volLocal
        real(kind=realType), dimension(3) :: minX, maxX, v1, v2, v3, axisVec
        real(kind=realType), dimension(3) :: diag1, diag2, diag3, diag4, vertexPt
        real(kind=realType) :: dd1, dd2, dd3, dd4, diag_max
        type(adtType) :: ADT
        real(kind=realType), dimension(:, :), allocatable :: norm
        integer(kind=intType), dimension(:), allocatable :: normCount
        integer(kind=intType), dimension(:, :), pointer :: tmp

        ! ADT Type required data
        ! 构建 ADT（交替数字树）所需的额外数据。
        integer(kind=intType), dimension(:), pointer :: frontLeaves, frontLeavesNew
        type(adtBBoxTargetType), dimension(:), pointer :: BB
        real(kind=realType) :: coor(4), uvw(5)
        real(kind=realType) :: dummy(3, 2)

        ! we use the same approach as the actuator zone addition; we project the cell centers to the
        ! surface provided. This way, we can fairly quickly determine the coordinates
        ! that are inside the closed volumes. The surface mesh is duplicated on all procs, whereas
        ! the nodes projected are distributed based on the grid paritioning.
        ! 本算法与执行器盘（actuator zone）的处理方式类似：将 cell 中心投影到
        ! 给定的封闭曲面上。通过判断投影点与 cell 中心的相对位置，快速确定 cell 是否在
        ! 封闭体积内部。表面网格在所有进程上重复存储，而待投影的 cell 按网格分区分布。

        ! Since this is effectively a wall-distance calc it gets super
        ! costly for the points far away. Luckly, we can do a fairly
        ! simple shortcut: Just compute the bounding box of the region and
        ! use that as the "already found" distance in the closest point
        ! search. This will eliminate all the points further away
        ! immediately and this should be sufficiently fast.
        ! 由于这本质上是壁面距离计算，对于远离曲面的点会非常耗时。
        ! 采用简化策略：先计算曲面的包围盒，将其对角线长度作为 ADT 搜索的初始
        ! "已找到距离"。这样所有距离更远的点会被立即排除，大幅提升效率。

        ! So...compute that bounding box:
        ! 因此计算该 patch 的包围盒。
        do iDim = 1, 3
            minX(iDim) = minval(pts(iDim, :))
            maxX(iDim) = maxval(pts(iDim, :))
        end do

        ! Get the max distance. This should be quite conservative.
        ! 获取最大距离，作为保守的搜索半径。
        dStar = (maxX(1) - minx(1))**2 + (maxX(2) - minX(2))**2 + (maxX(3) - minX(3))**2

        ! Now build the tree.
        ! 现在构建 ADT 搜索树。
        call buildSerialQuad(size(conn, 2), size(pts, 2), pts, conn, ADT)

        ! Compute the (averaged) unique nodal vectors:
        ! 计算平均后的节点法向量。
        allocate (norm(3, size(pts, 2)), normCount(size(pts, 2)))

        norm = zero
        normCount = 0

        do i = 1, size(conn, 2)

            ! Compute cross product normal and normalize
            ! 计算叉积法向量并归一化。
            v1 = pts(:, conn(3, i)) - pts(:, conn(1, i))
            v2 = pts(:, conn(4, i)) - pts(:, conn(2, i))

            v3(1) = (v1(2) * v2(3) - v1(3) * v2(2))
            v3(2) = (v1(3) * v2(1) - v1(1) * v2(3))
            v3(3) = (v1(1) * v2(2) - v1(2) * v2(1))
            v3 = v3 / sqrt(v3(1)**2 + v3(2)**2 + v3(3)**2)

            ! Add to each of the four pts and increment the number added
            ! 将法向量累加到四个节点，并增加计数。
            do j = 1, 4
                norm(:, conn(j, i)) = norm(:, conn(j, i)) + v3
                normCount(conn(j, i)) = normCount(conn(j, i)) + 1
            end do
        end do

        ! Now just divide by the norm count
        ! 将累加结果除以法向量计数，得到平均法向量。
        do i = 1, size(pts, 2)
            norm(:, i) = norm(:, i) / normCount(i)
        end do

        ! Norm count is no longer needed
        ! 法向量计数不再需要，释放内存。
        deallocate (normCount)

        ! Allocate the extra data the tree search requires.
        ! 分配树搜索所需的额外数据。
        allocate (stack(100), BB(20), frontLeaves(25), frontLeavesNew(25))

        ! Now search for all the coordinate. Note that We have explictly
        ! 搜索所有坐标。注意：这里显式将 sps 设为 1，因为该功能仅在单网格下实现。
        ! set sps to 1 becuase it is only implemented for single grid.
        sps = 1
        level = 1
        cell_counter = 1

        do nn = 1, nDom
            call setPointers(nn, level, sps)

            ! only check this cell if it is within one of the block IDs we are asked to look at
            ! 仅当 cell 位于要求的 block ID 范围内时才检查。
            ! here, we reuse the famInList function from sorting.F90. The reason is just having
            ! 这里复用 sorting.F90 中的 famInList 函数，用于判断 block 是否在指定列表中。
            ! if (any(blockids == nbkGlobal)) does not work with complexify; complexify changes the
            ! == (or .eq.) to .ceq., which does not work with integers. The famInList is originally
            ! written for surface integrations, but the same idea applies here.
            if (famInList(nbkGlobal, blockids)) then
                do k = 2, kl
                    do j = 2, jl
                        do i = 2, il

                            ! get the k index of this cell in the cgns grid
                            ! 获取该 cell 在 CGNS 网格中的 k 方向索引。
                            k_cgns = k + kBegOr - 2

                            ! check if we are above the kmin range needed. if no kmin is provided, then the value
                            ! 检查是否超过所需的 kmin 范围。若未提供 kmin，则默认值 -1 使所有点都满足检查。
                            ! defaults to -1 from python, so all points satisfy the check
                            if (k_cgns .gt. k_min) then

                                ! calculate the 4 diagonals of the cell
                                ! 计算 cell 的四条对角线长度。
                                diag1 = x(i - 1, j - 1, k - 1, :) - x(i, j, k, :)
                                diag2 = x(i, j - 1, k - 1, :) - x(i - 1, j, k, :)
                                diag3 = x(i, j, k - 1, :) - x(i - 1, j - 1, k, :)
                                diag4 = x(i - 1, j, k - 1, :) - x(i, j - 1, k, :)

                                dd1 = diag1(1) * diag1(1) + diag1(2) * diag1(2) + diag1(3) * diag1(3)
                                dd2 = diag2(1) * diag2(1) + diag2(2) * diag2(2) + diag2(3) * diag2(3)
                                dd3 = diag3(1) * diag3(1) + diag3(2) * diag3(2) + diag3(3) * diag3(3)
                                dd4 = diag4(1) * diag4(1) + diag4(2) * diag4(2) + diag4(3) * diag4(3)

                                ! get the max
                                ! 取对角线长度的最大值。
                                diag_max = max(dd1, dd2, dd3, dd4)
                                ! if the projection is greater than this for any node, we stop testing the current point.
                                ! 若任意节点的投影距离大于此值，停止测试当前点。
                                ! we can work with squared distances for the sake of efficiency. the projection routine
                                ! 为提高效率，使用平方距离。投影例程本身也返回平方距离。
                                ! will also return the squared distance for the same reason.

                                ! First test the cell center
                                ! 首先测试 cell 中心。
                                coor(1:3) = eighth * ( &
                                            x(i - 1, j - 1, k - 1, :) + &
                                            x(i, j - 1, k - 1, :) + &
                                            x(i - 1, j, k - 1, :) + &
                                            x(i, j, k - 1, :) + &
                                            x(i - 1, j - 1, k, :) + &
                                            x(i, j - 1, k, :) + &
                                            x(i - 1, j, k, :) + &
                                            x(i, j, k, :))

                                ! reset the "closest point already found" variable.
                                ! 重置已找到最近点的变量。
                                coor(4) = dStar
                                intInfo(3) = 0
                                call minDistancetreeSearchSinglePoint(ADT, coor, intInfo, &
                                                                      uvw, dummy, 0, BB, &
                                                                      frontLeaves, frontLeavesNew)
                                cellID = intInfo(3)

                                if (cellID > 0) then

                                    ! Now check if this was successful or not:
                                    ! 检查投影是否成功。
                                    if (checkInside()) then
                                        ! We are inside the region. Flag this cell
                                        ! 点在区域内，标记该 cell。
                                        flag(cell_counter) = 1
                                    else if (uvw(4) .lt. diag_max) then
                                        ! We are outside, but the projection is smaller than the biggest diagonal.
                                        ! 点在区域外，但投影距离小于最大对角线。
                                        ! This means we are outside, but not sufficiently far.
                                        ! 这意味着点在区域外，但距离不够远。
                                        ! Check vectors between the center and each vertex

                                        do l = 1, 8
                                            select case (l)
                                            case (1)
                                                vertexPt = x(i - 1, j - 1, k - 1, :)
                                            case (2)
                                                vertexPt = x(i, j - 1, k - 1, :)
                                            case (3)
                                                vertexPt = x(i, j, k - 1, :)
                                            case (4)
                                                vertexPt = x(i - 1, j, k - 1, :)
                                            case (5)
                                                vertexPt = x(i - 1, j - 1, k, :)
                                            case (6)
                                                vertexPt = x(i, j - 1, k, :)
                                            case (7)
                                                vertexPt = x(i, j, k, :)
                                            case (8)
                                                vertexPt = x(i - 1, j, k, :)
                                            end select

                                            ! Now check if this was successful or not:
                                            ! 检查投影是否成功。
                                            if (checkNearby()) then
                                                ! We are inside the region. Flag this cell.
                                                ! 点在区域内，标记该 cell。
                                                flag(cell_counter) = 1
                                                exit
                                            end if
                                        end do

                                    end if
                                end if
                            end if

                            cell_counter = cell_counter + 1
                        end do
                    end do
                end do
            else
                ! we dont want to consider block, but we need to increment the counter
                ! 不需要考虑该 block，但仍需递增计数器。
                cell_counter = cell_counter + (kl - 1) * (jl - 1) * (il - 1)
            end if
        end do

        ! Final memory cleanup
        ! 最后的内存清理。
        deallocate (stack, norm, frontLeaves, frontLeavesNew, BB)
        call destroySerialQuad(ADT)

    contains

        function checkInside()

            implicit none
            logical :: checkInside
            integer(kind=intType) :: jj
            real(kind=realType) :: shp(4), xp(3), normal(3), v1(3), dp

            ! bi-linear shape functions (CCW ordering)
            ! 双线性形函数（逆时针顺序）。
            shp(1) = (one - uvw(1)) * (one - uvw(2))
            shp(2) = (uvw(1)) * (one - uvw(2))
            shp(3) = (uvw(1)) * (uvw(2))
            shp(4) = (one - uvw(1)) * (uvw(2))

            xp = zero
            normal = zero
            do jj = 1, 4
                xp = xp + shp(jj) * pts(:, conn(jj, cellID))
                normal = normal + shp(jj) * norm(:, conn(jj, cellID))
            end do

            ! Compute the dot product of normal with cell center
            ! 计算法向量与 cell 中心的点积。
            ! (stored in coor) with the point on the surface.
            v1 = coor(1:3) - xp
            dp = normal(1) * v1(1) + normal(2) * v1(2) + normal(3) * v1(3)

            if (dp < zero) then
                checkInside = .True.
            else
                checkInside = .False.
            end if
        end function checkInside

        function checkNearby()

            implicit none
            logical :: checkNearby
            integer(kind=intType) :: jj
            real(kind=realType) :: shp(4), xp(3), normal(3), v1(3), projLen
            real(kind=realType) :: vertexVec(3), projVec(3), projDist

            ! bi-linear shape functions (CCW ordering)
            ! 双线性形函数（逆时针顺序）。
            shp(1) = (one - uvw(1)) * (one - uvw(2))
            shp(2) = (uvw(1)) * (one - uvw(2))
            shp(3) = (uvw(1)) * (uvw(2))
            shp(4) = (one - uvw(1)) * (uvw(2))

            xp = zero
            do jj = 1, 4
                xp = xp + shp(jj) * pts(:, conn(jj, cellID))
            end do

            ! this is the vector that points from the cell center to the vertex
            ! 从 cell 中心指向顶点的向量。
            vertexVec = vertexPt - coor(1:3)

            ! this is the vector from the cell center to the projection
            ! 从 cell 中心指向投影点的向量。
            projVec = xp - coor(1:3)

            ! get the projection distance
            ! 获取投影距离。
            projDist = mynorm2(projVec)
            ! normalize it
            projVec = projVec / projDist

            ! compute the projected length of the vertexVec in the direction of projVec
            ! 计算 vertexVec 在 projVec 方向上的投影长度。
            projLen = vertexVec(1) * projVec(1) + vertexVec(2) * projVec(2) + vertexVec(3) * projVec(3)

            ! we flag this cell if this dot product is greater than the projection length
            ! 若该点积大于投影长度，则标记该 cell。
            if (projLen .gt. projDist) then
                checkNearby = .True.
            else
                checkNearby = .False.
            end if

        end function

    end subroutine flagCellsInSurface

    subroutine updateOverset(flag, n, closedFamList, nFam)

        ! This is the main gateway routine for updating the overset
        ! 这是更新重叠网格连接关系的主入口子程序。
        ! connectivity during a solution. It is wrapped and intended to be
        ! 它在对流场求解过程中被调用，供 Python 层调用。
        ! called from Python. What this routine does depends on the value
        ! of oversetUpdateMode:

        ! updateFrozen: Nothing happens. The initial
        ! updateFrozen：不更新，保持初始化时的连接关系。
        ! connectivity computed during initialization is kept.

        ! updateFast: Update just the weight, but leave the donors
        ! updateFast：仅更新权重，donor 不变，仅适用于整个网格一起做刚体运动时。
        ! unchanged. This is only applicable when the entire mesh is
        ! warped at the same time like with USMesh in IDWarp.

        ! updateFull: Complete from scratch update. Run the full
        ! oversetComm routine.
        ! updateOverset 是 Python 层调用的主入口，用于在流场计算过程中
        ! 更新 overset 连通性。根据 oversetUpdateMode 有三种模式：
        !   - updateFrozen：冻结模式，保持初始化时的连通性不变。
        !   - updateFast：快速模式，仅更新插值权重（donor 不变）。适用于网格整体
        !     变形（如 IDWarp 的 USMesh）但拓扑不变的情况。
        !   - updateFull：完整模式，重新执行完整的 oversetComm 流程。适用于动态
        !     网格或相对运动导致拓扑变化的情况。

        use constants
        use inputOverset, only: oversetUpdateMode, recomputeOverlapMatrix
        use block, only: flowDOms
        use inputTimeSpectral, only: nTimeIntervalsSpectral
        use oversetCommUtilities, onlY: updateOversetConnectivity
        use oversetData, only: oversetPresent
        implicit none

        ! Input/Output
        integer(kind=intType), intent(in) :: n, nFam
        integer(kind=intType), dimension(n) :: flag
        integer(kind=intType), dimension(nFam) :: closedFamList

        ! Working
        integer(kind=intType) :: nLevels, level, sps, nn, nDoms, mm

        ! If no overset, don't do anything.
        ! 若没有重叠网格，直接返回。
        if (.not. oversetPresent) then
            return
        end if

        select case (oversetUpdateMode)
        case (updateFrozen)
            return

        case (updateFast)
            ! Run our fast version.
            ! 执行快速更新版本。
            nLevels = ubound(flowDoms, 2)
            do level = 1, nLevels
                do sps = 1, nTimeIntervalsSpectral
                    call updateOversetConnectivity(level, sps)
                end do
            end do

        case (updateFull)
            ! Do the full update like we would have done during
            ! 执行与初始化时相同的完整更新流程。
            ! initialization.
            nLevels = ubound(flowDoms, 2)

            ! Reinitialize domain iblanks
            ! 重新初始化各 domain 的 iblank 数组。
            nDoms = ubound(flowDoms, 1)
            do nn = 1, nDoms
                do level = 1, nLevels
                    do sps = 1, nTimeIntervalsSpectral
                        flowDoms(nn, level, sps)%iBlank = 1
                        flowDoms(nn, level, sps)%forcedRecv = 0
                        flowDoms(nn, level, sps)%status = 0
                        do mm = 1, flowDoms(nn, level, sps)%nBocos
                            flowDoms(nn, level, sps)%BCData(mm)%iblank = 1
                        end do
                    end do
                end do
            end do

            do level = 1, nLevels
                if (level == 1) then
                    call setExplicitHoleCut(flag)
                    call oversetComm(level, recomputeOverlapMatrix, .false., closedFamList)
                else
                    call oversetComm(level, .False., .True., closedFamList)
                end if
            end do

        end select

    end subroutine updateOverset

    subroutine setBlockPriority(blkName, value, setValue)

        ! Set the CGNSblock with blkName to have a priority of "value"
        ! 设置指定 CGNS block 的优先级（priority）。优先级用于隐式挖洞
        ! 时的质量比较：优先级高的 block 其 cell 更难被挖掉（质量乘以优先级系数）。
        ! 常用于确保前景网格（如机身）在重叠区域中优先于背景网格。

        use constants
        use cgnsGrid, only: cgnsDoms, cgnsNDom
        use communication
        implicit none

        ! Input Parameters
        character(len=*), intent(in) :: blkName
        real(kind=realType), intent(in) :: value
        logical, intent(out) :: setValue

        ! Working
        integer(kind=intType) :: iDom

        ! We should do a binary search for the block names, but for now
        ! 这里应该用二分搜索查找 block 名称，但目前直接遍历 CGNS domain。
        ! just loop over the number of CGNS Doms.
        if (cgnsNDom > 0) then
            setValue = .False.
            do iDom = 1, CGNSnDom
                if (trim(cgnsDoms(iDom)%zoneName) == trim(blkName)) then
                    setValue = .True.
                    cgnsDoms(iDom)%priority = value
                    exit
                end if
            end do
        else
            ! If there are no domains yet, just say we did it so we don't
            ! 若尚无 domain，直接返回成功，避免 Python 层报错。
            ! raise an error in python.
            setValue = .True.
        end if
    end subroutine setBlockPriority

end module oversetAPI
