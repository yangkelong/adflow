# ADflow Overset (嵌套网格) 模块文档

本文档基于对 `src/overset` 目录下全部源码的完整阅读，系统梳理了 ADflow 中嵌套网格算法的实现原理、核心流程及其与求解器之间的数据交换机制。

---

## 1. 模块概述

ADflow 的 overset 模块实现了**隐式挖洞法 (Implicit Hole Cutting, IHC)** 来确定多块重叠网格之间的插值连接关系。该模块支持：

- 多块结构网格之间的自动重叠区域识别
- 基于 Alternating Digital Tree (ADT) 的快速捐赠单元搜索
- 壁面距离感知的高质量 donor 选择
- 洪水填充 (Flooding) 算法处理物面内部洞切割
- 表面重叠处理（Zipper Mesh）用于精确的力积分
- 完整的 MPI 并行分布式通信框架
- 时间谱方法和网格变形下的连接关系更新

---

## 2. 核心算法流程

顶层入口为 `oversetAPI.F90` 中的 `oversetComm` 子程序，其执行流程如下：

### Phase 1: 初始化与全局信息构建
1. **计算域边界框** (`computeDomainBoundingBoxes`): 每个 block 计算轴向包围盒，通过 `MPI_Allgatherv` 广播到所有进程。
2. **构建全局稀疏重叠矩阵** (`buildGlobalSparseOverlap`): 基于边界框和 cluster 信息，构建 CSR 格式的全局 block-to-block 重叠矩阵 `overlapMatrix`。
3. **负载均衡** (`oversetLoadBalance`): 可选地根据搜索代价将重叠矩阵条目分配给不同进程。
4. **确定通信模式** (`getCommPattern`): 基于重叠矩阵确定需要发送/接收的 `oBlock` 和 `oFringe` 列表。

### Phase 2: 数据准备与通信
5. **构建 Cluster 壁面** (`buildClusterWalls`): 收集所有壁面边界条件，按 cluster 构建全局减化表面网格和 ADT/KDTree。
6. **计算近壁点** (`computeCellWallPoint`): 为每个体单元确定最近的壁面点坐标，存储于 `xSeed`。
7. **初始化 oBlock** (`initializeOBlock`): 为本地 block 构建基于对偶网格 (dual mesh) 的六面体 ADT，包含单元质量、全局单元索引、近壁标记等。
8. **初始化 oFringe** (`initializeOFringe`): 提取所有计算单元的中心坐标作为搜索点，标记壁面边界单元。
9. **非阻塞通信**: 通过 `MPI_Isend/Irecv` 交换打包后的 `oBlock` (ADT 树) 和 `oFringe` (搜索点)。

### Phase 3: 搜索与 donor 确定
10. **Fringe 搜索** (`fringeSearch`): 对每个 oFringe 中的搜索点，在接收到的 oBlock ADT 中进行包含性搜索 (`containmentTreeSearchSinglePoint`)，确定捐赠单元及其插值分数 `donorFrac`。
11. **表面修正** (`surfaceCorrection`): 对于近壁区域的 fringe 点，检测壁面表面重叠并施加偏移量，避免体单元穿透到错误的壁面后方。
12. **收集 Wall Donors**: 在 fringe 搜索过程中，记录壁面边界附近的候选 donors，用于后续的 flooding 种子。

### Phase 4: 隐式洞切割与迭代精化
13. **初始化状态** (`initializeStatus`): 将所有单元标记为 compute 状态。
14. **确定 Donors** (`determineDonors`): 将 fringe 列表按 donor 进程排序，通过 `MPI_Alltoall` 交换后，标记 donor 单元及其周围 2x2x2  stencil。
15. **状态交换** (`exchangeStatus`): 通过 1:1 halo 交换将 donor/compute 状态传播到 halo 单元。
16. **洪水填充** (`floodInteriorCells`): 以 wallDonor 为种子，使用栈式非递归洪水填充将物面内部单元标记为 hole (`iblank = -2/-3`)。
17. **隐式受体选择** (在 `oversetComm` 内): 每个 compute 单元遍历其所有候选 donors，选择质量最优者作为 receptor，标记为 receiver。
18. **迭代精化** (`refineLoop`): 重复执行 reinitialize -> exchangeStatus -> checkDonors -> flooding -> determineDonors -> exchangeStatusTranspose -> flagForcedRecv -> irregularCellCorrection，直到 `iblank` 不再变化或达到最大迭代次数 `nRefine`。

### Phase 5: 最终通信结构构建
19. **Fringe 精化** (`fringeReduction`): 移除无效 donor，保留实际使用的 fringe。
20. **Fringe 交换** (`exchangeFringes`): 通过 1:1 halo 交换将 donor 信息（donorProc, donorBlock, dIndex, donorFrac）传播到二级 halo。
21. **构建最终通信结构** (`finalOversetCommStructures`): 收集所有实际 receiver 单元，按 donor 进程排序，构建 overset 插值专用的 `commPatternOverset` 和 `internalOverset` 通信模式。
22. **全局索引设置** (`setupFringeGlobalInd`): 为每个 donor 单元的 8 个角点设置全局节点索引 `gInd`。

---

## 3. 嵌套模块与求解器的数据交换

### 3.1 通信结构层次

ADflow 使用三层通信结构：

| 层次 | 数据结构 | 用途 |
|------|----------|------|
| **1:1 Block-to-Block** | `commPatternCell_1st/2nd`, `internalCell_1st/2nd` | 同 grid 内相邻 block 的 halo 交换（一级/二级 halo） |
| **Overset Interpolation** | `commPatternOverset`, `internalOverset` | 不同 grid 之间 receiver -> donor 的插值数据交换 |
| **Global Reduction** | `MPI_Allreduce`, `MPI_Allgatherv` | 全局状态同步、边界框广播、负载均衡 |

### 3.2 Overset 通信的详细流程

在 `finalOversetCommStructures` 中构建的通信结构包含：

**发送端 (Donor side)**:
- `sendProc`, `nSend`, `sendList`: 列出需要向哪些进程发送 donor 数据
- `sendList(ii)%block(j)`: donor 所在的本地 block 索引
- `sendList(ii)%indices(j, 1:3)`: donor 单元在 block 中的 (i,j,k) 索引
- `sendList(ii)%interp(j, 1:8)`: 三线性插值权重（8 个角点权重）
- `sendList(ii)%xCen(j, 1:3)`: receiver 单元的中心坐标（用于更新连接关系）

**接收端 (Receiver side)**:
- `recvProc`, `nRecv`, `recvList`: 列出从哪些进程接收 donor 数据
- `recvList(ii)%block(j)`: receiver 所在的本地 block 索引
- `recvList(ii)%indices(j, 1:3)`: receiver 单元在 block 中的 (i,j,k) 索引

**本地拷贝 (Internal copy)**:
- `internalOverset%donorBlock`, `donorIndices`, `donorInterp`: 本地 donor 信息
- `internalOverset%haloBlock`, `haloIndices`: 本地 receiver 信息

### 3.3 求解器运行时的数据交换

在流场求解过程中，overset 连接通过 `wOverset` (forward) 和 `wOverset_b` (reverse/adjoint) 例程执行实际数据交换：

1. **Forward Exchange**: 从 donor 单元提取流场变量，通过 `commPatternOverset` 发送到 receiver 进程，在 receiver 侧执行三线性插值后填入 halo 单元。
2. **Reverse Exchange (Adjoint)**: 将 receiver 单元的敏感性（seeds）通过转置的通信模式回传到 donor 进程，累加到 donor 单元的敏感性。

### 3.4 状态与 iblank 交换

- `exchangeStatus`: 通过 `wHalo1to1IntGeneric` 将 `status` 数组（compute/donor/hole/receiver 等状态）交换到 1:1 halo 单元。
- `exchangeStatusTranspose`: 执行 halo -> owned 单元的反向累积（使用 `MPI_LOR` 逻辑或），用于将 halo 中的 donor 信息传播回 owned 单元。
- `exchangeFringes`: 将 `fringes` 中的 donor 信息（整数：donorProc/block/dIndex；实数：donorFrac）通过 1:1 halo 交换传播到二级 halo。

---

## 4. 关键数据结构

### 4.1 oversetBlock (捐赠单元搜索树)
```fortran
type oversetBlock
    integer :: il, jl, kl, proc, block, cluster
    real, allocatable :: qualDonor(:,:)      ! 单元质量（用于选择最优 donor）
    real, allocatable :: xADT(:,:)           ! 对偶网格节点坐标（ADT 搜索点）
    integer, allocatable :: hexaConn(:,:)    ! 六面体连接关系
    integer, allocatable :: globalCell(:,:,:)! 全局单元索引
    integer, allocatable :: nearWall(:,:,:)  ! 近壁标记
    integer, allocatable :: invalidDonor(:,:,:) ! 无效 donor 标记（forced receiver 等）
    type(adtType) :: ADT                     ! ADT 搜索树
    ...
end type
```

### 4.2 oversetFringe (接收单元搜索点)
```fortran
type oversetFringe
    integer :: il, jl, kl, nx, ny, nz, proc, block, cluster
    real, allocatable :: x(:,:)              ! 搜索点坐标（单元中心）
    real, allocatable :: xSeed(:,:)          ! 最近壁面点坐标
    integer, allocatable :: wallInd(:)       ! 最近壁面全局节点索引
    integer, allocatable :: isWall(:)        ! 壁面边界标记
    integer, pointer :: fringeIntBuffer(:,:) ! 搜索结果整数数据 (donorProc, donorBlock, dIndex, myBlock, myIndex)
    real, pointer :: fringeRealBuffer(:,:)   ! 搜索结果实数数据 (donorFrac(3), quality)
    ...
end type
```

### 4.3 fringeType (捐赠-接收关系)
```fortran
type fringeType
    integer :: donorProc, donorBlock, dIndex  ! Donor 位置和索引
    integer :: myBlock, myIndex               ! Receiver 位置和索引
    real :: donorFrac(3)                      ! 三线性插值分数
    real :: quality                           ! 搜索质量（距离/体积）
end type
```

### 4.4 CSRMatrix (重叠稀疏矩阵)
```fortran
type CSRMatrix
    integer :: nRow, nCol, nnz, nnzLocal
    real, allocatable :: data(:)              ! 条目代价/数据
    integer, allocatable :: colInd(:)         ! 列索引
    integer, allocatable :: rowPtr(:)         ! 行指针
    integer, allocatable :: assignedProc(:)   ! 负责该条目的进程
    ...
end type
```

---

## 5. 源码文件功能索引

| 文件 | 功能描述 |
|------|----------|
| `oversetAPI.F90` | 顶层 API，`oversetComm` 主流程，cluster 确定，显式洞切割回调 |
| `oversetInitialization.F90` | 初始化 `oBlock`, `oFringe`, `oSurf` 及状态数组 |
| `oversetCommUtilites.F90` | 通信模式确定、MPI 非阻塞收发、状态/fringe 交换、连接关系更新 |
| `oversetPackingRoutines.F90` | `oBlock`, `oFringe`, `oSurf` 的打包/解包及缓冲区大小计算 |
| `oversetUtilities.F90` | 通用工具：索引编解码、排序、状态位操作、内存管理、计时 |
| `fringeSearch.F90` | 基于 ADT 的捐赠单元搜索，包含性搜索与最小距离搜索 |
| `surfaceCorrection.F90` | 壁面表面重叠检测与搜索点偏移修正 |
| `determineDonors.F90` | 将 fringe 列表按 donor 进程分组并标记 donor 状态 |
| `floodInteriorCells.F90` | 基于 wallDonor 种子的洪水填充洞切割算法 |
| `computeHolesInsideBody.F90` | 基于全局壁面 ADT 和射线投射的体内单元标记（iblank=-3） |
| `buildClusterWalls.F90` | 按 cluster 构建全局减化壁面表面网格和 ADT |
| `computeCellWallPoint.F90` | 为每个体单元计算最近壁面点（KDTree 搜索） |
| `flagNearWall.F90` | 标记近壁区域单元（支持跨 block 传播的迭代算法） |
| `wallSearch.F90` | 壁面表面之间的重叠检测与空白标记（分离轴定理） |
| `zipperMesh.F90` | 创建 zipper 表面网格以处理重叠表面的力积分 |
| `makeBoundaryStrings.F90` | 从空白边界提取 gap boundary strings |
| `finalOversetCommStructures.F90` | 构建最终的 overset 插值通信模式 |
| `stringOps.F90` | 字符串/边界线操作工具（拉链算法用） |
| `cartMesh.F90` | 笛卡尔背景网格相关功能 |

---

## 6. 核心算法细节补充

### 6.1 隐式挖洞 (Implicit Hole Cutting)

与传统的显式挖洞不同，ADflow 的 IHC 方法：
1. 先假设所有单元都是 compute 单元
2. 通过 flooding 从壁面向外填充，将体内单元标记为 hole
3. 每个 compute 单元独立选择质量最优的 donor
4. 被选中的单元成为 receiver，donor 单元则不能再作为 hole
5. 通过迭代精化确保 donor/receiver/hole 状态的一致性

### 6.2 单元质量计算

Donor 单元质量 `qualDonor` 基于单元体积计算：
- **壁面 block**: `qual = vol^(1/3) / aspectRatioFactor`，高展弦比边界层单元会得到修正
- **背景 block**: `qual = (backgroundVolScale * vol)^(1/3)`
- 用户可通过 `priority` 参数显式调整特定 block 的优先级

Receiver 单元在选择 donor 时，比较 `fringe%quality` 与本地 `curQuality`，只有当 donor 质量优于本地质量时才接受插值。

### 6.3 强制接收器 (Forced Receiver)

位于 overset 外边界 (`OversetOuterBound`) 附近的两层 halo 单元被强制标记为 receiver，确保边界处的插值稳定性。此外， flooded/explicitly blanked 单元周围的 stencil 也会被强制标记，以维持离散 stencil 的完整性。

### 6.4 连接关系更新

对于网格变形问题（如 CFD/CSD 耦合），`updateOversetConnectivity` 提供了基于牛顿迭代的快速更新：
1. 通过前向 halo 交换获取变形后 receiver 单元的新坐标 `xSeed`
2. 将 `xSeed` 反向发送到 donor 进程
3. 在每个 donor 单元上进行局部牛顿搜索，更新插值分数 `donorFrac`
4. 支持前向模式 (`_d`) 和反向模式 (`_b`) 的自动微分

---

*文档生成日期: 2026-06-10*
