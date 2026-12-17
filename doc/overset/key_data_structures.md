# ADflow Overset 关键数据结构详解

本文档详细说明 ADflow overset 模块中使用的核心 Fortran derived types 及其内存布局、用途和相互关系。

## 1. oversetBlock - 捐赠单元搜索树

**定义位置**: `src/overset/oversetData.F90` (推测，由使用处推断)
**主要使用者**: `oversetInitialization.F90`, `oversetPackingRoutines.F90`, `fringeSearch.F90`

### 完整字段说明

```fortran
type oversetBlock
    ! ---------- 元数据 ----------
    integer(kind=intType) :: il, jl, kl        ! Block 计算单元尺寸
    integer(kind=intType) :: proc              ! 所属进程号
    integer(kind=intType) :: block             ! 本地 block 索引
    integer(kind=intType) :: cluster           ! 所属 cluster 索引
    logical :: allocated = .False.             ! 内存分配标志
    logical :: realBufferReady, intBufferReady ! MPI 接收就绪标志

    ! ---------- 搜索质量数据 ----------
    real(kind=realType), allocatable :: qualDonor(:,:)
    ! 维度: (1, ie*je*ke)
    ! 每个对偶网格单元的 donor 质量值
    ! 壁面 block: qual = vol^(1/3) / aspectRatioFactor
    ! 背景 block: qual = (backgroundVolScale * vol)^(1/3)

    ! ---------- 全局索引 ----------
    integer(kind=intType), allocatable :: globalCell(:,:,:)
    ! 维度: (0:ib, 0:jb, 0:kb)
    ! 每个节点的全局单元索引（负值表示 halo）

    ! ---------- 近壁与无效标记 ----------
    integer(kind=intType), allocatable :: nearWall(:,:,:)
    ! 维度: (1:il, 1:jl, 1:kl)
    ! 标记: 1 = 该对偶单元靠近壁面，0 = 否
    ! 用途: wallSearch 中避免将壁面附近的 fringe 标记为 wallDonor

    integer(kind=intType), allocatable :: invalidDonor(:,:,:)
    ! 维度: (1:ie, 1:je, 1:ke)
    ! 标记: non-zero = 该单元不能作为 donor（forced receiver 或 flooded）

    ! ---------- ADT 搜索树 ----------
    real(kind=realType), allocatable :: xADT(:,:)
    ! 维度: (3, ie*je*ke)
    ! 对偶网格节点坐标（即原始网格单元中心）

    integer(kind=intType), allocatable :: hexaConn(:,:)
    ! 维度: (8, il*jl*kl)
    ! 对偶六面体连接关系，每个单元由 8 个对偶节点组成
    ! 节点顺序遵循标准六面体编号

    type(adtType) :: ADT
    ! 由 buildSerialHex 构建的 Alternating Digital Tree
    ! 用于快速空间包含性搜索

    ! ---------- MPI 通信缓冲区 ----------
    real(kind=realType), allocatable :: rBuffer(:)
    integer(kind=intType), allocatable :: iBuffer(:)
    ! 打包后的序列化数据，用于 MPI 传输

    real(kind=realType) :: minVol
    ! Block 中最小单元体积
end type
```

### 内存估算示例

对于 `100x100x100` 的 block (`il=jl=kl=100`, `ie=je=ke=101`):
- `qualDonor`: 101^3 * 8B ≈ 8.2 MB
- `globalCell`: 103^3 * 4B ≈ 4.4 MB
- `nearWall`: 100^3 * 4B ≈ 4.0 MB
- `invalidDonor`: 101^3 * 4B ≈ 4.1 MB
- `xADT`: 3 * 101^3 * 8B ≈ 24.7 MB
- `hexaConn`: 8 * 100^3 * 4B ≈ 32.0 MB
- ADT 树: ~10-20 MB
- **总计**: 约 80-90 MB 每 block

## 2. oversetFringe - 接收单元搜索点

**定义位置**: `src/overset/oversetData.F90`
**主要使用者**: `oversetInitialization.F90`, `oversetPackingRoutines.F90`, `fringeSearch.F90`, `oversetAPI.F90`

### 完整字段说明

```fortran
type oversetFringe
    ! ---------- 元数据 ----------
    integer(kind=intType) :: il, jl, kl        ! Block 计算单元尺寸
    integer(kind=intType) :: nx, ny, nz        ! 计算单元数 (il-1, jl-1, kl-1)
    integer(kind=intType) :: proc              ! 所属进程号
    integer(kind=intType) :: block             ! 本地 block 索引
    integer(kind=intType) :: cluster           ! 所属 cluster 索引
    logical :: allocated = .False.
    logical :: realBufferReady, intBufferReady

    ! ---------- 搜索点坐标 ----------
    real(kind=realType), allocatable :: x(:,:)
    ! 维度: (3, nx*ny*nz)
    ! 所有 compute 单元的中心坐标
    ! 索引 ii 对应单元 (i,j,k)，其中:
    !   i = mod(ii-1, nx) + 2
    !   j = mod((ii-1)/nx, ny) + 2
    !   k = (ii-1)/(nx*ny) + 2

    ! ---------- 壁面相关信息 ----------
    real(kind=realType), allocatable :: xSeed(:,:)
    ! 维度: (3, nx*ny*nz)
    ! 每个单元最近的壁面点坐标（由 computeCellWallPoint 计算）
    ! 用于 surfaceCorrection 和 nearWall 判断

    integer(kind=intType), allocatable :: wallInd(:)
    ! 维度: (nx*ny*nz)
    ! 最近壁面的全局节点索引

    integer(kind=intType), allocatable :: isWall(:)
    ! 维度: (nx*ny*nz)
    ! 标记该单元是否紧邻壁面 BC（值为 BCFaceID: iMin=1, iMax=2, ...）
    ! 仅标记壁面 BC 外第一层单元

    ! ---------- 搜索结果缓冲区 ----------
    integer(kind=intType), pointer :: fringeIntBuffer(:,:)
    ! 维度: (5, nDonor_max)
    ! 每列对应一个找到的 donor:
    !   row 1: donorProc
    !   row 2: donorBlock
    !   row 3: dIndex (donor 单元的线性化索引)
    !   row 4: myBlock (receiver 的 block 索引)
    !   row 5: myIndex (receiver 单元的线性化索引)

    real(kind=realType), pointer :: fringeRealBuffer(:,:)
    ! 维度: (4, nDonor_max)
    ! 每列对应一个找到的 donor:
    !   row 1-3: donorFrac(3) (三线性插值局部坐标 u,v,w)
    !   row 4: quality (搜索质量度量)

    integer(kind=intType) :: nDonor = 0
    ! 当前已找到的 donor 数量

    integer(kind=intType) :: fringeReturnSize
    ! 需要返回给 owning 进程的 donor 数量

    ! ---------- MPI 通信缓冲区 ----------
    real(kind=realType), allocatable :: rBuffer(:)
    integer(kind=intType), allocatable :: iBuffer(:)
end type
```

### 动态扩容机制

`fringeIntBuffer` 和 `fringeRealBuffer` 采用动态扩容策略：
- 初始大小: `nx*ny*nz`（假设每个单元一个 donor）
- 当 `nDonor` 超过当前容量时，通过 `addToFringeBuffer` 自动扩容到 `1.5 * 当前大小`
- 扩容操作涉及 `allocate` 新数组、复制旧数据、释放旧数组

## 3. oversetWall - 壁面表面网格

**定义位置**: `src/overset/oversetData.F90`
**主要使用者**: `oversetInitialization.F90`, `buildClusterWalls.F90`, `wallSearch.F90`, `surfaceCorrection.F90`, `computeHolesInsideBody.F90`

### 完整字段说明

```fortran
type oversetWall
    ! ---------- 元数据 ----------
    integer(kind=intType) :: il, jl, kl        ! 原始 block 尺寸
    integer(kind=intType) :: nNodes            ! 表面节点数
    integer(kind=intType) :: nCells            ! 表面四边形单元数
    integer(kind=intType) :: maxCells          ! 最大单元数（包括未激活的）
    integer(kind=intType) :: cluster           ! 所属 cluster
    logical :: allocated = .False.

    ! ---------- 几何数据 ----------
    real(kind=realType), allocatable :: x(:,:)
    ! 维度: (3, nNodes)
    ! 表面节点坐标

    integer(kind=intType), allocatable :: conn(:,:)
    ! 维度: (4, nCells)
    ! 四边形连接关系（逆时针， inward normal）

    integer(kind=intType), allocatable :: ind(:)
    ! 维度: (nNodes)
    ! 全局节点索引（与体积网格对应）

    integer(kind=intType), allocatable :: indCell(:)
    ! 维度: (nCells)
    ! 全局单元索引（仅原始网格模式有效）

    ! ---------- 空白与映射 ----------
    integer(kind=intType), allocatable :: iBlank(:)
    ! 维度: (maxCells)
    ! 单元空白状态: 1 = 活跃, -2 = 被 wallSearch 标记为重叠

    integer(kind=intType), allocatable :: cellPtr(:)
    ! 维度: (nCells)
    ! 从内部单元编号到外部（含 iblank 筛选）编号的映射

    ! ---------- 节点-单元逆映射 ----------
    integer(kind=intType), allocatable :: nte(:,:)
    ! 维度: (4, nNodes)
    ! nodeToElem: 每个节点周围最多 4 个单元
    ! 用途: wallSearch 中快速获取邻近单元

    ! ---------- 法向与偏差 ----------
    real(kind=realType), allocatable :: norm(:,:)
    ! 维度: (3, nNodes)
    ! 节点平均法向（由 surrounding quads 的叉积平均）

    real(kind=realType), allocatable :: delta(:)
    ! 维度: (nNodes)
    ! 表面偏差估计（用于自适应 nearWallDist）

    ! ---------- 搜索树 ----------
    type(adtType) :: ADT
    ! 表面四边形 ADT（由 buildSerialQuad 构建）

    type(kdtree2), pointer :: tree
    ! KDTree（由 kdtree2_create 构建）
    ! 用于快速最近邻搜索

    ! ---------- 原始节点数据（临时） ----------
    real(kind=realType), allocatable :: xPrimalCen(:,:)
    integer(kind=intType), allocatable :: indPrimal(:)
    ! 仅用于 computeCellWallPoint 中的 KDTree 构建

    ! ---------- MPI 通信缓冲区 ----------
    real(kind=realType), allocatable :: rBuffer(:)
    integer(kind=intType), allocatable :: iBuffer(:)
end type
```

### 两种构建模式

1. **对偶网格模式** (`useDual=.True.`):
   - 节点: 原始网格单元面的中心
   - 单元: 由 4 个面中心组成的四边形
   - 用途: zipper mesh 的 gap boundary string 提取

2. **原始网格模式** (`useDual=.False.`):
   - 节点: 原始网格表面节点
   - 单元: 原始表面四边形
   - 用途: wallSearch 中的重叠检测

## 4. fringeType - 捐赠-接收关系

**定义位置**: `src/block.F90` (推测)
**主要使用者**: `oversetAPI.F90`, `determineDonors.F90`, `finalOversetCommStructures.F90`, `oversetUtilities.F90`

### 字段说明

```fortran
type fringeType
    integer(kind=intType) :: donorProc
    ! Donor 单元所在的 MPI 进程号

    integer(kind=intType) :: donorBlock
    ! Donor 单元所在的 block 索引（本地编号，若来自其他进程则为全局编号）

    integer(kind=intType) :: dIndex
    ! Donor 单元的线性化索引（通过 windIndex 编码的 (i,j,k)）

    integer(kind=intType) :: myBlock
    ! Receiver 单元所在的 block 索引（本地编号）

    integer(kind=intType) :: myIndex
    ! Receiver 单元的线性化索引

    real(kind=realType) :: donorFrac(3)
    ! 三线性插值局部坐标 (u, v, w)
    ! 范围: [0, 1]，超出则视为无效 donor

    real(kind=realType) :: quality
    ! Donor 选择的质量度量
    ! 物理意义: 对于包含性搜索，通常是 donor 单元体积的某种度量
    ! 对于最小距离搜索，是距离平方
end type
```

### 排序规则

`qsortFringeType` 支持两种排序模式：

1. **sortByDonor (=1)**: 按 `(donorProc, donorBlock, dIndex)` 字典序排序
   - 用途: `determineDonors` 中按进程分组发送 donor 标记

2. **sortByReceiver (=2)**: 按 `(myBlock, myIndex)` 字典序排序
   - 用途: `oversetComm` 中设置 `fringePtr` 的 start/end 索引

## 5. CSRMatrix - 稀疏重叠矩阵

**定义位置**: `src/overset/oversetData.F90`
**主要使用者**: `oversetAPI.F90`, `oversetCommUtilites.F90`, `oversetUtilities.F90`

### 字段说明

```fortran
type CSRMatrix
    integer(kind=intType) :: nRow, nCol
    ! 矩阵维度 (均为 nDomTotal)

    integer(kind=intType) :: nnz
    ! 全局非零元总数

    integer(kind=intType) :: nnzLocal
    ! 当前进程拥有的非零元数

    logical :: allocated = .False.

    real(kind=realType), allocatable :: data(:)
    ! 维度: (nnz)
    ! 非零元值:
    !   - 初始化时: 估计的搜索代价（donor 单元数）
    !   - 运行时: 实际搜索耗时（用于负载均衡反馈）

    integer(kind=intType), allocatable :: colInd(:)
    ! 维度: (nnz)
    ! 列索引 (1-based)

    integer(kind=intType), allocatable :: rowPtr(:)
    ! 维度: (nRow+1)
    ! 行指针: row i 的数据范围是 data(rowPtr(i):rowPtr(i+1)-1)

    integer(kind=intType), allocatable :: assignedProc(:)
    ! 维度: (nnz)
    ! 负责处理该非零元的 MPI 进程号
    ! 由 oversetLoadBalance 分配
end type
```

### 示例

假设有 3 个 block，重叠关系为:
- Block 1 与 Block 2, 3 重叠
- Block 2 与 Block 1, 3 重叠
- Block 3 与 Block 1, 2 重叠

CSR 表示:
```
rowPtr = [1, 3, 5, 7]  ! 每行 2 个非零元
colInd = [2, 3, 1, 3, 1, 2]
data   = [cost_12, cost_13, cost_21, cost_23, cost_31, cost_32]
assignedProc = [0, 1, 0, 1, 0, 1]  ! 进程分配
```

## 6. 通信模式数据结构

### 6.1 commType (通信模式)

**定义位置**: `src/communication.F90` (推测)
**主要使用者**: `oversetCommUtilites.F90`, `finalOversetCommStructures.F90`

```fortran
type commType
    integer :: nProcSend, nProcRecv
    ! 需要发送/接收的进程数

    integer, allocatable :: sendProc(:), recvProc(:)
    ! sendProc(i): 第 i 个发送目标进程的 MPI rank
    ! recvProc(i): 第 i 个接收来源进程的 MPI rank

    integer, allocatable :: nSend(:), nRecv(:)
    ! nSend(i): 发送给 sendProc(i) 的数据条目数
    ! nRecv(i): 从 recvProc(i) 接收的数据条目数

    integer, allocatable :: nSendCum(:), nRecvCum(:)
    ! 累积形式: nSendCum(0)=0, nSendCum(i)=sum(nSend(1:i))
    ! 用于快速索引到缓冲区

    type(subCommList), allocatable :: sendList(:), recvList(:)
    ! sendList(i): 发送给第 i 个目标进程的详细条目列表
    ! recvList(i): 从第 i 个来源进程接收的详细条目列表
end type
```

### 6.2 subCommList (通信子列表)

```fortran
type subCommList
    integer, allocatable :: block(:)
    ! block(j): 第 j 个条目对应的本地 block 索引

    integer, allocatable :: indices(:,:)
    ! indices(j,1:3): 第 j 个条目对应的 (i,j,k) 索引

    real, allocatable :: interp(:,:)
    ! interp(j,1:8): 第 j 个条目的三线性插值权重
    ! 仅用于 overset 发送端（donor 提供权重）

    real, allocatable :: interpd(:,:)
    ! interpd(j,1:8): 权重的导数（伴随模式使用）

    real, allocatable :: xCen(:,:)
    ! xCen(j,1:3): 第 j 个条目对应的 receiver 单元中心坐标
    ! 用于网格变形时的连接更新
end type
```

### 6.3 internalCommType (本地通信)

```fortran
type internalCommType
    integer :: nCopy
    ! 本地 donor-receiver 对的数量

    integer, allocatable :: donorBlock(:)
    integer, allocatable :: donorIndices(:,:)
    real, allocatable :: donorInterp(:,:)
    real, allocatable :: donorInterpd(:,:)
    real, allocatable :: xCen(:,:)
    ! 含义与 subCommList 类似，但用于本地 block 间的拷贝

    integer, allocatable :: haloBlock(:)
    integer, allocatable :: haloIndices(:,:)
    ! Receiver (halo) 单元的位置
end type
```

## 7. 全局数组与映射

### 7.1 clusters

```fortran
integer(kind=intType), allocatable :: clusters(:)
! 维度: (nDomTotal)
! clusters(i) = 第 i 个 block 所属的 cluster 编号
! Cluster 定义: 通过 1:1 面匹配连接的 block 组
```

**示例**:
- 网格 A (block 1-3) 互相面匹配: cluster 1
- 网格 B (block 4-5) 互相面匹配: cluster 2
- 网格 A 和 B 之间通过 overset 重叠

### 7.2 cumDomProc / nDomProc

```fortran
integer(kind=intType) :: nDomProc(0:nProc-1)
! nDomProc(i) = 进程 i 拥有的 block 数

integer(kind=intType) :: cumDomProc(0:nProc)
! cumDomProc(0) = 0
! cumDomProc(i) = sum(nDomProc(0:i-1))
! 用途: 将全局 block 编号映射到本地 block 编号
!   本地编号 nn = 全局编号 iDom - cumDomProc(myid)
```

### 7.3 overlapMatrix

```fortran
type(CSRMatrix), allocatable :: overlapMatrix(:,:)
! 维度: (nLevels, nTimeIntervalsSpectral)
! 每个 multigrid level 和 spectral instance 有独立的重叠矩阵
! 原因: 粗网格的 block 划分和尺寸与细网格不同
```

## 8. 与求解器核心数据结构的关联

### 8.1 flowDoms 中的 Overset 相关字段

```fortran
type domainType  ! flowDoms(nn, level, sps)
    ! ... 其他流场字段 ...

    ! ---------- Overset 核心字段 ----------
    integer(kind=intType), allocatable :: iblank(:,:,:)
    ! 维度: (0:ib, 0:jb, 0:kb)
    ! 空白状态:
    !   1  = 正常计算单元
    !   0  = hole (flooded)
    !  -1  = receiver (从 donor 插值)
    !  -2  = flooded interior
    !  -3  = flood seed (体内单元)
    !  -4  = 显式洞切割

    integer(kind=intType), allocatable :: status(:,:,:)
    ! 维度: (0:ib, 0:jb, 0:kb)
    ! 位掩码编码的状态（见 oversetUtilities.F90）

    integer(kind=intType), allocatable :: forcedRecv(:,:,:)
    ! 维度: (1:ie, 1:je, 1:ke) 或更大
    ! 标记: non-zero = 强制为 receiver（如 overset 外边界附近）

    type(fringeType), pointer :: fringes(:)
    ! 动态数组，存储该 block 的所有候选 donor 关系

    integer(kind=intType), pointer :: fringePtr(:,:,:,:)
    ! 维度: (3, 0:ib, 0:jb, 0:kb)
    ! fringePtr(1,i,j,k): 该单元实际使用的 fringe 索引（0=无）
    ! fringePtr(2,i,j,k): 该单元所有候选 fringe 的起始索引
    ! fringePtr(3,i,j,k): 该单元所有候选 fringe 的结束索引

    integer(kind=intType) :: nDonors
    integer(kind=intType) :: nDonorsOnOwnedCells
    ! 当前 fringes 数组中有效条目的数量

    ! ---------- 壁面距离字段 ----------
    real(kind=realType), allocatable :: xSeed(:,:,:,:)
    ! 维度: (0:ib, 0:jb, 0:kb, 3)
    ! 每个单元最近的壁面点坐标

    integer(kind=intType), allocatable :: wallInd(:,:,:)
    ! 维度: (2:il, 2:jl, 2:kl)
    ! 最近壁面的全局节点索引

    real(kind=realType), allocatable :: nearWall(:,:,:)
    ! 近壁标记（也存在于 oBlock 中）

    ! ---------- Zipper 相关 ----------
    integer(kind=intType), allocatable :: globalCGNSNode(:,:,:)
    ! CGNS 全局节点编号，用于 zipper 中的节点去重

    ! ---------- 连接更新相关 ----------
    integer(kind=intType), allocatable :: gInd(:,:,:,:)
    ! 维度: (8, 0:ib, 0:jb, 0:kb)
    ! 每个单元的 8 个角点的全局节点索引
    ! 用于伴随求解中的稀疏 Jacobian 构建

    integer(kind=intType), allocatable :: iBlankLast(:,:,:)
    ! 用于 refineLoop 中检测 iblank 是否收敛
end type
```

### 8.2 BCData 中的 Overset 相关字段

```fortran
type BCDataType
    ! ... 其他边界条件字段 ...

    integer(kind=intType), allocatable :: iBlank(:,:)
    ! 维度: (inBeg:inEnd+1, jnBeg:jnEnd+1)
    ! 表面单元的空白状态（用于 zipper）

    real(kind=realType), allocatable :: delta(:,:)
    ! 表面单元偏差估计（用于自适应 nearWallDist）

    real(kind=realType), allocatable :: deltaNode(:,:)
    ! 节点偏差估计（取 surrounding cells 的最大值）

    integer(kind=intType), allocatable :: surfIndex(:,:)
    ! 表面节点的全局索引（用于 gap boundary string）
end type
```

## 9. 数据生命周期与内存管理

### 9.1 Overset 连接构建阶段

```
初始化
├── allocate oBlocks(nDomTotal), oFringes(nDomTotal)
├── 为本地 block 初始化 oBlock, oFringe
├── 非阻塞交换 oBlock, oFringe
├── fringeSearch (填充 fringeBuffer)
├── 返回 fringe 结果 (deallocate oBlocks)
├── refineLoop
│   ├── determineDonors (标记 status)
│   ├── exchangeStatus
│   ├── floodInteriorCells
│   └── 重复 ...
├── exchangeFringes (更新 halo fringe)
├── finalOversetCommStructures
│   └── 构建 commPatternOverset, internalOverset
├── setupFringeGlobalInd
└── deallocate oFringes, 临时数组
```

### 9.2 流场求解阶段

```
每个时间步
├── wOverset (前向)
│   ├── 发送: 从 donor 提取 w 到 sendBuffer
│   ├── 接收: 从其他进程接收 donor 数据
│   └── 插值: 加权填入 receiver halo
├── Runge-Kutta 推进
├── wOverset_b (伴随反向, 若需要)
└── 更新流场
```

### 9.3 关键内存释放点

| 数据结构 | 释放时机 | 释放例程 |
|----------|----------|----------|
| `oBlocks` | fringe 搜索完成后 | `deallocateOBlocks` |
| `oFringes` | 最终通信结构构建后 | `deallocateOFringes` |
| `clusterWalls` | computeCellWallPoint 后 | 显式 deallocate |
| `localFringes` | finalOversetCommStructures 内 | 局部 deallocate |
| `fringes` (临时) | fringeReduction 后 | 重分配或局部释放 |
| `iBlankLast` | oversetComm 结束时 | 显式 deallocate |
