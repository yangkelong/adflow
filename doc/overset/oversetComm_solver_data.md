# oversetComm 修改的求解器数据

## 概要：哪些数据是求解器真正依赖的？

若绕开 IHC 用外部数据注入，只需填充 **4 样** 即可驱动求解器：

| 必须填 | 声明 | 作用 |
|--------|------|------|
| `iblank` | block.F90:315 | 求解器残差直接读取: 1=计算, 0=洞, -1=插值接收 |
| `status` | block.F90:317 | `finalOversetCommStructures` 读取 `isReceiver` 位来构建通信模式 |
| `fringes` + `nDonors` | block.F90:319,322 | donor 进程/块/索引 + (u,v,w) 插值权重 |
| `fringePtr(1,...)` | block.F90:320 | 指向该接收单元的 donor 在 fringes 中的索引 |

**不必管** `iblankLast`, `forcedRecv`, `nDonorsOnOwnedCells`, `fringePtr(2:3)`, `orphans`（均 IHC 内部用）。
`commPatternOverset`, `internalOverset`, `gInd` 由后处理 `finalOversetCommStructures` + `setupFringeGlobalInd` 自动生成。

数据依赖链: `fringes` + `status(isReceiver)` + `fringePtr(1)` → `finalOversetCommStructures` → `commPatternOverset` + `internalOverset`

---

下文列出 `oversetComm` (oversetAPI.F90) 及其调用的子程序对求解器数据的**所有写操作**,
包含数据位置、类型声明、数组维度、合法值和含义。

数据来源:

| 模块 | 文件 | 行号 |
|------|------|------|
| `blockType` / `flowDoms` | `src/modules/block.F90` | 315–326, 750 |
| 全局通信模式 | `src/modules/communication.F90` | 192, 204 |
```
        !/core-modules/adflow/src/modules/block.F90
        !         Overset interpolation information

        integer(kind=intType), dimension(:, :, :), pointer :: iblank
        integer(kind=intType), dimension(:, :, :), pointer :: iblankLast
        integer(kind=intType), dimension(:, :, :), pointer :: status
        integer(kind=intType), dimension(:, :, :), pointer :: forcedRecv
        type(fringeType), dimension(:), pointer :: fringes => null()
        integer(kind=intType), dimension(:, :, :, :), pointer :: fringePtr => null()
        integer(kind=intType), dimension(:, :, :, :), pointer :: gInd => null()
        integer(kind=intType), pointer :: nDonors
        integer(kind=intType) :: nDonorsOnOwnedCells

        integer(kind=intType), dimension(:, :), pointer :: orphans
        integer(kind=intType) :: nOrphans
```

---

## 1. `flowDoms%iblank` — 单元挖洞标记

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:315` |
| 类型 | `integer, pointer :: iblank(:, :, :)` |
| 维度 | `(0:ib, 0:jb, 0:kb)` — 双 halo |
| 写入 | `setIblankArray()` (oversetUtilities.F90:2175) |
| 调用时机 | IHC 每次迭代后 + 最终收敛后 |

**合法值:**

| 值 | 含义 | 来源 |
|----|------|------|
| **1** | 计算单元 (求解器正常求解) | 默认初始化 |
| **0** | 洞单元 (被挖除, 不参与计算) | `isHole(status)` |
| **-1** | 插值接收单元 (fringe, 从 donor 插值) | `isReceiver(status)` |
| **-2** | 洪水填充单元 (hole, 洪水算法填充的内部区域) | `isFlooded(status)` |
| **-3** | 洪水种子 (hole, 壁面临近作为洪水起点的单元) | `isFloodSeed(status)` |
| **-4** | 显式挖洞 (用户或 callback 指定的 hole) | `setExplicitHoleCut()` |
| **-5** | 孤儿单元 (计算单元但 stencil 不完整) | `checkOverset()` 最后调用 |

**写入逻辑** (setIblankArray 核心代码, oversetUtilities.F90:2204-2243):
```fortran
do k=2,kl; do j=2,jl; do i=2,il    ! 仅 owned cells
  if      (iblank == -4)  → 保持 -4
  else if (isReceiver)    → -1
  else if (isFloodSeed)   → -3
  else if (isFlooded)     → -2
  else if (isHole)        →  0
  else if (forcedRecv≠0)  →  0    ! 强制接收但未找到 donor
  else                    →  1
```

---

## 2. `flowDoms%iblankLast` — 上一迭代 iblank (收敛检测)

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:316` |
| 类型 | `integer, pointer :: iblankLast(:, :, :)` |
| 维度 | `(2:il, 2:jl, 2:kl)` — owned cells only |
| 写入 | IHC 迭代后 (oversetAPI.F90:1379) |
| 生命周期 | IHC 循环内分配, 收敛后释放 |

每轮 IHC 迭代后与当前 `iblank` 比较。全局无变化时退出循环。

---

## 3. `flowDoms%status` — 单元状态位字段

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:317` |
| 类型 | `integer, pointer :: status(:, :, :)` |
| 维度 | `(0:ib, 0:jb, 0:kb)` — 双 halo |
| 写入 | IHC 循环中多处 (reInitializeStatus, floodInteriorCells 等) |

**位定义** (oversetUtilities.F90):

| Bit | Mask | 标志 | 含义 | 设置函数 |
|-----|------|------|------|---------|
| 0 | 1 | **isDonor** | 作为捐赠方 (其他单元的插值来源) | `setIsDonor()` |
| 1 | 2 | **isHole** | 洞单元 | `setIsHole()` |
| 2 | 4 | **isCompute** | 求解器计算单元 | `setIsCompute()` |
| 3 | 8 | **isFloodSeed** | 洪水种子 (壁面临近, 洪水起点) | `setIsFloodSeed()` |
| 4 | 16 | **isFlooded** | 洪水中被填充的单元 | `setIsFlooded()` |
| 5 | 32 | **isWallDonor** | 近壁捐赠单元 (使用壁面插值) | `setIsWallDonor()` |
| 6 | 64 | **isReceiver** | 插值接收单元 (fringe) | `setIsReceiver()` |

**初始化**: `reInitializeStatus()` → 所有单元 `isCompute = true`

**halo 同步**: status 的双 halo 层通过以下调用同步:
- `exchangeStatus()` (oversetCommUtilities.F90) — 标准 halo 交换
- `exchangeStatusTranspose()` (oversetCommUtilities.F90) — 转置方向交换 (donor→receiver 回传)
- 调用点: oversetAPI.F90:935, 939, 940, 962, 1121, 1122, 1417, 1421

**收敛检查**: 比较两次迭代间 `status` 的变化 (`status` → `iblank` → 与 `iblankLast` 对比)

---

## 4. `flowDoms%forcedRecv` — 强制接收标记

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:318` |
| 类型 | `integer, pointer :: forcedRecv(:, :, :)` |
| 维度 | `(0:ib, 0:jb, 0:kb)` — 双 halo |
| 写入 | `flagForcedRecv()` (oversetUtilities.F90:368) |

**值**: `0` = 非强制; `>0` = 必须成为接收单元 (无论质量如何)

**触发条件**: 某单元 stencil 内有被 flood/hole 的邻居时, 该单元被标记为强制接收

---

## 5. `flowDoms%fringes` — 插值模板列表

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:319` |
| 类型 | `type(fringeType), pointer :: fringes(:)` |
| 维度 | `(:)` — 动态 1D 数组 |
| 写入 | `addToFringeList()` (oversetUtilities.F90:1224) |

**fringeType 定义** (block.F90:162):
```fortran
type fringeType
    real(realType) :: quality          ! 捐赠单元质量指标 (用于 IHC 竞争)
    integer        :: myBlock, myIndex ! 接收方标识: 本地 block 索引 + 1D cell 索引
    integer        :: donorProc        ! 捐赠方 MPI rank
    integer        :: donorBlock       ! 捐赠方在其进程上的本地 block 索引
    integer        :: dIndex           ! 捐赠方 1D cell 索引 (windIndex)
    real(realType) :: donorFrac(3)     ! 三线性插值分数 (u,v,w ∈ [0,1])
end type fringeType
```

**含义**: 每条记录描述一个 "接收单元从哪个捐赠单元获取插值数据"。
一个接收单元可能有多条候选 fringe (IHC 从中挑选质量最佳的)。
`fringePtr(2:3)` 指向该单元在 fringes 数组中的起止范围。

---

## 6. `flowDoms%fringePtr` — 每单元的 fringe 索引

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:320` |
| 类型 | `integer, pointer :: fringePtr(:, :, :, :)` |
| 维度 | `(3, 0:ib, 0:jb, 0:kb)` |
| 写入 | IHC 循环 (oversetAPI.F90:895, 1047) |

**三个索引的含义:**

| 索引 | 名称 | 值 | 含义 |
|------|------|----|------|
| `fringePtr(1, i, j, k)` | 选中 donor | 0 或无 | 当前 IHC 迭代选中的最佳 donor 在 fringes 中的索引。0 = 无 |
| `fringePtr(2, i, j, k)` | 候选起 | fringes 索引 | 该单元候选 donors 在 fringes 数组中的起始位置 |
| `fringePtr(3, i, j, k)` | 候选止 | fringes 索引 | 该单元候选 donors 在 fringes 数组中的结束位置 |

---

## 7. `flowDoms%gInd` — 捐赠单元角点全局索引

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:321` |
| 类型 | `integer, pointer :: gInd(:, :, :, :)` |
| 维度 | `(8, 0:ib, 0:jb, 0:kb)` |
| 写入 | `setupFringeGlobalInd()` (oversetCommUtilites.F90:1250) |
| 调用时机 | IHC 收敛后 (oversetAPI.F90:1427); updateFast 模式不经过此处 |

**含义**: `gInd(1:8, i, j, k)` 是接收单元 `(i,j,k)` 的捐赠六面体单元 **8 个角点** 的全局单元索引。
- `-1` = 未设置 (非 fringe)
- `≥ 0` = 全局 cell index

用于求解器的 MPI 通信: 把捐赠单元的 8 个角点值带到接收进程, 用 `interp(1:8)` 权重做三线性插值。

---

## 8. `flowDoms%nDonors` / `flowDoms%nDonorsOnOwnedCells` — fringe 计数

**声明** (block.F90:322-323):
```fortran
integer(kind=intType), pointer :: nDonors              ! 当前 fringes 元素数
integer(kind=intType)          :: nDonorsOnOwnedCells  ! IHC 迭代前的快照
```

由 `addToFringeList` 递增。`nDonorsOnOwnedCells` 在 each IHC 迭代前保存快照用于重置。

---

## 9. `flowDoms%orphans` / `flowDoms%nOrphans` — 孤儿单元

**声明** (block.F90:325-326):
```fortran
integer(kind=intType), dimension(:, :), pointer :: orphans   ! (3, nOrphans)
integer(kind=intType)                           :: nOrphans  ! scalar
```

| 属性 | 值 |
|------|----|
| 写入 | `checkOverset()` (oversetUtilities.F90:1638, 1641, 1667) |

**含义**: 孤儿单元 = 计算单元但 viscous stencil 不完整。`nOrphans` 是孤儿数量, `orphans(1:3, n)` 存储第 `n` 个孤儿的 `(i, j, k)` 索引。孤儿最终被标记为 `iblank = -5`。

**生命周期**: 每次 `checkOverset()` 先释放旧的 `orphans`, 根据本次 `nOrphans` 重新分配。

---

## 10. `commPatternOverset(level, sps)` — MPI 通信模式

| 属性 | 值 |
|------|----|
| 声明 | `communication.F90:192` |
| 类型 | `type(commType), allocatable, target :: commPatternOverset(:, :)` |
| 维度 | `(nLevels, nTimeIntervalsSpectral)` |
| 写入 | `finalOversetCommStructures()` (finalOversetCommStructures.F90:1) 或 `emptyOversetComm()` (oversetCommUtilites.F90:1695) |
| 调用时机 | IHC 收敛后 (oversetAPI.F90:1420); updateFast 模式不重建 |

**结构** (communication.F90:85-132):
```fortran
type commType
    integer :: nProcSend, nProcRecv         ! 需要通信的进程数
    integer, pointer :: sendProc(:)         ! 发送目标 MPI rank 列表
    integer, pointer :: recvProc(:)         ! 接收来源 MPI rank 列表
    integer, pointer :: nSend(:)            ! 向每个目标发送的条目数
    integer, pointer :: nRecv(:)            ! 从每个来源接收的条目数
    integer, pointer :: nSendCum(:)         ! nSend 的累积和 (0:nProcSend)
    integer, pointer :: nRecvCum(:)         ! nRecv 的累积和 (0:nProcRecv)
    type(sendCommListType), pointer :: sendList(:)
    type(recvCommListType), pointer :: recvList(:)
end type commType
```

**sendList 内容** (每条):
| 字段 | 含义 |
|------|------|
| `block(j)` | 捐赠单元所在本地 block |
| `indices(j, 1:3)` | 捐赠单元的 (i, j, k) |
| `interp(j, 1:8)` | 8 点插值权重 (由 `donorFrac` 通过 `fracToWeights` 计算, 见下) |
| `interpd(j, 1:8)` | 权重导数 (均为 0) |
| `xCen(j, 1:3)` | 捐赠单元中心 (设为 0) |

**recvList 内容** (每条):
| 字段 | 含义 |
|------|------|
| `block(j)` | 接收 (halo) 单元所在本地 block |
| `indices(j, 1:3)` | 接收单元的 (i, j, k) |

**语义**:
- `sendList`: "我拥有的 donor cell → 把值发给其他进程"
- `recvList`: "其他进程的 donor cell → 接收后放在这些 halo 位置"
- 无 overset 时: `nProcSend=0, nProcRecv=0` (空数组), 通信步骤成为空操作

**`fracToWeights`** (oversetUtilities.F90:2505, 调用点: finalOversetCommStructures.F90:238,323):
由三线性参数坐标 `(u,v,w)` 计算六面体 8 角点插值权重:
```
w1 = (1-u)*(1-v)*(1-w)    w2 = u*(1-v)*(1-w)
w3 = (1-u)*v*(1-w)        w4 = u*v*(1-w)
w5 = (1-u)*(1-v)*w        w6 = u*(1-v)*w
w7 = (1-u)*v*w            w8 = u*v*w
```

---

## 11. `internalOverset(level, sps)` — 进程内插值拷贝

| 属性 | 值 |
|------|----|
| 声明 | `communication.F90:204` |
| 类型 | `type(internalCommType), allocatable, target :: internalOverset(:, :)` |
| 维度 | `(nLevels, nTimeIntervalsSpectral)` |
| 写入 | `finalOversetCommStructures()` (finalOversetCommStructures.F90:1) 或 `emptyOversetComm()` (oversetCommUtilites.F90:1695) |
| 调用时机 | 与 commPatternOverset 同步, 仅在 IHC 收敛后 |

**结构** (communication.F90:138-168):
```fortran
type internalCommType
    integer :: nCopy                     ! 本地拷贝次数
    integer, pointer :: donorBlock(:)    ! donor 所在 block
    integer, pointer :: donorIndices(:, :)  ! donor (i,j,k)
    real, pointer    :: donorInterp(:, :)   ! 8 point interp weights
    real, pointer    :: donorInterpd(:, :)  ! derivative weights (=0)
    real, pointer    :: xCen(:, :)          ! donor cell center (=0)
    integer, pointer :: haloBlock(:)        ! receiver/halo block
    integer, pointer :: haloIndices(:, :)   ! receiver/halo (i,j,k)
end type internalCommType
```

**含义**: donor 和 receiver 都在同一 MPI 进程上时, 不经过网络, 直接用内存拷贝 + 插值权重完成数据传递。`nCopy` 为 0 时无操作。

---

## 12. `flowDoms%intCommVars(1)%var` — 通信临时指针

| 属性 | 值 |
|------|----|
| 声明 | `block.F90:750` (type: `iPtr` at line 41-43) |
| 类型 | `type(iPtr)` → `integer, pointer :: var(:, :, :)` |
| 含义 | 并非持久数据, 而是一个可重定向指针, 指向需要做 halo exchange 的整数数组 |

在不同阶段分别指向:
| 指向 | 用途 |
|------|------|
| `%iblank` | 交换 iblank halo (explicitHoleCut, setIblankArray) |
| `%status` | 交换 status halo (exchangeStatusTranspose) |
| `%forcedRecv` | 交换 forcedRecv halo (flagForcedRecv) |

---

## 数据依赖关系图

```
外部输入: 网格 + overset BC 标记
  │
  ▼
initializeOBlock / initializeOFringes
  │  构建 ADT 树 + 搜索点
  ▼
fringeSearch (donor 查找)
  │  找到候选 donor → 存入 localFringes
  ▼
IHC 迭代循环:
  ├── 写 status (isCompute / isReceiver / isHole / ...)
  ├── 写 fringes (从候选 donor 中选择最佳)
  ├── 写 fringePtr(1) → 记录选中 donor 索引
  ├── 写 iblank ← setIblankArray(status, forcedRecv)
  └── 写 iblankLast ← iblank (收敛检测)
  ▼
收敛后处理:
  ├── finalOversetCommStructures (finalOversetCommStructures.F90:1)
  │   │  (仅 IHC 收敛后, updateFast 不触发)
  │   ├── 写 commPatternOverset (跨进程 MPI 通信模式 + interp 权重)
  │   │     interp 权重: donorFrac → fracToWeights (oversetUtilities.F90:2505)
  │   └── 写 internalOverset (进程内拷贝 + interp 权重)
  ├── checkOverset (oversetUtilities.F90:1544)
  │   └── 写 nOrphans, orphans(:, nOrphans)
  ├── setIblankArray (oversetUtilities.F90:2175) → 最终 iblank
  └── setupFringeGlobalInd (oversetCommUtilites.F90:1250) → 写 gInd(8,i,j,k)
```
