# 自定义嵌套网格数据注入方案

## 1. 动机

ADflow 内置的 IHC 算法在运行时自动计算嵌套网格插值连接。如已有外部预处理器生成的
组装文件（含完整插值信息），可绕开 IHC 直接将数据注入求解器。

---

## 2. 架构

```
外部组装文件 (二进制, MPI 进程共同写入)
        │
        ▼
Python OsetChimeraReader
 ├── 解析 fringes / holes / special fringes
 ├── zone → (proc, local_blk) 映射 (MPI allgather)
 └── IJK → 1D windIndex 转换
        │
        ▼
输出: iblank_flat, fringe_int[5,n], fringe_real[3,n]
        │
        ▼
Fortran preprocessingCustomOverset (新)
 ├── 填充 iblank / status / forcedRecv / fringes / fringePtr
 ├── exchangeStatus → exchangeFringes → fringeReduction
 ├── finalOversetCommStructures  ← 核心: 构建 MPI 通信模式
 ├── setIblankArray → checkOverset → setupFringeGlobalInd
        │
        ▼
    求解器运行 (不变)
```

---

## 3. 外部文件格式 (OsetAssemble 输出)

单文件, 各 MPI 进程按 rank 顺序以 `MPI_Barrier` 分隔追加写入:

```
Header (仅 rank 0, 12B):
  [dummy=8B] [glo_nfringe] [glo_nhole] [dummy]

Fringe Section (每进程按 rank 0..N-1 写):
  每条: [dummy=44B] [fringe_zone] [i][j][k] [donor_zone] [di][dj][dk]
        [frac_x][frac_y][frac_z (float64×3)] [dummy]
  来源: oset_pair_map_ + special_fringes_map1 + remain_orphans_map

Hole Section (每进程按 rank 顺序):
  每条: [dummy=16B] [zone] [i][j][k] [dummy]

Special Fringe Section:
  Header (rank 0): [dummy=4B] [glb_n_special_fringe] [dummy]
  每条: [dummy=32B] [zone][i][j][k] [zone][i'][j'][k'] [dummy]
  (来自 special_fringes_map, 无 param_coord → 默认 0.5)

Pure Orphan Section: 空 (glo_npureOrphan=0)
```

**约定**: 整数 int32, 浮点 float64, Fortran record 包裹。zone_idx = `gloBlkId()+1` (1-based 全局)。
IJK 扣除 `dims_offset` 后从 0 开始, 对应 ADflow `(0:ib, 0:jb, 0:kb)` 的双 halo 索引空间。

---

## 4. Fortran 新增: `preprocessingCustomOverset`

### 4.1 求解器依赖 vs IHC 内部数据

绕开 IHC 时，并非所有 `flowDoms` 字段都需要填充。下表区分:

| 数据 (block.F90) | 用途 | 需要填充? |
|------------------|------|----------|
| **`iblank`** (315) | 求解器残差直接读取, 屏蔽洞单元 (0/hole) 和接收单元 (-1) | **必须** |
| `iblankLast` (316) | IHC 收敛检测 | 不需要 |
| **`status`** (317) | `finalOversetCommStructures` 读取 `isReceiver` 位来构建通信模式 | **必须** (isCompute / isHole / isReceiver) |
| `forcedRecv` (318) | IHC 的 `flagForcedRecv` + `setIblankArray` 检查; 全设 0 即可 | 不需要 (设 0) |
| **`fringes(:)`** (319) | 存储 donor→receiver 插值关系, `finalOversetCommStructures` 读取 | **必须** |
| **`fringePtr(1,...)`** (320) | `finalOversetCommStructures` 仅读 `fringePtr(1)` 取选中 donor 索引 | **必须** (仅第一维) |
| `fringePtr(2:3,...)` (320) | IHC 候选 donor 起止范围 | 不需要 (留 0) |
| **`nDonors`** (322) | fringes 数组当前长度 | **必须** |
| `nDonorsOnOwnedCells` (323) | IHC 迭代重置快照 | 不需要 |
| `orphans` / `nOrphans` (325-326) | 诊断, `checkOverset` 写 | 不需要 (由 checkOverset 自动生成) |
| `gInd` (321) | 由 `setupFringeGlobalInd` 自动生成 | 不需要 (后处理自动填) |

**全局通信模式** (communication.F90):

| 数据 | 用途 | 需要填充? |
|------|------|----------|
| `commPatternOverset` (192) | 求解器 MPI 插值交换 | **由 `finalOversetCommStructures` 自动构建** |
| `internalOverset` (204) | 求解器进程内插值拷贝 | **同上** |

**数据依赖链**: `fringes` + `status(isReceiver)` + `fringePtr(1)` → `finalOversetCommStructures` → `commPatternOverset` + `internalOverset`

### 4.2 位置

`src/overset/oversetAPI.F90`

### 4.2 接口

```fortran
subroutine preprocessingCustomOverset(iblankIn, fringeIntData, &
    fringeRealData, closedFamList)
```

| 参数 | 维度 | 含义 |
|------|------|------|
| `iblankIn` | `integer(:)` | 所有 local block 的展平 iblank。每块 `(0:ib,0:jb,0:kb)` 列优先拼接。1=compute, -1=fringe, 0=hole |
| `fringeIntData` | `integer(5, n)` | `[myBlock, myIndex, donorProc, donorBlock, dIndex]` — 全部 1-based 本地索引 |
| `fringeRealData` | `real(3, n)` | `[donorFrac_x, donorFrac_y, donorFrac_z]` — 三线性插值参数坐标 |
| `closedFamList` | `integer(:)` | 闭合面家族列表 (传 checkOverset) |

### 4.3 内部流程

```
对 leve=1 (细网格):
  1. iblankIn → 各 block iblank(0:ib,0:jb,0:kb)
  2. iblank → status:
       1 → isCompute,  0 → isHole,  -1 → isReceiver
     forcedRecv = 0 (全设 0, 外部数据权威)
  3. 逐条填充 fringes(:) + nDonors
     fringePtr(1,i,j,k) = 选中 donor 的 fringes 索引
     fringePtr(2:3) 不填 (IHC 内部用)
  4. exchangeStatus (MPI halo)
  5. exchangeFringes (MPI halo)
  6. fringeReduction     (清理非法 fringe)
  7. finalOversetCommStructures  (构建 commPatternOverset + internalOverset)
  8. setIblankArray
  9. checkOverset        (验证连通性)
 10. setupFringeGlobalInd + setBufferSizes
```

### 4.4 复用的已有子程序

| 子程序 | 来源 | 作用 |
|--------|------|------|
| `exchangeStatus` | `oversetCommUtilities.F90` | MPI halo 交换 status |
| `exchangeFringes` | `oversetCommUtilities.F90` | MPI halo 交换 fringes |
| `fringeReduction` | `oversetUtilities.F90` | 清理无 compute 邻居的 fringe |
| `finalOversetCommStructures` | `finalOversetCommStructures.F90` | 构建 solver 通信模式 |
| `setIblankArray` | `oversetUtilities.F90` | status→iblank 转换 |
| `checkOverset` | `oversetUtilities.F90` | 验证插值连通性 |
| `setupFringeGlobalInd` | `oversetCommUtilities.F90` | 捐赠单元 8 角全局索引 |
| `addToFringeList` | `oversetUtilities.F90` | 向 fringes 追加元素 |

### 4.5 关键数据结构

**fringeType** (block.F90:162):
```fortran
type fringeType
    real    :: quality          ! 外部数据填 1.0
    integer :: myBlock, myIndex ! 接收方
    integer :: donorProc        ! 捐赠方 MPI rank
    integer :: donorBlock       ! 捐赠方本地 block 索引
    integer :: dIndex           ! 捐赠方 1D cell index
    real    :: donorFrac(3)     ! (u,v,w) 参数坐标
end type
```

**status bitfield** — 需要设置的位:
| Bit | Flag | 含义 |
|-----|------|------|
| 1 | isHole | 洞单元 (iblank=0) |
| 2 | isCompute | 计算单元 (iblank=1) |
| 6 | isReceiver | 插值接收单元 (iblank=-1) |

**windIndex** (1D 展平):
```fortran
windIndex(i,j,k, il,jl,kl) = k*(il+3)*(jl+3) + j*(il+3) + i + 1
! 其中 i∈[0,il+2], j∈[0,jl+2], k∈[0,kl+2]
```

---

## 5. f2py 接口

`src/f2py/adflow.pyf`, 在 `module oversetapi` 内新增:

```fortran
subroutine preprocessingcustomoverset(iblankin, fringeintdata, fringerealdata, closedfamlist)
    integer(kind=inttype) dimension(:),    intent(in) :: iblankin
    integer(kind=inttype) dimension(5,:),  intent(in) :: fringeintdata
    real(kind=realtype)    dimension(3,:), intent(in) :: fringerealdata
    integer(kind=inttype) dimension(:),    intent(in) :: closedfamlist
end subroutine preprocessingcustomoverset
```

Python 调用:
```python
self.adflow.oversetapi.preprocessingcustomoverset(
    iblank_flat,      # ndarray[int32], 1D
    fringe_int,       # ndarray[int32], (5, nFringe), order='F'
    fringe_real,      # ndarray[float64], (3, nFringe), order='F'
    fam_list          # ndarray[int32], (nFam,)
)
```

---

## 6. Python 端

### 6.1 OsetChimeraReader

新文件 `chimera_reader/oset_reader.py`:

```python
class OsetChimeraReader:
    def __init__(self, comm, block_dims, zone_map):
        """
        block_dims: {local_blk (1-based): (il, jl, kl)}
        zone_map:   {global_zone_idx: (proc_rank, local_blk)}
        """

    def read(self, filename: str):
        """返回 (iblank_flat, fringe_int, fringe_real)"""
        # 1. 读 Header (仅 rank0, Bcast)
        # 2. 读 Fringe Section → 逐条转换 zone→(proc,locBlk) + IJK→windIndex
        # 3. 读 Hole Section → 记录 (zone,i,j,k)
        # 4. 构建 iblank: all=1 → 标 fringes=-1, holes=0
        # 5. 展平 iblank: 每 block (0:ib,0:jb,0:kb) → 1D 拼接
        # 6. 返回 3 个 numpy 数组
```

**zone_map 构建** (ADflow 初始化后):
```python
def build_zone_map(comm, adflow):
    local_zones = get_local_zone_info(adflow)  # 需暴露或已有接口
    all_zones = comm.allgather(local_zones)
    zone_map = {}
    for proc, zones in enumerate(all_zones):
        for zone_id, loc_blk in zones:
            zone_map[zone_id] = (proc, loc_blk)
    return zone_map
```

**windIndex (Python)**:
```python
def windIndex(i, j, k, il, jl, kl):
    iSize = il + 3
    jSize = jl + 3
    return k * iSize * jSize + j * iSize + i + 1
```

**iblank 展平** (Fortran 列优先):
```python
def flatten_iblank(iblanks: dict[int, np.ndarray]) -> np.ndarray:
    """每 block 的 (ib+1, jb+1, kb+1) 按 block 顺序拼接"""
    parts = [iblanks[loc].ravel(order='F') for loc in sorted(iblanks)]
    return np.concatenate(parts)
```

### 6.2 集成入口

用户子类 (零侵入 ADflow 核心):

```python
class CustomOversetADflow(ADFLOW):
    def __init__(self, chimera_file=None, comm=None, options=None, debug=False):
        super().__init__(comm=comm, options=options, debug=debug)
        if chimera_file is not None:
            block_dims = self._get_block_dims()
            zone_map = build_zone_map(self.comm, self.adflow)
            reader = OsetChimeraReader(self.comm, block_dims, zone_map)
            iblank_flat, fringe_int, fringe_real = reader.read(chimera_file)
            fam_list = self._getFamilyList(self.closedFamilyGroup)
            self.adflow.oversetapi.preprocessingcustomoverset(
                iblank_flat, fringe_int, fringe_real, fam_list
            )
```

参考 `adflow/oversetCheck.py` 中已有的 `preprocessingcustomoverset()` 预留调用模式。

---

## 7. 实施步骤

| 步 | 文件 | 内容 |
|----|------|------|
| 1 | `src/overset/oversetAPI.F90` | 实现 `preprocessingCustomOverset` |
| 2 | `src/f2py/adflow.pyf` | 注册接口 |
| 3 | `chimera_reader/oset_reader.py` | 实现解析器 |
| 4 | 用户脚本 | 实现子类 or 修改 pyADflow.py |
| 5 | 测试 | 端到端验证 |

**不修改的文件**: `preprocessingAPI.F90`, `block.F90`, `overset*.F90` (除 oversetAPI.F90), Makefile.

---

## 8. 局限性

| 限制 | 说明 |
|------|------|
| 静态网格 | 当前只支持初始化时注入, 不支持 mesh deformation 后 update |
| donor quality | 外部数据无质量度量, 统一填 1.0 — 不影响插值精度, 仅影响 IHC 竞争 (已绕开) |
| forcedRecv | 全部设 0, 不依赖 ADflow 自动判断的 forced receiver 逻辑 |
| orphan | `checkOverset` 标记警告, 外部数据应确保 fringe 指向有效 compute cell |

---

## 9. 源码审查评价 (基于 overset 模块完整阅读)

### 9.1 总体结论

**方案可行，设计思路成熟。** 核心策略正确：ADflow 求解器运行时**只依赖** `commPatternOverset` + `internalOverset` + `status/iblank` + `fringes` 这些持久化结构，绕开 IHC（Phase 1~4）直接注入外部数据并复用 `finalOversetCommStructures` 构建通信模式，侵入性低且与源码架构吻合。

### 9.2 方案的优点

| 方面 | 评价 |
|------|------|
| **侵入性低** | 仅在 `oversetAPI.F90` 新增入口，不动核心通信/求解代码 |
| **复用正确** | `finalOversetCommStructures`、`exchangeStatus`、`exchangeFringes`、`fringeReduction` 确实是组装阶段的关键且可复用组件 |
| **数据流清晰** | Python 负责解析/映射，Fortran 负责填充内部结构，分工合理 |
| **位掩码处理正确** | `status` 的 `isCompute`/`isHole`/`isReceiver` 位设置与源码一致 |

### 9.3 需要修正/验证的关键点

#### 1. `fringePtr` 不能只设 `(1,:,:,:)=1`
`fringePtr` 是 `(3, 0:ib, 0:jb, 0:kb)` 数组：
- `fringePtr(1,i,j,k)` = 实际使用的 fringe 索引
- `fringePtr(2,i,j,k)` = 候选 fringe 起始索引
- `fringePtr(3,i,j,k)` = 候选 fringe 结束索引

**建议**：对每个 receiver 单元，设 `fringePtr(1)=fringeIdx`，同时 `fringePtr(2)=fringePtr(3)=fringeIdx`（因为外部数据通常一个 receiver 只对应一个 donor）。

#### 2. `donorBlock` 必须是**本地索引**（1-based）
`finalOversetCommStructures` 处理本地 donor 时直接访问 `flowDoms(donorBlock)`。Python 端的 `zone_map` 已经做了全局→本地的映射，但要确保传入 Fortran 时 `donorBlock` 是**本地 block 编号**而非全局 zone ID。

#### 3. `status` 中 `isDonor` 位的处理
方案没有提到 donor 单元本身需要设置 `isDonor`。实际上绕开 IHC 后，`finalOversetCommStructures` **只检查 `isReceiver`** 来构建通信结构，donor 端的 `isDonor` 状态不是通信构建的必要条件。但如果后续 `checkOverset` 检查 donor 有效性，需要确保 donor 单元没有被标记为 hole。

#### 4. Multigrid 粗网格（`level > 1`）
方案只写了 `level=1`。ADflow 的 multigrid 需要每层都有 `commPatternOverset`。粗网格的 block 划分和尺寸与细网格不同，外部组装文件如果只有细网格数据，**粗网格的连接需要额外处理**：
- 选项 A：让 ADflow 从细网格 coarsen（但 coarsen 逻辑依赖其内部数据结构）
- 选项 B：外部预处理器也输出粗网格组装文件
- 选项 C：只用单网格（`level=1`），关闭 multigrid

#### 5. `forcedRecv` 的潜在影响
方案设 `forcedRecv = 0`。如果外部数据中有 receiver 位于 overset 外边界附近，`checkOverset` 可能会将其误判为 orphan。建议：
- 要么让外部组装文件也包含 forced receiver 信息
- 要么在注入后手动调用 `flagForcedRecv()` 再执行后续步骤

#### 6. `fringeReduction` 的前提
`fringeReduction` 会遍历所有 fringe，检查其 donor 是否仍然有效（未被 flood 成 hole）。如果外部数据已经保证了 donor→receiver 的正确性，调用它是安全的（不会误删），但如果 donor 被标记成了 hole，它会清理掉。

#### 7. `special fringes`（无 `param_coord`）的默认 `0.5`
源码中壁面边界附近有特殊处理逻辑（`wallDonor`/`isWall`）。如果 special fringes 是壁面边界的插值，默认 `frac=0.5` 意味着线性插值中心点，这在物理上通常是合理的，但需要验证是否匹配外部预处理器的意图。

### 9.4 建议的修改/补充

| 修改位置 | 内容 |
|----------|------|
| `preprocessingCustomOverset` 内 | 填充 `fringePtr` 时同时设置 `fringePtr(2)` 和 `fringePtr(3)` |
| `preprocessingCustomOverset` 内 | 在 `exchangeFringes` 之前确保所有 halo 单元的 `fringePtr` 初始化为 0 |
| Python `OsetChimeraReader` | 确保传入 Fortran 的 `donorBlock` 是 1-based **本地** block 索引 |
| 用户子类 | 若用 multigrid，需决定粗网格处理方式（建议先验证 level=1） |
| 测试 | 注入后检查 `checkOverset` 的 `totalOrphans` 是否为 0 |

### 9.5 风险评估

- **低风险**：`level=1` 单网格、静态几何、外部数据完整准确的情况，方案可以顺利工作
- **中风险**：`forcedRecv` 缺失导致 orphan 误报；`fringePtr` 初始化不完整导致 `checkOverset` 越界
- **高风险**：multigrid 粗网格处理、网格变形后的连接更新——这两处需要额外设计

**建议**：先按 `level=1`（单网格）实现并验证，确认 `checkOverset` 无 orphan 后再考虑 multigrid 支持。
