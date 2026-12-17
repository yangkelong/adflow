# ADflow Overset 源码文件结构说明

本文档对 `src/overset` 目录下的 19 个源码文件进行逐一说明，阐述每个文件的功能定位、核心例程及与其他文件的调用关系。

## 文件列表总览

| 文件名 | 行数 | 核心功能类别 |
|--------|------|-------------|
| `oversetAPI.F90` | ~2100 | 顶层 API 与主流程控制 |
| `oversetInitialization.F90` | ~614 | 数据结构与 ADT 初始化 |
| `oversetCommUtilites.F90` | ~2461 | 通信模式构建与 MPI 数据交换 |
| `oversetPackingRoutines.F90` | ~835 | 数据打包/解包与缓冲区管理 |
| `oversetUtilities.F90` | ~1800+ | 通用工具函数与状态管理 |
| `fringeSearch.F90` | ~173 | ADT 捐赠单元搜索 |
| `surfaceCorrection.F90` | ~174 | 壁面表面偏移修正 |
| `determineDonors.F90` | ~190 | Donor 单元标记与通信 |
| `floodInteriorCells.F90` | ~267 | 洪水填充洞切割 |
| `computeHolesInsideBody.F90` | ~798 | 体内单元检测与壁面距离计算 |
| `buildClusterWalls.F90` | ~571 | 全局壁面表面构建 |
| `computeCellWallPoint.F90` | ~124 | 单元最近壁面点计算 |
| `flagNearWall.F90` | ~267 | 近壁区域标记 |
| `wallSearch.F90` | ~424 | 壁面表面重叠检测 |
| `zipperMesh.F90` | ~1800+ | Zipper 表面网格生成 |
| `makeBoundaryStrings.F90` | ~608 | Gap Boundary String 提取 |
| `finalOversetCommStructures.F90` | ~346 | 最终通信结构构建 |
| `stringOps.F90` | ~800+ | 字符串/边界线操作工具 |
| `cartMesh.F90` | ~300+ | 笛卡尔背景网格支持 |

---

## 1. oversetAPI.F90

**定位**: Overset 模块的顶层入口，包含主流程控制、cluster 识别、显式洞切割接口。

### 核心例程

#### `oversetComm(level, firstTime, coarseLevel, closedFamList)`
- **功能**: 完整的隐式挖洞流程，对给定 multigrid level 和 spectral instance 构建 overset 连接关系
- **调用链**:
  1. `computeDomainBoundingBoxes` - 计算全局 block 包围盒
  2. `buildGlobalSparseOverlap` - 构建稀疏重叠矩阵
  3. `oversetLoadBalance` (可选) - 负载均衡
  4. `buildClusterWalls` - 构建壁面表面
  5. `computeCellWallPoint` - 计算壁面点
  6. `flagForcedRecv` - 标记强制接收器
  7. `initializeOBlock`/`initializeOFringe` - 初始化搜索结构
  8. 非阻塞 MPI 交换 oBlock/oFringe
  9. `doMyWork` -> `fringeSearch` - 执行搜索
 10. `determineDonors` - 标记 donors
 11. `floodInteriorCells` - 洪水填充
 12. `refineLoop` - 迭代精化
 13. `finalOversetCommStructures` - 构建通信模式

#### `determineClusters()`
- **功能**: 识别通过 1:1 CGNS 连接拓扑相连的 block 组（cluster）
- **算法**: 深度优先搜索 (DFS) 遍历 CGNS 块连接关系
- **输出**: `clusters(nDomTotal)`, `nClusters`

#### `determineViscousDirs()`
- **功能**: 根据壁面边界条件确定粘性方向标记

#### `setExplicitHoleCut(flag)`
- **功能**: 外部回调接口，允许 Python 层通过 flag 数组显式标记洞单元 (`iblank = -4`)

#### `flagCellsInSurface(pts, npts, conn, nconn, flag, ncell, blockids, nblocks, k_min)`
- **功能**: 给定闭合表面网格，标记位于其内部的体单元
- **应用**: 用于 Python 层实现的自定义几何挖洞

---

## 2. oversetInitialization.F90

**定位**: 初始化 overset 专用数据结构（oBlock, oFringe, oSurf）。

### 核心例程

#### `initializeStatus(level, sps)` / `reInitializeStatus(level, sps)`
- **功能**: 初始化/重新初始化 `status` 数组
- **区别**: `reInitializeStatus` 保留 wallDonor 信息，其他状态清零

#### `initializeOBlock(oBlock, nn, level, sps)`
- **功能**: 为第 nn 个本地 block 构建 `oversetBlock`
- **关键步骤**:
  1. 提取 block 尺寸、全局索引、近壁标记
  2. 计算 `qualDonor` (donor 质量，基于单元体积和展弦比)
  3. 构建对偶网格节点 `xADT` (ie*je*ke 个单元中心)
  4. 构建对偶六面体连接 `hexaConn` (il*jl*kl 个单元)
  5. 调用 `buildSerialHex` 构建 ADT 树

#### `initializeOFringes(oFringe, nn, famList)`
- **功能**: 为第 nn 个本地 block 构建 `oversetFringe`
- **关键步骤**:
  1. 计算所有 compute 单元的中心坐标 `x(:,ii)`
  2. 提取最近壁面点 `xSeed` 和全局节点索引 `wallInd`
  3. 标记壁面边界单元 `isWall` (基于 `famList` 匹配的 BC)
  4. 分配 fringe 缓冲区

#### `initializeOSurf(famList, oSurf, dualMesh, cluster)`
- **功能**: 构建壁面表面 `oversetWall` 及 ADT
- **模式**:
  - `dualMesh=.True.`: 使用对偶网格表面（用于 donor 搜索和 zipper）
  - `dualMesh=.False.`: 使用原始网格表面（用于 wallSearch 和 blanking）

---

## 3. oversetCommUtilites.F90

**定位**: 构建通信模式、执行 MPI 数据交换、状态传播的高级通信工具。

### 核心例程

#### `getCommPattern(oMat, sendList, nSend, recvList, nRecv)`
- **功能**: 基于 CSR 重叠矩阵确定 oBlock/oFringe 的发送/接收列表
- **逻辑**: 遍历矩阵非零元，若某进程负责搜索但不拥有该行/列数据，则需接收；若拥有数据被其他进程需要，则需发送

#### `getOSurfCommPattern(oMat, oMatT, ...)`
- **功能**: 类似于 `getCommPattern`，但考虑 oSurf 的特殊需求（行和列都可能需要）

#### `sendOBlock`/`sendOFringe`/`sendOSurf`
- **功能**: 非阻塞发送打包后的数据，使用 `MPI_Isend`

#### `recvOBlock`/`recvOFringe`/`recvOSurf`
- **功能**: 非阻塞接收并分配缓冲区，使用 `MPI_Irecv`

#### `getFringeReturnSizes(...)`
- **功能**: 确定 fringe 搜索结果返回时的数据量
- **通信**: 使用 `MPI_Isend/Irecv` 交换每个 oFringe 的返回大小

#### `oversetLoadBalance(overlap)`
- **功能**: 贪心算法分配重叠矩阵条目以实现负载均衡
- **输入**: `overlap%data` 中的搜索代价估计
- **输出**: `overlap%assignedProc`

#### `exchangeFringes(level, sps, commPattern, internal)`
- **功能**: 通过 1:1 halo 交换 fringe 的 donor 信息
- **两阶段**: 先交换整数 (donorProc, donorBlock, dIndex)，再交换实数 (donorFrac)

#### `exchangeStatus(level, sps, commPattern, internal)`
- **功能**: 前向 halo 交换 `status` 数组

#### `exchangeStatusTranspose(level, sps, commPattern, internal)`
- **功能**: 转置 halo 交换，将 halo 中的 donor 状态通过 `MPI_LOR` 累积回 owned 单元

#### `setupFringeGlobalInd(level, sps)`
- **功能**: 为每个 donor 单元的 8 个角点设置全局节点索引 `gInd`
- **通信**: 通过 overset 通信模式发送 `globalCell` 的 8 个角点值

#### `exchangeSurfaceDelta` / `exchangeSurfaceIblanks`
- **功能**: 通过 1:1 halo 交换表面 `delta` 和 `iblank`
- **技巧**: 临时将表面数据映射到体积数组指针，复用通用 halo 交换例程

#### `updateOversetConnectivity(level, sps)`
- **功能**: 网格变形后的快速连接更新
- **算法**: 前向 halo -> 反向 overset 交换坐标 -> 局部牛顿搜索 -> 更新权重

#### `updateOversetConnectivity_d` / `updateOversetConnectivity_b`
- **功能**: 自动微分的前向/反向模式

---

## 4. oversetPackingRoutines.F90

**定位**: 将复杂数据结构序列化为 MPI 通信缓冲区。

### 核心例程

#### `getOBlockBufferSizes(il, jl, kl, iSize, rSize)`
- **功能**: 计算打包 oBlock 所需的整数/实数缓冲区大小
- **组成**: block 元数据(6) + hexaConn(8*il*jl*kl) + globalCell((ie+2)*(je+2)*(ke+2)) + nearWall(il*jl*kl) + invalidDonor(ie*je*ke) + ADT 树结构

#### `packOBlock(oBlock)` / `unpackOBlock(oBlock)`
- **功能**: oBlock 的序列化/反序列化
- **特殊**: unpack 时不仅恢复数据，还重新分配 ADT 内部指针（如 `coor`, `hexaConn`, `ADTree`）

#### `getOFringeBufferSizes` / `packOFringe` / `unpackOFringe`
- **功能**: oFringe 的缓冲区计算与打包/解包

#### `getOSurfBufferSizes` / `packOSurf` / `unpackOSurf`
- **功能**: oSurf (壁面表面) 的缓冲区计算与打包/解包

#### `getWallSize(famList, nNodes, nCells, dualMesh)`
- **功能**: 统计当前 block 上属于给定 family 的壁面节点和单元数

---

## 5. oversetUtilities.F90

**定位**: 通用工具函数库，被几乎所有其他 overset 文件调用。

### 核心例程

#### 索引编解码
- `windIndex(i,j,k,il,jl,kl)`: 将 (i,j,k) 编码为线性索引
- `unwindIndex(index,il,jl,kl,i,j,k)`: 解码线性索引

#### CSR 矩阵操作
- `transposeOverlap(A, B)`: CSR 矩阵转置
- `deallocateCSRMatrix`: 释放 CSR 矩阵内存

#### 排序与搜索
- `qsortFringeType`: 快速排序 fringe 列表（支持按 donor 或 receiver 排序）
- `computeFringeProcArray`: 计算按进程分组的累积索引
- `binSearchNodes`: 二分查找节点索引

#### 内存管理
- `deallocateOBlocks` / `deallocateOFringes` / `deallocateOSurfs`
- `addToFringeList`: 动态扩容的 fringe 列表追加
- `addToFringeBuffer`: 向整数/实数 fringe 缓冲区追加

#### 状态位操作
- `isDonor`, `isHole`, `isCompute`, `isFloodSeed`, `isFlooded`, `isWallDonor`, `isReceiver`: 状态查询
- `setIsDonor`, `setIsHole`, ...: 状态设置
- `setStatus` / `getStatus`: 编码/解码位掩码

#### 辅助函数
- `wallsOnBlock`: 判断当前 block 是否有壁面 BC
- `flagForcedRecv`: 标记 overset 外边界附近的强制接收器
- `tic` / `toc`: 计时器

---

## 6. fringeSearch.F90

**定位**: 执行核心的捐赠单元搜索。

### 核心例程

#### `fringeSearch(oBlock, oFringe)`
- **功能**: 在 oBlock 的 ADT 中搜索 oFringe 的每个点
- **流程**:
  1. 调用 `surfaceCorrection` 获取壁面偏移
  2. 对每个搜索点 `xx = x(:,i) + offset(:,i)`:
     - `containmentTreeSearchSinglePoint`: 包含性搜索
     - 若失败或精度不足: `minDistanceTreeSearchSinglePoint`
     - 验证精度: `||xcheck - xx|| <= oversetProjTol` (或 `100*tol`)
  3. 若找到 donor:
     - 计算对偶单元内的 (i,j,k) 索引
     - 检查 donor 的 2x2x2 stencil 是否被标记为 invalidDonor
     - 通过 `addToFringeBuffer` 记录结果
     - 若该点是壁面点且 donor 非近壁: 记录 wallDonor

---

## 7. surfaceCorrection.F90

**定位**: 修正壁面附近搜索点，防止体单元穿透到错误壁面后方。

### 核心例程

#### `surfaceCorrection(oBlock, oFringe, offset, n)`
- **功能**: 检测 donor 和 receiver 两侧壁面是否重叠，计算偏移量
- **流程**:
  1. 提取 oFringe 中的唯一 wall points
  2. 对每个 wall point:
     - 投影到 oBlock 的壁面 ADT (`minDistanceTreeSearchSinglePoint`)
     - 若投影点在单元内或距离小于 `nearWallDist`:
       - 使用 KDTree 找到 receiver 壁面上的最近节点
       - 检查两侧壁面四边形是否重叠 (`quadOverlap`)
       - 若重叠，计算偏移 `masterOffset = ptB - xx`
  3. 对所有体单元搜索点施加衰减偏移：`offset = fact * masterOffset`，`fact = max(1 - (dist/nearWallDist)^3, 0)`

---

## 8. determineDonors.F90

**定位**: 将 fringe 搜索结果中的 donor 信息回传到 donor 所在进程并标记状态。

### 核心例程

#### `determineDonors(level, sps, fringeList, nFringe, useWall)`
- **功能**: 处理 fringe 列表，标记 donor 单元
- **流程**:
  1. `qsortFringeType(fringeList, nFringe, sortByDonor)`: 按 donorProc 排序
  2. `computeFringeProcArray`: 确定每个 donor 进程的范围
  3. `MPI_Alltoall`: 交换接收大小
  4. 打包 `(donorBlock, dIndex)` 并通过 `MPI_Isend/Irecv` 发送
  5. **本地处理**: 对本地 donor，通过 `unwindIndex` 解码 (i,j,k)，然后：
     - 普通 donor: 标记 2x2x2 stencil 为 donor (`setIsDonor`)
     - Wall donor (`useWall=.True.`): 仅标记单个单元为 wallDonor (`setIsWallDonor`)
  6. **远程处理**: 接收其他进程的 donor 请求，同样标记状态

---

## 9. floodInteriorCells.F90

**定位**: 洪水填充算法，将物面内部标记为 hole。

### 核心例程

#### `floodInteriorCells(level, sps)`
- **功能**: 基于 wallDonor 种子进行六邻域洪水填充
- **流程**:
  1. 分配 `changed(ib+1,jb+1,kb+1)` 数组记录本轮修改
  2. **第一轮**: 遍历所有 compute 单元，收集 `isWallDonor` 单元作为种子
  3. **栈式填充** (非递归):
     - 对每个种子，压入栈
     - 弹出栈顶，检查六邻居
     - 若邻居是 compute、不是 receiver、且未被显式挖洞 (`iblank/=-4`)：
       - 标记为 hole (`setIsHole`, `setIsFlooded`)
       - 移除 compute 状态
       - 邻居压入栈
  4. **并行同步**: `wHalo1to1IntGeneric` 交换 `changed` 数组
  5. **后续轮次**: 从 halo 边界接收到的 changed 单元作为新种子继续填充
  6. 直到全局没有新单元被修改 (`MPI_Allreduce` 检查)

---

## 10. computeHolesInsideBody.F90

**定位**: 通过全局壁面 ADT 识别位于闭合体内的单元。

### 核心例程

#### `computeHolesInsideBody(level, sps)`
- **功能**: 对每个体单元，判断其是否在闭合壁面内部
- **流程**:
  1. 收集本地壁面节点/单元，通过 `MPI_Allgatherv` 广播到所有进程
  2. 按 cluster 分组构建独立的壁面 ADT
  3. 构建全局 `fullWall`（所有 cluster 的合并表面）
  4. 对每个 compute 单元：
     - 计算单元中心 `coor`
     - 搜索最近壁面点 (`minDistanceTreeSearchSinglePoint`)
     - 若距离小于 cutoff 且在壁面法向内侧 (`dot(normal, coor-xp) < 0`):
       - 标记 `iblank = -3` (flood seed)
     - 若未找到最近点但射线投射有交点：
       - 重新搜索无距离限制，再次判断
  5. 最后通过 `wHalo1to1IntGeneric` 交换 iblank

#### `buildUniqueNormal(wall)`
- **功能**: 为壁面每个节点计算平均法向（基于 surrounding quads 的叉积平均）

---

## 11. buildClusterWalls.F90

**定位**: 构建按 cluster 分组的全局减化壁面表面网格。

### 核心例程

#### `buildClusterWalls(level, sps, useDual, walls, famList, nFamList)`
- **功能**: 收集所有进程的壁面数据，按 cluster 构建独立表面
- **流程**:
  1. 统计本地壁面节点/单元数
  2. `MPI_Allgather` 收集各进程大小
  3. `MPI_Allgatherv` 收集节点坐标、连接关系、cluster 归属
  4. 按 cluster 重新分配节点和单元到独立的 `walls(c)`
  5. 对每个 cluster:
     - 更新连接关系为局部节点编号
     - `pointReduce`: 消除距离小于 `tol=1e-12` 的重复节点
     - `buildSerialQuad`: 构建表面 ADT
  6. 保存全局节点索引 `ind`（用于后续与体积网格关联）

---

## 12. computeCellWallPoint.F90

**定位**: 为每个体单元计算最近的壁面点。

### 核心例程

#### `computeCellWallPoint(level, sps)`
- **功能**: 使用 KDTree 快速查找每个单元的最近壁面节点
- **流程**:
  1. 为每个 cluster 的壁面构建 KDTree（仅使用有效节点 `ind >= 0`）
  2. 遍历所有 compute 单元：
     - 计算单元中心 `xp`
     - `kdtree2_n_nearest(wall%tree, xp, 1, results)`: 查找最近节点
     - 存储壁面点坐标到 `xSeed(i,j,k,:)`
     - 存储全局节点索引到 `wallInd(i,j,k)`
  3. 销毁 KDTree 释放内存
  4. `wHalo1to1RealGeneric`: 交换 xSeed 到 halo 单元

---

## 13. flagNearWall.F90

**定位**: 标记距离壁面小于 `nearWallDist` 的所有单元。

### 核心例程

#### `flagNearWallCells(level, sps)`
- **功能**: 从壁面出发向外逐层标记近壁单元
- **挑战**: block 可能在壁面法向被分割，需要跨 block 传播
- **流程**:
  1. 对每个壁面 BC，沿法向方向逐层计算距离
  2. 若距离 < `nearWallDist`，标记 `nearWall=1`
  3. 若标记传播到 block 边界，在边界处保存壁面种子坐标 `xSeed`
  4. `wHalo1to1RealGeneric`: 交换边界 `xSeed`
  5. 下一轮从接收到的边界种子继续向外标记
  6. 迭代直到全局没有新的边界种子

---

## 14. wallSearch.F90

**定位**: 检测不同 cluster 壁面之间的表面重叠。

### 核心例程

#### `wallSearch(aSurf, bSurf)`
- **功能**: 检测 bSurf 中哪些单元与 aSurf 重叠，标记为 `iblank = -2`
- **逻辑**: 仅当 `clusterAreas(b) >= clusterAreas(a)` 时执行（优先保留小网格）
- **流程**:
  1. 对 bSurf 的每个节点，在 aSurf 的 ADT 中搜索最近单元
  2. 对 bSurf 的每个单元，检查其 4 个节点找到的 aSurf 单元是否与其重叠
  3. 若直接检查未重叠，根据相对大小递归检查邻近单元 (`getNeighbourCells`)
  4. 重叠检测使用分离轴定理 (`quadOverlap` / `quadOverlap2D`)

#### `quadOverlap(q1, q2, overlapped)`
- **功能**: 判断 3D 空间中两个四边形是否重叠
- **方法**:
  1. 快速排除：检查中心点距离是否大于半径和
  2. 计算两个四边形的法向 `n1`, `n2`
  3. 若法向反向（点积 < 0），认为是薄壁，不重叠
  4. 分别将两个四边形投影到以对方法向为 z 轴的平面上
  5. 在 2D 平面上使用分离轴定理 (`quadOverlap2D`) 判断

#### `getNeighbourCells(aSurf, mask, baseElemID, layers, elemList, nElemFound)`
- **功能**: 递归收集 baseElemID 周围 `layers` 层内的所有邻近单元
- **方法**: 通过节点-单元逆映射 `nte` (nodeToElem) 获取共享节点的单元

---

## 15. zipperMesh.F90

**定位**: 创建 zipper 表面网格，解决重叠壁面区域的力积分问题。

### 核心例程

#### `createZipperMesh(zipperFamList, nZipFam)`
- **功能**: 为每组 BC family 创建 zipper 网格
- **流程**:
  1. `initBCDataiBlank`: 从体积 iblank 初始化表面 iblank
  2. `slitElimination`: 预消除窄缝单元
  3. `surfaceDeviation`: 计算表面曲率偏差估计
  4. 构建并交换 oSurf（原始网格壁面）
  5. `wallSearch`: 标记重叠表面单元
  6. `bowTieAndIsolationElimination`: 消除蝴蝶结和孤立单元
  7. `makeGapBoundaryStrings`: 提取 gap 边界字符串
  8. `zipperCore`: 核心拉链算法
  9. 构建 PETSc VecScatter 用于后续力积分

#### `zipperCore(master, pocketMaster, debugZipper)`
- **功能**: 从 gap boundary strings 生成三角形网格
- **流程**:
  1. `createOrderedStrings`: 将边排序为连续字符串
  2. `stringMatch`: 匹配不同字符串间的对应关系
  3. `performSelfZip`: 自拉链（匹配同一字符串的不同部分）
  4. `makeCrossZip`: 交叉拉链（不同字符串间）
  5. `makePocketZip`: 封闭口袋拉链

#### `determineClusterAreas(famList)`
- **功能**: 计算每个 cluster 的平均壁面单元面积，用于 wallSearch 中的 blanking 优先级

#### `surfaceDeviation(famList, level, sps)`
- **功能**: 通过 Catmull-Rom 样条估计局部表面与线性近似之间的最大偏差
- **用途**: 用于自适应地确定 `nearWallDist`

---

## 16. makeBoundaryStrings.F90

**定位**: 从表面空白边界提取有向边字符串。

### 核心例程

#### `makeGapBoundaryStrings(zipperFamList, level, sps, master)`
- **功能**: 收集所有 gap 边界边，在 root 进程构建全局有序字符串
- **流程**:
  1. 遍历所有壁面 BC，检查每条边两侧单元的 iblank：
     - 若一侧为空白 (0) 一侧为计算 (1)，记录该边为 gap boundary
  2. 计算边的方向：确保计算单元在有向边的左侧
  3. 为每条边存储：节点坐标、法向、垂直向量、表面偏差、全局索引
  4. 对每个 cluster 的本地字符串进行减化 (`reduceGapString`)
  5. `MPI_Gather` 收集到 root 进程
  6. Root 进程合并所有 cluster 的字符串为 `master`

---

## 17. finalOversetCommStructures.F90

**定位**: 构建最终的持久化 overset 通信结构。

### 核心例程

#### `finalOversetCommStructures(level, sps)`
- **功能**: 从 `fringes` 列表构建 `commPatternOverset` 和 `internalOverset`
- **流程**:
  1. 收集所有实际 receiver 单元（包括二级 halo）到 `localFringes`
  2. 按 donorProc 排序
  3. `MPI_Alltoall` 确定接收大小
  4. `MPI_Reduce_scatter_block` (兼容实现: reduce + scatter) 确定发送进程数
  5. 分配通信结构内存
  6. 非阻塞发送/接收 `(donorBlock, dIndex)` 和 `donorFrac(3)`
  7. 本地 donor-receiver 对填入 `internalOverset`
  8. 接收远程 donor 信息填入 `commPatternOverset%sendList`
  9. 发送本地 receiver 信息填入 `commPatternOverset%recvList`
  10. 计算累积索引 `nSendCum`, `nRecvCum`

---

## 18. stringOps.F90

**定位**: Zipper 算法的底层字符串操作工具。

### 核心功能
- `createOrderedStrings`: 将无序边列表排序为连续线段
- `stringMatch`: 基于距离和法向匹配不同字符串
- `performSelfZip`: 对单条字符串进行自我三角化
- `makeCrossZip`: 在匹配的字符串对之间创建三角形
- `makePocketZip`: 对未闭合的边界口袋进行三角化
- `reduceGapString`: 减化字符串，消除共线边
- `writeOversetString` / `writeOversetTriangles`: 调试输出

---

## 19. cartMesh.F90

**定位**: 笛卡尔背景网格支持。

### 核心功能
- 生成/管理笛卡尔背景网格（用于 Chimera 方法中的背景层）
- 与结构网格的 overset 连接支持
- 在 ADflow 中主要用于特定应用的背景网格初始化

---

## 调用关系图（简化）

```
oversetAPI::oversetComm
├── computeDomainBoundingBoxes
├── buildGlobalSparseOverlap
├── oversetLoadBalance (optional)
├── getCommPattern ─────────────────┐
├── buildClusterWalls               │
│   └── buildSerialQuad             │
├── computeCellWallPoint            │
│   └── kdtree2_n_nearest           │
├── flagForcedRecv                  │
├── initializeOBlock                │
│   └── buildSerialHex              │
├── initializeOFringe               │
├── MPI_Isend/Irecv (oBlock/oFringe)│
├── doMyWork                        │
│   └── fringeSearch                │
│       ├── surfaceCorrection       │
│       │   └── quadOverlap         │
│       ├── containmentTreeSearch...│
│       └── minDistanceTreeSearch...│
├── determineDonors ────────────────┤
│   └── qsortFringeType             │
├── exchangeStatus ─────────────────┤
│   └── wHalo1to1IntGeneric         │
├── floodInteriorCells              │
│   └── wHalo1to1IntGeneric         │
├── refineLoop (iterate)            │
│   ├── reInitializeStatus          │
│   ├── exchangeStatus              │
│   ├── checkDonors (in oversetComm)│
│   ├── floodInteriorCells          │
│   ├── determineDonors             │
│   ├── exchangeStatusTranspose     │
│   ├── flagForcedRecv              │
│   └── irregularCellCorrection     │
├── fringeReduction                 │
├── exchangeFringes ────────────────┤
│   └── wHalo1to1IntGeneric         │
├── finalOversetCommStructures      │
│   └── qsortFringeType             │
└── setupFringeGlobalInd            │
    └── wOverset-like comm pattern  │

zipperMesh::createZipperMesh
├── initBCDataiBlank
├── slitElimination
│   └── flagForcedRecv
├── surfaceDeviation
├── wallSearch (via oSurf exchange)
│   └── quadOverlap
├── makeGapBoundaryStrings
│   └── reduceGapString
├── zipperCore
│   ├── createOrderedStrings
│   ├── stringMatch
│   ├── performSelfZip
│   ├── makeCrossZip
│   └── makePocketZip
└── PETSc VecScatter setup
```
