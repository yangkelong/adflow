# ADflow 嵌套网格算法详解

## 1. 算法总览

ADflow 采用 **隐式挖洞法 (Implicit Hole Cutting, IHC)** 实现多块重叠网格之间的自动连接。与传统显式挖洞不同，IHC 不需要用户预定义洞边界，而是通过以下迭代过程自动确定：

1. 所有单元初始标记为 **compute**（可计算）
2. 通过壁面距离搜索确定体内单元并标记为 **hole**（洞）
3. 每个 compute 单元在所有重叠网格中寻找质量最优的 **donor**（捐赠单元）
4. 获得 donor 的单元成为 **receiver**（接收单元）
5. 通过迭代精化确保 donor/receiver/hole 三种状态的拓扑一致性

## 2. 隐式挖洞的理论基础

### 2.1 为什么需要迭代

在复杂重叠区域（尤其涉及近壁边界层时），单次搜索无法保证全局一致性：
- 某单元被选为 receiver 后，其 donor 单元就不能再是 hole
- donor 单元被标记后，可能影响其周围单元的 flooding 传播
-  forced receiver 约束可能改变局部最优选择

因此算法通过 `refineLoop` (默认最多 `nRefine` 次迭代) 逐步收敛到稳定状态。

### 2.2 状态机定义

每个单元维护一个整数 `status`，通过位掩码编码以下状态：

| 位 | 状态名 | 含义 |
|----|--------|------|
| 0  | isDonor | 该单元是某 receiver 的 donor |
| 1  | isHole | 该单元在物面内部，不参与计算 |
| 2  | isCompute | 该单元是正常计算单元 |
| 3  | isFloodSeed | 该单元是 flooding 的种子点（wall donor）|
| 4  | isFlooded | 该单元已被 flooding 标记为 hole |
| 5  | isWallDonor | 该单元是壁面边界附近的 donor |
| 6  | isReceiver | 该单元从其他 block 接收插值数据 |

这些状态通过 `oversetUtilities.F90` 中的 `setStatus`/`getStatus` 例程进行编码和解码。

## 3. 核心子算法详解

### 3.1 全局重叠矩阵构建

`buildGlobalSparseOverlap` (位于 `oversetAPI.F90`) 构建一个 CSR 稀疏矩阵，描述所有 block 对之间的潜在空间重叠关系：

**步骤**：
1. 每个进程计算其本地 block 的轴向包围盒 `xMin`/`xMax`
2. 通过 `MPI_Allgatherv` 收集全局所有 block 的包围盒
3. 对每对 block (i,j) 进行相交测试：
   - **Cluster 排除**: 同一 cluster 内的 block 不重叠（`clusters(i) == clusters(j)`）
   - **包围盒测试**: 6 个方向上的轴对齐包围盒相交判断
4. 将结果存储为 CSR 矩阵：
   - `rowPtr`: 每行起始索引
   - `colInd`: 非零列索引
   - `data`: 搜索代价（初始为 donor 单元数估计）
   - `assignedProc`: 负责该重叠对搜索的进程

### 3.2 ADT 搜索与 Fringe 搜索

#### 3.2.1 oBlock 的 ADT 构建

`initializeOBlock` 为每个 block 构建**对偶网格 (dual mesh)** 的 ADT：

1. **对偶网格节点** (`xADT`): 原始网格单元中心点，共 `ie*je*ke` 个
2. **六面体连接** (`hexaConn`): 对偶网格单元，共 `il*jl*kl` 个，每个由 8 个对偶节点组成
3. **调用 `buildSerialHex`**: 构建层次化的轴对齐包围盒树

#### 3.2.2 搜索过程

`fringeSearch` (位于 `fringeSearch.F90`) 执行实际的 donor 搜索：

对于 oFringe 中的每个搜索点 `x(:,i)`：
1. **表面修正**: 调用 `surfaceCorrection` 获取可能的壁面偏移量 `offset`
2. **包含性搜索**: `containmentTreeSearchSinglePoint` 在 ADT 中查找包含该点的对偶单元
   - 若找到，返回 `elemID` 和局部坐标 `uvw(1:3)`
   - 验证搜索精度：`||xcheck - (x+offset)|| < oversetProjTol`
3. **容错搜索**: 若包含性搜索失败或精度不足，执行最小距离搜索 `minDistanceTreeSearchSinglePoint`
   - 放宽容差到 `100 * oversetProjTol`
4. **结果记录**: 若搜索成功，创建 `fringeType` 记录：
   - `donorProc/donorBlock`: donor 所在进程和 block
   - `dIndex`: donor 单元的线性化索引
   - `donorFrac(3)`: 三线性插值局部坐标 (u,v,w)
   - `quality`: 搜索质量（单元体积或距离度量）

### 3.3 壁面距离与近壁处理

#### 3.3.1 全局壁面构建

`buildClusterWalls` 收集所有壁面边界条件（`NSWallAdiabatic`, `NSWallIsothermal`, `EulerWall`）：
1. 每个进程提取本地壁面节点和四边形单元
2. 通过 `MPI_Allgatherv` 收集到全局列表
3. 按 **cluster** 分组（每个 overset mesh 为一个 cluster）
4. 对每个 cluster 执行 **点减化** (`pointReduce`) 消除重复节点
5. 构建表面 ADT (`buildSerialQuad`) 和 KDTree (`kdtree2_create`)

#### 3.3.2 近壁标记

`flagNearWallCells` 标记距离壁面小于 `nearWallDist` 的单元：
1. 从壁面 BC 出发，沿法向逐层向外标记
2. 若标记传播到 block 边界，通过 halo 交换 `xSeed` 继续传播
3. 迭代直到没有新的边界单元被标记

#### 3.3.3 壁面点计算

`computeCellWallPoint` 为每个体单元计算最近的壁面点：
1. 使用 cluster 壁面的 KDTree 进行最近邻搜索
2. 存储最近壁面点坐标到 `xSeed(ib,jb,kb,3)`
3. 存储最近壁面全局节点索引到 `wallInd`

#### 3.3.4 表面修正

`surfaceCorrection` 解决壁面附近两个重叠表面之间的穿透问题：
1. 提取 fringe 点中属于壁面边界的唯一 wall points
2. 对每个 wall point，投影到 donor block 的壁面 ADT 上
3. 检测 donor 和 receiver 两侧壁面四边形是否重叠（`quadOverlap`，使用分离轴定理）
4. 若重叠，计算偏移量 `masterOffset = ptB - xx`
5. 对体单元搜索点按距离壁面的远近施加衰减的偏移量：`offset = fact * masterOffset`，其中 `fact = max(1 - (dist/nearWallDist)^3, 0)`

### 3.4 洪水填充 (Flooding)

`floodInteriorCells` 是 IHC 的核心，负责将物面内部单元标记为 hole：

**算法**:
1. **种子收集**: 遍历所有 compute 单元，将 `isWallDonor` 的单元加入种子列表 `floodSeeds`
2. **栈式填充**: 对每个种子，使用栈（非递归）进行六邻域广度优先搜索：
   - 若邻居是 compute 且不是 receiver 且不是显式洞切割 (`iblank /= -4`)：
     - 标记为 hole 和 flooded
     - 移除 compute 状态
     - 将邻居压入栈
3. **并行同步**: 填充完成后，通过 `wHalo1to1IntGeneric` 交换边界上被修改单元的信息
4. 若某进程在边界处修改了单元，下一轮迭代继续从这些边界单元向外填充

**关键设计**:
- 使用 `changed(i,j,k)` 数组记录本轮被修改的单元
- 只在第一轮初始化 wallDonor 为种子，后续轮次依赖 halo 交换传播的边界种子
- 通过 `MPI_Allreduce` 检查全局是否还有单元被修改，决定何时停止

### 3.5 Donor 确定与状态传播

#### 3.5.1 determineDonors

`determineDonors` 接收一个 fringe 列表，将其中每个 fringe 的 donor 单元标记为 donor：

1. **排序**: 按 `donorProc` 对 fringe 列表进行快速排序
2. **分组**: 计算每个 donor 进程负责的 fringe 范围 `cumFringeProc`
3. **通信**:
   - 使用 `MPI_Alltoall` 交换每个进程需要接收的 fringe 数量
   - 通过非阻塞 `MPI_Isend/Irecv` 发送 `(donorBlock, dIndex)` 对
4. **标记**:
   - 对本地 donor：在 `status(iii,jjj,kkk)` 上设置 `isDonor = .True.`
   - 同时标记周围 2x2x2 stencil 内所有单元为 donor（保证插值 stencil 完整）
   - 对 wall donor 模式：仅标记单个单元（用于 flooding 种子）

#### 3.5.2 exchangeStatus 与 exchangeStatusTranspose

- **exchangeStatus** (前向交换): 将 owned 单元的 `status` 复制到 1:1 halo 单元。使用 `wHalo1to1IntGeneric` 实现。
- **exchangeStatusTranspose** (转置交换): 将 halo 单元中的 donor/wallDonor 信息通过逻辑或 (`MPI_LOR`) 累积回 owned 单元。这对于确保跨 block 边界的 donor 一致性至关重要。

### 3.6 最优 Donor 选择

在 `oversetComm` 的 `refineLoop` 中，每个 compute 单元执行 donor 选择：

```fortran
curQuality = (vol(i,j,k)**third / fact) * overlapFactor * priority
if (forcedRecv(i,j,k) > 0) curQuality = large

! 遍历候选 donors
iStart = fringePtr(2,i,j,k)
iEnd   = fringePtr(3,i,j,k)
do ii = iStart, iEnd
    if (fringes(ii)%quality < curQuality) then
        fringePtr(1,i,j,k) = ii  ! 记录最优 donor
        curQuality = fringes(ii)%quality
        call setIsReceiver(status(i,j,k), .True.)
        call setIsCompute(status(i,j,k), .False.)
    end if
end do
```

**选择逻辑**:
- 若单元有 wall，考虑边界层展弦比修正 `fact`
- 若单元是 forced receiver，赋予极大质量 `large`，强制接受任意 donor
- 最终选择 `quality` 值最小的 donor（质量最优）
- `priority` 允许用户显式提升某些 block 的优先级

### 3.7 不规则单元修正

`irregularCellCorrection` 处理以下异常情况：
- 孤立的 receiver 单元（没有足够邻居支持离散 stencil）
- 孤立的 compute 单元（被 hole/receiver 包围）
- 确保所有 receiver 都有有效的 donor stencil

## 4. Zipper Mesh 算法（表面重叠处理）

当多块壁面表面在重叠区域相互穿透时，直接积分会产生错误的空气动力。`zipperMesh.F90` 创建 zipper 网格解决这个问题：

### 4.1 主要步骤

1. **表面空白消除** (`slitElimination`): 基于体积 `iblank` 初始化表面 `iblank`，并预消除窄缝单元
2. **表面偏差估计** (`surfaceDeviation`): 通过 Catmull-Rom 样条估计局部表面曲率偏差
3. **壁面搜索** (`wallSearch`): 检测不同 cluster 壁面之间的四边形重叠，将重叠单元标记为 `iblank = -2`
4. **Gap Boundary String 提取** (`makeGapBoundaryStrings`): 从空白边界提取有向边字符串
5. **Zipper 核心** (`zipperCore`):
   - `createOrderedStrings`: 将边字符串排序为连续线段
   - `stringMatch`: 匹配不同字符串之间的对应关系
   - `performSelfZip`: 将匹配的字符串对通过三角形缝合
   - `makeCrossZip`: 处理交叉区域的三角化
   - `makePocketZip`: 处理封闭口袋区域的三角化
6. **构建 PETSc 散点**: 创建从全局节点向量到 zipper 局部向量的 `VecScatter`

### 4.2 与流场求解的集成

Zipper 网格构建后，在力积分时：
1. 通过 `VecScatter` 将流场变量从全局网格散点到 zipper 三角形的节点
2. 在 zipper 三角形上执行表面压力和摩擦力的数值积分
3. 这样可以避免在重叠区域对多个壁面进行重复积分

## 5. 并行性能优化

### 5.1 负载均衡

`oversetLoadBalance` 采用贪心算法分配重叠矩阵条目：
1. 计算总搜索代价 `totalSearch = sum(overlap%data)`
2. 目标每进程代价 `evenCost = totalSearch / nProc`
3. 按行遍历矩阵条目，将条目分配给当前进程直到接近目标代价
4. 通过 `assignedProc` 记录分配结果

### 5.2 非阻塞通信重叠

在 `oversetComm` 中：
1. 先发送所有本地 `oBlock` 和 `oFringe`
2. 立即尝试用已就绪的数据执行 `fringeSearch`
3. 通过 `MPI_Waitany` 等待接收完成，每收到一个 `oBlock`/`oFringe` 就立即尝试更多搜索
4. 这种细粒度重叠显著减少了通信等待时间

### 5.3 数据压缩

`packOBlock` 将 ADT 树序列化为紧凑的整数/实数缓冲区：
- 整数: block 尺寸、连接关系、全局索引、近壁标记、ADT 树结构
- 实数: donor 质量、对偶节点坐标、包围盒坐标

解包时 `unpackOBlock` 重新分配内存并恢复 ADT 指针关系，避免在每个进程上重建 ADT。

## 6. 时间谱方法与连接更新

对于时间谱 (Time Spectral) 方法，`oversetComm` 外层循环遍历 `sps = 1 .. nTimeIntervalsSpectral`，为每个谱实例独立构建连接关系。

对于动网格问题，`updateOversetConnectivity` 提供快速更新：
1. 前向 halo 交换获取变形后坐标
2. 反向 overset 交换将 receiver 坐标发送到 donor
3. 在 donor 上进行局部牛顿迭代更新插值分数
4. 验证新分数是否在 `[0,1]` 范围内
5. 支持复数模式（`_d`）和伴随模式（`_b`）的自动微分
