# ADflow Overset 模块与求解器的数据交换机制

## 1. 概述

ADflow 的 overset 模块与流场求解器之间通过精心设计的**三层通信架构**进行数据交换。本文档详细解析各层通信的数据流、通信模式、MPI 调用及与求解器核心模块的接口。

## 2. 三层通信架构

### 2.1 第一层：1:1 Block-to-Block Halo 交换

用于同一网格（cluster）内拓扑相连的 block 之间的 halo 数据交换。

**数据结构**:
- `commPatternCell_1st`, `internalCell_1st`: 一级 halo 交换
- `commPatternCell_2nd`, `internalCell_2nd`: 二级 halo 交换（overset 连接构建必需）

**交换内容**:
- 流场变量（密度、动量、能量等）
- 整数标记（`status`, `iblank`, `forcedRecv`）
- 坐标数据（`x`, `xSeed`）

**实现**: 通过 `haloExchange` 模块中的 `wHalo1to1IntGeneric` 和 `wHalo1to1RealGeneric` 实现。

### 2.2 第二层：Overset 插值通信

用于不同网格（cluster）之间 receiver 单元从其 donor 单元获取插值数据。

**数据结构**:
- `commPatternOverset(level, sps)`: 发送/接收进程列表及单元索引
- `internalOverset(level, sps)`: 本地 donor-receiver 对的插值信息

**交换内容**:
- 流场变量（前向传播）
- 伴随敏感性（反向传播）
- 坐标更新（网格变形时）

### 2.3 第三层：全局集合通信

用于所有进程间的全局数据同步。

**MPI 操作**:
- `MPI_Allgatherv`: 广播 block 尺寸、边界框、壁面节点
- `MPI_Allreduce`: 同步全局状态变化、错误标志
- `MPI_Alltoall`: 交换 donor/receiver 数量信息

## 3. Overset 通信结构的构建过程

### 3.1 构建时机

`finalOversetCommStructures` 在隐式挖洞循环收敛后被调用，负责从临时的 `fringes` 列表构建持久的通信模式。

### 3.2 构建流程

```
1. 收集所有实际 receiver 单元（包括二级 halo）
   - 遍历所有 block 的所有单元 (0:ib, 0:jb, 0:kb)
   - 若 isReceiver(status(i,j,k))，将对应 fringe 加入 localFringes

2. 排序与分组
   - 按 donorProc 对 localFringes 进行快速排序
   - 计算每个 donor 进程的累积范围 cumFringeProc

3. 确定通信拓扑
   - 通过 MPI_Alltoall 交换每个进程需要接收的 fringe 数量
   - 确定 nProcSend（需要发送的进程数）和 nProcRecv（需要接收的进程数）
   - 分配 sendProc/recvProc 数组

4. 数据打包与发送
   - 整数缓冲区: (donorBlock, dIndex) 对
   - 实数缓冲区: donorFrac(3) 三线性插值分数
   - 使用非阻塞 MPI_Isend/Irecv 发送

5. 接收与解析
   - 接收 donor 信息
   - 为每个发送进程分配 sendList:
     - block: donor 所在的本地 block 索引
     - indices(3): donor 单元的 (i,j,k) 索引
     - interp(8): 由 donorFrac 计算的三线性插值权重
     - xCen(3): receiver 单元中心坐标（用于更新）
   - 为每个接收进程分配 recvList:
     - block: receiver 所在的本地 block 索引
     - indices(3): receiver 单元的 (i,j,k) 索引
   - 为本地 donor-receiver 对分配 internalOverset:
     - donorBlock, donorIndices(3), donorInterp(8)
     - haloBlock, haloIndices(3)
```

### 3.3 数据结构详细说明

#### commPatternOverset
```fortran
type commType
    integer :: nProcSend, nProcRecv
    integer, allocatable :: sendProc(:), recvProc(:)
    integer, allocatable :: nSend(:), nRecv(:)
    integer, allocatable :: nSendCum(:), nRecvCum(:)
    type(subCommList), allocatable :: sendList(:), recvList(:)
end type

type subCommList
    integer, allocatable :: block(:)
    integer, allocatable :: indices(:,:)
    real, allocatable :: interp(:,:)     ! 前向: 插值权重
    real, allocatable :: interpd(:,:)    ! 伴随: 权重导数
    real, allocatable :: xCen(:,:)       ! 单元中心坐标
end type
```

#### internalOverset
```fortran
type internalCommType
    integer :: nCopy
    integer, allocatable :: donorBlock(:)
    integer, allocatable :: donorIndices(:,:)
    real, allocatable :: donorInterp(:,:)
    real, allocatable :: donorInterpd(:,:)
    real, allocatable :: xCen(:,:)
    integer, allocatable :: haloBlock(:)
    integer, allocatable :: haloIndices(:,:)
end type
```

## 4. 求解器运行时的数据交换

### 4.1 前向流场交换 (wOverset)

在每次 Runge-Kutta 步或时间推进中，求解器调用 `wOverset` 更新 overset halo 单元：

**发送端流程**:
```fortran
! 1. 遍历所有发送进程
 do i = 1, commPattern%nProcSend
     procID = commPattern%sendProc(i)

     ! 2. 将 donor 单元的变量打包到 sendBuffer
     do j = 1, commPattern%nsend(i)
         d1 = commPattern%sendList(i)%block(j)
         i1 = commPattern%sendList(i)%indices(j,1)
         j1 = commPattern%sendList(i)%indices(j,2)
         k1 = commPattern%sendList(i)%indices(j,3)

         ! 提取 donor 单元的 8 个角点值
         do kk = k1, k1+1
             do jj = j1, j1+1
                 do ii = i1, i1+1
                     sendBuffer(ptr) = flowDoms(d1)%w(ii,jj,kk,:)
                 end do
             end do
         end do
     end do

     ! 3. 非阻塞发送
     call MPI_Isend(...)
 end do
```

**接收端流程**:
```fortran
! 1. 遍历所有接收进程
 do i = 1, commPattern%nProcRecv
     procID = commPattern%recvProc(i)
     call MPI_Irecv(recvBuffer, ..., procID, ...)
 end do

! 2. 等待接收完成
 do i = 1, nProcRecv
     call MPI_Waitany(..., index, ...)

     ! 3. 对接收到的 donor 数据进行三线性插值
     do j = 1, commPattern%nrecv(index)
         d2 = commPattern%recvList(index)%block(j)
         i2 = commPattern%recvList(index)%indices(j,1)
         ...

         ! 使用预先计算的插值权重
         interp = commPattern%recvList(index)%interp(j,:)

         ! 加权求和填入 receiver halo 单元
         flowDoms(d2)%w(i2,j2,k2,:) = sum(interp * recvValues)
     end do
 end do
```

### 4.2 反向伴随交换 (wOverset_b)

在伴随求解中，需要将 receiver 单元的敏感性（seeds）回传到 donor 单元：

**核心区别**:
- 通信方向相反：receiver 发送 seeds，donor 接收并累加
- 使用 `MPI_LOR` 或累加操作而非直接赋值
- 通过 `commPattern` 的反向映射确定数据流向

**代码逻辑** (位于伴随模块):
```fortran
! 1. Receiver 侧：将 seeds 打包发送给 donor 进程
 do i = 1, commPattern%nProcRecv
     do j = 1, commPattern%nrecv(i)
         d2 = commPattern%recvList(i)%block(j)
         i2 = commPattern%recvList(i)%indices(j,1)
         ...
         recvBuffer(ptr) = flowDoms(d2)%wd(i2,j2,k2,:)  ! 敏感性
     end do
     call MPI_Isend(recvBuffer(...), ..., commPattern%recvProc(i), ...)
 end do

! 2. Donor 侧：接收并累加到本地单元
 do i = 1, commPattern%nProcSend
     call MPI_Irecv(sendBuffer, ..., commPattern%sendProc(i), ...)
 end do

 do i = 1, nProcSend
     call MPI_Waitany(...)
     do j = 1, commPattern%nsend(index)
         d1 = commPattern%sendList(index)%block(j)
         i1 = commPattern%sendList(index)%indices(j,1)
         ...
         interp = commPattern%sendList(index)%interp(j,:)

         ! 反向传播：将 receiver seed 按权重分配到 donor 的 8 个角点
         do kk = k1, k1+1
             do jj = j1, j1+1
                 do ii = i1, i1+1
                     flowDoms(d1)%wd(ii,jj,kk,:) += &
                         interp * sendBuffer(ptr)
                 end do
             end do
         end do
     end do
 end do
```

### 4.3 坐标更新交换 (updateOversetConnectivity)

当网格变形时（如气动弹性问题），需要更新插值坐标但保持通信拓扑：

**步骤**:
1. **前向 halo 交换坐标**: 通过 `wHalo1to1RealGeneric` 确保所有单元（包括二级 halo）都有最新坐标
2. **计算单元中心**:
   ```fortran
   xSeed(i,j,k,:) = 1/8 * sum(x(i-1:i, j-1:j, k-1:k, :))
   ```
3. **反向 overset 交换**: 将 receiver 的 `xSeed` 发送到 donor 进程
4. **局部牛顿搜索**: 在每个 donor 单元上进行迭代，求解新的 `donorFrac`：
   ```fortran
   call newtonUpdate(xCen, x(i1-1:i1+1, j1-1:j1+1, k1-1:k1+1, :), frac0, frac)
   ```
5. **更新权重**: `call fracToWeights(frac, interp)`
6. **验证**: 若 `frac` 超出 `[0,1]` 范围，报错建议使用 `frozen` 或 `full` 更新模式

**前向模式自动微分** (`updateOversetConnectivity_d`):
- 同时交换 `xSeed` 及其导数 `xSeed_d`
- 调用 `newtonUpdate_d` 计算插值分数的导数
- 更新 `interp_d`

**反向模式自动微分** (`updateOversetConnectivity_b`):
- 反向传播：从 `interp_d` 回传到 `frac_d`，再到 `xCen_d`
- 通过反向 halo 交换 (`wHalo1to1RealGeneric_b`) 将 `xCen_d` 回传到网格节点坐标导数 `xd`

## 5. 状态交换的详细机制

### 5.1 exchangeStatus

将 `status` 数组（encode 了 compute/donor/hole/receiver 等状态）通过 1:1 halo 交换传播：

```fortran
subroutine exchangeStatus(level, sps, commPattern, internal)
    ! 设置指针：将 flowDoms%status 指向 intCommVars(1)%var
    do nn = 1, nDom
        flowDoms(nn,level,sps)%intCommVars(1)%var => &
            flowDoms(nn,level,sps)%status
    end do

    ! 调用通用整数 halo 交换
    call wHalo1to1IntGeneric(1, level, sps, commPattern, internal)
end subroutine
```

**作用**: 确保 block 边界处的 halo 单元具有正确的状态，使 flooding 和 donor 标记能够跨 block 传播。

### 5.2 exchangeStatusTranspose

执行 halo -> owned 的反向状态传播，使用 `MPI_LOR` 逻辑或：

```fortran
subroutine exchangeStatusTranspose(level, sps, commPattern, internal)
    ! 发送端：从 recvList 收集 halo 数据（注意这里是反向！）
    do i = 1, commPattern%nProcRecv
        do j = 1, commPattern%nrecv(i)
            d2 = commPattern%recvList(i)%block(j)
            i2 = commPattern%recvList(i)%indices(j,1)
            ...
            recvBuf(jj) = flowDoms(d2)%status(i2,j2,k2)
        end do
        call MPI_Isend(recvBuf, ...)
    end do

    ! 接收端：接收数据并 OR 到 owned 单元
    do i = 1, commPattern%nProcSend
        call MPI_Irecv(sendBuf, ..., commPattern%sendProc(i), ...)
    end do

    ! 本地拷贝：halo -> owned 的 OR 操作
    do i = 1, internal%ncopy
        d1 = internal%donorBlock(i); d2 = internal%haloBlock(i)
        status_d1 = status_d1 .or. status_d2  ! 逻辑或
    end do

    ! 完成非阻塞接收，执行同样的 OR 操作
    do i = 1, nProcSend
        call MPI_Waitany(...)
        do j = 1, commPattern%nsend(index)
            cellStatus = flowDoms(d1)%status(i1,j1,k1)
            donorStatus = sendBuf(jj)
            call setIsDonor(status, isDonor(cellStatus) .or. isDonor(donorStatus))
            call setIsWallDonor(status, isWallDonor(cellStatus) .or. isWallDonor(donorStatus))
        end do
    end do
end subroutine
```

**作用**: 当某个 owned 单元的 halo 副本被标记为 donor 时，将 donor 状态传播回 owned 单元。这对于保持跨 block 边界的 donor stencil 完整性至关重要。

### 5.3 exchangeFringes

将实际使用的 fringe（由 `fringePtr(1,:,:,:)` 指向）的 donor 信息传播到二级 halo：

**整数交换** (donorProc, donorBlock, dIndex):
- 发送方：提取 donor 信息打包发送
- 接收方：接收后在本地 fringe 列表中创建或更新对应的 fringe

**实数交换** (donorFrac):
- 发送方：提取 donorFrac 打包
- 接收方：接收后直接填入已创建的 fringe 条目

**关键设计**:
- 先交换整数信息以创建 fringe 条目，再交换实数信息填充权重
- 若发送方没有有效 fringe (`iFringe <= 0`)，接收方将 `fringePtr(1,:,:,:)` 置 0

## 6. 与求解器核心模块的接口

### 6.1 输入接口

求解器通过以下方式向 overset 模块提供输入：

| 输入 | 来源 | 说明 |
|------|------|------|
| `flowDoms%w` | 流场求解器 | 守恒变量（用于 donor 提取） |
| `flowDoms%x` | 网格模块 | 网格坐标（用于 ADT 构建和搜索） |
| `BCData` | 边界条件模块 | 壁面边界信息 |
| `cgnsDoms` | CGNS I/O | 原始网格拓扑和家族信息 |
| `nTimeIntervalsSpectral` | 时间谱模块 | 谱实例数 |

### 6.2 输出接口

Overset 模块向求解器提供以下输出：

| 输出 | 接收者 | 说明 |
|------|--------|------|
| `commPatternOverset` | 求解器/伴随 | 持久化的 overset 通信模式 |
| `internalOverset` | 求解器/伴随 | 本地 overset 插值信息 |
| `flowDoms%iblank` | 流场/力积分 | 单元空白状态 (-2=hole, 1=compute, -1=receiver) |
| `flowDoms%status` | 洞切割/标记 | 单元状态位掩码 |
| `zipperMeshes` | 力积分模块 | 拉链表面网格用于重叠区域力积分 |

### 6.3 调用时机

**初始化阶段**:
1. 网格读入后，调用 `determineClusters()` 识别连通网格组
2. 在首次流场迭代前，调用 `oversetComm()` 构建完整连接关系

**运行时**:
1. 每个时间步/伪时间步开始前，调用 `wOverset()` 更新 overset halo
2. 若启用时间谱，为每个 `sps` 实例独立调用

**网格变形时**:
1. 调用 `updateOversetConnectivity()` 更新插值分数
2. 可选地完全重新调用 `oversetComm()` 重建连接

**伴随求解时**:
1. 前向求解阶段：与流场求解相同
2. 反向求解阶段：调用 `wOverset_b()` 传播敏感性

## 7. 通信性能特征

### 7.1 通信量分析

假设：
- `N` 个 block，分布在 `P` 个进程上
- 平均每 block `nx*ny*nz` 个单元
- 重叠区域约占总网格的 10%

**初始化阶段**:
- 边界框交换: `O(N * P)` 个实数
- 重叠矩阵: `O(N^2)` 个整数（稀疏存储）
- oBlock 交换: 每个 ADT 约 `il*jl*kl * (8 + 3*8 + 6)` 个实数/整数
- oFringe 交换: 每个 block 约 `nx*ny*nz * (3 + 3)` 个实数

**运行时每次交换**:
- 前向 wOverset: 每个 receiver 约 `nVar * 8` 个实数（8 个角点值）
- 反向 wOverset_b: 与正向通信量相同，但方向相反

### 7.2 优化策略

1. **稀疏化**: 通过包围盒预筛选，只交换实际可能重叠的 block 对
2. **打包**: 将 ADT 树序列化为连续缓冲区，减少通信次数
3. **非阻塞重叠**: 搜索计算与 MPI 通信重叠
4. **持久通信**: `commPatternOverset` 持久化，避免运行时重复计算通信拓扑
5. **负载均衡**: 将搜索任务均匀分配到各进程

## 8. 错误处理与调试

### 8.1 Orphan 检测

`checkOverset` 在每次连接构建后检查：
- 没有 donor 的 receiver 单元（orphan）
- 没有有效插值 stencil 的单元
- 若发现 orphan，设置 `fail` 标志并打印警告

### 8.2 调试输出

通过 `debugZipper`, `writePartitionedMesh`, `writeDualMesh` 等例程可输出：
- 分区后的网格坐标
- 对偶网格和体积数据
- Zipper 三角化的中间结果
- 每个单元的 iblank 和状态可视化

### 8.3 连接关系更新失败

`updateOversetConnectivity` 中若牛顿搜索导致 `frac` 超出 `[0,1]`：
- 报错："Invalid overset connectivity update"
- 建议用户改用 `oversetUpdateMode='frozen'` 或 `'full'`
- `frozen`: 保持初始连接不变
- `full`: 完全重新构建连接
- `fast`: 使用牛顿更新（默认，仅适用于小变形）
