# ADflow GPU 功能覆盖与限制

**适用范围**　实数 FP64、可压缩定常直接求解、静止多块结构网格。本文以 `computeBackend="p1"` 的常驻迭代为主。支持状态取决于 Python、Fortran、CUDA 三层共同接受的配置。

**选型**　层流、SA 和 Menter SST 可用五级显式 RK。外部重叠插值要求 SA。若需要隐式主流推进，可在 SA 对接网格上使用实验性后向欧拉。当前没有 GPU 主流 Krylov 线性求解器。需要 ANK、NK 或伴随计算时请使用 CPU 后端。

| 标记 | 含义 |
|---|---|
| ✅ 支持 | 该路径已实现，须满足本页的组合条件 |
| ⚠️ 受限 | 只覆盖列出的特定模式或部分阶段 |
| ❌ 未支持 | 当前常驻迭代未实现或明确拒绝 |
| ❓ 未验证 | 有相关实现，但缺少对应组合的运行证据 |

[物理模型](#physics) · [离散与通量](#space) · [推进方法](#time) · [线性求解器与预条件](#linear) · [边界](#bc) · [网格与重叠插值](#mesh) · [多卡](#parallel) · [主机与设备分工](#resident) · [配置](#config)

<a id="physics"></a>
## 1. 物理模型与可用组合

| 模型 | 匹配对接网格 RK | 外部重叠网格 RK | 对接网格后向欧拉 | 限制 |
|---|---|---|---|---|
| 可压缩 Euler | ❌ | ❌ | ❌ | 单进程 `cuda` 后端有部分计算核 |
| 层流 Navier–Stokes | ✅ | ❌ | ❌ | 五个主流守恒量 |
| RANS · Spalart–Allmaras | ✅ | ⚠️ | ⚠️ | 单个湍流输运量，重叠网格要求静态外部连接 |
| RANS · Menter SST | ✅ | ❌ | ❌ | k 与 ω 联立线扫描，包含壁面 ω 和跨块 F1 交换 |
| 其他湍流模型、转捩、LES、DES | ❌ | ❌ | ❌ | 未接入常驻路径 |
| 不可压缩流、多组分、反应流 | ❌ | ❌ | ❌ | 未接入常驻路径 |

### 物性和湍流选项

| 功能 | 状态 | 实现范围 |
|---|---|---|
| 气体与黏度 | ✅ | 定比热，常数 γ，Sutherland 分子黏度 |
| SA 生产项 | ✅ | `vorticity`、`strain`，可传入 ft2 和近似形式开关 |
| SST 混合函数与源项 | ✅ | F1、F2、交叉扩散、生产项限制及壁面处理 |
| SST 应变率生产项 | ❓ | 已接入选择开关，常规回归采用涡量形式 |
| 壁面函数、QCR、SA 旋转修正 | ❌ | 要求解析近壁区，关闭上述选项 |
| 复数、复步长、GPU 伴随 | ❌ | 仅实数双精度直接求解 |

依据见 [Python 选项检查](../../adflow/pyADflow.py)、[常驻初始化](../gpu/resident_setup.inc)、[SA 参数](../gpu/sa_setup.inc) 和 [SST 实现](../gpu/p1_sst_private.cuh)。

<a id="space"></a>
## 2. 空间离散、梯度与数值通量

| 项目 | 状态 | 说明 |
|---|---|---|
| 结构网格有限体积、中心对流通量 | ✅ | 单元中心存储，多块合批，按三个结构方向累积面通量 |
| 标量 JST 人工耗散 | ✅ | 基于 `p/ρ^γ` 的熵传感器、二阶和四阶耗散，使用 RK 分阶段系数 |
| 矩阵耗散、迎风主流通量、Roe | ❌ | 主流仅接受 `central plus scalar dissipation` |
| 主流 MUSCL、Van Albada、minmod | ❌ | 当前中心格式不走迎风重构和限制器分支 |
| 黏性梯度、应力与热通量 | ✅ | 按网格几何计算速度及热力学变量梯度，装配面黏性通量和壁面应力 |
| 可切换的最小二乘梯度 | ❌ | 常驻核使用固定的结构网格梯度算法 |
| SA、SST 输运对流 | ⚠️ | 各自实现一阶迎风和二阶修正，由 `turbulenceOrder` 选择，独立于主流格式 |
| 低马赫数预处理、耗散延续、集中耗散 | ❌ | 初始化要求无低速预条件、无耗散延续、无集中耗散 |
| 残差平均 | ❌ | 要求 `resAveraging="never"` |

依据见 [通量配置](../gpu/flux_setup.inc)、[对流与耗散](../gpu/inviscid.cu)、[黏性梯度与通量](../gpu/viscous.cu) 和 [批处理接口](../gpu/flux_batch.cu)。

<a id="time"></a>
## 3. 时间推进与收敛控制

| 方法 | 状态 | 适用条件 |
|---|---|---|
| 显式五级 Runge–Kutta | ✅ | 定常局部伪时间步，默认 `P1_METHOD=rk`，每个外迭代更新一次湍流 |
| 后向欧拉 BE | ⚠️ | `P1_METHOD=be`，限定 SA、匹配对接网格。主流五个方程做阻尼不动点迭代，成功后推进一次 SA |
| 多重网格、其他 RK 级数、主流 DADI | ❌ | 仅支持 `MGCycle="sg"`，初始化要求五级 RK 配置 |
| 物理非定常、双时间推进、时间谱 | ❌ | 要求 `equationMode="steady"` |
| 收敛监控 | ✅ | 归约残差、压力与黏性力及力矩，设备判断停止条件，主机读取状态 |
| 每步写解、墙钟限时退出、作动器源项 | ❌ | 专用循环只支持结束后导出求解状态 |

**BE 的收敛判据**　冻结局部步长，对主流缺陷 `U − U_old + CFL × dtl × R(U)` 做阻尼修正。默认初始阻尼 0.5、相对容差 10⁻⁶、最多 40 次内迭代，密度或压力不满足正性时最多回溯 8 次。拒步会恢复主流旧状态并报告失败。内迭代容差和外层稳态收敛判据分别判断。

依据见 [迭代入口](../solver/solvers.F90)、[显式推进](../gpu/resident.cu)、[隐式推进](../gpu/p1_implicit.inc) 和 [残差监控](../gpu/p0_monitor.inc)。

<a id="linear"></a>
## 4. 线性求解器与预条件

| 系统或方法 | GPU 状态 | 具体能力 |
|---|---|---|
| 主流显式 RK | 无需线性系统 | 每级直接更新守恒量 |
| 主流 BE | ⚠️ | 采用非线性不动点迭代，不组装全局雅可比矩阵 |
| SA · DDADI | ✅ | 三个方向按 J、I、K 顺序扫线，每条线解标量三对角系统，线间并行 |
| SST · DDADI | ✅ | 按 J、I、K 扫线，k、ω 使用 2×2 块消元和回代 |
| 重叠网格循环依赖 · Jacobi | ⚠️ | 限于加权插值的循环组，采用双缓冲。不能选作主流线性求解器 |
| GMRES、FGMRES、BiCGStab、CG | ❌ | 常驻主流没有 Krylov 迭代接口 |
| ILU、加性 Schwarz、AMG、LU-SGS | ❌ | 常驻主流没有这些预条件器或平滑器 |
| PETSc KSP、GPU 稀疏直接法 | ❌ | 初始化可涉及 CPU 稀疏结构，常驻迭代未调用 GPU KSP 或直接法 |
| ANK、NK | ❌ | 两者是非线性求解框架，GPU 后端要求关闭 |

依据见 [SA 线扫描](../gpu/sa.cu)、[SST 块线扫描](../gpu/p1_sst_private.cuh)、[隐式缺陷迭代](../gpu/p1_implicit.inc) 与 [插值约束](../../adflow/weighted.py)。

<a id="bc"></a>
## 5. 物理边界与块间接口

| 边界或接口 | 常驻状态 | 约束 |
|---|---|---|
| 绝热无滑移壁面 | ✅ | `NSWallAdiabatic`，层流、SA 和 SST，SST 使用近壁距离与黏度设置 ω |
| 对称面 | ✅ | `Symm`，根据边界法向处理速度 |
| 远场 | ✅ | `FarField`，使用来流状态 |
| 外推 | ✅ | `Extrap` |
| 一对一匹配面 | ✅ | `B2BMatch`，通过 Halo 交换传值 |
| 重叠外边界 | ⚠️ | SA 静态外部插值，要求没有孤立单元 |
| 等温壁面 | ❌ | 部分黏性和 SA 代码识别该类型，常驻主流边界入口未接受 |
| Euler 滑移壁 | ❌ | 仅无黏分支允许定压外推，常驻初始化要求黏性流 |
| 总压总温入口、给定静压出口、滑移接口 | ❌ | 未纳入常驻主流边界类型 |
| 平移或旋转周期面 | ❓ | 匹配面通信不能证明周期变换和矢量旋转已完整覆盖 |

依据见 [边界注册](../gpu/bc_setup.inc)、[主流边界核](../gpu/boundary.cu) 和 [SST 边界注册](../gpu/resident_setup.inc)。

<a id="mesh"></a>
## 6. 网格与外部插值

| 功能 | 状态 | 数据约束 |
|---|---|---|
| 静止多块三维结构网格 | ✅ | 每个方向至少有一层物理单元，支持展向单层 |
| 动网格、网格速度、滑动接口 | ❌ | 网格与通信映射在迭代期间固定 |
| HDF5 单供体 | ⚠️ | `mode=host_only`，每行一个单位权重的计算单元。单层输入可按展向逐层复制 |
| NPZ 加权插值 | ⚠️ | 使用 `externalDCIFile`，每行 1–32 个供体，FP64 有限权重，行和误差小于 10⁻¹¹。单卡或双卡主机暂存模式 |
| 受体依赖 | ⚠️ | 按依赖层更新，循环组只有在收缩性检查通过后才可执行 64 轮 Jacobi。初始化仍要求能找到计算单元宿主，禁止空洞供体 |
| 在线挖洞与重新选供体、动态更新插值 | ❌ | 重叠网格要求预先给定外部连接，采用 `frozen` |
| CPU 两级 HDF5、自动 zipper 积分 | ❌ | 本分支接受单供体 HDF5 或展开的 NPZ，外部 DCI 要求关闭 zipper |

NPZ 中的物理编号从零开始，按原始块排列，i 方向变化最快。初始化时在主机完成分类核对、MPI 归属映射和供体去重，求解开始时登记算子。之后各次交换读取当前场值。通过静态算子检查只能说明插值关系满足约束，不能据此推断任意重叠网格上的流场收敛性。

依据见 [分区与输入检查](../../adflow/external_dci.py)、[CSR 校验与登记](../../adflow/weighted.py) 和 [设备插值](../gpu/weighted.inc)。

<a id="parallel"></a>
## 7. 多 GPU 与通信

| 方式 | 状态 | 生效条件 |
|---|---|---|
| 单进程单卡 | ✅ | 一个 MPI 进程绑定一个 CUDA 设备 |
| 单节点双进程双卡 | ✅ | 每进程一张不同的卡，设备序号由 `P0_DEVICE` 指定 |
| 主机暂存 `P0_TRANSPORT=staged` | ✅ | GPU 打包和解包，锁页主机缓冲区承接跨进程 MPI 数据 |
| CUDA IPC `P0_TRANSPORT=ipc` | ⚠️ | 双卡要求设备互访、正确的可见设备映射及 IPC 支持。底层未设置传输变量时选择此路径。设备不支持时需显式选 staged |
| 通信与计算重叠 | ⚠️ | 仅双进程 staged、匹配网格、显式 RK 第 1–4 级。要求有双向远程交换，同时存在独立块和接口块 |
| 超过两个 MPI 进程、单进程管理多卡、跨节点 | ❌ | 超出当前常驻传输实现的范围 |
| CUDA-aware MPI、NCCL 集合通信 | ❌ | 当前提供主机暂存和 CUDA IPC 两种实现 |

`P1_OVERLAP=1` 允许在满足条件时重叠，`0` 强制关闭。独立块先计算通量，接口块等待 Halo 到达。最后一级、湍流扫线、重叠网格和 BE 不使用该重叠窗口。检查实际生成的 `p1_overlap.<rank>.csv`，不能仅凭开关判断重叠已生效。

依据见 [设备选择](../gpu/runtime.cu)、[传输和归约](../gpu/p0_transport.inc)、[重叠条件](../gpu/p1_overlap.inc) 与 [分块调度](../gpu/p1_partition.inc)。

<a id="resident"></a>
## 8. 主机与设备分工

| 阶段 | GPU | CPU |
|---|---|---|
| 初始化 | 分配状态和工作数组，接收几何及初值 | 读网格、分区、准备壁距、边界及通信表，设置初值或重启 |
| 主流迭代 | 局部步长、边界、通量、耗散、黏性项、残差组装和更新 | 调度内核和 MPI 调用 |
| 湍流 | 涡黏度、源项、输运、线扫描与边界 | 传入模型参数，参与通信调度 |
| 数据交换 | 打包、解包、插值、接口依赖处理 | staged 模式承担通信缓冲中转，IPC 模式仍有进程同步 |
| 收敛与统计 | 局部残差、壁面力与力矩、停止条件 | 读取状态标志，BE 内循环还需读回接受或拒步标志 |
| 输出 | 在求解结束时回传状态与监控记录 | Python 接口、最终函数计算、日志和文件输出 |

**常驻范围**　主流和湍流状态在迭代期间保留于设备。双卡 staged 仍有 Halo 和归约缓冲的主机传输，主机也会读取控制量。该模式不能按零主机传输估算带宽。

依据见 [壁面积分](../gpu/p0_wall.cuh)、[设备监控](../gpu/p0_monitor.inc) 和 [求解器入口](../solver/solvers.F90)。

<a id="config"></a>
## 9. 后端选择与配置检查

| `computeBackend` | 用途 |
|---|---|
| `cpu` | 默认 CPU 数值路径。链接了 CUDA 库的构建仍需能加载该动态库 |
| `cuda` | 单进程分阶段加速，可选 Euler 或 RANS-SA。主机参与各阶段，适合逐项比较 |
| `p1` | 本文列出的常驻求解路径，支持一至两个 MPI 进程 |

以下是 SA 对接网格的求解选项片段。网格文件、迭代步数、来流、参考量和输出目录由调用程序提供。

```python
options = {
    "computeBackend": "p1",
    "equationMode": "steady",
    "equationType": "RANS",
    "turbulenceModel": "SA",
    "turbulenceProduction": "vorticity",
    "nSubiterTurb": 1,
    "MGCycle": "sg",
    "smoother": "Runge-Kutta",
    "discretization": "central plus scalar dissipation",
    "resAveraging": "never",
    "oversetUpdateMode": "frozen",
    "useZipperMesh": False,
    "useBlockettes": False,
    "useANKSolver": False,
    "useNKSolver": False,
    "useDissContinuation": False,
    "lowSpeedPreconditioner": False,
    "useGridMotion": False,
    "useQCR": False,
    "useWallFunctions": False,
    "useRotationSA": False,
}
```

采用 SST 时将 `turbulenceModel` 改为 `"Menter SST"`，采用层流时设置 `equationType="laminar NS"`。静态外部插值需要保持 SA，并指定 `externalDCIFile`。BE 由环境变量选择，Python 的 `smoother` 仍须设置为 `"Runge-Kutta"`。开始迭代前还需通过 Fortran 的网格、边界和物性检查。

## 10. 验证范围

- **数值回归**　可逐步比较残差、升阻力、力矩和湍流量，并对齐分区和初始场后比较物理单元状态。短程回归不能代替稳态收敛验证。
- **插值**　[纯 CPU 格式测试](../../tests/unit_tests/test_weighted_dci.py) 覆盖依赖顺序、空洞引用、权重和循环约束。设备上的算子还应分别检查常量与非均匀场。
- **并行**　分别检查单卡、双卡以及重叠开关的数值一致性。区分初始化、迭代、结果回传和文件输出耗时。硬件、网格、回归数据及性能报告由算例库单独管理。
