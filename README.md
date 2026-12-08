# 储能设备热扩散试验复核

热工试验人员可以离线回放储能设备平面截面在充能、稳态负载和卸载冷却期间的温度分布。每个阶段结束后可查看热点、局部超温和各条热量路径，保存运行断点，也可以用同一份计划继续已完成部分。示例使用合成材料与工况，供台架软件验证。

## 构建与运行

需要 Linux 上的 Clang 14、CMake、Make 和 C++17 标准库。ASan 构建需要 Clang 14 AddressSanitizer 运行库。

```sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
mkdir -p run-output
build/thermal-replay fixtures/rack.plan --output run-output/ramp --stop-after ramp
build/thermal-replay fixtures/rack.plan --output run-output/full --resume run-output/ramp/checkpoint.txt
```

`--stop-after` 接受阶段名，并在该阶段结束后保存结果。恢复时要使用与断点对应的原计划文件。输出目录必须是新目录，父目录必须存在。多个进程写同一目录会争用同一个暂存位置，先持有者负责发布，后到者会报错。进程被强制终止后，若留下同名 `.pending` 目录，确认没有进程再写入后可清理该暂存目录或另选输出位置。同一套二进制、输入和执行环境下，逐阶段恢复与完整运行生成相同的结果。校验和用于发现截断和意外损坏。

## 计划格式

计划为本地纯文本，记录按空白分词，`#` 起为注释。几何声明在第一个阶段之前。名称区分大小写，可用 ASCII 字母、数字、点、下划线与连字符，最多 48 字符。绝对温度用 K。下表中的起止坐标为左闭右开区间，索引从 0 开始。

| 记录 | 字段（按顺序） |
|---|---|
| `thermal-plan` | 版本号 1 |
| `mesh` | x、y 方向单元数，宽、高、厚度（m） |
| `step` | 每个阶段内的步长（整数 ms） |
| `zone` | 名称，x 起止、y 起止，两个方向的导热率（W/m/K），体积热容（J/m³/K），初始温度及超温阈值（K） |
| `patch` | 名称，面向 `west`、`east`、`south` 或 `north`，面段起止索引 |
| `seam` | 材料对形式：名称，相邻材料 A、B，沿共享边的起止索引，单位面积接触热阻 R″（m²K/W，≥0） |
| `seam` | 显式面形式：名称，法向轴 `x` 或 `y`，内部网格线 `line`，沿面起止索引，小坐标侧材料、大坐标侧材料，R″ |
| `phase` | 名称，持续时间（整数 ms） |
| `power` | 分区名，体积发热率（W/m³） |
| `edge` | 面段名，边界类型及参数 |
| `end` | 结束当前阶段 |

矩形材料区必须无重叠地覆盖全网格。边界面段须覆盖四边，东西边按 y 索引，南北边按 x 索引。角单元有两个不同的外露面。每个阶段必须给每个分区和面段各分配一次条件。边界支持 `insulated`、`temperature K`、`flux W/m²` 和 `convection K W/m²/K`，正热流进入试件。阶段结束处可能产生短步，下一阶段从这个时点启用新的输入。计划最多 262,144 个单元、7 天及十亿单元步，分区、面段、阶段与接缝各最多 256 个。输入校验或求解失败时命令退出并保留已有输出。

`seam` 描述电芯与外壳等材料之间的物理装配接缝，只作用于声明覆盖的内部面。材料对形式按两个矩形分区的公共边自动确定轴、网格线与位置：竖直公共边（法向 x）的起止索引是 y 单元索引，水平公共边（法向 y）是 x 单元索引，范围必须落在两分区公共边的重叠区间内；显式形式直接给出内部网格线 `line`（x 轴时为列分界线，取 1..nx-1；y 轴时取 1..ny-1）和沿面范围。两种形式都按记录中的材料顺序定义报表正方向 `A->B`：若 A 位于坐标较小一侧则沿坐标轴正向，否则自动取反，因此同一对材料可以用任意顺序声明多条接缝。接缝面的串联热阻在相邻半单元热阻之间加入 `R″/面积`，即该接触面电导为 `面积 / (半单元1/k1 + R″ + 半单元2/k2)`；未标记的内部面以及 `R″=0` 的接缝与原有两材料串联计算完全一致（`R″=0` 的接缝仍保留独立凭证）。同一条内部面不得被两条接缝重叠声明；范围越界、网格线落在外边界、找不到两侧对应材料的内部面、材料名未知或 R″ 为负都会在求解前被拒绝。

## 结果解释

- `summary.csv` 记录每阶段每材料区的相对 273.15 K 热库存、发热量、边界净入热、来自相邻区的净入热及平衡残差。全域统计时，分区交换项应相消。热点包含起始和每步步末样本，同温时取最早时点及行优先排列的第一个单元。
- `first_over_ms` 是阶段内温度严格高于阈值的首个样本时刻，空值表示没有超温样本。`cell_s_over` 把每步步末超温单元数乘以该步时长后求和。
- `patches.csv` 按阶段和物理面段拆解热流。材料区净边界热等于所属外露面上的累计能量，总边界热与面段汇总一致。
- `seams.csv` 按阶段和接缝给出沿声明方向 `material_a->material_b` 的实际累计交换 `exchange_a_to_b_J`（正为 A 流向 B，负为反向），并附两侧凭证 `into_material_a_J = -exchange` 与 `into_material_b_J = exchange`；每行还记录轴、网格线、范围、材料对和 R″。同一对材料的多条接缝各占一行，因此两条接缝一正一负、在分区总账中近似抵消时仍可分别复核。接缝流量是对应内部面串联通量的逐时步积分，与 `summary.csv` 中分区 `exchange_in_J` 的接缝部分同源：接缝两侧凭证等量反号，所有接缝与未标记界面的跨区交换合计为零，并与材料区库存变化、发热和外露面热流满足同一逐时步平衡。`checkpoint.txt` 保存每个已完成阶段的接缝凭证，恢复后续算后历史 `seams.csv` 行仍可回查，且逐阶段恢复与完整运行生成相同的 `seams.csv` 和校验和。
- `field.csv` 包含末时刻的单元中心位置和温度。`checkpoint.txt` 同时保存末场和已完成阶段的台账。

求解器采用守恒的面通量、相邻半单元串联热阻，以及后向欧拉推进。在同一个离散时步上核对计算出的库存增量与发热、散热和区域交换。粒度应由空间和时间收敛试验确定，避免用粗步长解读短热脉冲。

## 参考解与内存验收

CTest 包含解析衰减、稳态制造解、混合边界、非均匀界面、接缝合约与中断恢复。接缝验证（`seam-tests`，CTest 名 `seam-contract`）用独立的稠密后向欧拉网络参考核对 2×2 合成截面上两段不同接触热阻（含一段反向梯度、两接缝异号）的温度与分段能量；用三段串联材料、两条不同 R″ 接缝的一维解析网络在 8/16/32 列加密下比较单元温度与接缝能量（误差约机器精度），并验证边界梯度反向时接缝符号翻转且数值反对称；另验证 `R″=0` 接缝与删除接缝的原行为逐位一致、接缝报表与断点在续算后逐字节一致。`seam-cli` 用 `fixtures/seams.plan`（同一材料对的 `seam_fit` 与 `seam_gasket` 两段、含梯度反向阶段）核对完整运行与 `--stop-after warm` 加恢复的全部产物哈希一致、`seams.csv` 的方向符号以及重叠/找不到内部面计划被拒绝。用 ASan 单独编译并运行同一套测试，然后在最大支持网格分别回放普通构建和 ASan 构建。普通构建通过进程的 Linux `VmHWM` 读取峰值常驻内存，上限定为这个夹具下的 96 MiB（当前实现约 46 MiB）。

```sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
mkdir -p run-output
build/thermal-replay fixtures/seams.plan --output run-output/seams
cat run-output/seams/seams.csv
```

```sh
cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build build-asan --parallel 4
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ctest --test-dir build-asan --output-on-failure -V
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 cmake \
  -DRELEASE="$PWD/build/thermal-replay" -DSANITIZED="$PWD/build-asan/thermal-replay" \
  -DCASE="$PWD/fixtures/memory.plan" -DOUTPUT_ROOT="$PWD/run-output/memory" \
  -P tools/acceptance.cmake
```
