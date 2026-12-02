# Transport3.1 方板协同搬运（MATLAB R2023b）

本目录以带批注的 Transport3_test 为底稿。新增 Robotics System Toolbox 负责单臂运动学与动力学。第三版双臂 MPC 继续用 Optimization Toolbox 的 `quadprog` 求解；此工程无需调用 Model Predictive Control Toolbox。

在本目录的 MATLAB 命令窗口执行

```matlab
verify_transport31                          % 与附带的带批注原函数逐项比较
report = run_planar_transport;              % 默认运行 62 s 并绘图
```

四个单臂函数位于 `+dualarm`。先读 `loadArm` 了解世界坐标系与夹指开度，再读 `armGeometry` 对照末端位姿、雅可比、惯量和重力。`armEvaluate` 供全阶仿真使用，`armBias` 为预测模型提供零关节加速度时的动力学和末端偏置。二者都采用第三版的符号及坐标顺序。

`original_notes` 保存这四个文件的完整原文，扩展名为 `.m.txt`，可在 MATLAB 编辑器中打开。针对旧推导的行末批注仍与原公式排在一起。其余原有 MATLAB 文件及模型数据逐字保留。运行结果由本版本重新生成。

## Transport3 正方形薄板平面协同搬运

固定基座双机械臂力矩 MPC，MATLAB R2023b + Optimization Toolbox。解压后进入包含 run_planar_transport.m、+dualarm 和 model_data 的目录。主入口为 run_planar_transport，原入口 run_closed_loop_30cm 也转到本实验。

## MATLAB 场景

两台 EC66 直接固定在地面，安装点分别为 (−0.50, 0, 0) m、(+0.50, 0, 0) m，保留原基座朝向。方板尺寸 0.30 × 0.30 × 0.01 m，默认质量沿用原负载 0.15 kg，按均匀长方体计算质心惯量。可用 `run_planar_transport('plateMass',质量)` 指定实测质量（kg）。方板质心初始在 (0, 0, 0.40) m，水平放置，面内转角 45°。

板自身坐标系中的左、右夹点依次为 (−0.15, 0, 0) m、(+0.15, 0, 0) m。两夹爪沿板边法向相向，沿板厚方向闭合。理想夹点 TCP 取掌部局部 +z 方向 0.110 m；指位移按两安装原点之间的理想间距设置。刚性抓取由固定变换施加，未模拟指垫形状、摩擦或接触过程。两侧真实指垫尺寸和 TCP 需在后续 Gazebo 场景中标定。初始关节角、掌部到夹点的偏移和两端 FK 校验均见 +dualarm/squarePlateSetup.m。

此版本仅用于 MATLAB。后续 ROS 2 对接使用单独工作空间或目录；原 ROS 2 工程可作为控制器及消息接口参考。

## 参考轨迹与运行

在 MATLAB 命令窗口运行：

~~~matlab
% 默认：对齐当前抓持点的平面曲线，60 s 运动 + 2 s 保持
report = run_planar_transport;

% 如需对照未经平移、按世界坐标和物理时间给出的原始指令
reportWorld = run_planar_transport('referenceMode','world');
~~~

可选 world 模式严格使用 x=0.1*sin(t)+0.2*t、y=cos(0.3*t)、z=z0，包括 MPC 预测窗内各节点的参考位置及其解析速度。z0 和参考姿态取自初始板位姿。初始板质心为 (0, 0, 0.40) m，故原式起点已有 1000 mm 的位置误差。起点的 x 参考速度为 0.30 m/s，原 MPC 的各轴上限是 0.05 m/s，x 参考坐标随时间持续增长。这组设置用于观察有约束系统追踪不可达目标时的表现。它没有可行的全程关节参考，关节参考偏差记为 NaN。按原式运行时不设终点静止条件。

默认 anchored 模式沿同一曲线的有限区段运动。取 s=clip(t/60,0,1)，u=10s³−15s⁴+6s⁵。世界坐标为 x=x0+0.1*sin(u)+0.2*u、y=y0+cos(0.3*u)−1、z=z0。起止速度为零，终点相对于抓持起点移动约 (+284.15,−44.66,0) mm。采用 61 点双臂逆运动学与 PCHIP 检查连续关节路径。原第二版 QP 的对照入口也可配合此模式运行：

~~~matlab
baseline = run_planar_transport('controller','v2','referenceMode','anchored','makePlots',false);
~~~

两步冒烟测试与完整实验使用不同的输出目录：

~~~matlab
s = run_planar_transport('referenceMode','anchored','simDuration',0.10, ...
    'makePlots',false,'outputDir',fullfile(pwd,'smoke'));
assert(s.completed,'%s',s.stopReason)
report = run_planar_transport('referenceMode','anchored');
~~~

## 结果

默认存入 results/planar_world/v3 或 results/planar_anchored/v3。CSV 包含实际与参考的三个世界坐标、三向误差及姿态误差。planar_tracking.mat 保存完整状态、控制与诊断。report.completed 表示仿真跑完请求的时长，report.accepted 表示达到跟踪与力矩验收条件。若 MPC 不可行，保存最后有效时刻与 stopReason。report.peakHeightDrift_mm 是相对于实际初始高度的最大漂移，report.finalError_mm 是终点的三维误差。求解和控制耗时只记日志。

1. 01_xyz_tracking_errors：x、y、z 三方向实际减参考误差，单位 mm。
2. 02_3d_trajectory：世界坐标下板质心的参考与实际轨迹，三个轴等比例，标出初始质心。
3. 03_torque_and_attitude：左右臂峰值力矩使用率及板姿态误差角。

每图分别导出 PNG 和可编辑的 FIG。闭环对象、关节力矩输入、跟踪与力矩幅值代价以及速度和力矩硬约束沿用第三版。
