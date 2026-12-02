function report=run_planar_transport(varargin)
%% 运行参数与采样周期
root=fileparts(mfilename('fullpath'));  % 按本文件的位置定位 model_data 和默认结果目录
p=inputParser;
addParameter(p,'simDuration',62,@(x)validateattributesLogical(x));
addParameter(p,'referenceMode','anchored',@(s)any(strcmp(s,{'world','anchored'})));  % anchored 从当前抓持点出发；world 按原世界坐标公式取值
addParameter(p,'plateMass',0.15,@(x)isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>0);
addParameter(p,'controller','v3',@(s)any(strcmp(s,{'v3','v2'})));
addParameter(p,'makePlots',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'outputDir',fullfile(root,'results'),@(x)ischar(x)||isStringScalar(x));
addParameter(p,'verbose',true,@(x)islogical(x)&&isscalar(x));
parse(p,varargin{:}); opt=p.Results;
out=fullfile(opt.outputDir,['planar_' char(opt.referenceMode)],char(opt.controller));
if ~isfolder(out),mkdir(out);end
c.dt=.05; c.N=10;  % 0.05 s 更新一次；10 个预测步覆盖 0.50 s
steps=round(opt.simDuration/c.dt);
if steps<1 || abs(steps*c.dt-opt.simDuration)>1e-8
    error('V3:Duration','simDuration must be a positive multiple of 0.05 s.');
end
%% 落地基座、正方形板及两端固定夹持
urdf=fullfile(root,'model_data','dualarm_effort.urdf');
% 理想夹点模型：两指安装原点的半间距为 26.5 mm，闭合至 5 mm 半厚。
fingerTravel=.0265-.01/2;
c.arms={dualarm.loadArm(urdf,'left',[1 1]*fingerTravel),...
        dualarm.loadArm(urdf,'right',[1 1]*fingerTravel)};
[c.payload,rod0,q0,c.grasp,c.tipToRod]=dualarm.squarePlateSetup(c.arms,opt.plateMass);
% rod0、tipToRod 是第三版沿用的内部字段，当前代表方板位姿及掌部到板的变换。
c.iq=[1:6,13:18]; c.iv=[7:12,19:24];%角度放在一起，速度放在一起。在后面的X(c.iq)=q0中使用
%% 执行器限幅与 MPC 权重（式 23、26）
c.limits=[c.arms{1}.effort;c.arms{2}.effort];%最大关节力矩
c.lower=[c.arms{1}.lower;c.arms{2}.lower];%关节角约束，下界
c.upper=[c.arms{1}.upper;c.arms{2}.upper];%关节角约束，上界【数值要核实一下】
c.Q=1./repelem([.003;pi/180;.01;.02],3).^2;  %【能否用单位阵？】式（26）：保存 Q 的对角元素，依次归一化位置、姿态角、线速度、姿态角速度
c.R=.01./c.limits.^2;  % 式（26）：按各关节力矩上限归一化完整力矩 u。Q,R这里是在设置MPC的权重
c.qpOptions=optimoptions('quadprog','Algorithm','interior-point-convex',...
    'Display','off','ConstraintTolerance',1e-8,'MaxIterations',500);%二次规划求解器
%% 平面路径与初始静力平衡
path=struct('mode',char(opt.referenceMode),'rod0',rod0,'duration',60,'phaseEnd',1);  %这里是定义轨迹结构体path 平面曲线参数从 0 走到 1，运动段为 60 s
if strcmp(path.mode,'anchored')%上一行的rod0 是前面 squarePlateSetup.m 返回的物体初始位姿
    [path.spline,path.splineDerivative]=dualarm.planarJointReference(c.arms,q0,path);%【轨迹参数只用t？】在函数planarPose里
elseif strcmp(opt.controller,'v2')%不要
    error('Planar:Baseline','V2 requires a reachable joint reference; select referenceMode anchored.');
else%不要
    warning('Planar:Workspace',['Absolute path starts at y=1 m and vx=0.3 m/s. ',...
        'The original initial pose and actuator/speed limits are active.']);
end
X=zeros(24,1); X(c.iq)=q0; rod=rod0; twist=zeros(6,1);  % 初始关节速度和板速度均为零。初始化
[F,b,~,previous]=dualarm.jointDynamics(c,X);  % 取等分负载的静态平衡力矩作为上一拍输入
full=dualarm.localModel(c.arms,q0,zeros(12,1),rod,twist,c.grasp,c.payload);
if max(abs([F*previous+b;full.F*previous+full.g]))>1e-7 || any(abs(previous)>c.limits)  % 分别检查预测器和全阶对象的静态加速度，同时核验力矩限幅
    error('V3:Equilibrium','Initial equal-share torque is not a feasible equilibrium.');
end
Ubar=repmat(previous,1,c.N);
%% 生成物体与关节参考序列
refCount=steps+c.N+1;  % 在仿真终点后额外取参考值，供最后一个预测窗口使用
referenceQ=nan(12,refCount); referenceDQ=referenceQ;
references=zeros(12,refCount); referenceT=zeros(4,4,refCount);
referenceTwist=zeros(6,refCount);
for n=1:refCount
    [Td,vd,phase]=dualarm.planarPose(path,(n-1)*c.dt);
    if isfield(path,'spline')  % 有可达的关节参考样条时才计算 q_ref、dq_ref
        referenceQ(:,n)=ppval(path.spline,phase);
        phaseRate=vd(1)/(0.1*cos(phase)+0.2);  % 由 x 方向参考速度反求参数变化率 dphase/dt
        referenceDQ(:,n)=ppval(path.splineDerivative,phase)*phaseRate;  % 链式法则：dq_ref/dt=(dq_ref/dphase)·(dphase/dt)
    end
    referenceT(:,:,n)=Td;
    referenceTwist(:,n)=vd;
    references(:,n)=dualarm.poseOutput(Td,vd,rod0(1:3,1:3));  % 式（20）：得到 12 维期望物体输出，给第三版 QP 求跟踪误差
end
%% 预分配状态和控制日志
stateHistory=zeros(24,steps+1); stateHistory(:,1)=X;
rodHistory=zeros(4,4,steps+1); rodHistory(:,:,1)=rod;
twistHistory=zeros(6,steps+1);
command.torque=zeros(steps,12); command.utilization=zeros(steps,2);
names={'torqueStep','cycleTime','solveTime','constraintViolation','accelerationMismatch'};
for i=1:numel(names),command.(names{i})=zeros(steps,1);end
command.predictionClosure=nan(steps,4); command.preClosure=zeros(steps,4);
command.postClosure=zeros(steps,4); command.projectionCorrection=zeros(steps,2);
command.internal=zeros(steps,12); command.oneStepError=nan(steps,2);
last=0; failedAt=NaN; stopReason='';
%% 闭环控制：预测、首步执行与对象反馈
for k=1:steps  % 每拍从当前状态预测，施加首步力矩，再用仿真对象反馈
    try
        controllerClock=tic;
        window=k:k+c.N;  % N 个控制阶段对应 N+1 个状态节点
        if strcmp(opt.controller,'v3')
            solved=dualarm.solveJointMPC(c,X,Ubar,previous,references(:,window),rod(1:3,1:3));
            u=solved.U(:,1);  % 实际施加的 u 是最优序列首列，含左、右臂各六个力矩
            Ubar=[solved.U(:,2:end),solved.U(:,end)];  % 余下力矩左移，并重复末列，作为下一拍名义输入
            elapsed=solved.solveTime; violation=solved.violation;
        else
            model=dualarm.localModel(c.arms,X(c.iq),X(c.iv),rod,twist,c.grasp,c.payload);  % 第二版对照采用 36 维局部状态，组装自己的状态参考
            v2refs=zeros(c.N+1,36);
            for j=1:c.N+1
                n=window(j); Td=referenceT(:,:,n);
                rotDiff=dualarm.rotLog(Td(1:3,1:3)*rod(1:3,1:3)');
                v2refs(j,:)=[referenceQ(:,n)-X(c.iq);Td(1:3,4)-rod(1:3,4);...
                    rotDiff;referenceDQ(:,n);referenceTwist(:,n)]';
            end
            solved=dualarm.solveMPC(model,X(c.iq),v2refs,previous,c.lower,c.upper,c.limits,c.N,c.dt);
            u=solved.torque; elapsed=solved.solveTime; violation=solved.residual;
        end
        cycleTime=toc(controllerClock);
        [F,b]=dualarm.jointDynamics(c,X);  % 独立计算式（16）的加速度映射，供本拍模型一致性检查
        [next,nextRod,nextTwist,checks]=dualarm.advanceFullPlant(c,X,rod,twist,u);  % 对象单独积分，把同一 u 变成下一拍关节状态和板运动
        if any(~isfinite([next;nextRod(:);nextTwist;u]))
            error('V3:Plant','Nonfinite plant state or control.');
        end
        if strcmp(opt.controller,'v3')
            gaps=zeros(4,c.N+1);
            for j=1:c.N+1
                gaps(:,j)=dualarm.closureMetric(c,solved.nodes(:,j));  % 在每个线性预测节点重新计算非线性闭链残差
            end
            command.predictionClosure(k,:)=max(gaps,[],2)';
            [~,predictedRod]=dualarm.jointOutput(c,solved.nodes(:,2),rod(1:3,1:3));
            command.oneStepError(k,:)=[norm(predictedRod(1:3,4)-nextRod(1:3,4)),...
                norm(dualarm.rotLog(predictedRod(1:3,1:3)*nextRod(1:3,1:3)'))];
        end
        command.accelerationMismatch(k)=norm(F*u+b-checks.acceleration,inf);  % 比较相同 X、u 下预测器与全阶对象的关节加速度
        command.torque(k,:)=u'; use=abs(u)./c.limits;
        command.utilization(k,:)=[max(use(1:6)),max(use(7:12))];
        command.torqueStep(k)=max(abs(u-previous));
        command.cycleTime(k)=cycleTime; command.solveTime(k)=elapsed;
        command.constraintViolation(k)=violation;
        command.preClosure(k,:)=checks.pre'; command.postClosure(k,:)=checks.post';
        command.projectionCorrection(k,:)=checks.correction';
        command.internal(k,:)=checks.internal';
        X=next; rod=nextRod; twist=nextTwist; previous=u;
        stateHistory(:,k+1)=X; rodHistory(:,:,k+1)=rod; twistHistory(:,k+1)=twist;
        last=k;
        if opt.verbose && (k==1 || mod(k,100)==0 || k==steps)
            fprintf('Step %d/%d, t %.2f s, xyz error %.3f mm, controller %.3f s\n',...
                k,steps,k*c.dt,1000*norm(rod(1:3,4)-references(1:3,k+1)),cycleTime);
        end
    catch exception
        failedAt=(k-1)*c.dt;
        stopReason=getReport(exception,'basic','hyperlinks','off');
        warning('V3:Stopped','Stopped at %.3f s: %s',failedAt,stopReason);
        break
    end
end
%% 计算轨迹误差并核验验收指标
valid=1:last+1; t=(valid'-1)*c.dt;  % 只保留成功推进的采样点，状态数组比力矩数组多一个初值
log=struct; log.time=t; log.X=stateHistory(:,valid)';
log.twist=twistHistory(:,valid)'; log.rod=rodHistory(:,:,valid);
log.xyz=reshape(rodHistory(1:3,4,valid),3,[])';
log.refXYZ=references(1:3,valid)'; log.xyzError=log.xyz-log.refXYZ;  % 图 1 的误差定义为实际减参考，此处单位为 m
log.attitudeDeg=zeros(last+1,1);
for n=valid
    log.attitudeDeg(n)=rad2deg(norm(dualarm.rotLog(rodHistory(1:3,1:3,n)*referenceT(1:3,1:3,n)')));
end
log.jointError=log.X(:,c.iq)-referenceQ(:,valid)';
fields=fieldnames(command);
for n=1:numel(fields)
    value=command.(fields{n}); log.(fields{n})=value(1:last,:);
end
report.controller=opt.controller; report.completed=(last==steps);
report.stopReason=stopReason; report.failedAt_s=failedAt; report.simulated_s=t(end);
report.referenceMode=path.mode;
report.plateMass_kg=c.payload.mass; report.plateSize_m=c.payload.size;
report.initialPlateXYZ_m=rod0(1:3,4).';
report.finalXYZ_m=log.xyz(end,:); report.finalReferenceXYZ_m=log.refXYZ(end,:);
report.finalError_mm=1000*norm(log.xyzError(end,:));
report.peakHeightDrift_mm=1000*max(abs(log.xyz(:,3)-rod0(3,4)));
report.initialOffset_mm=1000*norm(log.xyzError(1,:));
errorsMM=1000*vecnorm(log.xyzError,2,2);
report.peakXYZ_mm=max(errorsMM); report.rmsXYZ_mm=sqrt(mean(errorsMM.^2));
report.peakAngle_deg=max(log.attitudeDeg); report.peakJoint_rad=max(abs(log.jointError),[],'all');
report.integratedEffort=c.dt*sum((log.torque.^2)*c.R);  % 对 uᵀRu 按采样周期求和，与式（22）的力矩代价对应
report.peakTorqueRatio=max([0;log.utilization(:)]);
report.peakTorqueStep_Nm=max([0;log.torqueStep]);
report.peakQpViolation=max([0;log.constraintViolation]);
report.peakAccelerationMismatch=max([0;log.accelerationMismatch]);
report.accepted=report.completed && report.peakXYZ_mm<=3 && report.finalError_mm<=2 ...
    && report.peakAngle_deg<=1 && report.peakTorqueRatio<=1+1e-6 ...
    && report.peakTorqueStep_Nm<=.9+1e-6;  % 跟踪与力矩验收；completed 单独表示是否跑完请求时长
if strcmp(path.mode,'anchored')
    report.accepted=report.accepted && t(end)>=path.duration+2-1e-8 ...
        && report.peakJoint_rad<=.02 && max(abs(X(c.iv)))<=.01 && max(abs(twist))<=.005;
end
%% 保存数据与绘图
report.qpTiming=timingSummary(log.solveTime,c.dt);
report.controllerTiming=timingSummary(log.cycleTime,c.dt);
save(fullfile(out,'planar_tracking.mat'),'log','report','opt','q0','rod0','path','-v7');  % 完整状态、参考和诊断均来自本轮同一份闭环记录
tab=array2table([t,log.xyz,log.refXYZ,log.xyzError,log.attitudeDeg], ...
    'VariableNames',{'time_s','actual_x_m','actual_y_m','actual_z_m','ref_x_m', ...
    'ref_y_m','ref_z_m','ex_m','ey_m','ez_m','attitude_deg'});
writetable(tab,fullfile(out,'tracking.csv'));
if opt.makePlots && last>0, plot_transport3(log,out); end
if opt.verbose,disp(report);end
end

%% 局部函数：验证仿真时长参数
function ok=validateattributesLogical(x)
ok=isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>0;
end

%% 局部函数：统计求解和控制周期耗时
function stats=timingSummary(samples,dt)
if isempty(samples)
    values=nan(1,5);
else
    sorted=sort(samples);
    values=[samples(1),median(samples),sorted(ceil(.95*numel(samples))),...
        max(samples),mean(samples>dt)];
end
stats=struct('first_ms',1000*values(1),'median_ms',1000*values(2),...
    'p95_ms',1000*values(3),'max_ms',1000*values(4),'overPeriodFraction',values(5));
end
