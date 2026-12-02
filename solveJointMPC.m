function result=solveJointMPC(c,X,Ubar,previous,refs,Ranchor)
%% 决策变量与节点边界（式 14、23）
N=c.N; n=12*N;  % 式（14）、（22）：N 步对应 12N 个变量，du 表示相对于名义力矩的偏移
q0=X(c.iq);
initialOut=dualarm.jointOutput(c,X,Ranchor);
lo=[max(c.lower+.01,q0-.15);-0.2*ones(12,1); ...
    initialOut(13:15)-.03;-.10*ones(3,1);-.05*ones(3,1);-.10*ones(3,1)];  % 式（23）：关节绝对限位与相对本拍起点的局部范围取交集
hi=[min(c.upper-.01,q0+.15);0.2*ones(12,1); ...
    initialOut(13:15)+.03;.10*ones(3,1);.05*ones(3,1);.10*ones(3,1)];
%% 沿名义轨迹消去状态，构造二次代价（式 18、21、22）
box=zeros(36*(N+1),n); centre=zeros(36*(N+1),1);  % 每个节点的 36 行依次约束 12 个角度、12 个关节速度和 12 个物体物理输出
S=zeros(24,n); Xbar=X;  % 状态偏差等于 S*du；本拍实测初态给定，因此 S 从零开始
jointNodes=zeros(24,N+1); sensitivity=zeros(24,n,N+1);
Rseq=repmat(c.R,N,1);  % 将式（26）的 12 个力矩权重复制到整个预测域
H=diag(Rseq); f=Rseq.*Ubar(:);  % 展开完整力矩 (Ubar+du) 的代价，保留关于 du 的二次项和一次项
for j=1:N+1
    if j<=N
        [next,A,B,out,C]=dualarm.linearStage(c,Xbar,Ubar(:,j),Ranchor);  % 沿名义力矩序列逐节点推进并线性化
    else
        out=dualarm.jointOutput(c,Xbar,Ranchor);  % 终端状态只有跟踪代价和状态约束，无后续控制阶段
        C=zeros(24,24);
        for col=1:12 % left arm determines the terminal output on the tangent space
            probe=Xbar; probe(col)=probe(col)+1e-6;
            C(:,col)=(dualarm.jointOutput(c,probe,Ranchor)-out)/1e-6;
        end
    end
    Y=C*S;  % 式（21）：Y=C*S 是输出对整段输入偏移的灵敏度
    errorY=out(1:12)-refs(:,j);  % 前 12 个输出是物体位姿和位姿坐标导数
    Ycost=Y(1:12,:);
    H=H+Ycost'*(c.Q.*Ycost);  % 式（22）：把节点跟踪代价累加到 H、f；终端同样参与，P=Q
    f=f+Ycost'*(c.Q.*errorY);
    rows=(j-1)*36+(1:36);  % 后 12 个物理输出用于限幅，另加两臂关节角及速度边界
    box(rows,:)=[S(c.iq,:);S(c.iv,:);Y(13:24,:)];
    centre(rows)=[Xbar(c.iq);Xbar(c.iv);out(13:24)];
    jointNodes(:,j)=Xbar; sensitivity(:,:,j)=S;
    if j<=N
        S=A*S;  % 式（18）的递推：既有影响左乘 A，当步力矩所在列再加 B
        cols=(j-1)*12+(1:12); S(:,cols)=S(:,cols)+B;
        Xbar=next;
    end
end
%% 力矩幅值和逐拍变化率约束（式 23）
D=kron(eye(N)-diag(ones(N-1,1),-1),eye(12));  % 对相邻时刻的完整力矩作差，首步以 previous 为基准
dbar=D*Ubar(:); dbar(1:12)=dbar(1:12)-previous;
Aineq=[box;-box;D;-D];  % 式（23）：力矩变化率只作硬约束，每拍上限为 18*dt=0.9 N·m
rhs=[repmat(hi,N+1,1)-centre;centre-repmat(lo,N+1,1);...
    18*c.dt-dbar;18*c.dt+dbar];
limits=repmat(c.limits,N,1); lb=-limits-Ubar(:); ub=limits-Ubar(:);  % 把完整力矩上下限换算为对 du 的上下限
H=(H+H')/2;
%% 求解二次规划并核验可行性
clock=tic;
unconstrained=-(H\f);  % 无约束最优解若满足全部不等式，可直接采用
if all(isfinite(unconstrained)) && max([Aineq*unconstrained-rhs;...
        lb-unconstrained;unconstrained-ub])<=1e-9
    du=unconstrained;
else
    [du,~,flag]=quadprog(H,f,Aineq,rhs,[],[],lb,ub,[],c.qpOptions);  % 有约束被违反时求解完整凸 QP
    if isempty(du) || flag<=0 || any(~isfinite(du))
        error('V3:QP','Joint MPC quadprog exit flag %d.',flag);
    end
end
result.solveTime=toc(clock);
result.violation=max([0;Aineq*du-rhs;lb-du;du-ub]);
if result.violation>1e-6
    error('V3:Constraint','QP maximum violation %.4g.',result.violation);
end
%% 恢复完整力矩序列与预测状态
result.U=Ubar+reshape(du,12,N);  % 将 du 加回名义力矩，主程序只执行首列
result.nodes=jointNodes;
for j=1:N+1
    result.nodes(:,j)=jointNodes(:,j)+sensitivity(:,:,j)*du;  % 还原线性预测节点，供闭链残差诊断
end
end
