function [next,A,B,out,C] = linearStage(c,X,u,Ranchor)
%% 名义状态的一步预测（式 17）
X=dualarm.projectJoints(c,X);  % 先将名义状态投影到双臂闭链
[F,b]=dualarm.jointDynamics(c,X);
a=F*u+b;
raw=X;  % 式（17）：用区间起点加速度积分一步
raw(c.iq)=X(c.iq)+c.dt*X(c.iv)+0.5*c.dt^2*a;
raw(c.iv)=X(c.iv)+c.dt*a;
next=dualarm.projectJoints(c,raw);  % 积分暂态再投影，得到名义下一状态
out=dualarm.jointOutput(c,X,Ranchor);
%% 对状态、投影和输出求导（式 18、21）
h=1e-6;
Dend=zeros(24); Draw=zeros(24); C=zeros(24);
for j=1:24  % 逐列扰动 24 维状态，作前向差分
    perturb=zeros(24,1); perturb(j)=h;
    Dend(:,j)=(dualarm.projectJoints(c,raw+perturb)-next)/h;  % Dend 是末端投影对积分暂态的导数
    trial=dualarm.projectJoints(c,X+perturb);  % 受扰初态也投影回闭链，随后重算状态相关的动力学
    [Ft,bt]=dualarm.jointDynamics(c,trial);
    at=Ft*u+bt;
    trialRaw=trial;
    trialRaw(c.iq)=trial(c.iq)+c.dt*trial(c.iv)+0.5*c.dt^2*at;
    trialRaw(c.iv)=trial(c.iv)+c.dt*at;
    Draw(:,j)=(trialRaw-raw)/h;
    C(:,j)=(dualarm.jointOutput(c,trial,Ranchor)-out)/h;  % 式（21）：C 包含跟踪输出和约束输出的状态导数
end
%% 关节力矩输入矩阵与链式求导
Uraw=zeros(24,12);  % 给定 X 时加速度对 u 的导数就是 F
Uraw(c.iq,:)=0.5*c.dt^2*F;
Uraw(c.iv,:)=c.dt*F;
A=Dend*Draw; B=Dend*Uraw;  % 式（18）：链式法则合成 A（24×24）、B（24×12）
end
