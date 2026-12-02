function [X,residual] = projectJoints(c,X)
%% 闭链位置投影
q = X(c.iq); dq = X(c.iv); qStart = q;  % 记录积分后的关节角，作为位置最小修正的参照
for iteration = 1:12
    [left,J1] = dualarm.objectKinematics(c.arms{1},q(1:6),c.tipToRod{1});
    [right,J2] = dualarm.objectKinematics(c.arms{2},q(7:12),c.tipToRod{2});
    gap = [left(1:3,4)-right(1:3,4); ...
           dualarm.rotLog(left(1:3,1:3)*right(1:3,1:3)')];  % gap 的前三项是位置差，后三项是相对旋转向量
    D = [J1,-J2];
    gram = D*D';
    if rcond(gram)<1e-12
        error('V3:Projection','Singular closure Jacobian.');
    end
    correction = qStart-q-D'*(gram\(gap+D*(qStart-q)));  % 在本次线性化闭链上选择距 qStart 最近的关节构型
    if norm(gap,inf)<1e-12 && norm(correction,inf)<1e-12
        break
    end
    if iteration==12 || norm(correction,inf)>0.15
        error('V3:Projection','Position projection failed, residual %.3g.',norm(gap,inf));
    end
    q = q+correction;
end
%% 闭链速度投影（式 15）
dq = dq-D'*(gram\(D*dq));  % 式（15）：把速度投影到 D 的零空间，使两侧恢复的杆速度一致
X(c.iq) = q; X(c.iv) = dq;
if nargout>1
    residual = [norm(gap(1:3));norm(gap(4:6));norm(D*dq)];
end
end
