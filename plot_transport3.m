function figs=plot_transport3(log,outputDir)
if ~isfolder(outputDir), mkdir(outputDir); end
t=log.time; tk=t(1:end-1); figs=gobjects(3,1);  % 状态有初始和终止采样点；控制命令对应两个状态之间的区间，所以力矩时间序列少一个点。
%% 图 1：三个坐标方向的质心跟踪误差
figs(1)=figure('Name','XYZ tracking errors','Color','w');  % 图 1：显示板质心实际位置减参考位置的 x、y、z 分量，乘 1000 将 m 换算为 mm。
panels=tiledlayout(3,1,'TileSpacing','compact');
labels={'x','y','z'}; colors=lines(3);
for i=1:3
    nexttile; plot(t,1e3*log.xyzError(:,i),'LineWidth',1.4,'Color',colors(i,:));
    yline(0,':'); ylabel(sprintf('e_%s (mm)',labels{i})); grid on
end
xlabel('Time (s)'); title(panels,'Plate tracking error (actual - reference)');
%% 图 2：期望与实际的三维质心轨迹
figs(2)=figure('Name','3D plate trajectory','Color','w');  % 图 2：世界坐标系中的板质心轨迹，虚线为参考，实线为实际，圆圈为初始实际位置。
ax=axes(figs(2)); hold(ax,'on');
plot3(ax,log.refXYZ(:,1),log.refXYZ(:,2),log.refXYZ(:,3),'--','LineWidth',2.1);
plot3(ax,log.xyz(:,1),log.xyz(:,2),log.xyz(:,3),'-','LineWidth',1.15);
plot3(ax,log.xyz(1,1),log.xyz(1,2),log.xyz(1,3),'ko','MarkerFaceColor','w');
grid(ax,'on'); axis(ax,'equal'); view(ax,35,25);
xlabel(ax,'World x (m)'); ylabel(ax,'World y (m)'); zlabel(ax,'World z (m)');
legend(ax,'Reference','Actual','Initial COM','Location','best');
title(ax,'Plate centre of mass in world coordinates');
%% 图 3：关节力矩使用率和板姿态误差
figs(3)=figure('Name','Torque and attitude','Color','w');  % 图 3：逐臂报告其六个关节中的最大力矩使用率，并用相对旋转角显示姿态偏差。
tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(tk,100*log.utilization,'LineWidth',1.1); hold on; yline(100,':');
grid on; ylabel('Peak torque use (%)'); legend('Left','Right','Limit','Location','best');
nexttile; plot(t,log.attitudeDeg,'LineWidth',1.4); grid on
ylabel('Attitude error (deg)'); xlabel('Time (s)');
%% 保存 FIG 和 PNG
names={'01_xyz_tracking_errors','02_3d_trajectory','03_torque_and_attitude'};
for i=1:numel(figs)
    savefig(figs(i),fullfile(outputDir,[names{i} '.fig']));
    exportgraphics(figs(i),fullfile(outputDir,[names{i} '.png']),'Resolution',160);
end
end
