function verify_transport31()
% 在当前版本与附带的原版之间比较单臂输出，无需切换工程路径。
root = fileparts(mfilename('fullpath'));
urdf = fullfile(root,'model_data','dualarm_effort.urdf');
work = tempname;
pkg = fullfile(work,'+v3baseline');
mkdir(pkg);
addpath(work,'-begin');
cleanup = onCleanup(@()removeBaseline(work));
for name = {'loadArm','armGeometry','armBias','armEvaluate'}
    file = [name{1} '.m'];
    code = fileread(fullfile(root,'original_notes',[file '.txt']));
    fid = fopen(fullfile(pkg,file),'w','n','UTF-8');
    assert(fid >= 0,'Cannot write temporary baseline function.');
    closeFile = onCleanup(@()fclose(fid));
    fprintf(fid,'%s',strrep(code,'dualarm.','v3baseline.'));
    clear closeFile
end
copyfile(fullfile(root,'+dualarm','skew.m'),pkg);
rehash
q0 = [2.7213418525 -1.4122802846 -1.7563551820 -3.1145697349 .3651510355 -.0000198944;
      2.0167814840 -1.7293211059 1.7563489954 -.0270285190 2.8021833206 -.0000006294];
sides = {'left','right'};
poses = [zeros(6,1) [.2;-.1;.3;.1;-.2;.15] [-.4;.1;-.15;.3;.2;-.1]];
speeds = [zeros(6,1) [.1;-.2;.3;-.4;.5;-.6] [-.4;.2;.5;.3;-.1;-.2]];
widths = [.0215 .0215; .008 .019];
for k = 1:2
    for b = 1:size(widths,1)
        arm = dualarm.loadArm(urdf,sides{k},widths(b,:));
        old = v3baseline.loadArm(urdf,sides{k},widths(b,:));
        assert(isequal(arm.names,old.names),'Joint names/order differ.');
        for field = {'lower','upper','effort','velocity','damping','friction'}
            assert(isequal(old.(field{1}),arm.(field{1})),'Mismatch in %s',field{1});
        end
        for i = 1:size(poses,2)
            q = q0(k,:).' + poses(:,i);
            dq = speeds(:,i);
            [T,J,M,g] = dualarm.armGeometry(arm,q);
            [To,Jo,Mo,go] = v3baseline.armGeometry(old,q);
            [~,h] = dualarm.armEvaluate(arm,q,dq);
            [~,ho] = v3baseline.armEvaluate(old,q,dq);
            [~,hp,~,~,bias] = dualarm.armBias(arm,q,dq);
            [~,hpo,~,~,bo] = v3baseline.armBias(old,q,dq);
            errors = [max(abs(T-To),[],'all') max(abs(J-Jo),[],'all') ...
                max(abs(M-Mo),[],'all') norm(g-go,inf) norm(h-ho,inf) ...
                norm(hp-hpo,inf) norm(bias-bo,inf)];
            labels = {'T','J','M','g','h (plant)','h (prediction)','Jdot*dq'};
            tolerances = [1e-10 1e-10 1e-9 1e-8 1e-7 1e-8 1e-9];
            for j = 1:numel(errors)
                assert(errors(j)<=tolerances(j), ...
                    '%s arm, grip %d, pose %d: %s error %.3g (limit %.3g)', ...
                    sides{k},b,i,labels{j},errors(j),tolerances(j));
            end
        end
    end
end
fprintf('Transport3.1: passed 12 arm / grip / state comparisons against V3.\n');
end

function removeBaseline(work)
rmpath(work);
rmdir(work,'s');
end
