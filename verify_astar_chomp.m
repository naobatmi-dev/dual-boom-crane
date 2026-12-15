% VERIFY_ASTAR_CHOMP - Tự kiểm chứng các phần quan trọng sau khi sửa dự án.
% Gõ results=verify_astar_chomp để chạy; không mở đồ thị.
% Kiểm tra khép kín cáp/dầm, dữ liệu lỗi, gradient khoảng cách, cả ba trường hợp,
% đường cuối cố định hai mút, U giảm sau mỗi lượt được nhận và kiểm tra cạnh dày hơn.
% Kiểm tra thêm đầu trùng đích và thông báo rõ khi A* chạm giới hạn tìm kiếm.
% assert dừng chương trình tại phép thử không đạt; PASS nghĩa phép thử đó đã qua.

function results=verify_astar_chomp()
    root=fileparts(mfilename('fullpath'));
    previous=pwd;restore=onCleanup(@()cd(previous)); %#ok<NASGU>
    cd(root);addpath(root,'-begin');
    cfg=config.PlannerConfig();cfg.verbose=false;
    fprintf('Checking six independent configuration axes...\n');
    assert(~cfg.chomp_preserve_coordination,'Default CHOMP must not project back to three coordinated variables.');
    s=config.PaperScenarioLoader.loadScenario(1);sys=models.CraneSystem(s);
    assert(isequal(models.CraneSystem(),sys), ...
        'The no-argument constructor must load scenario 1.');
    chart=planner.ConfigurationSpace6D.create(s.Cstart,s.Cend,sys,cfg);
    assert(numel(chart.axes)==6 && size(chart.moves,2)==6);
    assert(isequal(chart.dimensions,[13 11 9 13 11 9]) && chart.potential_states==1656369);
    for id=1:3
        checkScenario=config.PaperScenarioLoader.loadScenario(id);
        checkSys=models.CraneSystem(checkScenario);
        checkChart=planner.ConfigurationSpace6D.create(checkScenario.Cstart,checkScenario.Cend,checkSys,cfg);
        assert(isequal(checkChart.dimensions,cfg.astar_grid_levels));
        assert(checkChart.potential_states==prod(cfg.astar_grid_levels));
        % Cùng miền, gấp đôi số khoảng chia trên từng trục -> bước danh định /2.
        coarseCfg=cfg;coarseCfg.astar_grid_levels=[7 6 5 7 6 5];
        coarseChart=planner.ConfigurationSpace6D.create(checkScenario.Cstart,checkScenario.Cend,checkSys,coarseCfg);
        assert(max(abs(checkChart.step-coarseChart.step/2))<1e-12);
        for axis=1:6
            assert(all(diff(checkChart.axes{axis})>0));
            assert(checkChart.axes{axis}(1)==checkChart.lower(axis));
            assert(checkChart.axes{axis}(end)==checkChart.upper(axis));
        end
    end
    assert(all(ismember([eye(6);-eye(6)],chart.moves,'rows')));
    assert(size(chart.moves,1)==24);
    assert(norm(planner.ConfigurationSpace6D.configuration(chart,chart.start_sub)-s.Cstart)<1e-12);
    assert(norm(planner.ConfigurationSpace6D.configuration(chart,chart.goal_sub)-s.Cend)<1e-12);
    % Mỗi tọa độ thực sự có thể đổi riêng; không tự đổi biến phía cẩu còn lại.
    for j=1:6
        sub=chart.start_sub;direction=1;
        if sub(j)==chart.dimensions(j),direction=-1;end
        sub(j)=sub(j)+direction;
        q=planner.ConfigurationSpace6D.configuration(chart,sub);
        changed=find(abs(q-s.Cstart)>1e-12);
        assert(isequal(changed,j),'A single-axis grid move changed another coordinate.');
    end
    % Môi trường bỏ hộp cản để thử riêng một chuyển động bất đối xứng theo mỗi biến.
    freeSys=sys;freeSys.obstacles=zeros(0,6);freeCfg=cfg;
    freeCfg.astar_search_margin=zeros(1,6);base=s.Cend;
    for j=1:6
        delta=deg2rad(0.25);if ismember(j,[3 6]),delta=0.05;end
        target=base;target(j)=target(j)+delta;
        if ~validation.FeasibilityChecker.check(target,freeSys,freeCfg),target(j)=base(j)-delta;end
        assert(validation.FeasibilityChecker.check(target,freeSys,freeCfg));
        [one,oneInfo]=planner.AStarPlanner.plan(freeSys,freeCfg,base,target);
        other=setdiff(1:6,j);
        assert(max(abs(one(:,other)-base(other)),[],'all')<1e-12);
        assert(abs(oneInfo.graph_cost-norm((target-base)./cfg.configuration_scale))<1e-10);
    end
    % Hai mút cách nhau rất nhỏ vẫn phải giữ đúng, không ghi đè start khi thêm goal.
    near=base;near(1)=near(1)+5e-12;
    tiny=planner.ConfigurationSpace6D.create(base,near,freeSys,freeCfg);
    assert(isequal(planner.ConfigurationSpace6D.configuration(tiny,tiny.start_sub),base));
    assert(isequal(planner.ConfigurationSpace6D.configuration(tiny,tiny.goal_sub),near));
    % Hướng chéo bổ sung không thay thế các hướng độc lập.
    pairCfg=cfg;pairCfg.astar_pair_moves=true;
    pairChart=planner.ConfigurationSpace6D.create(s.Cstart,s.Cend,sys,pairCfg);
    assert(size(pairChart.moves,1)==72);
    badCfg=cfg;badCfg.astar_grid_levels=[];badCfg.astar_grid_step(1)=0;failed=false;
    try
        planner.ConfigurationSpace6D.create(s.Cstart,s.Cend,sys,badCfg);
    catch err
        failed=strcmp(err.identifier,'ConfigurationSpace6D:InvalidConfig');
    end
    assert(failed,'Invalid lattice steps must be rejected.');
    fprintf('Checking static suspension geometry...\n');
    % Khóa mẫu kiểm thử để có thể lặp lại; A* và CHOMP mặc định không dựa vào random.
    rng(7);
    % Kiểm tra cả ba môi trường, giữ đúng hai mút, và không nhận đường không hợp lệ.
    for id=1:3
        s=config.PaperScenarioLoader.loadScenario(id);sys=models.CraneSystem(s);
        samples=[s.Cstart;s.Cend];
        for k=1:30
            q=s.Cstart+rand*(s.Cend-s.Cstart)+ ...
                (rand-0.5)*deg2rad(15)*[0 1 0 0 1 0]-5*rand*[0 0 1 0 0 1];
            samples(end+1,:)=q; %#ok<AGROW>
        end
        for k=1:size(samples,1)
            q=samples(k,:);[a1,a2]=kinematics.ForwardKinematics.computeBoomEnds(q,sys);
            [x1,z1,x2,z2]=kinematics.ForwardKinematics.compute2DPlaneCoords(a1,a2);
            [v,st]=kinematics.SuspensionSolver.solve(x1,z1,x2,z2,q(3),q(6),sys.lobj,cfg.phi_h_max);
            % Tự kiểm chứng các ràng buộc hình học, không phụ thuộc code cũ.
            if v
                assert(all(isfinite([st.phi_h1,st.phi_h2,st.phi_obj,st.Oz])));
                [b1,b2]=validation.EdgeValidator.getB1B2(q,st,sys);
                assert(abs(norm(b1-a1)-q(3))<1e-8);
                assert(abs(norm(b2-a2)-q(6))<1e-8);
                % Dung sai tương ứng phép thử khép kín của bộ giải tĩnh.
                assert(abs(norm(b2-b1)-sys.lobj)<0.01*sys.lobj);
            end
        end
    end
    assert(~validation.FeasibilityChecker.check(nan(1,6),sys,cfg));
    assert(~validation.FeasibilityChecker.check([s.Cstart,1],sys,cfg));
    fprintf('Checking signed-distance penalty derivatives...\n');
    % Tạo một hộp đơn giản và các điểm có khoảng cách biết được để thử gradient độc lập.
    obstacleSys=sys;obstacleSys.obstacles=[10 0 0 12 2 2];
    points=[12.2 1 1;9.8 1 1;11 2.3 1;11 1 2.25];
    [~,gradient]=planner.CraneGeometry.obstacleCost(points,obstacleSys,cfg);
    % So sánh đạo hàm lập trình với sai phân trung tâm theo x,y,z.
    for j=1:3
        plus=points;minus=points;h=1e-6;
        plus(:,j)=plus(:,j)+h;minus(:,j)=minus(:,j)-h;
        cp=planner.CraneGeometry.obstacleCost(plus,obstacleSys,cfg);
        cm=planner.CraneGeometry.obstacleCost(minus,obstacleSys,cfg);
        assert(max(abs((cp-cm)/(2*h)-gradient(:,j)))<1e-6);
    end
    fprintf('Checking all three complete planning scenarios...\n');
    results=struct([]);
    for id=1:3
        s=config.PaperScenarioLoader.loadScenario(id);sys=models.CraneSystem(s);
        assert(~validation.EdgeValidator.validateEdge(s.Cstart,s.Cend,sys,cfg), ...
            'Benchmark should require an obstacle-avoiding detour.');
        % Đi qua cả hàm chạy chính để kiểm tra việc nạp/lưu kết quả sau khi dọn file.
        [path,info]=run_case(id,false,cfg);
        assert(norm(path(1,:)-s.Cstart)<1e-12 && norm(path(end,:)-s.Cend)<1e-12);
        assert(info.audit.valid && info.audit.checked_edges==size(path,1)-1);
        assert(info.independent_audit.valid);
        assert(info.astar.heuristic_weight==1,'Default verification must use ordinary A*, not hidden heuristic weighting.');
        assert(abs(info.astar.graph_cost-planner.AStarCHOMP.length(info.raw_path,cfg))<1e-9);
        assert(numel(info.astar.grid_dimensions)==6);
        assert(info.astar.potential_states==prod(cfg.astar_grid_levels));
        assert(info.astar.generated_states<info.astar.potential_states, ...
            'Search must store visited states, not allocate the whole 6D lattice.');
        assert(all(diff(info.chomp.history(:,1))<0),'Accepted CHOMP steps must reduce the actual objective.');
        assert(info.chomp.accepted_steps>0,'CHOMP must run, not silently return its seed.');
        assert(info.chomp.final_objective<info.chomp.initial_objective);
        % Lượt riêng lấy mẫu dày hơn nhưng dùng mô hình va chạm gốc không đệm phụ.
        fine=cfg;fine.edge_angle_step=deg2rad(0.125);fine.edge_hoist_step=0.025;fine.d_step=0.125;
        fine.collision_clearance=0;
        for k=1:size(path,1)-1
            assert(validation.EdgeValidator.validateEdge(path(k,:),path(k+1,:),sys,fine));
        end
        % Tạm tắt trọng số vật cản để kiểm tra riêng đạo hàm chi phí làm mượt.
        smoothCfg=cfg;smoothCfg.chomp_obstacle_weight=0;
        [~,~,g]=planner.CHOMPOptimizer.objective(path,sys,smoothCfg,true);
        k=round(size(path,1)/2);j=2;h=1e-6;
        plus=path;minus=path;
        plus(k,j)=plus(k,j)+h*cfg.configuration_scale(j);
        minus(k,j)=minus(k,j)-h*cfg.configuration_scale(j);
        fp=planner.CHOMPOptimizer.objective(plus,sys,smoothCfg,false);
        fm=planner.CHOMPOptimizer.objective(minus,sys,smoothCfg,false);
        assert(abs((fp-fm)/(2*h)-g(k,j))<1e-5);
        results(id).scenario=id;results(id).seconds=info.elapsed_seconds;
        results(id).expanded=info.astar.expanded_nodes;
        results(id).stored=info.astar.generated_states;
        results(id).potential=info.astar.potential_states;
        results(id).accepted=info.chomp.accepted_steps;
        results(id).initial_cost=info.chomp.initial_objective;
        results(id).final_cost=info.chomp.final_objective;
        results(id).finer_audit=true;
        fprintf('PASS case %d: %d expanded, %d CHOMP steps, %.6f -> %.6f, %.2f s\n', ...
            id,info.astar.expanded_nodes,info.chomp.accepted_steps, ...
            info.chomp.initial_objective,info.chomp.final_objective,info.elapsed_seconds);
    end
    fprintf('Checking stationary endpoint and bounded failure behaviour...\n');
    [same,sameInfo]=planner.AStarCHOMP.plan(sys,cfg,s.Cstart,s.Cstart);
    assert(sameInfo.audit.valid && max(abs(same-s.Cstart),[],'all')<1e-12);
    % Cố tình đặt giới hạn quá nhỏ để chắc chắn lỗi tìm kiếm được báo rõ.
    bounded=cfg;bounded.astar_max_expansions=1;failed=false;
    try
        planner.AStarPlanner.plan(sys,bounded,s.Cstart,s.Cend);
    catch err
        failed=strcmp(err.identifier,'AStarPlanner:SearchLimit');
    end
    assert(failed,'Search failure must be explicit, with no fabricated or RRT fallback path.');
    memoryBounded=cfg;memoryBounded.astar_max_states=1;failed=false;
    try
        planner.AStarPlanner.plan(sys,memoryBounded,s.Cstart,s.Cend);
    catch err
        failed=strcmp(err.identifier,'AStarPlanner:StateLimit');
    end
    assert(failed,'Stored-state limit must be enforced explicitly.');
    if ~isfolder(fullfile(root,'output','results')),mkdir(fullfile(root,'output','results'));end
    save(fullfile(root,'output','results','verification.mat'),'results');
    fprintf('All geometric A* + CHOMP verification checks passed.\n');
end
