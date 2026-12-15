% ASTARCHOMP - Ghép A* với CHOMP và kiểm tra kết quả cuối.
% sys: hình học; cfg: tham số; start/goal: hai hàng cấu hình 1 x 6.
% raw là đường A*; path là đường đã được CHOMP điều chỉnh.
% info.raw_cost/opt_cost là ĐỘ DÀI chuẩn hóa, khác hàm mục tiêu U của CHOMP.
% Chi phí U nằm ở info.chomp.initial_objective/final_objective/history.

classdef AStarCHOMP
    methods (Static)
        function [path,info]=plan(sys,cfg,start,goal)
            % Bắt đầu đo thời gian TÍNH TOÁN; đây không phải thời gian chuyển động cẩu.
            clock=tic;
            if cfg.verbose,fprintf('[PLAN] A* seed search (geometry only)\n');end
            % BƯỚC 1: tìm đường trên lưới sáu biến độc lập, lưu thưa.
            [raw,search]=planner.AStarPlanner.plan(sys,cfg,start,goal);
            if cfg.verbose,fprintf('[PLAN] A* found %d waypoints; starting CHOMP\n',size(raw,1));end
            % BƯỚC 2: tối ưu các cấu hình trung gian bằng CHOMP.
            [path,optimizer]=planner.CHOMPOptimizer.optimize(raw,sys,cfg);
            % BƯỚC 3: chỉ trả đường nếu đạt kiểm tra hình học theo mật độ cấu hình.
            [ok,audit]=validation.GeometricPathValidator.validate(path,sys,cfg);
            if ~ok,error('AStarCHOMP:FinalAudit','Final geometric audit failed: %s, edge %d.',audit.reason,audit.failed_edge);end
            % BƯỚC 4: kiểm tra độc lập trên mô hình va chạm gốc, cùng mật độ dày
            % đã dùng để nhận bước CHOMP (nửa bước audit cấu hình).
            % collision_clearance=0 chỉ bỏ ĐỆM PHỤ; không tắt kiểm tra va chạm.
            independentCfg=cfg;
            independentCfg.collision_clearance=0;
            independentCfg.edge_angle_step=cfg.geometry_audit_angle_step/2;
            independentCfg.edge_hoist_step=cfg.geometry_audit_hoist_step/2;
            independentCfg.d_step=min(cfg.d_step,0.125);
            [independentOK,independent]=validation.GeometricPathValidator.validate(path,sys,independentCfg);
            if ~independentOK
                error('AStarCHOMP:IndependentAudit','Finer geometric audit failed at edge %d.',independent.failed_edge);
            end
            % Đóng gói kết quả: không được nhầm expanded_nodes với accepted_steps.
            info=struct('algorithm','A* + CHOMP','scope','geometric_only', ...
                'raw_path',raw,'astar',search,'chomp',optimizer,'audit',audit, ...
                'independent_audit',independent, ...
                'raw_cost',planner.AStarCHOMP.length(raw,cfg), ...
                'opt_cost',planner.AStarCHOMP.length(path,cfg), ...
                'iterations',search.expanded_nodes,'elapsed_seconds',toc(clock));
        end
        % Độ dài = tổng khoảng cách giữa hai node liên tiếp sau chuẩn hóa.
        % Không dùng con số này thay cho hàm mục tiêu U trong đồ thị CHOMP.
        function cost=length(path,cfg)
            cost=sum(vecnorm(diff(path./cfg.configuration_scale),2,2));
        end
    end
end
