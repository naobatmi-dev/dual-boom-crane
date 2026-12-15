% RUN_CASE - Điều phối một trường hợp từ dữ liệu đến đồ thị.
% Đầu vào: scenarioId=1..3; showFigures=true/false; cfg là cấu hình tùy chọn.
% Đầu ra: path (N x 6), info (thống kê và kiểm tra), figures (bốn cửa sổ).
% Ví dụ: [path,info]=run_case(3,false) chỉ tính, không mở hình.
% Đọc file này trước để thấy thứ tự nạp môi trường -> lập kế hoạch -> lưu -> vẽ.

function [path,info,figures]=run_case(scenarioId,showFigures,cfg)
    % nargin là số đối số người dùng truyền vào; các if này đặt giá trị mặc định.
    if nargin<1,scenarioId=1;end
    if nargin<2,showFigures=true;end
    root=fileparts(mfilename('fullpath'));
    % Ghi nhớ thư mục hiện tại; onCleanup tự trả về thư mục cũ khi hàm kết thúc.
    previous=pwd;restore=onCleanup(@()cd(previous)); %#ok<NASGU>
    cd(root);addpath(root,'-begin');
    if nargin<3,cfg=config.PlannerConfig();end
    % Phát hiện trường hợp MATLAB còn nạp class trùng tên từ dự án khác.
    if ~isprop(cfg,'astar_grid_step')
        error('RunCase:WrongProject','A different config.PlannerConfig is loaded. Run clear classes and start from this project folder.');
    end
    % Nạp dữ liệu hình học: chân cẩu, chiều dài boom/dầm, hộp vật cản và hai mút.
    scenario=config.PaperScenarioLoader.loadScenario(scenarioId);
    % Gom dữ liệu thành sys để truyền nhất quán cho mọi hàm phía sau.
    sys=models.CraneSystem(scenario);
    fprintf('\n=== Scenario %d | A* 6D + CHOMP | GEOMETRY ONLY ===\n',scenarioId);
    % Đây là lời gọi thuật toán chính; phần bên dưới chỉ báo kết quả, lưu và vẽ.
    [path,info]=planner.AStarCHOMP.plan(sys,cfg,scenario.Cstart,scenario.Cend);
    info.scenario_id=scenarioId;
    fprintf('[OK] %s | %d nodes expanded | %d states stored | %d accepted CHOMP steps\n', ...
        info.astar.algorithm,info.astar.expanded_nodes,info.astar.generated_states,info.chomp.accepted_steps);
    fprintf('[OK] CHOMP objective %.6f -> %.6f | %.2f s total\n', ...
        info.chomp.initial_objective,info.chomp.final_objective,info.elapsed_seconds);
    fprintf('[OK] Geometric audit: %s | cable tilt <= %.3f deg | beam tilt <= %.3f deg\n', ...
        info.audit.reason,info.audit.max_cable_tilt_deg,info.audit.max_beam_tilt_deg);
    fprintf('[OK] Independent finer audit: %d geometric samples checked\n',info.independent_audit.checked_samples);
    % Lưu kết quả số để xem lại, tránh phải tính đường lần nữa khi chỉ muốn vẽ.
    folder=fullfile(root,'output','results');if ~isfolder(folder),mkdir(folder);end
    save(fullfile(folder,sprintf('case_%d_geometry.mat',scenarioId)), ...
        'path','info','scenario','cfg');
    figures=gobjects(0);
    % Mở bốn cửa sổ: hai cẩu trong XYZ, hai C-space riêng và chi phí CHOMP.
    if showFigures
        figures=visualization.PlotPlanningResult.show(path,info,sys,cfg,scenarioId);
    end
end
