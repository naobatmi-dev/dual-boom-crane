% CRANESYSTEM - Hộp dữ liệu hình học dùng chung của hai cẩu.
% Hàm tạo nhận scenario từ PaperScenarioLoader. Không truyền thì dùng kịch bản 1.
% sys không tự tìm đường hay điều khiển; A*, CHOMP và bộ kiểm tra đọc dữ liệu ở đây.
% base là vị trí gốc; lb là chiều dài boom; lobj là chiều dài dầm; obstacles là các hộp AABB.
% Đây là class kiểu giá trị: sửa một bản sao sys không đổi đối tượng ở nơi khác.

classdef CraneSystem
    properties
        base1        % Tọa độ gốc cẩu 1 [X, Y, Z] (mét)
        base2        % Tọa độ gốc cẩu 2 [X, Y, Z] (mét)
        lb1          % Chiều dài cần cẩu 1 (mét)
        lb2          % Chiều dài cần cẩu 2 (mét)
        lobj         % Chiều dài thanh dầm thép (mét)
        limits       % Cấu trúc giới hạn góc quay, góc nâng, dài cáp (crane_limits)
        obstacles    % Ma trận các khối vật cản AABB [Xmin Ymin Zmin Xmax Ymax Zmax]
        theta2_sign  % Hệ số đổi hướng góc quay cẩu 2 (1: chuẩn, -1: đối xứng gương)
    end
    
    methods
        % HÀM KHỞI TẠO (CONSTRUCTOR): Khởi tạo đối tượng từ dữ liệu scenario
        % Khi gọi sys=models.CraneSystem(scenario), MATLAB chạy hàm tạo này.
        function obj = CraneSystem(scenario)
            if nargin == 0
                scenario = config.PaperScenarioLoader.loadScenario(1);
            end

            % Gán tọa độ gốc cẩu 1 và cẩu 2
            obj.base1 = scenario.base_crane1;
            obj.base2 = scenario.base_crane2;
            
            % Gán chiều dài cần cẩu 1, cẩu 2 và chiều dài dầm thép
            obj.lb1 = scenario.lb1;
            obj.lb2 = scenario.lb2;
            obj.lobj = scenario.lobj;
            
            % Gán cấu trúc giới hạn vật lý và danh sách các khối vật cản AABB
            obj.limits = scenario.crane_limits;
            obj.obstacles = scenario.obstacles;
            
            % Gán hệ số hướng góc quay cẩu 2 (mặc định 1 nếu không chỉ định)
            if isfield(scenario, 'theta2_sign')
                obj.theta2_sign = scenario.theta2_sign;
            else
                obj.theta2_sign = 1;
            end
        end
    end
end
