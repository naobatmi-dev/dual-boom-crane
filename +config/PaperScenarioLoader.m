% PAPERSCENARIOLOADER - Dữ liệu ba môi trường hình học của hai cẩu.
% Đọc file này để biết robot ở đâu, vật cản ở đâu và hai cấu hình mút là gì.
% Các số liệu được kế thừa từ bản clone đang dùng; không tự đổi trong bước dọn code.
% cfg ở trong file này là hàm đổi đơn vị/sắp thứ tự số liệu, KHÔNG phải PlannerConfig.
% Mỗi C có thứ tự [theta1,phi1,lh1,theta2,phi2,lh2]; góc radian, chiều dài mét.

classdef PaperScenarioLoader
    methods (Static)
        function scenario = loadScenario(id)
            % 1. KHỞI TẠO GIỚI HẠN VẬT LÝ MẶC ĐỊNH CỦA HỆ THỐNG CẨU
            % Giới hạn góc quay cẩu theta: từ -180 độ đến +180 độ (-pi đến +pi rad)
            lim.theta_min = -pi; 
            lim.theta_max = pi;
            
            % Giới hạn góc nâng cần phi: từ 0 độ đến 80 độ (0 rad đến deg2rad(80))
            lim.phi_min = 0; 
            lim.phi_max = deg2rad(80); 
            
            % Chiều dài cáp tời tối thiểu: 1.0 mét
            lim.lh_min = 1;

            % Inline Function đổi góc độ (degrees) sang radian và sắp xếp vector C-space
            % Đầu vào q = [theta1_deg, theta2_deg, phi1_deg, phi2_deg, lh1, lh2]
            % Đầu ra = [theta1_rad, phi1_rad, lh1, theta2_rad, phi2_rad, lh2]
            % Dữ liệu gốc viết góc theo độ và nhóm theta1/theta2/phi1/phi2 trước.
            % Hàm ẩn danh đổi sang radian và đưa về đúng thứ tự sáu cột của chương trình.
            cfg = @(q) [deg2rad(q(1)), deg2rad(q(3)), q(5), ...
                        deg2rad(q(2)), deg2rad(q(4)), q(6)];

            % Inline Function chuyển đổi tọa độ 2 góc đối diện [X1 Y1 Z1 X2 Y2 Z2] 
            % thành chuẩn hình hộp AABB [Xmin Ymin Zmin Xmax Ymax Zmax]
            % AABB được lưu [xmin,ymin,zmin,xmax,ymax,zmax]; min/max chuẩn hóa hai góc nhập vào.
            corners = @(q) [min(q(1:3), q(4:6)), max(q(1:3), q(4:6))];

            % 2. LỰA CHỌN KỊCH BẢN MÔ PHỎNG THEO ID
            % Chỉ chọn một môi trường; không chọn thuật toán và không ngẫu nhiên hóa vật cản.
            switch id
                % KỊCH BẢN 1: BỤC NÂNG Ở GIỮA HAI CẨU
                case 1
                    % Tọa độ gốc cẩu 1 và cẩu 2 [X, Y, Z] (mét) - Đặt cao Zbase = 1.5m
                    scenario.base_crane1 = [5 20 1.5]; 
                    scenario.base_crane2 = [35 20 1.5];
                    
                    % Chiều dài cần cẩu 1 (lb1), cần cẩu 2 (lb2) và dầm thép (lobj) (mét)
                    scenario.lb1 = 20; 
                    scenario.lb2 = 20; 
                    scenario.lobj = 18;
                    
                    % Cấu hình ban đầu Cstart (Dầm chạm đất tại Z = 0.05m)
                    scenario.Cstart = cfg([-30 30 55 55 17.83 17.83]);
                    
                    % Cấu hình đích Cend (Dầm hạ lên mặt bục nâng Z = 6.09m)
                    scenario.Cend = cfg([-120 120 70 70 14.20 14.20]);
                    
                    % Danh sách vật cản AABB: Bục nâng đặt tại X:[12.5->27.5], Y:[15->19], Z:[0->6]
                    scenario.obstacles = corners([12.5 15 0 27.5 19 6]);
                    
                    % Hướng xoay cẩu 2 (1: cùng chiều chuẩn, -1: đối xứng gương)
                    scenario.theta2_sign = 1;

                % KỊCH BẢN 2: HỆ THỐNG 3 TƯỜNG/BỤC CẢN PHỨC TẠP
                case 2
                    % Tọa độ gốc cẩu 1 và 2 đặt tại mặt đất Z = 0m
                    scenario.base_crane1 = [5 20 0]; 
                    scenario.base_crane2 = [35 20 0];
                    
                    % Chiều dài cần cẩu 1, 2 và dầm thép (mét)
                    scenario.lb1 = 20; 
                    scenario.lb2 = 20; 
                    scenario.lobj = 15;
                    
                    % Cstart: Dầm đặt nằm ngang song song theo trục Y=30m, Z=0.05m (Chạm đất phía sau)
                    scenario.Cstart = cfg([-36.87 36.87 51.32 51.32 15.56 15.56]);
                    
                    % Cend: Dầm được đặt nằm phẳng phơi trên mặt bục phía trước Y=16.5m, Z=5.05m
                    scenario.Cend = cfg([-115 115 65.55 65.55 12.96 12.96]);
                    
                    % 3 khối vật cản hình hộp AABB (Bục trước, Tường giữa cao 9m, Bục sau)
                    scenario.obstacles = [corners([12.5 18 0 27.5 15 5]); ...
                                         corners([17.5 22 0 22.5 20 9]); ...
                                         corners([12.5 26 0 27.5 24 6])];
                    scenario.theta2_sign = 1;

                % KỊCH BẢN 3: KHE HẸP GIỮA 2 BỨC TƯỜNG CAO 12M
                case 3
                    % Gốc cẩu 1 tại (0,20,0), Gốc cẩu 2 tại (35,20,0)
                    scenario.base_crane1 = [0 20 0]; 
                    scenario.base_crane2 = [35 20 0];
                    
                    % Cần cẩu dài 27m, dầm thép dài 16m
                    scenario.lb1 = 27; 
                    scenario.lb2 = 27; 
                    scenario.lobj = 16;
                    
                    % Cstart: Dầm nằm sát đất phía sau 2 bức tường
                    scenario.Cstart = cfg([-44.8 -44.8 60 60 23.20 23.20]);
                    
                    % Cend: Dầm gác 2 đầu lên đỉnh 2 bức tường cao 12m (B1=[9.52,12.53,12.19], B2=[25.52,12.53,12.19])
                    scenario.Cend = cfg([-123.6 -123.6 60.0 60.0 11.33 11.33]);
                    
                    % 2 Bức tường cao 12m dựng đứng tạo khe hẹp ở giữa
                    scenario.obstacles = [corners([9 2 0 10 22 12]); ...
                                         corners([25 2 0 26 22 12])];
                    
                    % Tích hợp hệ tọa độ đối xứng gương cho cẩu 2
                    scenario.theta2_sign = -1;

                otherwise
                    error('PaperScenarioLoader:UnknownScenario', 'Chỉ hỗ trợ kịch bản 1, 2, hoặc 3.');
            end

            % 3. ĐIỀU CHỈNH GIỚI HẠN CÁP TỜI MAX THEO CHIỀU DÀI CẦN CẨU
            % Chiều dài cáp tời tối đa của cẩu 1 và cẩu 2 bằng chiều dài cần cẩu tương ứng
            % Cập nhật giới hạn chiều dài cáp theo từng cẩu trước khi đóng gói scenario.
            lim.lh_max1 = scenario.lb1; 
            lim.lh_max2 = scenario.lb2;
            
            % Gán cấu trúc giới hạn vào thuộc tính crane_limits của scenario
            scenario.crane_limits = lim;
        end
    end
end
