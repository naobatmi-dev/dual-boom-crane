% ANIMATEPATH - Vẽ chồng một số tư thế cẩu trên đường đi trong không gian XYZ.
% Đây là HÌNH TƯ THẾ TĨNH CHỒNG NHAU, không phải hoạt ảnh theo thời gian.
% Đường path N x 6 đã được kiểm tra; hàm vẽ không thay đổi kết quả tìm đường.
% Chỉ vẽ tối đa 14 tư thế để tránh hình quá dày. 14 không phải số node của CHOMP.
% Nội suy hiển thị hiện kế thừa bước Euclid 0.35 trộn đơn vị của bản cũ;
% nó chỉ phục vụ đồ họa, không thay mật độ kiểm tra hình học của bộ lập kế hoạch.
% PlotPlanningResult còn vẽ đường tâm qua các node kết quả để so sánh A*/CHOMP.

classdef AnimatePath
    methods (Static)
        % 1. HÀM CHÍNH MÔ PHỎNG VỆT CHUYỂN ĐỘNG 3D (animate)
        function animate(path, craneSystem, cfg)
            if nargin < 3, cfg = config.PlannerConfig(); end
            
            % Chia nhỏ đoạn để hiển thị; ngưỡng 0.35 là quy tắc vẽ kế thừa.
            % Chèn mẫu tuyến tính để chọn các tư thế hiển thị; không làm cong các góc gãy.
            densePath = visualization.AnimatePath.interpolatePath(path, 0.35);
            
            % Trích xuất tối đa 14 khung hình đại diện tiêu biểu (Static Sweep)
            % Chọn đều tối đa 14 chỉ số từ đường hiển thị đã nội suy.
            nFrames = min(14, max(6, size(densePath, 1)));
            frameIdx = unique(round(linspace(1, size(densePath, 1), nFrames)));
            centers = zeros(numel(frameIdx), 3);
            
            % Định nghĩa bảng màu cơ khí
            green = [0.05 0.42 0.12]; % Màu xanh lá đại diện cho Cần cẩu (Boom)
            cable = [0.10 0.22 0.12]; % Màu xanh đậm đại diện cho Cáp tời (Cable)
            brown = [0.55 0.25 0.04]; % Màu nâu đại diện cho Thanh dầm thép (Girder)

            % Vòng lặp vẽ 14 khung hình đại diện
            % Tại mỗi tư thế: tính A1/A2, giải tư thế treo, tính B1/B2 rồi vẽ năm bộ phận.
            for k = 1:numel(frameIdx)
                i = frameIdx(k);
                conf = densePath(i, :);
                
                % Tính vị trí 3D đỉnh cần A1, A2
                [A1, A2] = kinematics.ForwardKinematics.computeBoomEnds(conf, craneSystem);
                
                % Giải tư thế cân bằng vật lý cáp treo tìm điểm B1, B2
                [valid, B1, B2] = visualization.AnimatePath.pose( ...
                    conf, A1, A2, craneSystem, cfg);
                if ~valid, continue; end

                % 1. Vẽ Cần cẩu 1 và Cần cẩu 2 màu xanh lá
                plot3([craneSystem.base1(1) A1(1)], [craneSystem.base1(2) A1(2)], ...
                    [craneSystem.base1(3) A1(3)], '-', 'Color', green, 'LineWidth', 2.0);
                plot3([craneSystem.base2(1) A2(1)], [craneSystem.base2(2) A2(2)], ...
                    [craneSystem.base2(3) A2(3)], '-', 'Color', green, 'LineWidth', 2.0);
                
                % 2. Vẽ Cáp tời 1 và Cáp tời 2 màu xanh đậm
                plot3([A1(1) B1(1)], [A1(2) B1(2)], [A1(3) B1(3)], '-', 'Color', cable, 'LineWidth', 0.8);
                plot3([A2(1) B2(1)], [A2(2) B2(2)], [A2(3) B2(3)], '-', 'Color', cable, 'LineWidth', 0.8);
                
                % 3. Vẽ Thanh dầm thép nâng màu nâu
                plot3([B1(1) B2(1)], [B1(2) B2(2)], [B1(3) B2(3)], '-', 'Color', brown, 'LineWidth', 2.8);
                
                % Lưu lại tọa độ tâm dầm O = (B1 + B2) / 2
                centers(k, :) = ((B1 + B2) / 2)';
            end

            % 4. Vẽ đường vệt bay màu đỏ nối các tâm dầm thép
            validCenters = any(centers, 2);
            plot3(centers(validCenters, 1), centers(validCenters, 2), centers(validCenters, 3), ...
                'r-', 'LineWidth', 2.3);
            
            % Kích hoạt thanh công cụ xoay/zoom chuột 3D tương tác
            rotate3d on;
            cameratoolbar('Show');
            cameratoolbar('SetMode', 'orbit');
            drawnow;
        end

        % 2. HÀM NỘI SUY ĐƯỜNG ĐI ĐÀY DẶN (interpolatePath)
        % Giữ các đỉnh cũ và thêm điểm trên đoạn; số điểm tăng nhưng hình học đoạn không đổi.
        function densePath = interpolatePath(path, step)
            densePath = path(1, :);
            for k = 1:size(path, 1)-1
                n = max(1, ceil(norm(path(k+1,:) - path(k,:)) / step));
                for j = 1:n
                    densePath(end+1, :) = path(k,:) + (j / n) * (path(k+1,:) - path(k,:));
                end
            end
        end

        % 3. HÀM TÍNH TƯ THẾ CÂN BẰNG TĨNH DẦM (pose)
        % Tính tư thế treo từ chính cấu hình, không gán dầm theo một quỹ đạo XYZ độc lập.
        function [valid, B1, B2] = pose(conf, A1, A2, craneSystem, cfg)
            % Chiếu 3D về mặt phẳng 2D đứng
            [x1,z1,x2,z2] = kinematics.ForwardKinematics.compute2DPlaneCoords(A1,A2);
            
            % Giải thế năng tối thiểu cáp treo
            [valid,state] = kinematics.SuspensionSolver.solve(x1,z1,x2,z2, ...
                conf(3),conf(6),craneSystem.lobj,cfg.phi_h_max);
            
            if valid
                % Lấy tọa độ 3D hai đầu dầm B1, B2
                [B1,B2] = validation.EdgeValidator.getB1B2(conf,state,craneSystem);
            else
                B1 = []; B2 = [];
            end
        end
    end
end
