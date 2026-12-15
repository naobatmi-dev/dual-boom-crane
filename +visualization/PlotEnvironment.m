% PLOTENVIRONMENT - Dựng nền hình 3D: hai chân cẩu và các hộp vật cản.
% Không tham gia A*, CHOMP hay kiểm tra đường đi; chỉ đọc hình học từ sys.
% plotBox dùng tám đỉnh và sáu mặt để vẽ một hộp chữ nhật.
% Giới hạn khung ban đầu lấy theo môi trường; PlotPlanningResult mở rộng
% khung theo các tư thế thực để không cắt mất vị trí đầu/cuối của dầm.

classdef PlotEnvironment
    methods (Static)
        % 1. HÀM VẼ TOÀN BỘ MÔI TRƯỜNG 3D (plotEnv)
        function plotEnv(craneSystem)
            % Tạo cửa sổ Figure mới tên 'Dual Crane Path Planning (3D Interactive)'
            figure('Name', 'Dual Crane Path Planning (3D Interactive)', 'NumberTitle', 'off', 'Color', 'w');
            hold on; grid on; axis equal;
            
            % Đặt góc quan sát 3D mặc định (azimuth = -37.5 độ, elevation = 30 độ)
            view(-37.5, 30);
            xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
            
            % Kích hoạt thanh công cụ camera xoay/zoom chuột tương tác
            cameratoolbar('Show');
            cameratoolbar('SetMode', 'orbit');
            rotate3d on;
            
            % VẼ CHÂN ĐẾ NỀN VÀ CỘT CẨU 1 VÀ 2
            % Vẽ tấm nền chân đế Cẩu 1 màu xanh sẫm
            visualization.PlotEnvironment.plotBox([craneSystem.base1(1)-4, craneSystem.base1(2)-1, 0, craneSystem.base1(1)+4, craneSystem.base1(2)+1, 0.5], [0.08 0.35 0.12]);
            
            % Vẽ tấm nền chân đế Cẩu 2 màu xanh sẫm
            visualization.PlotEnvironment.plotBox([craneSystem.base2(1)-4, craneSystem.base2(2)-1, 0, craneSystem.base2(1)+4, craneSystem.base2(2)+1, 0.5], [0.08 0.35 0.12]);
            
            % Vẽ cột cẩu thẳng đứng nếu chân cẩu được nâng cao Zbase > 0
            if craneSystem.base1(3) > 0
                plot3([craneSystem.base1(1), craneSystem.base1(1)], [craneSystem.base1(2), craneSystem.base1(2)], [0, craneSystem.base1(3)], 'k-', 'LineWidth', 4);
            end
            if craneSystem.base2(3) > 0
                plot3([craneSystem.base2(1), craneSystem.base2(1)], [craneSystem.base2(2), craneSystem.base2(2)], [0, craneSystem.base2(3)], 'k-', 'LineWidth', 4);
            end
            
            % Vẽ khớp bản lề quay cẩu (Pivot point) màu đen hình tam giác
            plot3(craneSystem.base1(1), craneSystem.base1(2), craneSystem.base1(3), 'k^', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
            plot3(craneSystem.base2(1), craneSystem.base2(2), craneSystem.base2(3), 'k^', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
            
            % VẼ DÁNH SÁCH CÁC KHỐI VẬT CẢN AABB (Tường, bục nâng)
            obs = craneSystem.obstacles;
            for i = 1:size(obs, 1)
                % Vẽ khối hộp AABB màu cam [0.82 0.35 0.02]
                visualization.PlotEnvironment.plotBox(obs(i,:), [0.82 0.35 0.02]);
            end
            
            % CĂN CHỈNH GIỚI HẠN CÁC TRỤC TỌA ĐỘ 3D (xlim, ylim, zlim)
            % Gom vị trí chân cẩu và các góc hộp để ước lượng khung nhìn ban đầu.
            corners = [craneSystem.base1; craneSystem.base2];
            for i = 1:size(obs, 1)
                corners = [corners; obs(i, 1:3); obs(i, 4:6)];
            end
            padding = 5; % Khoảng lề đệm 5 mét
            xlim([min(corners(:, 1)) - padding, max(corners(:, 1)) + padding]);
            ylim([min(corners(:, 2)) - padding, max(corners(:, 2)) + padding]);
            zlim([0, max([corners(:, 3); craneSystem.base1(3) + craneSystem.lb1; ...
                craneSystem.base2(3) + craneSystem.lb2]) + padding]);
        end
        
        % 2. HÀM VẼ MỘT KHỐI HỘP NỔI 3D PATCH (plotBox)
        function plotBox(box, color)
            x = [box(1) box(4) box(4) box(1) box(1) box(4) box(4) box(1)];
            y = [box(2) box(2) box(5) box(5) box(2) box(2) box(5) box(5)];
            z = [box(3) box(3) box(3) box(3) box(6) box(6) box(6) box(6)];
            % Mỗi hàng là bốn chỉ số đỉnh tạo thành một mặt của hộp.
            faces = [1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8; 1 2 3 4; 5 6 7 8];
            patch('Vertices', [x' y' z'], 'Faces', faces, 'FaceColor', color, ...
                'FaceAlpha', 0.82, 'EdgeColor', color * 0.65);
        end
    end
end
