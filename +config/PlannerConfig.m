classdef PlannerConfig
    % PLANNERCONFIG - Các tham số dùng chung của A* + CHOMP.
    %
    % Cách dùng:
    %   cfg = config.PlannerConfig();
    %   cfg.chomp_obstacle_weight = 0.30;
    %   [path,info] = run_case(3,true,cfg);
    %
    % cfg là đối tượng kiểu giá trị: gán audit=cfg tạo bản cấu hình riêng;
    % thay mật độ kiểm tra của audit không làm thay đổi cfg của người gọi.
    % Góc dùng radian, chiều dài dùng mét. Chỉ xét hình học và tư thế tĩnh;
    % không có phương trình swing động, lực căng hay thời gian thực hiện.
    properties
        % MÔ HÌNH HÌNH HỌC VÀ MẬT ĐỘ KIỂM TRA
        d_step = 1.0                  % Bước dịch chuyển đầu dầm dùng để chia cạnh (m).
        phi_h_max = deg2rad(10)        % Giới hạn góc nghiêng TĨNH của cáp.
        phi_obj_max = deg2rad(10)      % Giới hạn góc nghiêng TĨNH của dầm.
        collision_clearance = 0.10    % Đệm phụ so với mô hình va chạm gốc (m).
        % Lưu ý: bộ kiểm tra gốc thu nhỏ hộp vật cản 0.25 m để cho phép
        % đặt dầm lên bục. Đệm 0.10 m làm mức thu nhỏ thực tế còn 0.15 m;
        % không được diễn giải thành khoảng hở 0.10 m so với hộp gốc.
        configuration_scale = [deg2rad(30),deg2rad(15),3,deg2rad(30),deg2rad(15),3]
        % Sáu thang đo trên tương ứng [theta1,phi1,lh1,theta2,phi2,lh2].
        % Chia cấu hình cho thang đo trước khi tính khoảng cách/chi phí,
        % tránh cộng trực tiếp một thay đổi tính bằng radian với một thay đổi mét.
        edge_angle_step = deg2rad(1)   % Bước góc lớn nhất khi lấy mẫu một cạnh.
        edge_hoist_step = 0.20         % Bước chiều dài cáp lớn nhất (m).

        % LƯỚI SÁU BIẾN ĐỘC LẬP: [theta1,phi1,lh1,theta2,phi2,lh2].
        % Không còn p,a,h. Hai mút chính xác được ghim vào mỗi trục.
        % Giảm bước DANH ĐỊNH còn 1/2 so với [7,6,5,7,6,5]:
        % n_mới = 2*(n_cũ-1)+1 -> [13,11,9,13,11,9].
        % Tổng 1.656.369 tổ hợp tiềm năng; không tạo/lưu hết ngay từ đầu.
        % Bước thực có thể không đều vì giữ chính xác hai mút.
        astar_grid_levels = [13,11,9,13,11,9]
        % Chỉ dùng bước cố định dưới đây khi đặt astar_grid_levels=[].
        % Không thể vừa giữ bước rất nhỏ vừa giữ toàn miền chỉ khoảng 50k node.
        astar_grid_step = [deg2rad(3),deg2rad(1),0.4,deg2rad(3),deg2rad(1),0.4]
        % Miền mỗi trục bao hai mút và thêm margin, cắt theo giới hạn cơ khí.
        astar_search_margin = [deg2rad(15),deg2rad(18),12,deg2rad(15),deg2rad(18),12]
        astar_pair_moves = false      % 12 hướng một biến; true: thêm 60 hướng hai biến.
        astar_crane_pair_moves = true % Thêm 12 hướng cho cặp quay/nâng/cáp, vẫn giữ hướng độc lập.
        astar_goal_direction_move = true % Thêm một bước lân cận nhiều biến hướng đích, không ép phối hợp.
        astar_goal_direction_variants = true % Cho từng biến lệch riêng khỏi hướng đích, giảm đường bậc thang.
        astar_goal_connector = true   % Thử cạnh thẳng tới đích, kiểm tra dày toàn cạnh.
        astar_heuristic_weight = 1     % 1: A*; >1: Weighted A*, không bảo đảm nhỏ nhất.
        astar_max_expansions = 12000   % Giới hạn số lượt mở rộng node.
        astar_max_states = 150000      % Chặn bộ nhớ; chỉ lưu các node thực sự được xét.
        astar_timeout = 180           % Lưới bước /2 cần thêm thời gian; vẫn chặn chạy quá lâu.
        astar_log_interval = 200      % In tiến độ sau mỗi 200 lượt mở rộng.
        % Không cấp phát prod(dimensions) hàng cho toàn bộ không gian sáu chiều.

        % TỐI ƯU CHOMP: U = w_s*F_smooth + w_o*F_obs
        chomp_max_iterations = 45     % Số lượt tối ưu tối đa, không phải số node.
        chomp_max_waypoints = 220     % Chặn đường quá nhiều node để giới hạn tải tính.
        chomp_segment_step = 0.20     % Bước chèn node, tính theo cấu hình chuẩn hóa.
        chomp_smooth_weight = 1       % w_s: mức ưu tiên chi phí làm mượt.
        chomp_obstacle_weight = 0.08  % w_o: mức ưu tiên chi phí gần vật cản.
        chomp_clearance = 0.60        % Khoảng tác dụng của hàm phạt mềm (m).
        % chomp_clearance là vùng tạo gradient, khác collision_clearance
        % là đệm phụ trong phép kiểm tra hình học bắt buộc.
        chomp_body_samples = 17       % Số điểm trên MỖI bộ phận: tổng 5*17 điểm.
        chomp_finite_difference = 1e-4% Nhiễu chuẩn hóa để xấp xỉ Jacobian thân cẩu.
        chomp_max_update = 0.12       % Giới hạn biên độ cập nhật cấu hình chuẩn hóa.
        chomp_preserve_coordination = false % CHOMP được sửa độc lập đủ sáu biến.
        chomp_line_search_steps = 12  % Số lần thử giảm bước khi đề xuất chưa đạt.
        chomp_tolerance = 1e-6        % Ngưỡng dừng vì hướng nhỏ hoặc giảm chi phí ít.
        chomp_timeout = 90            % Giới hạn thời gian tối ưu (giây máy tính).

        % KIỂM TRA ĐƯỜNG CUỐI: lấy mẫu nhỏ bước hơn so với mức thông thường.
        geometry_audit_angle_step = deg2rad(0.25)
        geometry_audit_hoist_step = 0.05
        % Bộ kiểm tra dùng nửa hai bước trên cho CẢ nhận bước CHOMP và lượt cuối.
        % Lượt độc lập giữ mật độ dày đó, bỏ đệm phụ, không tắt collision.
        verbose = true                % true: in tiến độ; false: chạy ít thông báo.
    end
end
