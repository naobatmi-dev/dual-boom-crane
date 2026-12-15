% GEOMETRICPATHVALIDATOR - Kiểm tra TOÀN BỘ đường hình học N x 6.
% Trước hết kiểm tra từng node, sau đó từng cạnh và các mẫu nằm bên trong.
% report lưu trạng thái đạt, cạnh lỗi, số mẫu và góc nghiêng tĩnh lớn nhất đã thấy.
% Giới hạn độ chính xác là mật độ lấy mẫu; không phải phép chứng minh liên tục.
% Hàm được dùng khi nhận bước CHOMP và trước khi trả đường cuối.

classdef GeometricPathValidator
    methods (Static)
        function [ok,report]=validate(path,sys,cfg)
            ok=false;
            report=struct('valid',false,'reason','empty_or_invalid_path', ...
                'failed_edge',0,'checked_edges',0,'node_count',size(path,1), ...
                'checked_samples',0,'max_cable_tilt_deg',0,'max_beam_tilt_deg',0);
            if isempty(path)||size(path,2)~=6||any(~isfinite(path(:))),return;end
            % Cùng mật độ mạnh nhất cho đường khởi tạo, mỗi bước CHOMP và
            % lượt cuối: không nhận một đường rồi mới phát hiện lỗi do lấy mẫu dày hơn.
            audit=cfg;
            audit.edge_angle_step=min(cfg.edge_angle_step,cfg.geometry_audit_angle_step/2);
            audit.edge_hoist_step=min(cfg.edge_hoist_step,cfg.geometry_audit_hoist_step/2);
            audit.d_step=min(cfg.d_step,0.125);
            % Kiểm tra từng hàng trước để state tồn tại và thống kê các node trên đường.
            for k=1:size(path,1)
                [nodeOK,state]=validation.FeasibilityChecker.check(path(k,:),sys,audit);
                report.checked_samples=report.checked_samples+1;
                if ~nodeOK,report.reason='invalid_node';report.failed_edge=max(1,k-1);return;end
                report.max_cable_tilt_deg=max(report.max_cable_tilt_deg,rad2deg(max(abs([state.phi_h1,state.phi_h2]))));
                report.max_beam_tilt_deg=max(report.max_beam_tilt_deg,rad2deg(abs(state.phi_obj)));
            end
            % Kiểm tra cạnh cả khi hai mút đều đạt; tránh bỏ sót vùng ở giữa.
            for k=1:size(path,1)-1
                report.checked_edges=k;
                [edgeOK,inner]=validation.EdgeValidator.validateEdge(path(k,:),path(k+1,:),sys,audit);
                if ~edgeOK
                    report.reason='invalid_edge';report.failed_edge=k;return;
                end
                % Cập nhật thống kê tại cả các mẫu bên trong, không chỉ tại node cuối CHOMP.
                for j=1:size(inner,1)
                    [~,state]=validation.FeasibilityChecker.check(inner(j,:),sys,audit);
                    report.checked_samples=report.checked_samples+1;
                    report.max_cable_tilt_deg=max(report.max_cable_tilt_deg,rad2deg(max(abs([state.phi_h1,state.phi_h2]))));
                    report.max_beam_tilt_deg=max(report.max_beam_tilt_deg,rad2deg(abs(state.phi_obj)));
                end
            end
            % Chỉ đến đây khi không phát hiện vi phạm ở tất cả mẫu đã kiểm tra.
            ok=true;report.valid=true;report.reason='accepted_geometry';
        end
    end
end
