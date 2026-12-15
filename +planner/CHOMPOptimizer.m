% CHOMPOPTIMIZER - Cải thiện đường A* bằng tối ưu quỹ đạo có ràng buộc.
% Đầu vào rawPath: đường ban đầu N x 6. Đầu ra path: đường tối ưu cùng hai mút.
% U = w_s*F_smooth + w_o*F_obs. Không có F_inter riêng hay động lực học.
% F_smooth là bình phương sai phân BẬC MỘT, không phải bình phương gia tốc.
% F_obs cộng chi phí vật cản theo chiều dài chuyển động của các điểm thân cẩu.
% Gradient chỉ dự đoán hướng giảm: mỗi đề xuất phải được tính lại U và kiểm tra hình học.
% Mỗi lượt tối ưu giữ nguyên số node; accepted_steps là số lượt chấp nhận, không phải số node.

classdef CHOMPOptimizer
    methods (Static)
        function [path,info]=optimize(rawPath,sys,cfg)
            clock=tic;
            % Chèn node trên từng cạnh A*, giữ các đỉnh cũ để không cắt góc qua vật cản.
            path=planner.CHOMPOptimizer.densify(rawPath,cfg);
            % Không tối ưu từ đường ban đầu đã sai hình học ở mật độ kiểm tra cuối.
            [valid,~]=validation.GeometricPathValidator.validate(path,sys,cfg);
            if ~valid,error('CHOMPOptimizer:InvalidSeed','The initial A* path failed the dense geometric audit.');end
            if size(path,1)>cfg.chomp_max_waypoints
                error('CHOMPOptimizer:TooManyWaypoints','Increase chomp_max_waypoints or chomp_segment_step.');
            end
            % Chỉ thay đổi các hàng 2..n-1; hàng 1 và n là hai mút cố định.
            n=size(path,1);interior=2:n-1;
            % A (tên code: metric) là ma trận ba đường chéo 2,-1,-1 của chi phí làm mượt.
            % Đây là metric tối ưu, KHÔNG phải ma trận quán tính của cẩu.
            metric=[];
            if n>2
                metric=diag(2*ones(n-2,1));
                if n>3,metric=metric+diag(-ones(n-3,1),1)+diag(-ones(n-3,1),-1);end
            end
            % Tính U ban đầu. Mỗi hàng history chứa [U,F_smooth,F_obs] CHƯA nhân trọng số ở hai cột sau.
            [value,terms]=planner.CHOMPOptimizer.objective(path,sys,cfg,false);
            initial=value;history=[value,terms.smooth,terms.obstacle];
            accepted=0;reason='iteration_limit';
            % Mặc định projector=eye(6): sáu biến được điều chỉnh độc lập.
            % Chỉ ép phối hợp cũ khi người dùng chủ động bật tùy chọn tương ứng.
            % SVD lấy các hướng độc lập; projector chiếu một hướng 6D về không gian đó.
            projector=eye(6);
            if cfg.chomp_preserve_coordination
                basis=[(path(end,:)-path(1,:));[0 1 0 0 1 0];[0 0 1 0 0 1]]./cfg.configuration_scale;
                [U,S,~]=svd(basis','econ');keep=diag(S)>1e-10;
                projector=U(:,keep)*U(:,keep)';
            end
            % iteration đếm lượt thử tối ưu; có thể dừng sớm trước giới hạn cấu hình.
            for iteration=1:cfg.chomp_max_iterations
                if toc(clock)>cfg.chomp_timeout,reason='time_limit';break;end
                if n<=2,reason='no_interior_points';break;end
                % Gradient có kích thước n x 6 và được tính theo các biến ĐÃ CHUẨN HÓA.
                [~,~,gradient]=planner.CHOMPOptimizer.objective(path,sys,cfg,true);
                % Giải A*direction=-gradient bằng dấu \, không tính nghịch đảo tường minh.
                % Metric phân bố ảnh hưởng gradient trên nhiều node để bước sửa có tính liên kết.
                direction=-(metric\gradient(interior,:));
                % Mặc định không ép hai cẩu cùng nâng boom hoặc cùng thu cáp.
                direction=direction*projector;
                % Giới hạn biên độ để một lần thử không nhảy quá xa khỏi đường hiện tại.
                updateSize=max(abs(direction),[],'all');
                if ~isfinite(updateSize),error('CHOMPOptimizer:Numerics','Non-finite CHOMP direction.');end
                if updateSize<cfg.chomp_tolerance,reason='gradient_tolerance';break;end
                direction=direction*min(1,cfg.chomp_max_update/updateSize);
                changed=false;step=1;old=value;
                % Tìm bước: thử step=1 rồi 1/2,1/4,... khi đề xuất chưa đạt.
                for trial=1:cfg.chomp_line_search_steps
                    candidate=path;
                    % Nhân lại configuration_scale để đổi bước từ tọa độ chuẩn hóa về radian/mét.
                    candidate(interior,:)=candidate(interior,:)+step*direction.*cfg.configuration_scale;
                    % TÍNH LẠI chi phí thực tế. Gradient dự đoán giảm không bảo đảm bước hữu hạn sẽ giảm.
                    [cv,ct]=planner.CHOMPOptimizer.objective(candidate,sys,cfg,false);
                    % Điều kiện 1: chi phí mới nhỏ hơn. Điều kiện 2 bên trong: đường vẫn hợp lệ.
                    % Chỉ khi cả hai đạt mới ghi đè path và value.
                    if isfinite(cv) && cv<value-1e-10
                        [safe,~]=validation.GeometricPathValidator.validate(candidate,sys,cfg);
                        if safe
                            path=candidate;value=cv;terms=ct;changed=true;break;
                        end
                    end
                    % Nếu bước đầu chưa đạt, thử co các điểm về gần đường cũ bằng retract.
                    % Đường sau co vẫn phải giảm chi phí và vượt qua bộ kiểm tra.
                    if trial==1
                        candidate=planner.CHOMPOptimizer.retract(candidate,path,sys,cfg);
                        [cv,ct]=planner.CHOMPOptimizer.objective(candidate,sys,cfg,false);
                        if isfinite(cv) && cv<value-1e-10
                            [safe,~]=validation.GeometricPathValidator.validate(candidate,sys,cfg);
                            if safe,path=candidate;value=cv;terms=ct;changed=true;break;end
                        end
                    end
                    step=step/2;
                end
                % Dừng nếu không còn bước giảm hợp lệ; đây không phải chứng minh tối ưu toàn cục.
                if ~changed,reason='no_feasible_descent';break;end
                % Chỉ tăng số lượt được nhận và ghi history khi đã giữ đường mới.
                accepted=accepted+1;
                history(end+1,:)=[value,terms.smooth,terms.obstacle]; %#ok<AGROW>
                if cfg.verbose && (accepted==1 || mod(accepted,10)==0)
                    fprintf('[CHOMP] step %d | cost %.6f | %.1f s\n',accepted,value,toc(clock));
                    drawnow limitrate;
                end
                % Dừng khi mức cải thiện rất nhỏ, để tránh tính thêm nhưng hầu như không thay đổi.
                if old-value<cfg.chomp_tolerance*max(1,old),reason='cost_tolerance';break;end
            end
            info=struct('algorithm','CHOMP','accepted_steps',accepted,'reason',reason, ...
                'initial_objective',initial,'final_objective',value,'history',history, ...
                'seed_path',planner.CHOMPOptimizer.densify(rawPath,cfg), ...
                'elapsed_seconds',toc(clock),'waypoints',size(path,1));
        end
        % Co đề xuất về đường tham chiếu để xử lý các điểm/cạnh đang nằm sát biên hợp lệ.
        % Việc co này không tự bảo đảm tối ưu; optimize còn chấm lại U và kiểm tra toàn đường.
        function candidate=retract(candidate,reference,sys,cfg)
            % Khóa hai mút. Các phép trung bình phía sau giữ chúng tại chỗ vì bằng tham chiếu.
            candidate([1 end],:)=reference([1 end],:);
            % Một node không đạt sẽ được kéo nửa bước về cấu hình hợp lệ trước đó.
            for k=2:size(candidate,1)-1
                for attempt=1:8
                    if validation.FeasibilityChecker.check(candidate(k,:),sys,cfg),break;end
                    candidate(k,:)=(candidate(k,:)+reference(k,:))/2;
                end
                if ~validation.FeasibilityChecker.check(candidate(k,:),sys,cfg)
                    candidate(k,:)=reference(k,:);
                end
            end
            audit=cfg;audit.edge_angle_step=min(cfg.edge_angle_step,cfg.geometry_audit_angle_step/2);
            audit.edge_hoist_step=min(cfg.edge_hoist_step,cfg.geometry_audit_hoist_step/2);
            audit.d_step=min(cfg.d_step,0.125);
            % Sửa cả cạnh, vì hai node hợp lệ vẫn có thể có đoạn nối xuyên vật cản.
            for sweep=1:3
                changed=false;
                for k=1:size(candidate,1)-1
                    if validation.EdgeValidator.validateEdge(candidate(k,:),candidate(k+1,:),sys,audit),continue;end
                    changed=true;
                    for attempt=1:5
                        candidate(k:k+1,:)=(candidate(k:k+1,:)+reference(k:k+1,:))/2;
                        if validation.EdgeValidator.validateEdge(candidate(k,:),candidate(k+1,:),sys,audit),break;end
                    end
                    if ~validation.EdgeValidator.validateEdge(candidate(k,:),candidate(k+1,:),sys,audit)
                        candidate(k:k+1,:)=reference(k:k+1,:);
                    end
                end
                if ~changed,break;end
            end
        end
        % Chia từng cạnh theo khoảng cách chuẩn hóa; không bỏ góc rẽ của đường A*.
        function path=densify(raw,cfg)
            path=raw(1,:);
            for k=1:size(raw,1)-1
                count=max(1,ceil(norm((raw(k+1,:)-raw(k,:))./cfg.configuration_scale)/cfg.chomp_segment_step));
                path=[path;raw(k,:)+(1:count)'/count.*(raw(k+1,:)-raw(k,:))]; %#ok<AGROW>
            end
        end
        % Tính hàm mục tiêu; needGradient=false chỉ chấm điểm để tiết kiệm tính.
        % needGradient=true trả thêm gradient đối với từng tọa độ chuẩn hóa.
        function [value,terms,gradient]=objective(path,sys,cfg,needGradient)
            if nargin<4,needGradient=false;end
            n=size(path,1);gradient=zeros(n,6);
            % ./ chia từng cột theo đúng thang đo; tránh trộn trực tiếp đơn vị radian và mét.
            X=path./cfg.configuration_scale;
            % diff(X) lấy X(k+1)-X(k). Bình phương và cộng cho toàn bộ cạnh/sáu cột.
            smooth=0.5*sum(diff(X).^2,'all');
            % Mỗi ô lưu các điểm thân hệ tại một node; gc là gradient chi phí theo XYZ.
            % gp sẽ cộng gradient của toàn hàm F_obs theo các điểm thân tại từng node.
            positions=cell(n,1);cost=positions;gc=positions;gp=positions;
            for k=1:n
                [positions{k},valid]=planner.CraneGeometry.bodyPoints(path(k,:),sys,cfg);
                if ~valid
                    value=inf;terms=struct('smooth',smooth,'obstacle',inf);return;
                end
                [cost{k},gc{k}]=planner.CraneGeometry.obstacleCost(positions{k},sys,cfg);
                if needGradient,gp{k}=zeros(size(positions{k}));end
            end
            obstacle=0;weight=1/cfg.chomp_body_samples;
            % Xấp xỉ tích phân đường: chi phí trung bình hai đầu nhân chiều dài chuyển động.
            % Do đó đi nhanh qua vật cản trong tham số hóa không tự làm mất chi phí đường.
            for k=1:n-1
                delta=positions{k+1}-positions{k};
                % Số 1e-12 tránh chia 0 khi một điểm thân không chuyển động.
                lengths=sqrt(sum(delta.^2,2)+1e-12);
                average=(cost{k}+cost{k+1})/2;
                obstacle=obstacle+weight*sum(average.*lengths);
                if needGradient
                    unit=delta./lengths;
                    % Quy tắc đạo hàm tích: vừa đạo hàm c(x), vừa đạo hàm chiều dài đoạn.
                    % Hai đầu một đoạn có dấu ngược ở phần hướng unit.
                    gp{k}=gp{k}+weight*(0.5*lengths.*gc{k}-average.*unit);
                    gp{k+1}=gp{k+1}+weight*(0.5*lengths.*gc{k+1}+average.*unit);
                end
            end
            % Ghép hai chi phí thành U bằng trọng số trong PlannerConfig.
            value=cfg.chomp_smooth_weight*smooth+cfg.chomp_obstacle_weight*obstacle;
            terms=struct('smooth',smooth,'obstacle',obstacle);
            if ~needGradient || n<=2,return;end
            % Đạo hàm F_smooth tại node i là 2*X_i-X_(i-1)-X_(i+1).
            gradient(2:n-1,:)=cfg.chomp_smooth_weight*(2*X(2:n-1,:)-X(1:n-2,:)-X(3:n,:));
            % Nhiễu nhỏ trong tọa độ chuẩn hóa để tính Jacobian của điểm thân cẩu.
            delta=cfg.chomp_finite_difference;
            for k=2:n-1
                for j=1:6
                    plus=path(k,:);minus=plus;
                    plus(j)=plus(j)+delta*cfg.configuration_scale(j);
                    minus(j)=minus(j)-delta*cfg.configuration_scale(j);
                    [pp,okp]=planner.CraneGeometry.bodyPoints(plus,sys,cfg);
                    [pm,okm]=planner.CraneGeometry.bodyPoints(minus,sys,cfg);
                    % Sai phân trung tâm khi cả hai phía giải được; dùng một phía khi chỉ còn một nghiệm.
                    if okp && okm
                        jac=(pp-pm)/(2*delta);
                    elseif okp
                        jac=(pp-positions{k})/delta;
                    elseif okm
                        jac=(positions{k}-pm)/delta;
                    else
                        jac=zeros(size(positions{k}));
                    end
                    % Quy tắc chuỗi: gradient theo XYZ nhân Jacobian XYZ theo biến cấu hình.
                    % Cộng vào gradient làm mượt để có gradient tổng U.
                    gradient(k,j)=gradient(k,j)+cfg.chomp_obstacle_weight*sum(gp{k}.*jac,'all');
                end
            end
        end
    end
end
