% CONFIGURATIONSPACE6D - Lưới trực tiếp sáu biến, không dùng p,a,h.
% C=[theta1,phi1,lh1,theta2,phi2,lh2]; mỗi trục có miền và số mức riêng.
% Mặc định [13 11 9 13 11 9] -> 1.656.369 tổ hợp tiềm năng.
% Bước danh định bằng 1/2 lưới cũ [7 6 5 7 6 5], miền giữ nguyên.
% Chỉ tạo sáu vector trục và hướng đi, KHÔNG tạo toàn bộ tích Descartes.
classdef ConfigurationSpace6D
    methods (Static)
        function chart=create(start,goal,sys,cfg)
            start=start(:)';goal=goal(:)';
            step=cfg.astar_grid_step;margin=cfg.astar_search_margin;
            levels=cfg.astar_grid_levels;
            if ~isempty(levels) && (~isnumeric(levels) || ~isreal(levels) || ...
                    ~isvector(levels) || numel(levels)~=6 || any(~isfinite(levels)) || ...
                    any(levels<2) || any(levels~=floor(levels)))
                error('ConfigurationSpace6D:InvalidConfig','Grid levels must be six integer counts >=2, or empty for fixed-step mode.');
            end
            if ~isempty(levels),levels=levels(:)';end
            if ~isnumeric(step) || ~isreal(step) || ~isvector(step) || numel(step)~=6 || ...
                    any(~isfinite(step)) || any(step<=0) || ...
                    ~isnumeric(margin) || ~isreal(margin) || ~isvector(margin) || numel(margin)~=6 || ...
                    any(~isfinite(margin)) || any(margin<0)
                error('ConfigurationSpace6D:InvalidConfig','Grid steps must be positive and margins nonnegative six-element vectors.');
            end
            step=step(:)';margin=margin(:)';
            lim=sys.limits;
            lower=[lim.theta_min,lim.phi_min,lim.lh_min,lim.theta_min,lim.phi_min,lim.lh_min];
            upper=[lim.theta_max,lim.phi_max,lim.lh_max1,lim.theta_max,lim.phi_max,lim.lh_max2];
            chart.lower=max(lower,min(start,goal)-margin);
            chart.upper=min(upper,max(start,goal)+margin);
            chart.axes=cell(1,6);chart.start_sub=zeros(1,6);chart.goal_sub=zeros(1,6);
            for j=1:6
                if ~isempty(levels)
                    % Chia đều sơ bộ, rồi GHIM start/goal vào các mức có sẵn.
                    % Không thêm mức ngoài ngân sách. Vì ghim hai mút, khoảng
                    % cách cuối cùng giữa các mức có thể không đều nhau.
                    values=planner.ConfigurationSpace6D.axisLevels( ...
                        chart.lower(j),chart.upper(j),start(j),goal(j),levels(j));
                    step(j)=(chart.upper(j)-chart.lower(j))/max(1,numel(values)-1);
                else
                    % Chế độ bước cố định tùy chọn: neo tại start, thêm goal.
                    first=ceil((chart.lower(j)-start(j))/step(j)-1e-10);
                    last=floor((chart.upper(j)-start(j))/step(j)+1e-10);
                    values=start(j)+(first:last)*step(j);
                    [distance,index]=min(abs(values-goal(j)));
                    if distance<1e-10 && values(index)~=start(j)
                        values(index)=goal(j);
                    else
                        values=sort(unique([values,goal(j)]));
                    end
                end
                chart.axes{j}=values;
                [~,chart.start_sub(j)]=min(abs(values-start(j)));
                [~,chart.goal_sub(j)]=min(abs(values-goal(j)));
            end
            chart.dimensions=cellfun(@numel,chart.axes);
            chart.potential_states=prod(double(chart.dimensions));
            chart.step=step; % Bước DANH ĐỊNH, không phải giới hạn bước thực sau ghim.
            chart.min_step=zeros(1,6);chart.max_step=zeros(1,6);
            for j=1:6
                gaps=diff(chart.axes{j});
                if ~isempty(gaps),chart.min_step(j)=min(gaps);chart.max_step(j)=max(gaps);end
            end
            chart.requested_levels=levels;
            % Mỗi biến tăng/giảm riêng một mức -> 12 hướng cơ bản.
            chart.moves=[eye(6);-eye(6)];
            if cfg.astar_pair_moves
                % Hướng chéo bổ sung, không bắt buộc hai cẩu phải cùng thay đổi.
                for i=1:5
                    for j=i+1:6
                        for a=[-1 1]
                            for b=[-1 1]
                                move=zeros(1,6);move(i)=a;move(j)=b;
                                chart.moves(end+1,:)=move; %#ok<AGROW>
                            end
                        end
                    end
                end
            elseif cfg.astar_crane_pair_moves
                % Lựa chọn quay/nâng/thu cáp hai bên cùng lúc (cả cùng và ngược
                % chiều), KHÔNG bỏ các hướng một biến. Không hạn chế miền 6D.
                pairs=[1 4;2 5;3 6];
                for k=1:size(pairs,1)
                    for a=[-1 1]
                        for b=[-1 1]
                            move=zeros(1,6);move(pairs(k,1))=a;move(pairs(k,2))=b;
                            chart.moves(end+1,:)=move; %#ok<AGROW>
                        end
                    end
                end
            end
        end
        function values=axisLevels(lower,upper,start,goal,count)
            % Giữ hai biên miền và hai mút. Chọn các ô nội bộ gần start/goal
            % nhất theo tổng bình phương sai lệch, rồi thay đúng giá trị mút.
            % Một tổ hợp chọn ô có thứ tự để start/goal không đè lên cùng một ô.
            if lower==upper,values=lower;return;end
            values=unique(linspace(lower,upper,count));
            anchors=unique([start,goal]);
            anchors=anchors(anchors>lower & anchors<upper);
            if isempty(anchors),return;end
            slots=2:numel(values)-1;
            if numel(slots)<numel(anchors)
                error('ConfigurationSpace6D:InvalidConfig','Too few axis levels to preserve bounds and both exact endpoints.');
            end
            choices=nchoosek(slots,numel(anchors));
            costs=sum((values(choices)-anchors).^2,2);
            % MATLAB có thể trả vector hàng khi chỉ có một anchor.
            if numel(anchors)==1,costs=(values(choices(:))-anchors).^2;end
            [~,best]=min(costs);
            selected=choices(best,:);
            values(selected)=anchors;
            values=sort(values);
            if numel(unique(values))~=numel(values)
                error('ConfigurationSpace6D:InvalidConfig','Axis levels collapsed; use a smaller count or a wider range.');
            end
        end
        function q=configuration(chart,sub)
            q=zeros(1,6);
            for j=1:6,q(j)=chart.axes{j}(sub(j));end
        end
        function key=key(sub)
            % Khóa sáu chỉ số; không phụ thuộc tích số mức của toàn lưới.
            key=sprintf('%d,',sub);
        end
    end
end
