% PLOTPLANNINGRESULT - Mặc định tạo BỐN cửa sổ cho mỗi trường hợp.
% Hình 1: mô hình hai cẩu nâng dầm trong XYZ (các tư thế tĩnh vẽ chồng).
% Hình 2: cẩu 1 [theta1,phi1,lh1]; hình 3: cẩu 2 [theta2,phi2,lh2].
% Hình 4: lịch sử chi phí U của CHOMP, không phải một quỹ đạo XYZ.
% Đồ thị cấu hình không phải đường tâm dầm XYZ. Trục vòng lặp ở hình chi phí
% không phải thời gian hay số node. Mỗi chấm chi phí đại diện cho cả đường.
% Các điểm xám đậm là node A* đã mở rộng, không phải toàn bộ lưới 6D.
% Chấm đỏ đánh dấu từng node CHOMP thật; không chèn node giả để hiển thị.

classdef PlotPlanningResult
    methods (Static)
        function figures=show(path,info,sys,cfg,scenarioId)
            % Đặt nhãn riêng theo trường hợp để chạy lại chỉ đóng hình cũ của trường hợp đó.
            tag=sprintf('AStarCHOMPCase%d',scenarioId);
            close(findall(groot,'Type','figure','Tag',tag));
            figures=gobjects(1,4);
            figures(1)=visualization.PlotPlanningResult.showWorkspace(path,info,sys,cfg,scenarioId);
            % Gom hình XYZ vào cùng nhóm để chạy lại không nhân đôi cửa sổ.
            set(figures(1),'Tag',tag);
            for craneId=1:2
                figures(craneId+1)=visualization.PlotPlanningResult.showCrane( ...
                    path,info,scenarioId,craneId,tag);
            end
            % Hình thứ tư chỉ biểu diễn U sau mỗi lượt cập nhật được nhận.
            figures(4)=figure('Name',sprintf('Case %d - CHOMP cost',scenarioId), ...
                'NumberTitle','off','Tag',tag,'Color','w','Position',[180 160 850 620]);
            ax=axes('Parent',figures(4));h=info.chomp.history;
            plot(ax,0:size(h,1)-1,h(:,1),'o-','LineWidth',1.8,'Tag','CHOMPCostHistory');
            grid(ax,'on');box(ax,'on');
            xlabel(ax,'Accepted CHOMP iteration');ylabel(ax,'Weighted objective U');
            title(ax,{sprintf('Case %d | CHOMP cost: %.6f -> %.6f',scenarioId,h(1,1),h(end,1)), ...
                sprintf('%d accepted steps | Stop: %s',info.chomp.accepted_steps,info.chomp.reason)}, ...
                'Interpreter','none');
            for k=1:numel(figures)
                setappdata(figures(k),'PlanningInfo',info);
                visualization.PlotPlanningResult.styleFigure(figures(k));
            end
            drawnow;
        end
        % Vẽ hai cẩu và dầm trong XYZ; được show gọi cho cửa sổ đầu tiên.
        function fig=showWorkspace(path,info,sys,cfg,scenarioId)
            tag=sprintf('AStarCHOMPCase%dXYZ',scenarioId);
            close(findall(groot,'Type','figure','Tag',tag));
            visualization.PlotEnvironment.plotEnv(sys);
            fig=gcf;
            set(fig,'Name',sprintf('Case %d - A* + CHOMP - 3D geometry',scenarioId), ...
                'NumberTitle','off','Tag',tag,'Color','w');
            % Vẽ các tư thế trước, sau đó chồng đường tâm A* và CHOMP để so sánh.
            visualization.AnimatePath.animate(path,sys,cfg);
            raw=visualization.PlotPlanningResult.centers(info.raw_path,sys,cfg);
            final=visualization.PlotPlanningResult.centers(path,sys,cfg);
            hr=plot3(raw(:,1),raw(:,2),raw(:,3),'--','Color',[0.15 0.35 0.85],'LineWidth',1.8);
            hf=plot3(final(:,1),final(:,2),final(:,3),'-','Color',[0.9 0.12 0.08],'LineWidth',2.5);
            legend([hr,hf],{'A* initial path','After CHOMP'},'Location','best');
            title(sprintf('Case %d | %s + CHOMP | Geometric constraints only',scenarioId,info.astar.algorithm));
            % Lấy toàn bộ tư thế trên đường để mở rộng khung nhìn, tránh cắt mất dầm đầu/cuối.
            bounds=[];
            for k=1:size(path,1)
                [body,ok]=planner.CraneGeometry.bodyPoints(path(k,:),sys,cfg);
                if ok,bounds=[bounds;body];end %#ok<AGROW>
            end
            if ~isempty(bounds)
                lo=min(bounds,[],1)-1;hi=max(bounds,[],1)+1;
                oldX=xlim;oldY=ylim;oldZ=zlim;
                xlim([min(oldX(1),lo(1)),max(oldX(2),hi(1))]);
                ylim([min(oldY(1),lo(2)),max(oldY(2),hi(2))]);
                zlim([0,max(oldZ(2),hi(3))]);
            end

            visualization.PlotPlanningResult.styleFigure(fig);
            drawnow;
        end
        % Một cửa sổ C-space riêng cho mỗi cẩu, luôn lấy đúng ba cột của cẩu đó.
        function fig=showCrane(path,info,scenarioId,craneId,tag)
            fig=figure('Name',sprintf('Case %d - Crane %d - C-space (3 of 6)',scenarioId,craneId), ...
                'NumberTitle','off','Tag',tag,'Color','w', ...
                'Position',[80+50*(craneId-1),80+40*(craneId-1),900,720]);
            ax=axes('Parent',fig);hold(ax,'on');grid(ax,'on');box(ax,'on');
            if ~isempty(info.astar.explored_configs)
                p=visualization.PlotPlanningResult.project(info.astar.explored_configs,craneId);
                % Tăng độ đậm/kích thước để thấy rõ các node đã mở rộng.
                % Nhiều cấu hình 6D có thể chồng nhau khi chiếu ba tọa độ.
                plot3(ax,p(:,1),p(:,2),p(:,3),'.','Color',[0.45 0.45 0.45], ...
                    'MarkerSize',8,'HandleVisibility','off','Tag','CSpaceExploredNodes');
            end
            r=visualization.PlotPlanningResult.project(info.raw_path,craneId);
            % Đường vẫn lưu đủ sáu biến; chỉ chọn ba cột để nhìn được trong một hình 3D.
            p=visualization.PlotPlanningResult.project(path,craneId);
            rawLine=plot3(ax,r(:,1),r(:,2),r(:,3),'o--','Color',[0.15 0.35 0.85], ...
                'MarkerSize',5,'MarkerFaceColor','w','Tag','CSpaceAStarPath');
            % Hiện node thật trên đường đỏ để không nhầm đoạn nhìn thẳng với
            % một cạnh dài không có node trung gian. Chỉ đổi cách vẽ.
            finalLine=plot3(ax,p(:,1),p(:,2),p(:,3),'.-','Color',[0.9 0.12 0.08], ...
                'LineWidth',2,'MarkerSize',10,'Tag','CSpaceCHOMPPath');
            endpoints=plot3(ax,p([1 end],1),p([1 end],2),p([1 end],3),'ko', ...
                'MarkerFaceColor','w','MarkerSize',8,'LineWidth',1.2,'Tag','CSpaceEndpoints');
            % Ghi rõ hai mút: góc nhìn 3D có thể làm Goal nằm bên trái hình.
            text(ax,p(1,1),p(1,2),p(1,3),'  Start','FontWeight','bold', ...
                'FontSize',10,'VerticalAlignment','bottom','Tag','CSpaceStartLabel');
            text(ax,p(end,1),p(end,2),p(end,3),'  Goal','FontWeight','bold', ...
                'FontSize',10,'VerticalAlignment','top','Tag','CSpaceGoalLabel');
            xlabel(ax,sprintf('Yaw crane %d (deg)',craneId));
            ylabel(ax,sprintf('Elevation crane %d (deg)',craneId));
            zlabel(ax,sprintf('Hoist crane %d (m)',craneId));
            title(ax,{sprintf('Case %d | Crane %d | C-space (3 of 6)',scenarioId,craneId), ...
                sprintf('A*: %d path nodes | CHOMP: %d path nodes | %d expansions', ...
                size(info.raw_path,1),size(path,1),info.astar.expanded_nodes)},'FontSize',11);
            view(ax,-35,25);
            legend(ax,[rawLine,finalLine,endpoints],{'A* initial','CHOMP','Start / goal'},'Location','best');
            setappdata(fig,'CraneId',craneId);
        end
        % Đặt nền trắng/chữ đen tường minh để hình không phụ thuộc giao diện sáng/tối của MATLAB.
        function styleFigure(fig)
            set(fig,'Color','w','InvertHardcopy','off');
            axesHandles=findall(fig,'Type','axes');
            for k=1:numel(axesHandles)
                set(axesHandles(k),'Color','w','XColor','k','YColor','k','ZColor','k', ...
                    'GridColor',[0.65 0.65 0.65],'GridAlpha',0.25);
            end
            set(findall(fig,'Type','text'),'Color','k');
            legends=findall(fig,'Type','legend');
            for k=1:numel(legends)
                set(legends(k),'Color','w','TextColor','k','EdgeColor',[0.7 0.7 0.7]);
            end
        end
        % Cẩu 1 lấy cột 1:3; cẩu 2 lấy cột 4:6, không sao chép đồ thị cẩu 1.
        % Chỉ đổi radian sang độ để hiển thị, không sửa dữ liệu lập kế hoạch.
        function p=project(q,craneId)
            if nargin<2,craneId=1;end
            if ~isscalar(craneId) || ~ismember(craneId,[1,2])
                error('PlotPlanningResult:InvalidCrane','Crane ID must be 1 or 2.');
            end
            columns=(craneId-1)*3+(1:3);
            p=[rad2deg(q(:,columns(1))),rad2deg(q(:,columns(2))),q(:,columns(3))];
        end
        % Giải tư thế từng node rồi lấy trung điểm (B1+B2)/2 để vẽ vệt tâm dầm.
        function points=centers(path,sys,cfg)
            points=nan(size(path,1),3);
            for k=1:size(path,1)
                [ok,state]=validation.FeasibilityChecker.check(path(k,:),sys,cfg);
                if ok
                    [b1,b2]=validation.EdgeValidator.getB1B2(path(k,:),state,sys);
                    points(k,:)=((b1+b2)/2)';
                end
            end
        end
    end
end
