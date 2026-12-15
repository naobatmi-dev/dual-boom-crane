% ASTARPLANNER - A* lưu thưa trên sáu biến cấu hình ĐỘC LẬP.
% g: tổng khoảng cách chuẩn hóa; h: khoảng cách thẳng đến đích.
% f=g+w*h; w=1 là A*, w>1 là Weighted A* (không bảo đảm đường ngắn nhất).
% Chỉ lưu node đã gặp. Mỗi cạnh, kể cả cạnh nối đích, phải kiểm tra hình học.
classdef AStarPlanner
    methods (Static)
        function [path,info]=plan(sys,cfg,start,goal)
            clock=tic;start=start(:)';goal=goal(:)';
            if ~validation.FeasibilityChecker.check(start,sys,cfg) || ...
                    ~validation.FeasibilityChecker.check(goal,sys,cfg)
                error('AStarPlanner:InvalidEndpoint','Start or goal is geometrically invalid.');
            end
            if ~isscalar(cfg.astar_heuristic_weight) || ~isfinite(cfg.astar_heuristic_weight) || cfg.astar_heuristic_weight<1
                error('AStarPlanner:InvalidWeight','Heuristic weight must be finite and >=1.');
            end
            chart=planner.ConfigurationSpace6D.create(start,goal,sys,cfg);
            edgeCfg=cfg;
            edgeCfg.edge_angle_step=min(cfg.edge_angle_step,cfg.geometry_audit_angle_step/2);
            edgeCfg.edge_hoist_step=min(cfg.edge_hoist_step,cfg.geometry_audit_hoist_step/2);
            edgeCfg.d_step=min(cfg.d_step,0.125);
            % Bác bỏ nhanh trước; cạnh được nhận vẫn phải qua mật độ dày phía trên.
            preCfg=cfg;preCfg.edge_angle_step=deg2rad(2);preCfg.edge_hoist_step=0.5;
            scale=cfg.configuration_scale;weight=cfg.astar_heuristic_weight;
            algorithm='A* 6D';if weight>1,algorithm='Weighted A* 6D';end
            % Mảng tăng theo số node đã gặp, KHÔNG theo số tổ hợp của lưới.
            subs=chart.start_sub;configs=start;g=0;parent=0;closed=false;
            nodeMap=containers.Map('KeyType','char','ValueType','double');
            nodeMap(planner.ConfigurationSpace6D.key(subs))=1;
            feasible=int8(1);nStates=1;capacity=1024;
            subs(capacity,6)=0;configs(capacity,6)=0;g(capacity,1)=inf;
            parent(capacity,1)=0;closed(capacity,1)=false;feasible(capacity,1)=int8(-1);
            % Heap: mỗi hàng [f,h,g,id]. Khi cập nhật g, thêm bản ghi mới;
            % bỏ bản ghi lỗi thời khi lấy ra. Không quét toàn open mỗi lượt.
            heap=zeros(1024,4);heapSize=0;
            push(1,0,norm((goal-start)./scale));
            edgeCache=containers.Map('KeyType','char','ValueType','logical');
            expansions=0;edgeChecks=0;found=0;
            if cfg.verbose
                fprintf('[A* 6D] axes [%s] | %.0f potential states | %d local moves | w=%.2f\n', ...
                    num2str(chart.dimensions),chart.potential_states,size(chart.moves,1),weight);
            end
            while heapSize>0
                if toc(clock)>cfg.astar_timeout || expansions>=cfg.astar_max_expansions
                    error('AStarPlanner:SearchLimit','6D search limit (%d expansions, %d stored states, %.1f s). No path returned.',expansions,nStates,toc(clock));
                end
                entry=pop();current=entry(4);
                if closed(current) || entry(3)>g(current)+1e-12,continue;end
                q=configs(current,:);
                if all(subs(current,:)==chart.goal_sub),found=current;break;end
                closed(current)=true;expansions=expansions+1;
                % Cạnh nối thẳng tới đích là một cạnh bổ sung trên đồ thị.
                % Không trả đường ngay; đích vẫn phải được lấy khỏi heap theo f.
                if cfg.astar_goal_connector,relax(chart.goal_sub);end
                % Một hướng chéo về đích bổ sung. 12 hướng độc lập vẫn luôn có;
                % đây không phải tham số hóa p hoặc ràng buộc hai cẩu đi giống nhau.
                if cfg.astar_goal_direction_move
                    goalMove=sign(chart.goal_sub-subs(current,:));
                    relax(subs(current,:)+goalMove);
                    if cfg.astar_goal_direction_variants
                        % Hướng chéo hướng đích nhưng cho MỘT biến chọn riêng
                        % dấu +/-1. Ví dụ chỉ boom 1 nâng thêm khi các biến khác
                        % vẫn tiến về đích. Các cấu hình vẫn nằm trên lưới 6D.
                        for j=1:6
                            for side=[-1 1]
                                if goalMove(j)==side,continue;end
                                move=goalMove;move(j)=side;
                                variant=subs(current,:)+move;
                                if any(variant<1) || any(variant>chart.dimensions),continue;end
                                relax(variant);
                            end
                        end
                    end
                end
                for m=1:size(chart.moves,1)
                    nextSub=subs(current,:)+chart.moves(m,:);
                    if any(nextSub<1) || any(nextSub>chart.dimensions),continue;end
                    relax(nextSub);
                end
                if cfg.verbose && mod(expansions,cfg.astar_log_interval)==0
                    fprintf('[A* 6D] expanded %d | stored %d | heap %d | %.1f s\n',expansions,nStates,heapSize,toc(clock));
                    drawnow limitrate;
                end
            end
            if ~found,error('AStarPlanner:NoPath','No path on this bounded 6D lattice. Refine steps or enlarge margins; this does not prove continuous infeasibility.');end
            ids=found;
            while parent(ids(1))~=0,ids=[parent(ids(1));ids];end %#ok<AGROW>
            path=configs(ids,:);
            if size(path,1)==1,path=[path;path];end
            explored=find(closed(1:nStates));
            info=struct('algorithm',algorithm,'expanded_nodes',expansions, ...
                'generated_states',nStates,'edge_checks',edgeChecks,'search_seconds',toc(clock), ...
                'graph_cost',g(found),'grid_dimensions',chart.dimensions, ...
                'potential_states',chart.potential_states,'heuristic_weight',weight, ...
                'search_space','Independent bounded 6D configuration lattice', ...
                'explored_configs',configs(explored,:),'chart',chart);

            function relax(nextSub)
                if toc(clock)>cfg.astar_timeout
                    error('AStarPlanner:SearchLimit','6D search time limit (%d expansions, %d states). No path returned.',expansions,nStates);
                end
                % Tạo/lấy node; -1 chưa kiểm tra, 0 không hợp lệ, 1 hợp lệ.
                key=planner.ConfigurationSpace6D.key(nextSub);
                if isKey(nodeMap,key)
                    ni=nodeMap(key);
                else
                    if nStates>=cfg.astar_max_states
                        error('AStarPlanner:StateLimit','Stored-state limit reached (%d). No path returned.',nStates);
                    end
                    nStates=nStates+1;ni=nStates;
                    if ni>capacity
                        capacity=capacity*2;
                        subs(capacity,6)=0;configs(capacity,6)=0;g(capacity,1)=inf;
                        parent(capacity,1)=0;closed(capacity,1)=false;feasible(capacity,1)=int8(-1);
                    end
                    subs(ni,:)=nextSub;
                    configs(ni,:)=planner.ConfigurationSpace6D.configuration(chart,nextSub);
                    g(ni)=inf;parent(ni)=0;closed(ni)=false;feasible(ni)=int8(-1);
                    nodeMap(key)=ni;
                end
                if feasible(ni)<0
                    feasible(ni)=int8(validation.FeasibilityChecker.check(configs(ni,:),sys,cfg));
                end
                if feasible(ni)==0,return;end
                nextQ=configs(ni,:);tentative=g(current)+norm((nextQ-q)./scale);
                if tentative>=g(ni)-1e-12,return;end
                edgeKey=sprintf('%d:%d',min(current,ni),max(current,ni));
                if isKey(edgeCache,edgeKey)
                    safe=edgeCache(edgeKey);
                else
                    safe=validation.FeasibilityChecker.check((q+nextQ)/2,sys,cfg);
                    if safe,safe=validation.EdgeValidator.validateEdge(q,nextQ,sys,preCfg);end
                    if safe,safe=validation.EdgeValidator.validateEdge(q,nextQ,sys,edgeCfg);end
                    edgeCache(edgeKey)=safe;edgeChecks=edgeChecks+1;
                end
                if ~safe,return;end
                g(ni)=tentative;parent(ni)=current;closed(ni)=false;
                push(ni,tentative,norm((goal-nextQ)./scale));
            end
            function push(id,cost,heuristic)
                heapSize=heapSize+1;
                if heapSize>size(heap,1),heap(size(heap,1)*2,4)=0;end
                item=[cost+weight*heuristic,heuristic,cost,id];i=heapSize;
                while i>1
                    p=floor(i/2);
                    if ~less(item,heap(p,:)),break;end
                    heap(i,:)=heap(p,:);i=p;
                end
                heap(i,:)=item;
            end
            function item=pop()
                item=heap(1,:);tail=heap(heapSize,:);heapSize=heapSize-1;
                if heapSize==0,return;end
                i=1;
                while 2*i<=heapSize
                    child=2*i;
                    if child<heapSize && less(heap(child+1,:),heap(child,:)),child=child+1;end
                    if ~less(heap(child,:),tail),break;end
                    heap(i,:)=heap(child,:);i=child;
                end
                heap(i,:)=tail;
            end
            function yes=less(a,b)
                % f bằng nhau thì ưu tiên h nhỏ hơn; không đổi ưu tiên chính f.
                yes=a(1)<b(1) || (a(1)==b(1) && (a(2)<b(2) || (a(2)==b(2) && a(4)<b(4))));
            end
        end
    end
end
