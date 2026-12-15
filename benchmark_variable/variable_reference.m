function variable_reference()
% Analytical forward dynamics with two driven winch-length coordinates.
root = fileparts(mfilename('fullpath'));
p = jsondecode(fileread(fullfile(root,'config.json')));
out = fullfile(root,'output');
suite = jsondecode(fileread(fullfile(out,'inputs.json')));
z0 = suite.initial(:);
bias = suite.hold_effort(:);
options = odeset('RelTol',2e-10,'AbsTol',2e-12,'MaxStep',0.0025);
for k = 1:numel(suite.cases)
    test = suite.cases(k);
    t = (0:p.sample_dt:test.duration).';
    initial = z0;
    initial(12:13) = initial(12:13)+test.initial_lengths(:);
    [~,Y] = ode45(@(t,y) rhs(t,y,test,initial,bias,p),t,initial,options);
    lp = length(rhs_row(t(1),Y(1,:).',test,initial,bias,p));
    rows = zeros(numel(t),lp+1);
    for j=1:numel(t)
        rows(j,:) = [t(j),rhs_row(t(j),Y(j,:).',test,initial,bias,p)];
    end
    assert(all(isfinite(rows),'all'));
    writetable(array2table(rows,'VariableNames',string(suite.columns)), ...
               fullfile(out,test.name+"_matlab.csv"));
    fprintf('MATLAB %-20s %d samples\n',test.name,length(t))
end
fprintf('MATLAB %s\n',version)
end

function dy = rhs(t,y,test,initial,bias,p)
dy = dynamics(t,y,test,initial,bias,p);
end

function row = rhs_row(t,y,test,initial,bias,p)
[~,row] = dynamics(t,y,test,initial,bias,p);
end

function [dy,row] = dynamics(t,y,test,initial,bias,p)
q=y(1:13); v=y(14:25);
quat=q(8:11)/norm(q(8:11)); s=quat(1); e=quat(2:4);
R = (s*s-e.'*e)*eye(3)+2*(e*e.')+2*s*[0,-e(3),e(2);e(3),0,-e(1);-e(2),e(1),0];
[target,rate,refacc] = reference(t,test.knots,initial,test.duration);
driven = [q(1:4);q(12:13)];
driven_v = [v(1:4);v(11:12)];
u = bias+[p.kp_angle*ones(4,1);p.kp_winch*ones(2,1)].*(target-driven)+ ...
    [p.kd_angle*ones(4,1);p.kd_winch*ones(2,1)].*(rate-driven_v);
if test.open_loop
    u = bias+target-initial([1:4,12:13]);
end
Jb = p.M*p.L^2/3;
omega = R*v(8:10);
payload_force = [0;0;-p.mass*p.g];
moment = zeros(3,1);
a = zeros(12,1);
T = zeros(2,1); span = T; spanrate = T; spanacc = T;
tip = zeros(3,2); hook = tip;
tipvel = tip; hookvel = tip; D = zeros(3,2,2); DD = D;
for i=1:2
    idx=2*i-1:2*i;
    th=q(idx(1)); ph=q(idx(2)); tv=v(idx(1)); fv=v(idx(2));
    st=sin(th); ct=cos(th); sf=sin(ph); cf=cos(ph);
    tip(:,i)=[(i-1)*p.s;0;0]+p.L*[-st*cf;ct*cf;sf];
    dA = p.L*[-ct*cf,st*sf;-st*cf,-ct*sf;0,cf];
    D(:,:,i)=dA;
    DD(:,:,i) = p.L*[st*cf*tv+ct*sf*fv,ct*sf*tv+st*cf*fv; ...
                     -ct*cf*tv+st*sf*fv,st*sf*tv-ct*cf*fv;0,-sf*fv];
    tipvel(:,i)=dA*v(idx);
    arm=R*[(2*i-3)*p.w;0;p.d];
    hook(:,i)=q(5:7)+arm;
    hookvel(:,i)=v(5:7)+cross(omega,arm);
    sep=tip(:,i)-hook(:,i);
    span(i)=norm(sep);
    assert(span(i)>1e-8,'Cable endpoints coincide');
    n=sep/span(i);
    spanrate(i)=n.'*(tipvel(:,i)-hookvel(:,i));
    elong=span(i)-q(11+i);
    T(i)=max(0,p.k*max(elong,0)+p.c*max(0,min(1,elong/p.epsilon))*(spanrate(i)-v(10+i)));
    force=n*T(i);
    payload_force=payload_force+force;
    moment=moment+cross(arm,force);
    inertia=p.hub_inertia+p.boom_axial_inertia*sf^2+Jb*cf^2;
    slope=2*(p.boom_axial_inertia-Jb)*sf*cf;
    h=[slope*tv*fv;-.5*slope*tv^2+.5*p.M*p.g*p.L*cf];
    a(idx)=(u(idx)-p.boom_damping*v(idx)-h-dA.'*force)./[inertia;Jb];
    a(10+i)=(u(4+i)+T(i)-p.winch_damping*v(10+i))/p.winch_mass;
end
a(5:7)=payload_force/p.mass;
I=p.load_inertia(:);
a(8:10)=(R.'*moment-cross(v(8:10),I.*v(8:10)))./I;
qdot=.5*[-e.'*v(8:10); s*v(8:10)+cross(e,v(8:10))];
dy=[v(1:7);qdot;v(11:12);a];
if nargout>1
    for i=1:2
        idx=2*i-1:2*i;
        arm=hook(:,i)-q(5:7);
        hookacc=a(5:7)+cross(R*a(8:10),arm)+cross(omega,cross(omega,arm));
        tipacc=D(:,:,i)*a(idx)+DD(:,:,i)*v(idx);
        n=(tip(:,i)-hook(:,i))/span(i);
        dv=tipvel(:,i)-hookvel(:,i);
        spanacc(i)=n.'*(tipacc-hookacc)+(dv.'*dv-spanrate(i)^2)/span(i);
    end
    inertia=p.hub_inertia+p.boom_axial_inertia*sin(q([2,4])).^2+Jb*cos(q([2,4])).^2;
    stretch=max(span-q(12:13),0);
    E=.5*(inertia.'*(v([1,3]).^2)+Jb*sum(v([2,4]).^2)+p.mass*sum(v(5:7).^2)+ ...
       I.'*(v(8:10).^2)+p.winch_mass*sum(v(11:12).^2)+p.k*sum(stretch.^2))+ ...
       p.mass*p.g*q(7)+.5*p.M*p.g*p.L*sum(sin(q([2,4])));
    power=u.'*driven_v-p.boom_damping*sum(v(1:4).^2)-p.winch_damping*sum(v(11:12).^2)+ ...
          (p.k*stretch-T).'*(spanrate-v(11:12));
    row=[q;v;a;T;span;spanrate;spanacc;u;E;power;target;rate;refacc;tip(:);hook(:)].';
end
end

function [r,v,a] = reference(t,knots,initial,duration)
n=size(knots,1)-1;
dt=duration/n;
i=min(n,max(1,floor(t/dt)+1));
s=min(1,max(0,t/dt-i+1));
delta=(knots(i+1,:)-knots(i,:)).';
r=initial([1:4,12:13])+knots(i,:).'+(10*s^3-15*s^4+6*s^5)*delta;
v=delta*(30*s^2-60*s^3+30*s^4)/dt;
a=delta*(60*s-180*s^2+120*s^3)/dt^2;
end
