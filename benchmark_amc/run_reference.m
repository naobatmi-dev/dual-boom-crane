function run_reference()
% Liu et al., AMC 2024, Eqs. (1)-(3), (11)-(18).
% Reduced Lagrange equations from the closure and point-mass energy.
root = fileparts(mfilename('fullpath'));
p = jsondecode(fileread(fullfile(root,'config.json')));
out = fullfile(root,'output');
if ~isfolder(out), mkdir(out); end
q0 = [deg2rad(p.initial_pitch_deg); deg2rad(p.initial_pitch_deg); 0; 0];
rho = p.s-2*p.L*cos(q0(1));
alpha0 = asin((rho-2*p.w)/(2*p.l));
cases = ["static","axis_theta1","axis_phi1","axis_theta2","axis_phi2"];
for seed = [p.diagnostic_seeds; p.independent_seeds].'
    cases(end+1) = "seed_"+seed; %#ok<AGROW>
end
t = (0:p.sample_dt_s:3*p.knot_interval_s).';
for index = 1:numel(cases)
    name = cases(index);
    knots = repmat(q0.',4,1);
    if index >= 2 && index <= 5
        axis = [3,1,4,2];
        knots(2:3,axis(index-1)) = knots(2:3,axis(index-1))+deg2rad([3;-2]);
    elseif index > 5
        rng(str2double(extractAfter(name,"seed_")),'twister');
        knots(2:3,:) = knots(2:3,:) + deg2rad(p.random_amplitude_deg)*(2*rand(2,4)-1);
    end
    writematrix([(0:3)'*p.knot_interval_s, knots],fullfile(out,name+"_knots.csv"));
    options = odeset('RelTol',2e-9,'AbsTol',2e-11,'MaxStep',0.03);
    [~,state] = ode45(@(time,y) rhs(time,y,knots,p),t,[alpha0;0],options);
    data = zeros(numel(t),44);
    for i = 1:numel(t)
        [q,v,a] = command(t(i),knots,p);
        [~,row] = dynamics(q,v,a,state(i,:).',p);
        data(i,:) = [t(i),row];
    end
    names = ["t","theta1","phi1","l1","theta2","phi2","l2", ...
        "dtheta1","dphi1","dl1","dtheta2","dphi2","dl2", ...
        "ddtheta1","ddphi1","ddl1","ddtheta2","ddphi2","ddl2", ...
        "tau_pitch1","tau_pitch2","tau_yaw1","tau_yaw2", ...
        "px","py","pz","vx","vy","vz","ax","ay","az", ...
        "c1x","c1y","c1z","c2x","c2y","c2z", ...
        "sway1","sway2","tilt","yaw","T1","T2"];
    extra = [repmat([p.l,p.l],size(data,1),1), zeros(size(data,1),1)];
    writetable(array2table([data,extra],'VariableNames',[names,"length1","length2","contacts"]), ...
        fullfile(out,name+"_matlab.csv"));
    torque_data = zeros(size(data));
    initials = zeros(ceil((numel(t)-1)*p.sample_dt_s/p.torque_window_s),11);
    samples_per_window = round(p.torque_window_s/p.sample_dt_s);
    torque_fn = griddedInterpolant(t,data(:,20:23),'linear');
    for first = 1:samples_per_window:numel(t)-1
        rows = first:min(first+samples_per_window,numel(t));
        [q,v] = command(t(first),knots,p);
        initial = [q;state(first,1);v;state(first,2)];
        initials(1+(first-1)/samples_per_window,:) = [t(first),initial.'];
        [~,forward_state] = ode45(@(time,y) torque_rhs(time,y,torque_fn,p),t(rows),initial,options);
        for j = 1:numel(rows)
            y = forward_state(j,:).';
            [~,row] = dynamics(y(1:4),y(6:9),[],y([5,10]),p,torque_fn(t(rows(j))).');
            torque_data(rows(j),:) = [t(rows(j)),row];
        end
    end
    writetable(array2table([torque_data,extra],'VariableNames',[names,"length1","length2","contacts"]), ...
        fullfile(out,name+"_matlab_torque.csv"));
    writematrix(initials,fullfile(out,name+"_torque_initials.csv"));
    fprintf("MATLAB %s: %d samples, minimum cable tension %.6f N\n",name,numel(t),min(data(:,43:44),[],'all'));
end
fprintf("MATLAB %s completed\n",version);
end

function dy = rhs(t,y,knots,p)
[q,v,a] = command(t,knots,p);
dy = dynamics(q,v,a,y,p);
end

function dy = torque_rhs(t,y,torque_fn,p)
[~,~,acceleration] = dynamics(y(1:4),y(6:9),[],y([5,10]),p,torque_fn(t).');
dy = [y(6:10);acceleration];
end

function [q,v,a] = command(t,knots,p)
span = p.knot_interval_s;
i = min(3,floor(t/span)+1);
s = min(1,max(0,t/span-i+1));
delta = (knots(i+1,:)-knots(i,:)).';
q = knots(i,:).' + delta*(10*s^3-15*s^4+6*s^5);
v = delta*(30*s^2-60*s^3+30*s^4)/span;
a = delta*(60*s-180*s^2+120*s^3)/(span^2);
end

function [dy,row,acceleration] = dynamics(q,v,a,state,p,torque)
z = [q;state(1)];
velocity = [v;state(2)];
J = jacobian(z,p);
% Directional derivative of the position Jacobian times velocity.
h = 2e-5/max(1,norm(velocity));
convective = (jacobian(z+h*velocity,p)-jacobian(z-h*velocity,p))*velocity/(2*h);
mass = p.m*(J.'*J) + diag([ones(1,4)*(p.M*p.L^2/3),0]);
gravity = p.m*J.'*[0;0;p.g]+[0.5*p.M*p.g*p.L*cos(q(1:2));0;0;0];
bias = p.m*J.'*convective + gravity;
if nargin == 6
    acceleration = mass \ ([torque;0]-bias);
    a = acceleration(1:4);
else
    acceleration = [a; -(mass(5,1:4)*a+bias(5))/mass(5,5)];
end
dy = [state(2);acceleration(5)];
row = [];
if nargout == 2
    [P,C1,C2,B1,B2,angles] = geometry(z,p);
    pa = J*acceleration+convective;
    directions = [(B1-C1)/p.l,(B2-C2)/p.l];
    tension = directions \ (p.m*(pa+[0;0;p.g]));
    order = [3,1,4,2]; % Project yaw/pitch convention, with right yaw mirrored below.
    signs = [1;1;-1;1];
    row = [pack(q(order).*signs+[-pi/2;0;pi/2;0],p.l),pack(v(order).*signs,0),pack(a(order).*signs,0), ...
        (mass(1:4,:)*acceleration+bias(1:4)).',P.',(J*velocity).',pa.',C1.',C2.',angles.',tension.'];
end
end

function values = pack(a,l)
values = [a(1:2).',l,a(3:4).',l];
end

function J = jacobian(q,p)
J = zeros(3,5);
for i = 1:5
    z = q;
    z(i) = z(i)+1e-24i;
    J(:,i) = imag(geometry(z,p))/1e-24;
end
end

function [P,C1,C2,B1,B2,angles] = geometry(q,p)
sqnorm = @(x) sqrt(x.'*x);
B1 = p.L*[cos(q(1))*cos(q(3));cos(q(1))*sin(q(3));sin(q(1))];
B2 = [p.s;0;0]+p.L*[-cos(q(2))*cos(q(4));cos(q(2))*sin(q(4));sin(q(2))];
xy = B2(1:2)-B1(1:2);
rho = sqnorm(xy);
plane = [xy/rho,zeros(2,1);0,1];
A = p.l*[sin(q(5));-cos(q(5))];
right = [rho; B2(3)-B1(3)];
between = right-A;
dist = sqnorm(between);
a = ((2*p.w)^2-p.l^2+dist^2)/(2*dist);
h2 = (2*p.w)^2-a^2;
if real(h2) <= 0 || real(rho) < 1e-8
    error('Singular or infeasible cable closure');
end
u = between/dist;
D = A+a*u-sqrt(h2)*[-u(2);u(1)];
beam = (D-A)/(2*p.w);
P = B1+plane*((A+D)/2+p.d*[beam(2);-beam(1)]);
if nargout > 1
    C1 = B1+plane*A;
    C2 = B1+plane*D;
    angles = [q(5);atan2(D(1)-right(1),right(2)-D(2)); ...
        atan2(beam(2),beam(1));atan2(xy(2),xy(1))];
end
end
