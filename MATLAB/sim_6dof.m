function M = sim_6dof(P, dt, tmax)
% Integrates the 6DOF equations of motion (RK4, quaternion attitude, flat Earth with
% Coriolis). dt = ascent time step (s). Columns of M are listed in log_cols.m.
if nargin < 2 || isempty(dt), dt = 0.002; end
if nargin < 3 || isempty(tmax), tmax = 700; end

phi = P.lat0; h0 = P.h0;
g_sea = 9.7803253359*(1 + 0.00193185265241*sin(phi)^2)/sqrt(1 - 0.00669437999014*sin(phi)^2);
Om = 7.292115e-5*[cos(phi); 0; -sin(phi)];
if P.verify_const, Om = [0;0;0]; end

r = P.E0(1)/2; p = P.E0(2)/2; y = P.E0(3)/2;
q = [cos(r)*cos(p)*cos(y) + sin(r)*sin(p)*sin(y);
     sin(r)*cos(p)*cos(y) - cos(r)*sin(p)*sin(y);
     cos(r)*sin(p)*cos(y) + sin(r)*cos(p)*sin(y);
     cos(r)*cos(p)*sin(y) - sin(r)*sin(p)*cos(y)];
x = [0;0;0; 0;0;0; q; 0;0;0];

nmax = 200000;
M = zeros(nmax, 47); n = 0;
t = 0; t_log = 0; t_apo = inf; descending = false;
[~, out] = deriv(t, x);
n = n + 1; M(n,:) = out.';
while t < tmax
    % larger steps under the parachute
    if ~descending
        h = dt; dlog = 0.01;
    elseif t < t_apo + 8
        h = max(dt, 0.005); dlog = 0.01;
    else
        h = 0.05; dlog = 0.5;
    end
    % stop exactly at burnout, gust and pulse times
    tev = [P.T_bo, P.gust_t0, P.kick_t0, P.kick_t0 + P.kick_dur];
    for k = 1:numel(tev)
        if tev(k) > t + 1e-9 && tev(k) < t + h - 1e-9, h = tev(k) - t; end
    end
    k1 = deriv(t, x);
    k2 = deriv(t + h/2, x + h/2*k1);
    k3 = deriv(t + h/2, x + h/2*k2);
    k4 = deriv(t + h - 1e-9, x + h*k3);
    x = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
    x(7:10) = x(7:10)/norm(x(7:10));
    t = t + h;
    if ~descending && t > P.T_bo && x(6) > 0
        descending = true; t_apo = t;
    end
    landed = t > P.T_bo && x(3) >= 0 && x(6) > 0;
    if t >= t_log + dlog - 1e-9 || landed || t < 1
        [~, out] = deriv(t, x);
        n = n + 1; M(n,:) = out.'; t_log = t;
    end
    if landed || n >= nmax, break; end
end
M = M(1:n,:);

    function [dx, out] = deriv(tt, xx)
        pos = xx(1:3); v = xx(4:6); qq = xx(7:10)/norm(xx(7:10)); w = xx(11:13);
        q0 = qq(1); q1 = qq(2); q2 = qq(3); q3 = qq(4);
        C = [q0^2+q1^2-q2^2-q3^2, 2*(q1*q2+q0*q3), 2*(q1*q3-q0*q2);
             2*(q1*q2-q0*q3),     q0^2-q1^2+q2^2-q3^2, 2*(q2*q3+q0*q1);
             2*(q1*q3+q0*q2),     2*(q2*q3-q0*q1),     q0^2-q1^2-q2^2+q3^2];   % NED -> body
        if P.verify_const
            g = 9.80665;
        else
            g = g_sea - 3.086e-6*(h0 - pos(3));
        end
        g_b = C*[0;0;g];
        [m, xcg, Iyy, Ixx, thr, mdot, dIyy, dIxx] = mass_props(tt, P);
        [F, Mo, out] = forces(tt, pos, C*v, w, C, g_b, m, [thr; xcg; Iyy; Ixx; mdot], P);
        a = C.'*F/m;
        if out(41) >= 2     % Coriolis after rail exit
            a = a - 2*cross(Om, v);
        end
        I = [Ixx; Iyy; Iyy]; dI = [dIxx; dIyy; dIyy];
        wd = (Mo - cross(w, I.*w) - dI.*w)./I;
        qd = 0.5*[-q1*w(1) - q2*w(2) - q3*w(3);
                   q0*w(1) + q2*w(3) - q3*w(2);
                   q0*w(2) - q1*w(3) + q3*w(1);
                   q0*w(3) + q1*w(2) - q2*w(1)];
        dx = [v; a; qd; wd];
    end
end
