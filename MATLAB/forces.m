function [F_b, M_b, out, stop] = forces(t, pos, V_b, w_b, C_bn, g_b, mass, mp, P)
% Total force and moment in body axes (x nose, y right, z down).
% pos [N; E; D] from the pad, V_b ground velocity in body axes, w_b rates [p; q; r],
% C_bn NED to body, g_b gravity in body axes, mp = [thrust; xcg; Iyy; Ixx; mdot],
% out = log row (columns in log_cols.m)
pos = pos(:); V_b = V_b(:); w_b = w_b(:); g_b = g_b(:); mp = mp(:);
thrust = mp(1); xcg = mp(2); Iyy = mp(3); Ixx = mp(4); mdot = mp(5);

height = -pos(3);
[rho, a_snd] = isa_atmos(P.h0 + height);
V_ned = C_bn.'*V_b;

% wind and gust (NED)
Wn = -P.wind_mean*[cos(P.wind_from); sin(P.wind_from); 0];
gust = 0;
if P.gust_type == 1 && t >= P.gust_t0
    gust = P.gust_dV;
elseif P.gust_type == 2 && t >= P.gust_t0 && t <= P.gust_t0 + P.gust_dur
    gust = 0.5*P.gust_dV*(1 - cos(2*pi*(t - P.gust_t0)/P.gust_dur));
end
Wn = Wn - gust*[cos(P.gust_from); sin(P.gust_from); 0];

% air-relative velocity and incidence
V_rel = V_b - C_bn*Wn;
V = norm(V_rel);
Mach = V/a_snd;
u = V_rel(1); v = V_rel(2); w = V_rel(3);
Vlat = sqrt(v*v + w*w);
if V > 1e-6
    aT = atan2(Vlat, u);
    alpha = atan2(w, u);
    beta = asin(min(max(v/V, -1), 1));
else
    aT = 0; alpha = 0; beta = 0;
end
qd = 0.5*rho*V*V;

% flight phase
s = dot(pos, P.rail_dir);
on_rail = (s < P.rail_len) && (t < P.T_bo);
deployed = (P.chute_on > 0.5) && (t > P.T_bo) && (V_ned(3) > 0);

% aerodynamics
F_aero = zeros(3,1); M_aero = zeros(3,1); M_static = zeros(3,1);
CAx = 0; CNsum = 0; xcp = NaN; SM = NaN;
a_eff = min(aT, pi - aT);
if P.aero_on > 0.5
    a_cp = max(a_eff, 0.02*pi/180);
    sumN = 0; sumNx = 0;
    for i = 1:3
        if i == 1
            cn = lin_interp2(P.Mach_bp, P.AoA_bp, P.CN_nose, Mach, a_cp);
            xi = lin_interp2(P.Mach_bp, P.AoA_bp, P.X_nose, Mach, a_cp);
        elseif i == 2
            cn = lin_interp2(P.Mach_bp, P.AoA_bp, P.CN_body, Mach, a_cp);
            xi = lin_interp2(P.Mach_bp, P.AoA_bp, P.X_body, Mach, a_cp);
        else
            cn = lin_interp2(P.Mach_bp, P.AoA_bp, P.CN_fins, Mach, a_cp);
            xi = lin_interp2(P.Mach_bp, P.AoA_bp, P.X_fins, Mach, a_cp);
        end
        sumN = sumN + cn; sumNx = sumNx + cn*xi;
    end
    xcp = sumNx/sumN;
    SM = (xcp - xcg)/P.D;
end

if P.aero_on > 0.5 && ~deployed && V > 1e-6
    CAx = lin_interp2(P.Mach_bp, P.AoA_bp, P.CA, Mach, a_eff);
    F_aero(1) = -qd*P.S*CAx*sign(u);
    for i = 1:3
        if i == 1
            CNi = P.CN_nose; Xi = P.X_nose;
        elseif i == 2
            CNi = P.CN_body; Xi = P.X_body;
        else
            CNi = P.CN_fins; Xi = P.X_fins;
        end
        cn = lin_interp2(P.Mach_bp, P.AoA_bp, CNi, Mach, a_eff);
        x_i = lin_interp2(P.Mach_bp, P.AoA_bp, Xi, Mach, max(a_eff, 0.02*pi/180));
        r_i = [-(x_i - xcg); 0; 0];            % component CP relative to the CG
        Fs = zeros(3,1);
        if Vlat > 1e-9
            Fs = -qd*P.S*cn*[0; v/Vlat; w/Vlat];
        end
        % local flow including body rotation (damping)
        Vi = V_rel + cross(w_b, r_i);
        Vil = sqrt(Vi(2)^2 + Vi(3)^2);
        ai = atan2(Vil, Vi(1));
        cni = lin_interp2(P.Mach_bp, P.AoA_bp, CNi, Mach, min(ai, pi - ai));
        Fd = zeros(3,1);
        if Vil > 1e-9
            Fd = -0.5*rho*dot(Vi,Vi)*P.S*cni*[0; Vi(2)/Vil; Vi(3)/Vil];
        end
        Fi = Fs + P.k_damp*(Fd - Fs);
        F_aero = F_aero + Fi;
        M_aero = M_aero + cross(r_i, Fi);
        M_static = M_static + cross(r_i, Fs);
        CNsum = CNsum + cn;
    end
    Clp = lin_interp1(P.Mach_bp, P.Clp, Mach);
    M_aero(1) = M_aero(1) + P.k_damp*qd*P.S*P.D*Clp*(w_b(1)*P.D/(2*V));
end
M_damp = M_aero - M_static;

if deployed
    Vc = V_ned - Wn;     % parachute drag
    F_aero = C_bn*(-0.5*rho*P.CdS*norm(Vc)*Vc);
    M_aero = -[Ixx*w_b(1); Iyy*w_b(2); Iyy*w_b(3)]/0.5;
    M_damp = zeros(3,1);
end

% thrust, gravity, jet damping, moment pulse
F_b = F_aero + [thrust; 0; 0] + mass*g_b;
M_jet = zeros(3,1);
if mdot > 0
    M_jet = -P.k_jet*mdot*(P.x_exit - xcg)^2*[0; w_b(2); w_b(3)];
end
M_kick = zeros(3,1);
if P.kick_t0 >= 0 && t >= P.kick_t0 && t < P.kick_t0 + P.kick_dur
    M_kick = [0; Iyy*P.kick_dq; Iyy*P.kick_dr]/P.kick_dur;
end
M_b = M_aero + M_jet + M_kick;

% launch rail constraint
phase = 2;
if on_rail
    Fx = F_b(1);
    phase = 1;
    if s <= 1e-6 && Fx < 0          % resting on the pad stop
        Fx = 0; phase = 0;
    end
    F_b = [Fx; 0; 0];
    M_b = zeros(3,1);
elseif t >= P.T_bo
    phase = 3;
end
if deployed, phase = 4; end
stop = 0;
if t > P.T_bo && height <= 0 && V_ned(3) > 0
    stop = 1; phase = 5;
end

% log
pitch = asin(min(max(-C_bn(1,3), -1), 1));
roll = atan2(C_bn(2,3), C_bn(3,3));
yaw = atan2(C_bn(1,2), C_bn(1,1));
zen = acos(min(max(-C_bn(1,3), -1), 1));
a_ned = C_bn.'*F_b/mass;
g0 = 9.80665;
sf = F_b - mass*g_b;     % specific force
drag = 0;
if V > 1e-6 && ~deployed, drag = -dot(F_aero, V_rel)/V; end
if deployed, drag = norm(F_aero); end
out = zeros(47,1);
out(1)  = t;          out(2)  = pos(1);    out(3)  = pos(2);    out(4)  = height;
out(5)  = V_ned(1);   out(6)  = V_ned(2);  out(7)  = -V_ned(3); out(8)  = norm(V_ned);
out(9)  = V;          out(10) = Mach;      out(11) = qd;        out(12) = rho;
out(13) = alpha;      out(14) = beta;      out(15) = aT;
out(16) = roll;       out(17) = pitch;     out(18) = yaw;       out(19) = zen;
out(20) = w_b(1);     out(21) = w_b(2);    out(22) = w_b(3);
out(23) = thrust;     out(24) = mass;      out(25) = xcg;       out(26) = xcp;
out(27) = SM;         out(28) = Iyy;       out(29) = Ixx;
out(30:32) = F_aero;  out(33:35) = M_aero;
out(36) = M_damp(2);  out(37) = M_jet(2);
out(38) = norm(a_ned);
out(39) = sf(1)/(mass*g0);
out(40) = norm(sf(2:3))/(mass*g0);
out(41) = phase;      out(42) = norm(Wn);  out(43) = CAx;       out(44) = CNsum;
out(45) = s;          out(46) = -a_ned(3); out(47) = drag;
end
