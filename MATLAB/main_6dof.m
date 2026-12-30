function main_6dof(outdir)
% 6DOF flight simulation of the Tallaa rocket: reference flight, stability,
% disturbance response, sensitivity cases and checks.
% Tables (csv) and figures (png) are saved in outdir (default: results).
here = fileparts(mfilename('fullpath'));
addpath(here);
if nargin < 1, outdir = fullfile(here, 'results'); end
if ~exist(outdir, 'dir'), mkdir(outdir); end
L = labels();
c = log_cols();
r2d = 180/pi;
dt = 0.002;                % ascent time step, s

% reference case
P0 = params();
R = sim_6dof(P0, dt);
E = flight_metrics(R, P0);
asc = R(:,c.t) <= E.t_apo;
A = R(asc,:);
fprintf('rail exit %.1f m/s, burnout %.1f m/s, apogee %.1f m at %.2f s\n', E.v_rail, E.v_bo, E.apogee, E.t_apo);

%% Inputs
d = subdir(outdir, 'inputs');
[rho_s, ~, p_s, T_s] = isa_atmos(P0.h0);
Itot = trapz(P0.thrust_t, P0.thrust_F);
[cp03, cna03] = cp_slope(P0, 0.3);
cmq = cmq_of(P0, 0.3, 1.560);
ca03 = lin_interp2(P0.Mach_bp, P0.AoA_bp, P0.CA, 0.3, 0);
% name, model value, design value, tolerance, unit
T = {
 'Total length', P0.L*1000, 2095.7, 0.1, 'mm';
 'Reference diameter', P0.D*1000, 130.8, 0.01, 'mm';
 'Reference area', P0.S, 0.013437, 1e-6, 'm^2';
 'Lift-off mass', P0.mp_m(1), 18.861, 0.001, 'kg';
 'Burnout mass', P0.mp_m(end), 15.641, 0.001, 'kg';
 'Propellant mass', P0.mp_m(1)-P0.mp_m(end), 3.220, 0.001, 'kg';
 'CG at lift-off (from nose)', P0.mp_xcg(1), 1.560, 0.001, 'm';
 'CG at burnout', P0.mp_xcg(end), 1.498, 0.001, 'm';
 'Iyy = Izz at lift-off', P0.mp_Iyy(1), 4.596, 0.001, 'kg.m^2';
 'Iyy = Izz at burnout', P0.mp_Iyy(end), 4.183, 0.001, 'kg.m^2';
 'Ixx at lift-off', P0.mp_Ixx(1), 0.062, 0.0005, 'kg.m^2';
 'Ixx at burnout', P0.mp_Ixx(end), 0.057, 0.0005, 'kg.m^2';
 'CP at Mach 0.3, small incidence', cp03, 1.790, 0.001, 'm';
 'CN_alpha at Mach 0.3', cna03, 17.43, 0.02, '1/rad';
 'CA at Mach 0.3, zero incidence', ca03, 0.377, 0.001, '-';
 'Cmq at Mach 0.3', cmq, NaN, NaN, '-';
 'Total impulse DFA5.6', Itot, 5637, 1, 'N.s';
 'Peak thrust', max(P0.thrust_F), 2830, 1, 'N';
 'Burn time', P0.T_bo, 2.15, 0.001, 's';
 'Rail length', P0.rail_len, 6.0, 0, 'm';
 'Tilt from vertical', 90-P0.E0(2)*r2d, 10, 1e-9, 'deg';
 'Heading', P0.E0(3)*r2d, 90, 1e-9, 'deg';
 'Mean wind', P0.wind_mean, 6, 0, 'm/s';
 'Wind direction (from)', P0.wind_from*r2d, 180, 1e-9, 'deg';
 'Site elevation', P0.h0, 645, 0, 'm';
 'ISA temperature at site', T_s-273.15, 10.81, 0.02, 'degC';
 'ISA pressure at site', p_s/100, 938.41, 0.5, 'mbar';
 'Air density at site', rho_s, 1.151, 0.001, 'kg/m^3';
 'Parachute CdS', P0.CdS, 10.27, 0.01, 'm^2';
 };
rows = cell(size(T,1), 5);
for k = 1:size(T,1)
    ok = '-';
    if ~isnan(T{k,4})
        if abs(T{k,2} - T{k,3}) <= T{k,4} + 1e-12, ok = 'yes'; else, ok = 'no'; end
    end
    rows(k,:) = {T{k,1}, T{k,2}, T{k,3}, T{k,5}, ok};
end
write_table(fullfile(d, 'inputs'), {'Parameter', 'Model', 'Design', 'Unit', 'Match'}, rows);
fig = newfig(16, 14);
tb = linspace(0, 3.5, 351); q = zeros(numel(tb), 4);
for k = 1:numel(tb)
    [m, xg, iy, ~, th] = mass_props(tb(k), P0);
    q(k,:) = [th, m, xg, iy];
end
ys = {q(:,1), q(:,2), q(:,3), q(:,4)}; yl = {L.thrust_N, L.mass, L.xcg_m, L.iyy};
for k = 1:4
    subplot(2,2,k); plot(tb, ys{k}, 'b', 'LineWidth', 1.5); grid on;
    xlabel(L.t); ylabel(yl{k});
end
savefig_png(fig, fullfile(d, 'motor_mass_cg_inertia.png'));

%% Aerodynamic coefficients, forces and moments
d = subdir(outdir, 'forces');
Mg = linspace(0.05, 1.0, 96); z = zeros(numel(Mg), 4);
for k = 1:numel(Mg)
    [x1, s1] = cp_slope(P0, Mg(k));
    z(k,:) = [s1, x1, lin_interp2(P0.Mach_bp, P0.AoA_bp, P0.CA, Mg(k), 0), cmq_of(P0, Mg(k), 1.498)];
end
fig = newfig(16, 13);
yl = {L.cna, L.xcp_m, L.ca, L.cmq};
for k = 1:4
    subplot(2,2,k); plot(Mg, z(:,k), 'b', 'LineWidth', 1.5); grid on;
    xlabel(L.mach); ylabel(yl{k});
end
savefig_png(fig, fullfile(d, 'aero_coefficients.png'));
B = A(A(:,c.t) <= E.t_apo, :);
fig = newfig(16, 16);
subplot(3,1,1);
plot(B(:,c.t), B(:,c.thrust), B(:,c.t), B(:,c.drag), B(:,c.t), B(:,c.mass)*9.80665, ...
     B(:,c.t), hypot(B(:,c.fay), B(:,c.faz)), 'LineWidth', 1.2);
grid on; xlim([0 E.t_apo]); xlabel(L.t); ylabel(L.force);
legend(L.thrust, L.drag, L.weight, L.normal, 'Location', 'northeast');
subplot(3,1,2);
plot(B(:,c.t), B(:,c.may) - B(:,c.mdamp), 'b', B(:,c.t), B(:,c.maz), 'r', 'LineWidth', 1.0);
grid on; xlim([0 6]); xlabel(L.t); ylabel(L.moment);
legend([L.restoring ' (pitch)'], '(yaw)', 'Location', 'northeast');
subplot(3,1,3);
plot(B(:,c.t), B(:,c.mdamp), 'b', B(:,c.t), B(:,c.mjet), 'r', 'LineWidth', 1.0);
grid on; xlim([0 6]); xlabel(L.t); ylabel(L.moment);
legend(L.damping, L.jet, 'Location', 'northeast');
savefig_png(fig, fullfile(d, 'forces_moments.png'));

%% Reference flight
d = subdir(outdir, 'reference');
ev = [E.t_rail, E.t_bo, E.t_apo]; en = {L.rail, L.bo, L.apo};
fig = newfig(16, 10);
plot(R(:,c.t), R(:,c.h), 'b', 'LineWidth', 1.6); hold on; grid on;
pts = [E.t_rail E.h_rail; E.t_bo E.h_bo; E.t_apo E.apogee; E.t_land 0];
plot(pts(:,1), pts(:,2), 'ko', 'MarkerFaceColor', 'r');
text(E.t_rail+8, E.h_rail+60, L.rail); text(E.t_bo+8, E.h_bo, L.bo);
text(E.t_apo+10, E.apogee, [L.apo ' + ' L.deploy]); text(E.t_land-70, 180, L.land);
xlabel(L.t); ylabel(L.h); title(L.T_alt);
savefig_png(fig, fullfile(d, 'altitude.png'));

fig = newfig(16, 13);
subplot(2,2,1);
plot(R(:,c.east), R(:,c.h), 'b', 'LineWidth', 1.4); grid on; xlabel(L.east); ylabel(L.h);
subplot(2,2,2);
plot(R(:,c.north), R(:,c.h), 'b', 'LineWidth', 1.4); grid on; xlabel(L.north); ylabel(L.h);
subplot(2,2,3);
plot(R(:,c.east), R(:,c.north), 'b', 'LineWidth', 1.4); hold on; grid on;
plot(0, 0, 'ks', E.east_apo, E.north_apo, 'ro', E.east_land, E.north_land, 'kx');
xlabel(L.east); ylabel(L.north);
subplot(2,2,4);
plot3(R(:,c.east), R(:,c.north), R(:,c.h), 'b', 'LineWidth', 1.4); grid on; view(35, 20);
xlabel(L.east); ylabel(L.north); zlabel(L.h);
savefig_png(fig, fullfile(d, 'trajectory.png'));

fig = newfig(16, 12);
subplot(2,1,1);
plot(R(:,c.t), R(:,c.speed), 'b', R(:,c.t), R(:,c.vup), 'r', 'LineWidth', 1.3); grid on;
xlabel(L.t); ylabel(L.speed); title(L.T_vel); legend(L.speed_total, L.speed_vert, 'Location', 'northeast');
subplot(2,1,2);
plot(A(:,c.t), A(:,c.speed), 'b', A(:,c.t), A(:,c.vup), 'r', 'LineWidth', 1.3); grid on; hold on;
xlim([0 E.t_apo]); mark(ev, en); xlabel(L.t); ylabel(L.speed);
savefig_png(fig, fullfile(d, 'velocity.png'));

fig = newfig(16, 12);
subplot(2,1,1);
plot(A(:,c.t), A(:,c.accel), 'b', A(:,c.t), A(:,c.acc_up), 'r', 'LineWidth', 1.3); grid on; hold on;
xlim([0 E.t_apo]); mark(ev, en); xlabel(L.t); ylabel(L.accel); title(L.T_acc);
legend(L.accel_total, L.accel_vert, 'Location', 'northeast');
subplot(2,1,2);
plot(A(:,c.t), A(:,c.ax_g), 'b', A(:,c.t), A(:,c.lat_g), 'r', 'LineWidth', 1.3); grid on;
xlim([0 4]); xlabel(L.t); ylabel(L.gload); legend(L.axial, L.lateral, 'Location', 'northeast');
savefig_png(fig, fullfile(d, 'acceleration.png'));

ti = [0, E.t_rail, E.t_qmax, E.t_bo, E.t_apo, E.t_dep, E.t_land];
nm = {'Lift-off', 'Rail exit', 'Max dynamic pressure', 'Burnout', 'Apogee', 'Parachute deployment', 'Touchdown'};
rows = cell(numel(ti), 7);
[tu, iu] = unique(R(:,c.t)); Ru = R(iu,:);
for k = 1:numel(ti)
    s = interp1(tu, Ru, min(max(ti(k), tu(1)), tu(end)));
    spd = s(c.speed);
    if k == 6, spd = E.v_dep; end   % speed when the canopy opens
    rows(k,:) = {nm{k}, ti(k), s(c.h), spd, s(c.mach), s(c.east), s(c.north)};
end
write_table(fullfile(d, 'events'), {'Event', 'Time (s)', 'Altitude (m)', 'Speed (m/s)', 'Mach', 'East (m)', 'North (m)'}, rows);
rows = {
 'Rail exit speed', E.v_rail, 'm/s';
 'Burnout speed', E.v_bo, 'm/s';
 'Maximum speed', E.vmax, 'm/s';
 'Maximum Mach', E.mmax, '-';
 'Maximum acceleration', E.amax, 'm/s^2';
 'Maximum axial load factor', E.axg_max, 'g';
 'Maximum dynamic pressure', E.qmax/1000, 'kPa';
 'Apogee above pad', E.apogee, 'm';
 'Time to apogee', E.t_apo, 's';
 'Speed at apogee', E.v_apo, 'm/s';
 'Vertical touchdown speed', E.v_land_vert, 'm/s';
 'Flight time', E.t_land, 's';
 'Drift at touchdown', E.drift, 'm';
 };
write_table(fullfile(d, 'summary'), {'Quantity', 'Value', 'Unit'}, rows);

%% Static stability
d = subdir(outdir, 'static');
F = A(A(:,c.t) >= E.t_rail, :);
good = F(:,c.vair) >= 30;
fig = newfig(16, 10);
plot(F(:,c.t), F(:,c.xcg), 'b', F(:,c.t), F(:,c.xcp), 'r', 'LineWidth', 1.6); grid on; hold on;
set(gca, 'YDir', 'reverse'); xlim([0 E.t_apo]); mark(ev, en);
xlabel(L.t); ylabel(L.pos); title(L.T_cgcp); legend(L.xcg, L.xcp, 'Location', 'east');
savefig_png(fig, fullfile(d, 'cg_cp.png'));
fig = newfig(16, 12);
subplot(2,1,1);
plot(F(:,c.t), F(:,c.sm), 'b', 'LineWidth', 1.5); grid on; hold on;
plot([0 E.t_apo], [1.5 1.5], 'k--'); xlim([0 E.t_apo]); ylim([0 3]); mark(ev, en);
xlabel(L.t); ylabel(L.sm); title(L.T_sm);
subplot(2,1,2);
plot(F(:,c.t), F(:,c.sm), 'b', 'LineWidth', 1.5); grid on; hold on;
plot([0 4], [1.5 1.5], 'k--'); xlim([0 4]); ylim([0 3]); mark([E.t_rail E.t_bo], {L.rail, L.bo});
xlabel(L.t); ylabel(L.sm);
savefig_png(fig, fullfile(d, 'margin_vs_time.png'));
bo = F(F(:,c.t) <= E.t_bo, :); co = F(F(:,c.t) > E.t_bo & good, :);
fig = newfig(16, 10);
plot(bo(:,c.mach), bo(:,c.sm), 'b', co(:,c.mach), co(:,c.sm), 'r', 'LineWidth', 1.6); grid on; hold on;
mm = linspace(0.1, max(F(:,c.mach)), 60); s0 = zeros(2, numel(mm));
for k = 1:numel(mm)
    x1 = cp_slope(P0, mm(k));
    s0(1,k) = (x1 - 1.560)/P0.D; s0(2,k) = (x1 - 1.498)/P0.D;
end
plot(mm, s0(1,:), 'k:', mm, s0(2,:), 'k--');
xlabel(L.mach); ylabel(L.sm); title(L.T_sm);
legend(L.boost, L.coast, L.sm_static_wet, L.sm_static_dry, 'Location', 'southeast');
savefig_png(fig, fullfile(d, 'margin_vs_mach.png'));
ti = [E.t_rail, 0.5, interp_mach_time(bo, c, 0.3), 1.0, E.t_qmax, E.t_bo, 5, 10, 15, 20, E.t_apo - 0.3];
[tu, iu] = unique(R(:,c.t)); Ru = R(iu,:);
rows = cell(numel(ti), 7);
for k = 1:numel(ti)
    s = interp1(tu, Ru, ti(k));
    rows(k,:) = {ti(k), s(c.mach), s(c.vair), s(c.aoa)*r2d, s(c.xcg), s(c.xcp), s(c.sm)};
end
write_table(fullfile(d, 'margin_table'), {'Time (s)', 'Mach', 'Airspeed (m/s)', 'Incidence (deg)', 'x_CG (m)', 'x_CP (m)', 'Margin (cal)'}, rows);
x03 = cp_slope(P0, 0.3);
rows = {
 'Mach 0.3, lift-off CG, zero incidence', (x03-1.560)/P0.D;
 'Mach 0.3 in flight', E.sm_m03;
 'Rail exit', E.sm_rail;
 'Minimum in flight (airspeed >= 30 m/s)', E.sm_min;
 'Maximum in flight', E.sm_max;
 };
write_table(fullfile(d, 'margin_summary'), {'Case', 'Static margin (cal)'}, rows);

%% Response to disturbances
d = subdir(outdir, 'dynamic');
cases = {
 'D1', 'Crosswind step +5 m/s at 1.0 s', {'gust_type',1,'gust_t0',1.0,'gust_dV',5}, 1.0;
 'D2', 'Head-wind 1-cos pulse +6 m/s, 0.4 s, at 5 s', {'gust_type',2,'gust_t0',5.0,'gust_dur',0.4,'gust_dV',6,'gust_from_deg',90}, 5.4;
 'D3', 'Pitch-rate disturbance +20 deg/s at 4 s', {'kick_t0',4.0,'kick_dq_dps',20}, 4.05;
 'D4', 'Crosswind step +5 m/s just after rail exit (0.35 s)', {'gust_type',1,'gust_t0',0.35,'gust_dV',5}, 0.35;
 };
rows = cell(0, 11); S = cell(size(cases,1), 1);
for k = 1:size(cases,1)
    arg = cases{k,3};
    P = params(arg{:});
    S{k} = sim_6dof(P, dt);
    Ek = flight_metrics(S{k}, P);
    r = response(S{k}, R, cases{k,4}, c);
    response_figure(fullfile(d, [cases{k,1} '_response.png']), S{k}, R, cases{k,4}, [L.T_resp ': ' cases{k,2}], L, c);
    rows(end+1,:) = {cases{k,1}, cases{k,2}, 1.0, r.peak_aoa, r.peak_q, r.peak_r, r.zeta, r.freq, r.settle, Ek.apogee - E.apogee, r.verdict};
end
% D1 and D3 with aerodynamic damping +/-30%
kd = [0.7 1.0 1.3]; Sd = cell(3, 1); Sg = cell(3, 1);
for k = 1:3
    P = params('kick_t0', 4.0, 'kick_dq_dps', 20, 'k_damp', kd(k));
    Pr = params('k_damp', kd(k));
    X = sim_6dof(P, dt); Xr = sim_6dof(Pr, dt); Sd{k} = {X, Xr};
    r = response(X, Xr, 4.05, c);
    rows(end+1,:) = {sprintf('D3 damping x%.1f', kd(k)), 'Pitch disturbance, aerodynamic damping scaled', kd(k), r.peak_aoa, r.peak_q, r.peak_r, r.zeta, r.freq, r.settle, NaN, r.verdict};
    P = params('gust_type', 1, 'gust_t0', 1.0, 'gust_dV', 5, 'k_damp', kd(k));
    X = sim_6dof(P, dt); Sg{k} = {X, Xr};
    r = response(X, Xr, 1.0, c);
    rows(end+1,:) = {sprintf('D1 damping x%.1f', kd(k)), 'Crosswind step, aerodynamic damping scaled', kd(k), r.peak_aoa, r.peak_q, r.peak_r, r.zeta, r.freq, r.settle, NaN, r.verdict};
end
write_table(fullfile(d, 'dynamic_summary'), {'Case', 'Disturbance', 'Damping factor', 'Peak d-incidence (deg)', 'Peak d-pitch rate (deg/s)', 'Peak d-yaw rate (deg/s)', 'Damping ratio (measured)', 'Frequency (Hz)', 'Settling time (s)', 'Apogee change (m)', 'Response'}, rows);
fig = newfig(16, 12);
sty = {'r', 'b', 'g'}; leg = {'-30%', '100%', '+30%'};
sets = {Sd, Sg}; t0s = [4.05 1.0]; yl = {L.q, L.r}; col = [c.q c.r];
for m = 1:2
    subplot(2,1,m); hold on; grid on;
    for k = 1:3
        [tt, dy] = delta(sets{m}{k}{1}, sets{m}{k}{2}, col(m), c);
        plot(tt, dy*r2d, sty{k}, 'LineWidth', 1.2);
    end
    xlim([t0s(m)-0.2 t0s(m)+5]); xlabel(L.t); ylabel(['\Delta ' yl{m}]);
    legend(leg{:}, 'Location', 'northeast');
end
subplot(2,1,1); title(L.T_damp);
savefig_png(fig, fullfile(d, 'damping_sensitivity.png'));
% linearised pitch damping along the reference flight
G = F(F(:,c.vair) >= 30, :);
ks = [0.7 1.0 1.3]; zt = zeros(size(G,1), 3); zr = zeros(size(G,1), 1); fn = zr;
for i = 1:size(G,1)
    [~, ~, ~, ~, ~, mdot, dIyy] = mass_props(G(i,c.t), P0);
    [xcp0, cna] = cp_slope(P0, G(i,c.mach));
    qd = G(i,c.qdyn); V = G(i,c.vair); I = G(i,c.iyy); xg = G(i,c.xcg);
    kk = qd*P0.S*cna*(xcp0 - xg);
    Ca = qd*P0.S*P0.D^2*(-cmq_of(P0, G(i,c.mach), xg))/(2*V);
    Cj = mdot*(P0.x_exit - xg)^2 + dIyy;
    a = qd*P0.S*cna/(G(i,c.mass)*V);
    for j = 1:3
        C = ks(j)*Ca + Cj;
        wn = sqrt(max(kk + C*a, 0)/I);
        zt(i,j) = (C/I + a)/(2*wn);
        if j == 2, zr(i) = C/(2*sqrt(kk*I)); fn(i) = wn/(2*pi); end
    end
end
fig = newfig(16, 12);
subplot(2,1,1);
plot(G(:,c.t), zt(:,2), 'b', G(:,c.t), zt(:,1), 'r--', G(:,c.t), zt(:,3), 'g--', G(:,c.t), zr, 'k:', 'LineWidth', 1.3);
grid on; hold on; plot([0 E.t_apo], [0.05 0.05], 'k'); xlim([0 E.t_apo]);
xlabel(L.t); ylabel(L.zeta); legend('100%', '-30%', '+30%', L.zeta_rot, 'Location', 'northeast');
subplot(2,1,2);
plot(G(:,c.t), fn, 'b', 'LineWidth', 1.3); grid on; xlim([0 E.t_apo]); xlabel(L.t); ylabel(L.freq);
savefig_png(fig, fullfile(d, 'damping_ratio_theory.png'));
rows = cell(0, 4);
tl = [E.t_rail 1 E.t_bo 5 10 15 20];
for k = 1:numel(tl)
    if tl(k) >= G(1,c.t) && tl(k) <= G(end,c.t)
        rows(end+1,:) = {tl(k), interp1(G(:,c.t), fn, tl(k)), interp1(G(:,c.t), zr, tl(k)), interp1(G(:,c.t), zt(:,2), tl(k))};
    end
end
write_table(fullfile(d, 'damping_ratio_theory'), {'Time (s)', 'Natural frequency (Hz)', 'Damping ratio, rotation only', 'Damping ratio, with lift-force coupling'}, rows);

%% Sensitivity
d = subdir(outdir, 'sensitivity');
sc = {
 'Reference (6.0 m, 10 deg, 6 m/s)', {};
 'S1 alternate launch: 5.25 m rail, 5 deg', {'rail_len',5.25,'tilt_deg',5};
 'S2 strong crosswind 10 m/s', {'wind_mean',10};
 'S3 CG 20 mm further aft', {'dxcg',0.020};
 'S4 mass +3%', {'mass_scale',1.03};
 'S5 mass -3%', {'mass_scale',0.97};
 'S6 thrust curve from RATOC.mat', {'use_ratoc',1};
 };
n = size(sc,1); X = cell(n,1); Em = cell(n,1);
for k = 1:n
    arg = sc{k,2};
    P = params(arg{:});
    if k == 1, X{k} = R; else, X{k} = sim_6dof(P, dt); end
    Em{k} = flight_metrics(X{k}, P);
end
fld = {'v_rail','aoa_rail','sm_rail','sm_m03','sm_min','aoa_max','q_max','r_max','qmax','apogee','v_apo','drift'};
hdr = {'Case','Rail exit speed (m/s)','Incidence at rail exit (deg)','Margin at rail exit (cal)','Margin at Mach 0.3 (cal)','Minimum margin (cal)','Max incidence (deg)','Max pitch rate (deg/s)','Max yaw rate (deg/s)','Max q (Pa)','Apogee (m)','Speed at apogee (m/s)','Drift at landing (m)'};
rows = cell(n, numel(fld)+1); val = zeros(n, numel(fld));
for k = 1:n
    rows{k,1} = sc{k,1};
    for j = 1:numel(fld), val(k,j) = Em{k}.(fld{j}); rows{k,j+1} = val(k,j); end
end
write_table(fullfile(d, 'sensitivity_table'), hdr, rows);
jj = [1 3 5 6 9 10];
pc = 100*(val(2:n, jj) - repmat(val(1,jj), n-1, 1))./abs(repmat(val(1,jj), n-1, 1));
rows = cell(numel(jj), 3);
for j = 1:numel(jj)
    [mx, k] = max(abs(pc(:,j)));
    rows(j,:) = {hdr{jj(j)+1}, sc{k+1,1}, sign(pc(k,j))*mx};
end
write_table(fullfile(d, 'most_influential'), {'Output', 'Case with the largest effect', 'Change (%)'}, rows);
colr = {'b','r','m','g','c','k',[0.6 0.4 0]};
fig = newfig(16, 16);
tit = {L.h, L.aoa, L.sm}; cc = [c.h c.aoa c.sm]; sca = [1 r2d 1]; xl = {[0 25], [0.3 4], [0.3 22]};
for m = 1:3
    subplot(3,1,m); hold on; grid on;
    for k = 1:n
        Z = X{k}(X{k}(:,c.t) <= Em{k}.t_apo, :);
        if m > 1, Z = Z(Z(:,c.t) >= Em{k}.t_rail, :); end
        plot(Z(:,c.t), Z(:,cc(m))*sca(m), 'Color', colr{k}, 'LineWidth', 1.1);
    end
    xlim(xl{m}); xlabel(L.t); ylabel(tit{m});
    if m == 3, ylim([0.5 3]); end
end
subplot(3,1,1); title(L.T_sens);
legend('Ref', 'S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'Location', 'southeast');
savefig_png(fig, fullfile(d, 'comparison.png'));
fig = newfig(16, 10);
bar(pc(:, [1 2 3 4 6])); grid on;
lbl = {'S1','S2','S3','S4','S5','S6'};
set(gca, 'XTick', 1:n-1, 'XTickLabel', lbl(1:n-1));
ylabel(L.change); legend('V rail', 'SM rail', 'SM min', 'max AoA', 'apogee', 'Location', 'southoutside', 'Orientation', 'horizontal');
savefig_png(fig, fullfile(d, 'percent_change.png'));

%% Loads and limits
d = subdir(outdir, 'limits');
P = params('gust_type', 1, 'gust_t0', max(E.t_qmax - 0.05, 0.3), 'gust_dV', 6); % 6 m/s crosswind step near max q
Xq = sim_6dof(P, dt);
w = Xq(:,c.t) >= E.t_qmax - 0.3 & Xq(:,c.t) <= E.t_qmax + 0.4;
aoa_gq = max(Xq(w,c.aoa))*r2d;
S2 = Em{3}; S1 = Em{2};
rows = {
 'Max dynamic pressure (kPa)', E.qmax/1000, '48.0 (LC2)', passed(E.qmax/1000 <= 48.0*1.02);
 'Highest dynamic pressure, all cases (kPa)', max(val(:,9))/1000, '48.0 (LC2)', passed(max(val(:,9))/1000 <= 48.0*1.02);
 'Mach at max q', E.mach_qmax, '0.873 (LC2)', '-';
 'Incidence at max q, reference (deg)', E.aoa_qmax, '< 5', passed(E.aoa_qmax < 5);
 'Peak incidence near max q, sharp 6 m/s crosswind gust (deg)', aoa_gq, '< 5', passed(aoa_gq < 5);
 'Incidence at max q, 10 m/s wind (deg)', S2.aoa_qmax, '< 5', passed(S2.aoa_qmax < 5);
 'Static margin at Mach 0.3 (cal)', E.sm_m03, '1.5 to 2.5', passed(E.sm_m03 >= 1.5 && E.sm_m03 <= 2.5);
 'Static margin at rail exit, reference (cal)', E.sm_rail, '1.5', passed(E.sm_rail >= 1.5);
 'Lowest static margin at rail exit, all cases (cal)', min(val(:,3)), '1.0', passed(min(val(:,3)) >= 1.0);
 'Highest static margin in flight (cal)', E.sm_max, '2.5', passed(E.sm_max <= 2.5);
 'Rail exit speed, 6.0 m rail (m/s)', E.v_rail, '>= 25', passed(E.v_rail >= 25);
 'Rail exit speed, 5.25 m rail (m/s)', S1.v_rail, '>= 25', passed(S1.v_rail >= 25);
 'Speed at deployment (m/s)', E.v_dep, '< 40', passed(E.v_dep < 40);
 'Highest speed at apogee, all cases (m/s)', max(val(:,11)), '< 40', passed(max(val(:,11)) < 40);
 'Vertical touchdown speed (m/s)', E.v_land_vert, '<= 6.0', passed(E.v_land_vert <= 6.0);
 'Maximum axial load factor (g)', E.axg_max, '15.56 (LC1)', passed(E.axg_max <= 15.56);
 'Maximum lateral load factor (g)', E.latg_max, '-', '-';
 'Largest drift at landing, all cases (m)', max(val(:,12)), '-', '-';
 };
write_table(fullfile(d, 'limits'), {'Output', 'Value', 'Limit', 'Result'}, rows);

%% Checks
d = subdir(outdir, 'checks');
% vertical flight, no drag, constant thrust and g, against the rocket equation
P = params('verify_const', 1, 'tilt_deg', 0, 'wind_mean', 0, 'aero_on', 0, 'chute_on', 0);
Xv = sim_6dof(P, 0.001);
Ev = flight_metrics(Xv, P);
g0 = 9.80665; Mi = P.mp_m(1); Mf = P.mp_m(end); Tb = P.T_bo;
Ve = trapz(P.thrust_t, P.thrust_F)/(Mi - Mf); u = Mf/Mi;
an = [Ve*log(1/u) - g0*Tb, Ve*Tb*(1 + u*log(u)/(1-u)) - 0.5*g0*Tb^2, 0, 0];
an(3) = an(2) + an(1)^2/(2*g0); an(4) = Tb + an(1)/g0;
sm = [Ev.v_bo, Ev.h_bo, Ev.apogee, Ev.t_apo];
nm = {'Burnout speed (m/s)', 'Burnout height (m)', 'Apogee (m)', 'Time to apogee (s)'};
rows = cell(4, 5);
for k = 1:4
    e = 100*(sm(k) - an(k))/an(k);
    rows(k,:) = {nm{k}, an(k), sm(k), e, passed(abs(e) < 0.5)};
end
write_table(fullfile(d, 'rocket_equation'), {'Quantity', 'Analytic', 'Simulation', 'Error (%)', 'Result (< 0.5%)'}, rows);
% time step
hs = [0.01 0.005 0.001]; V = zeros(3, 4);
for k = 1:3
    Xh = sim_6dof(P0, hs(k));
    Eh = flight_metrics(Xh, P0);
    V(k,:) = [Eh.v_rail, Eh.v_bo, Eh.apogee, Eh.qmax];
end
rows = cell(3, 6);
for k = 1:3
    dd = 100*max(abs(V(k,:) - V(3,:))./abs(V(3,:)));
    rows(k,:) = {hs(k), V(k,1), V(k,2), V(k,3), V(k,4), dd};
end
write_table(fullfile(d, 'time_step'), {'Step (s)', 'Rail exit speed (m/s)', 'Burnout speed (m/s)', 'Apogee (m)', 'Max q (Pa)', 'Largest difference from 0.001 s (%)'}, rows);
fig = newfig(16, 10);
semilogx(hs, 100*(V - repmat(V(3,:), 3, 1))./repmat(V(3,:), 3, 1), 'o-', 'LineWidth', 1.3); grid on;
xlabel(L.dt); ylabel(L.change); title(L.T_dt); legend('V rail', 'V burnout', 'apogee', 'max q', 'Location', 'northwest');
savefig_png(fig, fullfile(d, 'timestep.png'));
% OpenRocket, Sim_10deg_dt0.01
[tu, iu] = unique(R(:,c.t)); Ru = R(iu,:);
s03 = interp1(tu, Ru, 0.32);
nm = {'Rail exit speed (m/s)', 'Rail exit time (s)', 'Burnout speed (m/s)', 'Burnout altitude (m)', 'Apogee (m)', 'Time to apogee (s)', 'Speed at apogee (m/s)', 'North position at apogee (m)', 'East position at apogee (m)', 'Vertical touchdown speed (m/s)', 'Flight time (s)', 'Margin at 0.32 s (cal)', 'Margin at Mach 0.3 (cal)'};
orv = [40.50 0.32 292.1 313.1 2717.6 22.74 36.5 -303.9 901.5 5.10 524.1 1.103 1.715];
us = [E.v_rail E.t_rail E.v_bo E.h_bo E.apogee E.t_apo E.v_apo E.north_apo E.east_apo E.v_land_vert E.t_land s03(c.sm) E.sm_m03];
rows = cell(numel(orv), 4);
for k = 1:numel(orv)
    rows(k,:) = {nm{k}, orv(k), us(k), 100*(us(k) - orv(k))/abs(orv(k))};
end
write_table(fullfile(d, 'openrocket'), {'Quantity', 'OpenRocket', 'This model', 'Difference (%)'}, rows);
O = dlmread(fullfile(here, 'or_reference.csv'), ',', 1, 0);
fig = newfig(16, 16);
subplot(3,1,1);
plot(O(:,1), O(:,2), 'k--', R(:,c.t), R(:,c.h), 'b', 'LineWidth', 1.3); grid on; xlim([0 30]);
xlabel(L.t); ylabel(L.h); title(L.T_or); legend('OpenRocket', 'DOF6', 'Location', 'southeast');
subplot(3,1,2);
plot(O(:,1), O(:,3), 'k--', R(:,c.t), R(:,c.speed), 'b', 'LineWidth', 1.3); grid on; xlim([0 30]);
xlabel(L.t); ylabel(L.speed);
subplot(3,1,3);
w = O(:,1) >= 0.32 & O(:,1) <= 22; w2 = R(:,c.t) >= E.t_rail & R(:,c.t) <= 22;
plot(O(w,1), O(w,12), 'k--', R(w2,c.t), R(w2,c.sm), 'b', 'LineWidth', 1.3); grid on; xlim([0 22]);
xlabel(L.t); ylabel(L.sm);
savefig_png(fig, fullfile(d, 'openrocket_overlay.png'));

save(fullfile(outdir, 'results.mat'), 'R', 'E', 'S', 'X', 'Em', 'P0');
end

function [xcp, cna] = cp_slope(P, M)
k = 0.02*pi/180;
n = [lin_interp2(P.Mach_bp,P.AoA_bp,P.CN_nose,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.CN_body,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.CN_fins,M,k)];
x = [lin_interp2(P.Mach_bp,P.AoA_bp,P.X_nose,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.X_body,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.X_fins,M,k)];
cna = sum(n)/k;
xcp = sum(n.*x)/sum(n);
end

function v = cmq_of(P, M, xcg)
k = 0.02*pi/180;
n = [lin_interp2(P.Mach_bp,P.AoA_bp,P.CN_nose,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.CN_body,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.CN_fins,M,k)]/k;
x = [lin_interp2(P.Mach_bp,P.AoA_bp,P.X_nose,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.X_body,M,k), lin_interp2(P.Mach_bp,P.AoA_bp,P.X_fins,M,k)];
v = -2*sum(n.*((x - xcg)/P.D).^2);
end

function t = interp_mach_time(B, c, M)
j = find(B(:,c.mach) >= M, 1);
t = interp1(B(j-1:j,c.mach), B(j-1:j,c.t), M);
end

function [t, dy] = delta(X, R, col, c)
[tr, ir] = unique(R(:,c.t));
t = X(:,c.t);
k = t <= min(tr(end), 22);
t = t(k);
dy = X(k,col) - interp1(tr, R(ir,col), t);
[t, iu] = unique(t); dy = dy(iu);
end

function r = response(X, R, t0, c)
% peak, damping ratio and settling time of the difference from the reference flight
r2d = 180/pi;
[t, da] = delta(X, R, c.alpha, c);
[~, db] = delta(X, R, c.beta, c);
[~, dq] = delta(X, R, c.q, c);
[~, dr] = delta(X, R, c.r, c);
k = t >= t0 - 0.6 & t <= t0 + 8;
t = t(k); da = da(k); db = db(k); dq = dq(k); dr = dr(k);
inc = hypot(da, db)*r2d;
r.peak_aoa = max(inc);
r.peak_q = max(abs(dq))*r2d;
r.peak_r = max(abs(dr))*r2d;
if max(abs(db)) > max(abs(da)), y = db; else, y = da; end
after = t > t0 + 0.02;
ty = t(after); y = y(after);
p = find(y(2:end-1) > y(1:end-2) & y(2:end-1) >= y(3:end)) + 1;
m = find(y(2:end-1) < y(1:end-2) & y(2:end-1) <= y(3:end)) + 1;
ex = sort([p; m]);
r.zeta = NaN; r.freq = NaN;
if numel(ex) >= 3
    amp = abs(diff(y(ex)));                      % peak-to-trough swings
    nn = find(amp < 0.02*amp(1), 1);
    if isempty(nn), nn = numel(amp) + 1; end
    amp = amp(1:nn-1); nn = min(numel(amp), 5);
    if nn >= 2
        del = log(amp(1)/amp(nn))/(nn-1);        % decrement per half cycle
        r.zeta = del/sqrt(pi^2 + del^2);
        r.freq = 1/(2*mean(diff(ty(ex(1:nn)))));
    end
end
pk = max(inc(t >= t0));
last = find(inc > 0.05*pk & t >= t0, 1, 'last');
r.settle = t(last) - t0;
if last >= numel(t) - 1, r.settle = NaN; end
if isnan(r.settle)
    r.verdict = 'not settled within 8 s';
elseif ~isnan(r.zeta) && r.zeta > 0
    r.verdict = 'decaying';
else
    r.verdict = 'returns to reference';
end
end

function response_figure(file, X, R, t0, ttl, L, c)
r2d = 180/pi;
fig = newfig(18, 22);
col = {c.alpha, c.beta, c.roll, c.pitch, c.yaw, c.p, c.q, c.r};
yl = {L.aoa, L.beta, L.roll, L.pitch, L.yaw, L.p, L.q, L.r};
for k = 1:8
    subplot(4,2,k); hold on; grid on;
    a = R(:,c.t) <= 22 & R(:,c.s_rail) >= 6; b = X(:,c.t) <= 22 & X(:,c.s_rail) >= 6;
    plot(R(a,c.t), R(a,col{k})*r2d, 'k--', X(b,c.t), X(b,col{k})*r2d, 'b', 'LineWidth', 1.0);
    xlim([max(0.3, t0-0.5) t0+6]); xlabel(L.t); ylabel(yl{k});
end
subplot(4,2,1); title(ttl);
subplot(4,2,2); legend(L.ref, L.disturbed, 'Location', 'northeast');
savefig_png(fig, file);
end

function mark(t, names)
yl = ylim;
for k = 1:numel(t)
    plot([t(k) t(k)], yl, 'k:');
    text(t(k), yl(1) + (0.95 - 0.12*mod(k-1,3))*diff(yl), [' ' names{k}]);
end
ylim(yl);
end

function s = passed(ok)
if ok, s = 'pass'; else, s = 'exceeded'; end
end

function d = subdir(outdir, name)
d = fullfile(outdir, name);
if ~exist(d, 'dir'), mkdir(d); end
end

function fig = newfig(w, h)
fig = figure('Visible', 'off', 'Color', 'w');
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [w h], 'PaperPosition', [0 0 w h], ...
    'Units', 'centimeters', 'Position', [1 1 w h]);
set(fig, 'DefaultAxesFontSize', 9, 'DefaultTextFontSize', 9);
end

function savefig_png(fig, file)
print(fig, '-dpng', '-r300', file);
close(fig);
end

function write_table(name, head, rows)
fid = fopen([name '.csv'], 'w');
fprintf(fid, '%s\n', strjoin(head, ';'));
for i = 1:size(rows,1)
    r = rows(i,:);
    for j = 1:numel(r)
        if ~ischar(r{j})
            if isempty(r{j}) || isnan(r{j}), r{j} = '-'; else, r{j} = sprintf('%.6g', r{j}); end
        end
    end
    fprintf(fid, '%s\n', strjoin(r, ';'));
end
fclose(fid);
end

function L = labels()
L.t = 'Time (s)';
L.h = 'Altitude above pad (m)';
L.speed = 'Speed (m/s)';
L.speed_total = 'Total';
L.speed_vert = 'Vertical';
L.accel = 'Acceleration (m/s^2)';
L.accel_total = 'Magnitude';
L.accel_vert = 'Vertical';
L.gload = 'Load factor (g)';
L.axial = 'Axial';
L.lateral = 'Lateral';
L.east = 'East (m)';
L.north = 'North (m)';
L.aoa = 'Angle of attack \alpha (deg)';
L.beta = 'Sideslip \beta (deg)';
L.roll = 'Roll \phi (deg)';
L.pitch = 'Pitch \theta (deg)';
L.yaw = 'Yaw \psi (deg)';
L.p = 'Roll rate p (deg/s)';
L.q = 'Pitch rate q (deg/s)';
L.r = 'Yaw rate r (deg/s)';
L.pos = 'Station from nose tip (m)';
L.xcg = 'Centre of gravity';
L.xcp = 'Centre of pressure';
L.xcg_m = 'x_CG (m)';
L.xcp_m = 'x_CP (m)';
L.sm = 'Static margin (cal)';
L.mach = 'Mach number';
L.rail = 'Rail exit';
L.bo = 'Burnout';
L.apo = 'Apogee';
L.deploy = 'Deployment';
L.land = 'Touchdown';
L.ref = 'Reference';
L.disturbed = 'Disturbed';
L.boost = 'Boost';
L.coast = 'Coast';
L.sm_static_wet = 'Static, lift-off CG';
L.sm_static_dry = 'Static, burnout CG';
L.force = 'Force (N)';
L.moment = 'Moment (N m)';
L.thrust = 'Thrust';
L.thrust_N = 'Thrust (N)';
L.mass = 'Mass (kg)';
L.iyy = 'Iyy (kg m^2)';
L.drag = 'Drag';
L.weight = 'Weight';
L.normal = 'Normal force';
L.restoring = 'Restoring moment';
L.damping = 'Aerodynamic damping';
L.jet = 'Jet damping';
L.cna = 'CN_\alpha (1/rad)';
L.ca = 'CA';
L.cmq = 'Cmq';
L.zeta = 'Damping ratio \zeta';
L.zeta_rot = 'Rotation only';
L.freq = 'Natural frequency (Hz)';
L.change = 'Change from reference (%)';
L.dt = 'Time step (s)';
L.T_alt = 'Altitude against time';
L.T_vel = 'Speed against time';
L.T_acc = 'Acceleration against time';
L.T_cgcp = 'CG and CP travel';
L.T_sm = 'Static margin';
L.T_resp = 'Response to disturbance';
L.T_damp = 'Sensitivity to damping model';
L.T_sens = 'Sensitivity analysis';
L.T_or = 'Comparison with OpenRocket 24.12';
L.T_dt = 'Time-step sensitivity';
end
