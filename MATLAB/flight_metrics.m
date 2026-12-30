function E = flight_metrics(M, P)
% Flight events and maximum values from the simulation log.
c = log_cols();
[t, iu] = unique(M(:,c.t)); M = M(iu,:);
r2d = 180/pi;
% rail exit
i = find(M(:,c.s_rail) >= P.rail_len, 1);
if isempty(i) || i < 2
    error('flight_metrics: rocket did not leave the rail');
end
s1 = M(i-1,c.s_rail); s2 = M(i,c.s_rail);
f = (P.rail_len - s1)/(s2 - s1);
rail = M(i-1,:) + f*(M(i,:) - M(i-1,:));
E.t_rail = rail(c.t); E.v_rail = rail(c.speed); E.h_rail = rail(c.h);
E.vair_rail = rail(c.vair); E.aoa_rail = rail(c.aoa)*r2d; E.sm_rail = rail(c.sm);
% burnout
E.t_bo = P.T_bo;
E.v_bo = interp1(t, M(:,c.speed), P.T_bo);
E.h_bo = interp1(t, M(:,c.h), P.T_bo);
% apogee
[E.apogee, k] = max(M(:,c.h));
E.t_apo = t(k);
jd = find(M(:,c.phase) == 4, 1);
if ~isempty(jd) && jd > 1
    k = jd - 1; E.t_apo = t(k);
end
E.v_apo = M(k,c.speed);
E.north_apo = M(k,c.north); E.east_apo = M(k,c.east);
asc = find(t >= E.t_rail & t <= E.t_apo);
A = M(asc,:);
E.vmax = max(A(:,c.speed)); E.mmax = max(A(:,c.mach));
E.amax = max(A(:,c.accel)); E.axg_max = max(A(:,c.ax_g)); E.latg_max = max(A(:,c.lat_g));
[E.qmax, k] = max(A(:,c.qdyn));
E.t_qmax = A(k,c.t); E.mach_qmax = A(k,c.mach); E.aoa_qmax = A(k,c.aoa)*r2d;
E.qalpha_max = max(A(:,c.qdyn).*A(:,c.aoa))*r2d/1000;         % kPa.deg
% incidence, margin and rates above 30 m/s
F = A(A(:,c.vair) >= 30, :);
[E.aoa_max, k] = max(F(:,c.aoa)); E.aoa_max = E.aoa_max*r2d; E.t_aoa_max = F(k,c.t);
E.sm_min = min(F(:,c.sm)); E.sm_max = max(F(:,c.sm));
E.p_max = max(abs(A(:,c.p)))*r2d;
E.q_max = max(abs(A(:,c.q)))*r2d;
E.r_max = max(abs(A(:,c.r)))*r2d;
% static margin at Mach 0.3 during boost
B = M(t <= P.T_bo & t >= E.t_rail, :);
j = find(B(:,c.mach) >= 0.3, 1);
if ~isempty(j) && j > 1
    E.sm_m03 = interp1(B(j-1:j,c.mach), B(j-1:j,c.sm), 0.3);
else
    E.sm_m03 = NaN;
end
% recovery and landing
j = find(M(:,c.phase) == 4, 1);
if isempty(j)
    E.t_dep = NaN; E.v_dep = NaN; E.h_dep = NaN;
else
    E.t_dep = t(j); E.v_dep = M(max(j-1,1),c.speed); E.h_dep = M(j,c.h);
end
E.t_land = t(end); E.v_land_vert = -M(end,c.vup); E.v_land = M(end,c.speed);
E.north_land = M(end,c.north); E.east_land = M(end,c.east);
E.drift = hypot(E.north_land, E.east_land);
end
