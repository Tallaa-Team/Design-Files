function [m, xcg, Iyy, Ixx, thrust, mdot, dIyy, dIxx] = mass_props(t, P)
% Mass, CG, inertia, thrust and their rates at time t.
n = numel(P.mp_t);
if t >= P.mp_t(n)
    m = P.mp_m(n); xcg = P.mp_xcg(n); Iyy = P.mp_Iyy(n); Ixx = P.mp_Ixx(n);
    mdot = 0; dIyy = 0; dIxx = 0;
else
    k = 1;
    while k < n-1 && t >= P.mp_t(k+1)
        k = k + 1;
    end
    h = P.mp_t(k+1) - P.mp_t(k);
    s = min(max((t - P.mp_t(k))/h, 0), 1);
    m    = P.mp_m(k) + s*(P.mp_m(k+1) - P.mp_m(k));
    xcg  = P.mp_xcg(k) + s*(P.mp_xcg(k+1) - P.mp_xcg(k));
    Iyy  = P.mp_Iyy(k) + s*(P.mp_Iyy(k+1) - P.mp_Iyy(k));
    Ixx  = P.mp_Ixx(k) + s*(P.mp_Ixx(k+1) - P.mp_Ixx(k));
    mdot = -(P.mp_m(k+1) - P.mp_m(k))/h;          % positive mass flow out
    dIyy = (P.mp_Iyy(k+1) - P.mp_Iyy(k))/h;
    dIxx = (P.mp_Ixx(k+1) - P.mp_Ixx(k))/h;
end
if t < 0 || t >= P.T_bo
    thrust = 0;
else
    thrust = lin_interp1(P.thrust_t, P.thrust_F, t);
end
end
