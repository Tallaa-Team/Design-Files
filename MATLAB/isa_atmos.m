function [rho, a, p, T] = isa_atmos(h)
% ISA atmosphere, h above sea level (m).
h = min(max(h, -500), 20000);
if h <= 11000
    T = 288.15 - 0.0065*h;
    p = 101325*(T/288.15)^5.255877;
else
    T = 216.65;
    p = 22632.06*exp(-9.80665*(h - 11000)/(287.05287*T));
end
rho = p/(287.05287*T);
a = sqrt(1.4*287.05287*T);
end
