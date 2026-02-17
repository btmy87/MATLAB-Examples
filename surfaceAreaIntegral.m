%% surfaceAreaIntegral
% example to integrate surface area from a set of unstructured points
close all
clear
clc

%% random points
% surface is a cone of height 3 and radius 2
H = 9.0;
R = 1.5;

n = 10000;
z = rand(n, 1)*H*1.05;
tempTheta = rand(n, 1)*2.0*pi;
x = z.*R./H.*cos(tempTheta);
y = z.*R./H.*sin(tempTheta);


figure(Name="InputPoints");
axes;hold on;grid on;box on;
xlabel("x");ylabel("y");zlabel("z");
plot3(x, y, z, ".");
view(3);


%% Calculate transformed parameters
% need 2-D parameters for surface, in this case theta and z, but we'll use
% the generic u and v
u = atan2(y, x);
v = z; % 

figure(Name="Transformed Grid");
ha = axes;hold on;grid on;box on;
xlabel("u=\theta");ylabel("v=z");


dt = delaunay(u, v);
triplot(dt, u, v, "-", Color=0.5*(ha.Color+ha.XColor), ...
    LineWidth=0.5);

plot(u, v, '.', Color=ha.ColorOrder(1, :), MarkerSize=10);
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

%% Need interpolant functions for x, y, z = f(u, v)

fx = scatteredInterpolant(u, v, x, "linear", "linear");
fy = scatteredInterpolant(u, v, y, "linear", "linear");
fz = scatteredInterpolant(u, v, z, "linear", "linear");

% create grid for plotting
[UP, VP] = ndgrid(linspace(-pi, pi, 101), linspace(0, H, 102));

% and sample onto grid
XP = fx(UP, VP);
YP = fy(UP, VP);
ZP = fz(UP, VP);

% and plot
figure(Name="CoordinateFits");
tiledlayout("flow");
ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("X-fit");
contourf(UP, VP, XP, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("Y-fit");
contourf(UP, VP, YP, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("Z-fit");
contourf(UP, VP, ZP, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

%% Evaluate derivatives of X, Y, Z w.r.t. u and v
du = UP(2, 1)-UP(1, 1);
dv = VP(1, 2)-VP(1, 1);
[DXDU, DXDV] = gradient(XP, du, dv);
[DYDU, DYDV] = gradient(YP, du, dv);
[DZDU, DZDV] = gradient(ZP, du, dv);


figure(Name="Derivative Fits");
tiledlayout(2, 3);
ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("dx/du");
contourf(UP, VP, DXDU, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("dy/du");
contourf(UP, VP, DYDU, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("dz/du");
contourf(UP, VP, DZDU, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("dx/dv");
contourf(UP, VP, DXDV, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("dy/dv");
contourf(UP, VP, DYDV, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

ha = nexttile;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("dz/dv");
contourf(UP, VP, DZDV, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];

%% Evaluate Integral
% first calculate the integrand
RU = cat(3, DXDU, DYDU, DZDU);
RV = cat(3, DXDV, DYDV, DZDV);
RU_cross_RV = cross(RU, RV);
DS = vecnorm(RU_cross_RV, 2, 3);

figure(Name="Integrand");
ha = axes;hold on;grid on;
xlabel("u=\theta (rad)");ylabel("v=z");title("dS");
contourf(UP, VP, DS, ShowText="on");
ha.XTick = [-1, -0.5, 0, 0.5, 1].*pi;
ha.XTickLabel = ["-\pi", "-\pi/2", "0", "\pi/2", "\pi"];


% then integrate twice
u = UP(:, 1);
v = VP(1, :);
S = trapz(u, trapz(v, DS, 2));

% check the integral against cone formula
Scheck = pi*R*sqrt(H.^2+R.^2);

fprintf("S = %.4f, Scheck=%.4f, Err=%.2f%%\n", ...
    S, Scheck, (S-Scheck)./Scheck.*100);
