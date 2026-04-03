%% APPM 4360 Code
% Cooper Wark
clc; close all; clear all;

%{
Relevant Information from Paper:
PG - Prandtl-Glaurt Transformation, SC - Schwarz-Christoffel Transformation
z = x + iy
xi = x, eta = beta*y. Transformation used to account for PG for SW transformation
zeta = xi + i*eta

Solved for specific case of SC transform where leading edge of airfoil at
-1, trailing edge at 1 and the top/bottom of airfoil at + or - a. Where 0 <
a < 1. SC transform unravels inside of diamond into flat line on xi,
Im(zeta) > 0.

Solution is valid for M > 1

Making plots showing magnitude of effect of transformation over airfoil
geometry.
%}
%% Plot Toggles
plotgeo = 0;

%% Airfoil Geometry
if plotgeo == 1

a = 0.5;
x = [-1 0 1 0]; % LE/TE CCW
y = [0 -a 0 a]; % Top/Bottom CCW
figure();
patch(x,y,'blue');
xlabel("X Position");
ylabel("Y Position");
title("Airfoil Geometry a = "+ num2str(a))

end

%% Magnitude of Conformal Mapping Transformation Code/Plot
% Flow factors
Minf = 2;
beta = sqrt(Minf^2-1);

% Airfoil Geometry
a = 0.5; % Shoulder of Airfoil, 0 < a < 1
theta = deg2rad(5); % 5 degree wedge angle converted to radians
alpha = 2*theta/pi; % For simplified exponent in SC transformation
A = 1; % Solve for actual later w/ -1,1 as LE,TE

% Spatial Geometry
N = 1e3; % Resolution
eta_eps = 1e-3; % Epsilon to keep off Im(z) = 0
xi = linspace(-2,2,N);
zeta = xi + 1i*(beta*eta_eps); % transformed z=x+iy to zeta=xi+i*eta

% Calculate SC Derivative
fpzeta = A./(((zeta.^2-1).^(1-alpha)).*((zeta.^2-a^2).^alpha));

% Plotting xi vs |fpzeta|
figure(); hold on;
plot(xi,abs(fpzeta),'k'); % Xi vs Magnitude of fpzeta
xline([-1 1],'--r'); % Expected singularities from LE, TE
xline([-a a],'--b'); % Expected singularities from shoulders
% Labels
xlabel("Xi ($\xi$)",Interpreter="latex");
ylabel("Magnitude of f'($\zeta$)",Interpreter="latex");
title("Scaling Factor for Schwarz Christoffel Transformation, $M_\infty$ = " +num2str(Minf)+", a = " + num2str(a),Interpreter="latex");
% Stuff to put legend in better location
lgd = legend("|f'($\zeta$)|","Leading, Trailing Edges","","Shoulders","",Interpreter="latex");
ax = gca;
ax_pos = ax.InnerPosition; % [left bottom width height] of plot
lgd_pos = lgd.Position;    % [left bottom width height] of legend
new_left = (ax_pos(1) + ax_pos(3)) - (lgd_pos(3) / 1.5);
lgd.Position(1) = new_left;
% Scaling
ylim([0 5]);

%% Mesh Grid Code/Plot
% Set up mesh
res = 500;
xi_vec = linspace(-2,2,res);
eta_vec = linspace(1e-3,1,res);
[XI,ETA] = meshgrid(xi_vec,eta_vec);

% Combine from PG Transform
Z = XI + 1i*(beta*ETA);
FPZ = A./(((Z.^2-1).^(1-alpha)).*((Z.^2-a^2).^alpha));

% Plotting
numlines = 50; % Number of colour groups for plotting
figure(); hold on;
contourf(XI,ETA,log10(abs(FPZ)),numlines,lineColor="none");
colorbar;
colormap("jet");
plot([-1 1],[0 0],'x',MarkerSize=20);
plot([-a a],[0 0],'x',MarkerSize=20);
% Labels
xlabel("Xi ($\xi$)",Interpreter="latex");
ylabel("Eta ($\eta$)",Interpreter="latex");
title("Log Scaled Density of Mapping Transformation Derivative f'($\zeta$), $M_\infty$ = " +num2str(Minf)+", a = " + num2str(a),Interpreter="latex");
legend("f'($\zeta$)","Leading/Trailing Edge ($\pm$ 1)","Shoulders ($\pm$ a)",Interpreter="latex");

