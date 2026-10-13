% Symplectic Euler solver, Explicit method for the P variable (SEEP)
%
% The integration of q is treated by the implicit Euler method and the integration of p by the explicit Euler method:
%   q(i) = q(i-1) + h * dq/dt(p(i))
%   p(i) = p(i-1) + h * dp/dt(q(i-1))
% This method requires that the Hamiltonian H(q,p) is separable, i.e. H(q,p) = T(p) + V(q). 
% As a result, q(i) and p(i) can be calculated without solving a nonlinear equation system.
%
% This function is based on the "seep" function by
%   Francisco J. Beron-Vera, 28-Mar-2005
%   $Revision: 1.0 $  $Date: 28-Mar-2005 14:58:31 $,
% which is available within the "Symplectic Integrators" package on Matlab File Exchange. The available "seep" function was modified by
%   Julian Vogelei, Engineering Dynamics Group, University of Kassel, Germany


function [T,Z] = seep(Fcn,tspan,z0,options)

% Parameters
dof = size(z0,1)/2;             % DOF of the system (= HALF OF state space dimension)
n0 = size(z0,2);                % Number of initial conditions

if numel(tspan) == 2
    tspan = linspace(tspan(1),tspan(2),100);
end
nt = length(tspan);             % Number of time values
h_vec = diff(tspan);            % Time step values
T = reshape(tspan,nt,1);        % Output time vector


% Initialisation - the 3-dimensional arrays are convenient to assemble the z vector to evaluate Fcn
q = NaN(dof,n0,nt);         q(:,:,1) = z0(1:dof,:);
p = NaN(dof,n0,nt);         p(:,:,1) = z0(dof+1:end,:);
Z = NaN(nt,2*dof*n0);       Z(1,:) = reshape([q(:,:,1);p(:,:,1)],1,2*dof*n0);


% Integration
for i = 2:nt

    t = tspan(i);
    h = h_vec(i-1);

    % The following reshapes are actually a bit unnecessary here
    % However, they enable the use of the function wrappers within the shooting algorithm

    % Integration of p (explicit with q(i-1))
    z = reshape([q(:,:,i-1);zeros(dof,n0)],2*dof*n0,1);     % z = [q_1; 0; q_2; 0; ...; q_(n_0); 0] with 0 = zeros(dof,1)
    dzdt = reshape(Fcn(t,z),2*dof,n0);                      % Evaluate Fcn - dz/dt is returned
    dpdt = dzdt(dof+1:end,:);                               % Get dp/dt
    p(:,:,i) = p(:,:,i-1) + h .* dpdt;                      % Euler explicit

    % Integration of q (implicit with p(i))
    z = reshape([zeros(dof,n0);p(:,:,i)],2*dof*n0,1);       % z = [0; p_1; 0; p_2; ...; 0; p_(n_0)] with 0 = zeros(dof,1)
    dzdt = reshape(Fcn(t,z),2*dof,n0);                      % Evaluate Fcn - dz/dt is returned
    dqdt = dzdt(1:dof,:);                                   % Get dq/dt
    q(:,:,i) = q(:,:,i-1) + h .* dqdt;                      % Euler implicit

    Z(i,:) = reshape([q(:,:,i);p(:,:,i)],1,2*dof*n0);

end

end