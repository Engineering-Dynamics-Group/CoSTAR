% Symplectic Euler solver, Implicit method for the Q variable (SEIQ)
%
% To construct this numerical integrator, the right-hand side f is evaluated at q(i) (as for implicit Euler) and p(i-1) (as for explicit Euler):
%   q(i) = q(i-1) + h * dq/dt(q(i),p(i-1))
%   p(i) = p(i-1) + h * dp/dt(q(i),p(i-1))
% After the q variable has been computed by the implicit Euler method, the p variable can be treated by the explicit Euler method. For convenience,
% however, q(i) and p(i) are solved via a nonlinear equation system simultaneously, because the separated treatment of q and p is cumbersome.
% If the Hamiltonian H(q,p) is separable, i.e. H(q,p) = T(p) + V(q), this method becomes the SEEQ method.
%
% This function is based on the "seiq" function by
%   Francisco J. Beron-Vera, 28-Mar-2005
%   $Revision: 1.0 $  $Date: 28-Mar-2005 14:58:31 $,
% which is available within the "Symplectic Integrators" package on Matlab File Exchange. The available "seiq" function was modified by
%   Julian Vogelei, Engineering Dynamics Group, University of Kassel, Germany


function [T,Z] = seiq(Fcn,tspan,z0,options)

% Parameters
dof = size(z0,1)/2;             % DOF of the system (= HALF OF state space dimension)
n0 = size(z0,2);                % Number of initial conditions
dFcn_dz = options.Jacobian;     % Jacobian of Fcn

if numel(tspan) == 2
    tspan = linspace(tspan(1),tspan(2),100);
end
nt = length(tspan);             % Number of time values
h_vec = diff(tspan);            % Time step values
T = reshape(tspan,nt,1);        % Output time vector


% Initialisation - the 3-dimensional arrays are convenient to assemble the z vector to evaluate Fcn
% q = NaN(dof,n0,nt);         q(:,:,1) = z0(1:dof,:);               % Only needed for the alternative variant
% p = NaN(dof,n0,nt);         p(:,:,1) = z0(dof+1:end,:);           % Only needed for the alternative variant
Z = NaN(nt,2*dof*n0);       Z(1,:) = reshape(z0,1,2*dof*n0);
opts = optimoptions('fsolve','Display','off','SpecifyObjectiveGradient',true);

% Integration
for i = 2:nt

    h = h_vec(i-1);
    z_old = Z(i-1,:).';         % z(i-1)

	z_i = fsolve(@(z) F(z,Fcn,dFcn_dz,z_old,h,dof,n0), z_old, opts);    % Solve nonlinear equation system for z(i)
    Z(i,:) = z_i.';             % Save z_i

    % Alternative variant: Similar structure as in SEEQ
    % First, we only solve for q(i) with the residuum function F_q
    % After that, we can explicitly calculate p(i), since Fcn is evaluated with p(i-1) (and not p(i))
    % It could be a bit faster (?) than solving for z(i) directly, because the system is only half as big
    % However, the "split" in integration (first q, than p) is cumbersome to code and requires much variable juggling
    %{
    % The following reshapes are actually a bit unnecessary here
    % However, they enable the use of the function wrappers within the shooting algorithm

    % Integration of q (implicit with q(i) and p(i-1)): q_i is a [dof*n_0 x 1] vector
    q_old = reshape(q(:,:,i-1),dof*n0,1);                  % q(i-1) as [dof*n_0 x 1] vector
    q_i = fsolve(@(q) F_q(q,Fcn,dFcn_dz,z_old,h,dof,n0), q_old, opts);
    q(:,:,i) = reshape(q_i,dof,n0);

    % Integration of p (semi-explicit with q(i) and p(i-1))
    z = reshape([q(:,:,i);p(:,:,i-1)],2*dof*n0,1);          % z = [q_1(i); p_1(i-1); q_2(i); p_2(i-1); ...]
    dzdt = reshape(Fcn(0,z),2*dof,n0);                      % Evaluate Fcn: dz/dt is returned
    dpdt = dzdt(dof+1:end,:);                               % Get dp/dt
    p(:,:,i) = p(:,:,i-1) + h .* dpdt;                      % p(i) = p(i-1) + h * dp/dt(q(i),p(i-1))

    Z(i,:) = reshape([q(:,:,i);p(:,:,i)],1,2*dof*n0);
    %}

end

end



%% Residuum function for fsolve to compute z(i)
function [res,J] = F(z,Fcn,dFcn_dz,z_old,h,dof,n0)

    Z = reshape(z,2*dof,n0);                % z(i) with size [2*dof x n_0]
    q = Z(1:dof,:);                         % q(i) with size [dof x n_0]
    Z_old = reshape(z_old,2*dof,n0);        % z(i-1) with size [2*dof x n_0]
    p_old = Z_old(dof+1:end,:);             % p(i-1) with size [dof x n_0]

    % Residuum
    z_eval = reshape([q; p_old],2*dof*n0,1);       % z_eval = [q_1(i); p_1(i-1); q_2(i); p_2(i-1); ...]
    res = z - z_old - h .* Fcn(0,z_eval);          % 0 = z(i) - z(i-1) - h * f(q(i),p(i-1))

    % Jacobian
    J_Fcn = dFcn_dz(0,z_eval);                      % dFcn/dz, but evaluated at (q(i),p(i-1)) - we only need dFcn/dq since dFcn/dp = 0!
    col_idx = reshape(repmat(2*dof*(0:n0-1),dof,1) + repmat((1:dof).',1,n0),dof*n0,1);
    dFcn_dq = sparse(2*dof*n0,2*dof*n0);            % Initialise a zero matrix
    dFcn_dq(:,col_idx) = J_Fcn(:,col_idx);          % Get the columns belonging to dFcn/dq
    J = speye(2*dof*n0) - h .* dFcn_dq;             % Jacobian of res

end


%% Alternative residuum function for fsolve to compute q(i)
%{
function [res,J] = F_q(q,Fcn,dFcn_dz,z_old,h,dof,n0)

    Q = reshape(q,dof,n0);                          % q is a [dof*n_0] vector
    Z_old = reshape(z_old,2*dof,n0);                % z(i-1) with size [2*dof x n_0]
    Q_old = Z_old(1:dof,:);                         % q(i-1) with size [dof x n_0]
    P_old = Z_old(dof+1:end,:);                     % p(i-1) with size [dof x n_0]

    % Evaluate Fcn at (q(i),p(i-1)) and get dq/dt
    z = reshape([Q;P_old],2*dof*n0,1);              % Build the evaluation vector z
    dzdt = reshape(Fcn(0,z),2*dof,n0);              % Evaluate Fcn: dz/dt is returned
    dqdt = reshape(dzdt(1:dof,:),dof*n0,1);         % Get dq/dt and reshape it to a vector

    % Residuum
    res = q - reshape(Q_old,dof*n0,1) - h .* dqdt;  % 0 = q(i) - q(i-1) - h * dqdt(q(i),p(i-1))

    % Jacobian
    J_Fcn = full(dFcn_dz(0,z));                     % This is the Jacobian dFcn/dz, but we only need the d(dq/dt)/dq
    % To extract the d(dq/dt)/dq, we first get the blocks from J_Fcn and reshape them into a [2*dof x 2*dof x n0] matrix
    % We do this because the d(dq/dt)/dq can be extracted from the [2*dof x 2*dof x n0] easily
    J_structure = kron(speye(n0),spones(ones(2*dof)));              % This matrix has the structure of dFcn/dz
    J_Fcn = reshape(J_Fcn(logical(J_structure)),2*dof,2*dof,n0);    % Get the blocks from J_Fcn and reshape them
    ddqdtdq = kron(speye(n0),spones(ones(dof)));    % Initialise a block diagonal matrix where the d(dq/dt)/dq are to be placed
    ddqdtdq(logical(ddqdtdq)) = J_Fcn(1:dof,1:dof,:);     % Get the elements belonging to d(dq/dt)/dq
    J = speye(dof*n0) - h .* ddqdtdq;               % Jacobian of res
    
end
%}