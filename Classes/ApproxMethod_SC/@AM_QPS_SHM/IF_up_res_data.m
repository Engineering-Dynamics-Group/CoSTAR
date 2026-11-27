% IF_up_res_data for Quasiperiodic Shooting
% This function is a method of subclass AM_QPS_SHM. 
% This method updates the necessary data of the ApproximationMethod object 
% with data from the Continuation object
%
% @obj:  ApproximationMethod subclass object
% @CON:  Continuation class object
% @DYN:  DynamicalSystem class object
%
% @obj:  ApproximationMethod object
%
function obj = IF_up_res_data(obj,var,DYN)

if isa(var,'Continuation')                                                          % If var is an object of Continuation
    obj.iv = var.y0(1:(end-1));                                                     % Set iv to predictor point
    y_old  = var.p_y0_old{end};                                                     % Get last curve point
elseif isa(var,'double')                                                            % var should be a solution vector (type double) in all other cases
    obj.iv = var(1:(end-1));                                                        % Set iv to given solution vector y0
    y_old  = var;                                                                   % Use given solution
end


%% If autonomous frequency present
% Calculate reference solution and evaluate the derivative of the reference
% solution to be able to evaluate the phase condition(s)
if DYN.n_auto==1 || DYN.n_auto==2
    dim = DYN.dim;                                                                  % Get dimension of state-space
    n_char = obj.n_char;                                                            % Get number of characteristics
    n_shoot = obj.n_shoot;                                                          % Get number of shooting points
    n_state = dim*n_shoot*n_char;
    Z0_nodes = reshape(y_old(1:n_state,1),[dim,n_shoot,n_char]);                    % Reshape the shooting nodes into a matrix
    param = DYN.param;                                                              % Set parameter vector
    param{DYN.act_param} = y_old(end,1);                                            % Set active parameter
    if DYN.n_auto==1
        Omega = [DYN.non_auto_freq(y_old(end,1)),y_old(end-1,1)];                   % Prescribed and autonomous frequency
    else
        Omega = [y_old(end-2,1),y_old(end-1,1)];                                   % Both autonomous frequencies
    end
    obj = obj.updatePhaseReference(Z0_nodes,Omega,param,DYN);                       % Reconstruct the reference from the accepted shooting nodes
end

end
