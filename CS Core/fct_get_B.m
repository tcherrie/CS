function [RHO,THETA,BR,BTH,NORMB] = fct_get_B(a_lh,b_lh,c_lh,d_lh,h_min,h_max,P,r_l,RHO,THETA)
% Vectorized version of the original fct_get_B.m

% Preallocate
BR  = zeros(size(RHO));
BTH = zeros(size(RHO));

% Determine sector index for all field points (vectorized)
% sector(i,j) = number of radii in r_l such that rho(i,j) > r_l(k)  + 1
sector = sum(RHO > reshape(r_l,1,1,[]), 3) + 1;

% Harmonic numbers vector
hvec = h_min:h_max;

for h = hvec
    HP = h * P;

    % --- coefficients indexed by sector and harmonic ---
    a = a_lh(sector,h);
    b = b_lh(sector,h);
    c = c_lh(sector,h);
    d = d_lh(sector,h);

    % --- radial terms ---
    rho_pow_pos = RHO.^(HP - 1);
    rho_pow_neg = RHO.^(-HP - 1);

    % --- angular terms ---
    cos_term = cos(HP * THETA);
    sin_term = sin(HP * THETA);

    % --- BR contribution ---
    BR = BR + ( ...
        (a.*rho_pow_pos + b.*rho_pow_neg) * HP .* cos_term - ...
        (c.*rho_pow_pos + d.*rho_pow_neg) * HP .* sin_term );

    % --- BTH contribution ---
    BTH = BTH + ( ...
        (-a.*rho_pow_pos + b.*rho_pow_neg) * HP .* sin_term + ...
        (-c.*rho_pow_pos + d.*rho_pow_neg) * HP .* cos_term );
end

% Norm
NORMB = sqrt(BR.^2 + BTH.^2);
