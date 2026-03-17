function dydt = data(t, y, C1, R1p, C3, C3p, G, R3, R3p, m, F, I, Ip, C2p, C5, n)
% Replicator dynamics for the tripartite evolutionary game of athletes' data rights
% Input:
%   t    - time (not used, but required for ODE solver)
%   y    - strategy vector [x; y2; z] 
%          x  : probability that athletes authorize secondary use
%          y2 : probability that data service enterprises process compliantly
%          z  : probability that event organizers adopt strict management
%   C1   - opportunity cost for athletes when authorizing
%   R1p  - additional revenue for athletes after authorization (R1')
%   C3   - additional cost for compliant data processing
%   C3p  - additional cost for non-compliant data processing (C3')
%   G    - government subsidy for compliant processing
%   R3   - additional revenue for compliant processing
%   R3p  - additional revenue for non-compliant processing (R3')
%   m    - degree of lenient regulation by event organizers (0 ≤ m < 1)
%   F    - government fine for non-compliant processing
%   I    - compensation paid by data service enterprises to athletes
%   Ip   - compensation paid by data service enterprises to event organizers (I')
%   C2p  - additional investment cost for event organizers under strict management (C2')
%   C5   - litigation cost for event organizers
%   n    - probability of detecting infringement under lenient management
% Output:
%   dydt - time derivatives [dx/dt; dy2/dt; dz/dt]

x = y(1);
y2 = y(2);
z = y(3);

% Equation (1): Athlete
dydt1 = x * (x - 1) * (C1 - R1p);

% Equation (2): Data service enterprise
term2 = C3p + G - R3p ...                     % constant terms
        + m*F + m*Ip + m*I ...                % fines/compensation under lenient management
        - x * C3 ...                           % effect of athlete authorization on compliant cost
        + z*F + z*Ip + z*I ...                  % fines/compensation under strict management
        - x * R3 ...                            % effect of authorization on non-compliant revenue
        - z*m*F - z*m*Ip - z*m*I ...            % reduction due to interaction of strict & lenient
        + 2 * z * x * R3;                        % cross term
dydt2 = y2 * (y2 - 1) * term2;

% Equation (3): Event organizer
factor = (1 - n);
inner3 = C5 - Ip - m*C5 + m*Ip ...              % constant part
         + x * C2p ...                           % additional investment when athletes authorize
         - y2 * C5 + y2 * Ip + y2 * m * C5 ...   % effects of enterprise's strategy
         - x * n * C2p ...                        % saving when strict management detects
         - y2 * m * Ip;                            % effect of enterprise under lenient management
dydt3 = z * (z - 1) * factor * inner3;

% Assemble output
dydt = [dydt1; dydt2; dydt3];
end