function [tau,rb,resnorm] = estTimeConstant(mt,fs,wvfrms,varargin)
%ESTTIMECONSTANT Estimate time constant using method of Peterchev et al.
%2013 (lsqcurvefit)
%  
%   Inputs 
%   ------ 
%   mt : vector
%        threshold values, same size as pws
%   fs : scalar
%        sampling frequency in Hz of waveform
%   wvfrms : array
%            num_timepoints x num_pws array of waveform recordings 
%   Optional Inputs 
%   --------------- 
%   tau_m0 : double
%            starting point for time constant estimation in sec
%   tau_m_lb : double
%              lower bound for time constant estimation in sec
%   tau_m_ub : double
%              upper bound for time constant estimation in sec
%   mt_b0 : double
%           starting point for estimation of rheobase (same units as mt)
%   mt_b_lb : double
%             lower bound for rheobase estimation
%   mt_b_ub : double
%             upper bound for rheobase estimation
%   Outputs 
%   ------- 
%   tau : double
%         time constant estimation in µs
%   rb : double
%        rheobase amplitude estimation in same units as mt
%   resnorm : double
%             squared norm of residual, output of lsqcurvefit
%   Examples 
%   --------------- 

% AUTHOR    : Aman Aberra, Angel Peterchev
% SOURCE    : https://github.com/apeterchev/TMS-strength-duration-time-constant-and-rheobase-estimation---Individual
%             (earlier version of that file). MIT licence, Copyright (c) 2024 Angel V.
%             Peterchev: see THIRD_PARTY_LICENSES.txt in the project root.

% For lsqcurve fitting - input parameters
in.tau_m0 = 200e-6; % sec
in.tau_m_lb = 10e-6; %sec
in.tau_m_ub = 100e-3;
in.mt_b0 = 30;
in.mt_b_lb = 1; 
in.mt_b_ub = 5000; 
in.display = 'final'; % 'off', 'none', 'final', 'final-detailed', 'iter', or 'iter-detailed'
in = sl.in.processVarargin(in,varargin); 
if isrow(mt)
    mt = mt'; 
end
options = optimoptions(@lsqcurvefit,'MaxFunEvals',2e3,...
                       'Algorithm','trust-region-reflective',...
                        'Display',in.display);
% [param,resnorm,residual,exitflag,output,lambda,jacobian] = lsqcurvefit(@mt_mtcalc,...
%                 [in.tau_m0,in.mt_b0],pws,mt./mt,[in.tau_m_lb,in.mt_b_lb],...
%                 [in.tau_m_ub,in.mt_b_ub],options);
[param,resnorm,residual,exitflag,output,lambda,jacobian] = lsqcurvefit(@mt_mtcalc,...
                [in.tau_m0,in.mt_b0],wvfrms,ones(size(mt)),[in.tau_m_lb,in.mt_b_lb],...
                [in.tau_m_ub,in.mt_b_ub],options);
tau = param(1)*1e6; % time constant in us
rb = param(2); % rheobase
       
    function mt_mt = mt_mtcalc(param,wvfrms) % outputs ratio of model threshold to target threshold (closer to 1 is best)
        % param(1) = membrane time const. (tau_m)
        % param(2) = depolarization threshold volt. relative to pulse amplitude (%)
        %           (rheobase)
        % wvfrms = matrix of waveforms in columns
        % fs
        tau_m = param(1);   % membrane time const.
        mt_b = param(2);    % depolarization threshold volt. relative to pulse amplitude (%)

        b = 1/(1+2*tau_m*fs).*[1 1];
        a = [1 (1-2*tau_m*fs)/(1+2*tau_m*fs)];                
        mt_mt = (mt_b./max(filter(b,a,wvfrms),[],1)')./mt;

    end

end