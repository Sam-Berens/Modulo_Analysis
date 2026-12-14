function [lq] = spbn_ll(P,x,theta)
% Description:
%    Computes the negative log-likelihood (nll) for a Softplus-tanh model
%    using the Binomial distribution given a set of model parameters,
%    predictor values, and observed angle responses.
%
% Inputs:
%    P     - a matrix of model paremeter, paremeters dims: nSamples x 2
%    x     - Vector of predictor values.
%    theta - Vector of observed angle responses (in radians) for each 
%            trial.
% Outputs:
%    lq   - Vector of log-likelihoods for all samples 

[pmf,bin] = spbn_pred(P,x);
theta = theta(~isnan(theta)); 
nTry = numel(theta);
massExcluded = 0;
lq = 0; 
nClamped = 0;
for k = 1:nTry
    t = theta(k);
    isCorrect = double(abs(t)<1e-6);
    [~,idxChosen] = ismember(isCorrect,bin);   
    p = pmf(:,idxChosen);
    if isCorrect
        top = p;
    else 
        top = p.*(1-(k-1)/5); %adjusted by proportion of wrong options still remaining
    end
    nClamped = nClamped + sum(top < 1e-15);   % count BEFORE clamping
    top = max(top, 1e-15);                    % clamp BEFORE taking the log
    lq = lq + log(top) - log(1-massExcluded);
    if ~isCorrect
        massExcluded = massExcluded + (p/5); %remove another wrong option
    end 

end
if nClamped > 0
    warning('spbn_ll: %i sample(s) clamped at 1e-15', nClamped);
end
return