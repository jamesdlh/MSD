function [k, m] = maxGain(Cshape, P, req, f)
%MAXGAIN  Largest gain k for which the loop L = k*Cshape*P meets ALL requirements.
%   req.GM  minimum gain margin  [dB]   (e.g. 6)
%   req.PM  minimum phase margin [deg]  (e.g. 30)
%   req.MM  maximum of |S|       [dB]   (e.g. 6)
%   req.Tpk (optional) maximum of |T| [dB]
%   The loop must also be closed-loop stable and have at most ONE cross-over
%   (no resonance peak that pokes above 0 dB at high frequency).
%   P may be a cell array of plants: then the requirements must hold for
%   EVERY plant (robust design); m is returned for the first (nominal) plant.
%   Method: bisection on log(k). Returns k = 0 if even a tiny gain fails.
if nargin < 4, f = logspace(0, log10(2e4), 8000); end
if ~iscell(P), P = {P}; end
ok1 = @(m) m.stable && m.GM >= req.GM && m.PM >= req.PM && m.MM <= req.MM && ...
           numel(m.fcAll) <= 1 && (~isfield(req, 'Tpk') || m.Tpk <= req.Tpk);
    function good = okAll(kk)
        good = true;
        for i = 1:numel(P)
            if ~ok1(loopMetrics(kk*Cshape, P{i}, f)), good = false; return; end
        end
    end
lo = 1;  hi = 1e6;
if ~okAll(lo), k = 0; m = loopMetrics(lo*Cshape, P{1}, f); return; end
for it = 1:40
    mid = sqrt(lo*hi);
    if okAll(mid), lo = mid; else, hi = mid; end
    if hi/lo < 1.001, break; end
end
k = lo;
m = loopMetrics(k*Cshape, P{1}, f);
end
