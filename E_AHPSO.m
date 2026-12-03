function GF = E_AHPSO(fhd, fId, n, d, range, Tmax)
% Return the best personal fitness reported at initialisation or after any phase.
phases = ConstituentAlgorithms();

% Each row allocates iterations to AHPSO, MaPSO and HPSO-TVAC respectively.
fractions = [0.50  0.25  0.25
             0.60  0.20  0.20
             0.70  0.15  0.15];
schedule = randi([1, size(fractions, 1)]);
iterations = round(Tmax .* fractions(schedule,:));

X = unifrnd(range(1), range(2), [n, d]);
V = zeros(n, d);
PX = X;
F = feval(fhd, X', fId);
F = F(:);  % One fitness value per particle, including objectives that return a row.
PF = F;
GF = updateBest(Inf, PF, n);

for i = 1:numel(phases)
    runPhase = phases{i};
    [V, X, F, PX, PF] = runPhase(fhd, fId, n, d, range, iterations(i), V, X, F, PX, PF);
    GF = updateBest(GF, PF, n);
end
end

function best = updateBest(best, fitness, n)
for k = 1:n
    if fitness(k) < best
        best = fitness(k);
    end
end
end