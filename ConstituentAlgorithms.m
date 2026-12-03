function phases = ConstituentAlgorithms()
% Return handles to the local phase functions in their fixed execution order.
phases = {@AHPSO, @HPSO_TVAC, @MaPSO};
end

function [V,X,F,PX,PF] = AHPSO(fhd,fId,n,d,range,TMax,V,X,F,PX,PF)
% AHPSO phase starting from the swarm state supplied by the ensemble.
usePPM = true;
showProgress = false;
alpha = 20;                 % Number of candidate lenders, before removing self.
nGuides = round(alpha / 2);
energyResetPeriod = 1;
counterResetPeriod = 5;
reshufflePeriod = round(TMax * 0.01);

tValues = 1:TMax;
weight = 0.99 + (0.2 - 0.99) * (1 ./ (1 + exp(-5 * (2*tValues/TMax - 1))));
weightOffset = 0.15;
highWeight = min(weight + weightOffset, 0.99);
lowWeight = max(weight - weightOffset, 0.20);
c1 = 2.5 - tValues*2/TMax;
c2 = 0.5 + tValues*2/TMax;

if usePPM
    switch d
        case 10
            pairedCount = 16;
        case 30
            pairedCount = 10;
        case 50
            pairedCount = 30;
        otherwise
            pairedCount = 20;
    end

    nPairs = pairedCount / 2;
    pairs = reshape(randperm(pairedCount), nPairs, 2);
    % The original draws initial pair scores, then overwrites them. Keep the RNG draw.
    rand(1, nPairs);
end

LB = range(1);
UB = range(2);
maxVelocity = 0.15 * (UB - LB);

E_c = unifrnd(0.1, 1, [1 n]);
E_a = unifrnd(0.5, 1, [1 n]);
L = randi(5, [1 n]);
B = randi(5, [1 n]);

GX = [];
GF = Inf;
for i = 1:n
    if PF(i) < GF
        GF = PF(i);
        GX = PX(i,:);
    end
end

for t = 1:TMax
    if rand < 0.5
        beta = 0.7;
    else
        beta = mean(L ./ B);
    end

    if usePPM
        if reshufflePeriod > 0 && mod(t, reshufflePeriod) == 0
            pairs = reshape(randperm(pairedCount), nPairs, 2);
        end

        % Pair scores are a start-of-iteration snapshot. Membership may change later.
        ratios = L ./ B;
        pairScores = ratios(pairs(:,1)) + ratios(pairs(:,2));
        [~, mostAltruisticRow] = max(pairScores);
        [~, leastAltruisticRow] = min(pairScores);
    end

    activeCount = sum(E_c >= E_a);
    for i = 1:n
        % Earlier particles have already updated F during this iteration.
        if F(i) >= mean(F)
            w = highWeight(t);
        else
            w = lowWeight(t);
        end

        dampVelocity = false;
        if E_c(i) >= E_a(i)
            socialTarget = GX;
        elseif (L(i)/B(i)) * (activeCount/n) < beta
            ratios = L ./ B;
            ratios(i) = Inf;  % Exclude the borrower when selecting the minimum.
            [~, peer] = min(ratios);
            socialTarget = PX(peer,:);
        else
            lenders = randperm(n, alpha);
            lenders(lenders == i) = [];
            share = (E_a(i) - E_c(i)) / alpha;
            borrowed = 0;
            for lender = lenders
                if E_c(lender) >= share
                    E_c(lender) = E_c(lender) - share;
                    borrowed = borrowed + share;
                    L(lender) = L(lender) + 1;
                end
            end
            E_c(i) = max(min(E_c(i) + borrowed, 1), 0);
            B(i) = B(i) + 1;

            if E_c(i) >= E_a(i)
                [~, peer] = max(L ./ B);
                socialTarget = PX(peer,:);
            else
                socialTarget = mean(X(lenders(1:nGuides),:), 1);
                dampVelocity = true;
            end
        end

        V(i,:) = guidedVelocity(V(i,:), X(i,:), w, c1(t), c2(t), PX(i,:), socialTarget);
        if dampVelocity
            V(i,:) = V(i,:) * E_c(i);
        end
        V(i,:) = min(max(V(i,:), -maxVelocity), maxVelocity);
        X(i,:) = min(max(X(i,:) + V(i,:), LB), UB);

        if usePPM && t < TMax*0.5 && i <= pairedCount
            [row, col] = find(pairs == i, 1);
            partnerCol = 3 - col;
            partner = pairs(row, partnerCol);
            coupling = randi(2) == 1;

            if coupling
                selfActive = E_c(i) >= E_a(i);
                partnerActive = E_c(partner) >= E_a(partner);
                if selfActive && partnerActive
                    firstTarget = X(partner,:) * E_c(i);
                    secondTarget = PX(partner,:) * E_c(i);
                elseif ~selfActive && ~partnerActive
                    firstTarget = PX(i,:) * E_c(i);
                    secondTarget = X(partner,:) * E_c(i);
                else
                    firstTarget = PX(i,:) * E_c(i);
                    secondTarget = GX;
                end
            else
                preferHigh = L(i)/B(i) > L(partner)/B(partner);
                behaviour = randi(3);
                if preferHigh
                    targetPair = pairs(mostAltruisticRow,:);
                else
                    targetPair = pairs(leastAltruisticRow,:);
                end

                firstTarget = PX(i,:);
                if behaviour == 1
                    secondTarget = mean(PX(targetPair,:), 1);
                else
                    % Individual ratios use live lending and borrowing counts.
                    memberRatios = L(targetPair) ./ B(targetPair);
                    if preferHigh
                        [~, member] = max(memberRatios);
                    else
                        [~, member] = min(memberRatios);
                    end
                    peer = targetPair(member);
                    if behaviour == 2
                        secondTarget = PX(peer,:);
                    else
                        secondTarget = X(peer,:);
                    end
                end
            end

            V(i,:) = guidedVelocity(V(i,:), X(i,:), w, c1(t), c2(t), firstTarget, secondTarget);

            % Draw the replacement row only after both velocity draws.
            if ~coupling && L(partner)/B(partner) < mean(L ./ B)
                newRow = randi(nPairs);
                pairs([row newRow], partnerCol) = pairs([newRow row], partnerCol);
            end

            V(i,:) = min(max(V(i,:), -maxVelocity), maxVelocity);
            X(i,:) = min(max(X(i,:) + V(i,:), LB), UB);
        end

        F(i) = feval(fhd, X(i,:)', fId);
        if F(i) < PF(i)
            PX(i,:) = X(i,:);
            PF(i) = F(i);
        end
        if PF(i) < GF
            GX = PX(i,:);
            GF = PF(i);
        end
    end

    if mod(t, energyResetPeriod) == 0
        E_c = unifrnd(0.1, 1, [1 n]);
        E_a = unifrnd(0.5, 1, [1 n]);
    end
    if mod(t, counterResetPeriod) == 0
        L = randi(10, [1 n]);
        B = randi(10, [1 n]);
    end
    if showProgress
        disp(['Iteration ' num2str(t) ': best cost = ' num2str(GF)]);
    end
end

end

function velocity = guidedVelocity(velocity, position, w, c1, c2, firstTarget, secondTarget)
velocity = w*velocity + c1*rand(size(position)).*(firstTarget - position) ...
                      + c2*rand(size(position)).*(secondTarget - position);
end

function [spd, newX, newF, newPX, newPF] = MaPSO(fhd, f, nop, dim, range, endgen, spd, x, F, PX, PF)
% MaPSO phase starting from the swarm state supplied by the ensemble.
global orthm action

vMin = -0.2 * (range(2) - range(1));
vMax = -vMin;
c = 1.49445;
wMax = 0.9;
wMin = 0.4;
orthm = orthm_generator(dim);

% mapso_exemplar expects each particle's fitness in its last column.
coordinates = 1:dim;
x(:,end+1) = F;
pbest = PX;
pbest(:,end+1) = PF;
bestFitness = min(pbest(:,end));

exemplars = zeros(nop, dim, 'like', pbest);
% The first refresh overwrites every initial exemplar. Keep the alternating
% particle and coordinate draws so seeded runs reach it at the same RNG state.
for k = 1:numel(exemplars)
    randi([1 nop]);
    randi([1 dim]);
end

refreshGap = 1;
alpha = 0.1;
beta = 0.1;
action = [1 2 3];  % Increase, decrease, or keep the refresh gap.
nActions = numel(action);
p = ones(1, nActions) / nActions;

for t = 1:endgen
    w = wMax * ((wMax - wMin) * t / endgen);

    if mod(t, refreshGap) == 0
        % Sample the original 1,000-entry wheel, then draw one entry.
        wheel = randsrc(1000, 1, [action; p]);
        act = wheel(ceil(1000 * rand));
        switch act
            case 1
                refreshGap = min(refreshGap + 1, 20);
            case 2
                refreshGap = max(refreshGap - 1, 1);
        end
        % All three actions refresh exemplars using the pre-update personal bests.
        for j = 1:nop
            exemplars(j,:) = mapso_exemplar(x, pbest, j);
        end
    end

    % Incorporate the current fitness before moving the swarm.
    previousBest = bestFitness;
    for j = 1:nop
        if x(j,end) < pbest(j,end)
            pbest(j,:) = x(j,:);
        end
        if pbest(j,end) < bestFitness
            bestFitness = pbest(j,end);
        end
    end

    spd = w .* spd + c .* rand(nop, dim) .* (exemplars - x(:,coordinates));
    spd = (spd > vMax) .* vMax + (spd <= vMax) .* spd;
    spd = (spd < vMin) .* vMin + (spd >= vMin) .* spd;
    x(:,coordinates) = x(:,coordinates) + spd;
    x(:,end) = feval(fhd, x(:,coordinates)', f);

    % Reward or penalise the last selected action, including between refreshes.
    others = action ~= act;
    if bestFitness < previousBest
        p(act) = p(act) + alpha .* (1 - p(act));
        p(others) = (1 - alpha) * p(others);
    else
        p(act) = (1 - beta) .* p(act);
        p(others) = beta / (nActions - 1) + (1 - beta) .* p(others);
    end
end

newX = x(:,coordinates);
newF = x(:,end);
newPX = pbest(:,coordinates);
newPF = pbest(:,end);
end

function [vel, pos, result, pbest_pos, pbest_val] = HPSO_TVAC(fhd, fId, num_g, dimension, range, max_iteration, vel, pos, result, pbest_pos, pbest_val)
% HPSO-TVAC phase starting from the swarm state supplied by the ensemble.

iterations = 1:max_iteration;
accelerationChange = iterations * 2 / max_iteration;
c1 = 2.5 - accelerationChange;
c2 = 0.5 + accelerationChange;

% The upper search bound sets both the velocity cap and the restart scale.
velocityLimit = range(2);
restartScale = velocityLimit - iterations * (0.9 * velocityLimit) / max_iteration;

[gbest_val, bestIndex] = min(pbest_val);
gbest_pos = pbest_pos(bestIndex,:);

for t = 1:max_iteration
    % HPSO-TVAC rebuilds velocity from the personal and global attractors.
    vel = c1(t) .* rand(num_g, dimension) .* (pbest_pos - pos) ...
        + c2(t) .* rand(num_g, dimension) .* (gbest_pos - pos);

    % Visit zero components in particle order, then coordinate order.
    % Each restart draws the sign first and the magnitude second.
    isZero = (vel == 0);
    [coordinate, particle] = find(isZero.');
    for k = 1:numel(particle)
        if rand < 0.5
            restart = rand * restartScale(t);
        else
            restart = -rand * restartScale(t);
        end
        vel(particle(k), coordinate(k)) = restart;
    end

    vel = sign(vel) .* min(abs(vel), velocityLimit);
    pos = pos + vel;

    % Evaluate each particle once. Strict improvement preserves the first best on ties.
    for i = 1:num_g
        result(i) = feval(fhd, pos(i,:)', fId);
        if result(i) < pbest_val(i)
            pbest_pos(i,:) = pos(i,:);
            pbest_val(i) = result(i);
        end
        if pbest_val(i) < gbest_val
            gbest_pos = pbest_pos(i,:);
            gbest_val = pbest_val(i);
        end
    end
end
end

function [pbestf] = mapso_exemplar(x,pbest,j)
    % j as particle index
    % Learning Probability PCi
    [nop,dim]= size(x); dim = dim - 1;
%     pbestf = zeros(1,dim);
pbestf = [];
    di = 1:nop; % discretized particle index
    Pc = 0.05+0.45*((exp(10*(di-1)/(nop-1))-1)/(exp(10)-1));
    % ======================================
    % calculatind exepmlar Pbest Function
    for k=1:dim
        if rand>Pc(j)
            pbestf(k) = pbest(j,k);
        else
            pind = di; %insert raw particles index in particle index vector
            pind = pind(pind ~= j);
            f1ind = pind(randi([1 length(pind)]));
            pind = pind(pind ~= f1ind);
            f2ind = pind(randi([1 length(pind)]));
            if pbest(f1ind,end)<pbest(f2ind,end)
                pbestf(k) = x(f1ind,k);
            else
                pbestf(k) = x(f2ind,k);
            end
        end
    end
    if pbestf == pbest(j,1:end-1)
        Dind = randi([1 dim]);
        Pind = randi([1 nop]);
        pbestf(Dind) = pbest(Pind,Dind);
    end
end

function M=orthm_generator(D)
pi=3.14159;
M=diag(ones(1,D));
for j=1:D%*D
    R1=diag(ones(1,D));
    x=pi/2.*rand;angel=[cos(x) -sin(x);sin(x) cos(x)];
    rc=randperm(D);row=rc(1:2);
    R1(row(1),row(1))=angel(1,1);
    R1(row(1),row(2))=angel(1,2);
    R1(row(2),row(1))=angel(2,1);
    R1(row(2),row(2))=angel(2,2);
    M=M*R1;
end
end