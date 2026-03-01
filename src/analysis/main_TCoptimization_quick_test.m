clearvars
close all

%% set path

addpath(genpath('...\fcn'))
addpath(genpath('...\ext'))

%% set directories 

data_dir = '...\mat';
out_dir = '...\out';
comm_dir = '...\out\optimized_comm';

%% load data and parameters

load(fullfile(data_dir, 'grandaverage_HCP'))
load(fullfile(data_dir, 'yeo7_200'));

randorder = randperm(N);
FCr = FC(randorder,randorder);  % randomize node order
yeo7r = yeo7(randorder);

N = size(FCr,1);

%% compute TSE curve

si = 10000;
[C, Ilvl, Ilvl_max] = calcCalt_Nint(FC, si);
[O, TC, D] = calcO_logdet(FC);

save(fullfile(out_dir, 'TSE_HCP_curve'), 'C', 'Ilvl', 'Ilvl_max', 'O', 'TC', 'D')


% Optimization settings

iter = 5;           % number of independent attempts (use 5 for quick test, ~100 for full run)
riter = 1000;       % iterations per attempt (use 1000 for quick test, ~1e6 for full run)

fprintf('=== TC optimization (quick test) ===\n');
fprintf('Config: iter=%d, riter=%d\n', iter, riter);
fprintf('Tip: increase iter/riter for full run\n');

%% annealing variables (vary hfrac as needed btw 10 and 100)

H = riter; hfrac = 10; Texp = 1-hfrac/H; T0 = 1;
flag = 0;  % display cost
Tall = T0.*Texp.^[1:1:H];

%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%% MAIN OPTIMIZATION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

numclust = [2:12];  % number of communities to test

C_out_all = zeros(N,iter,length(numclust));
cost_out_all = zeros(iter,length(numclust));
comm_sim = zeros(length(numclust),1);
sim2yeo = zeros(length(numclust),1);
sim2yeo_max = zeros(length(numclust),1);
Obc_all = zeros(iter,length(numclust));
Ibc_all = zeros(iter,length(numclust));
Dbc_all = zeros(iter,length(numclust));
TCO_rat = zeros(length(numclust),1);
TCI_rat = zeros(length(numclust),1);
ciu = zeros(N,length(numclust)+1);

fprintf('Testing %d community counts: %s\n', length(numclust), mat2str(numclust));

for numclust_idx = 1:length(numclust)
    
    numclust_val = numclust(numclust_idx);
    fprintf('Community count: %d\n', numclust_val);
    
    C_out = zeros(N,iter);
    cost_out = zeros(iter,1);
    
    for i=1:iter
        if mod(i,1) == 0 || i == iter
            fprintf('  Attempt %d/%d\n', i, iter);
        end
        [C_out(:,i), cost_out(i)] = anneal_comm(FCr, Ilvl, numclust_val, Tall, flag);
    end
    
    C_out_all(:,:,numclust_idx) = C_out;
    cost_out_all(:,numclust_idx) = cost_out;
    
    [max_cost, max_idx] = max(cost_out);
    
    if iter > 1
        [vi, mi] = partition_distance(C_out);
        utri = triu(ones(iter,iter),1);
        comm_sim(numclust_idx) = mean(mi(utri==1));
    end
    
    [~, mi_to_yeo] = partition_distance(C_out, yeo7r);
    sim2yeo(numclust_idx) = mean(mi_to_yeo);
    sim2yeo_max(numclust_idx) = mi_to_yeo(max_idx);
    
    %% compute o-info between communities
    
    samp = 10;  % samples for O-info estimation (use 10 for quick test)
    
    for i=1:iter
        if mod(i,1) == 0 || i == iter
            fprintf('  Attempt %d/%d\n', i, iter);
        end
        
        CI = C_out(:,i);
        
        stats = zeros(samp,3);
        for s=1:samp
            nod = [];
            for nc=1:numclust_val
                members = find(CI==nc);
                if isempty(members)
                    error('Encountered empty community during sampling');
                end
                idx = members(randi(length(members)));
                nod = [nod; idx];
            end
            [O_temp, TC_temp, D_temp] = calcO_logdet(FCr(nod,nod));
            stats(s,:) = [O_temp, TC_temp, D_temp];
        end
        Obc_all(i,numclust_idx) = mean(stats(:,1));
        Ibc_all(i,numclust_idx) = mean(stats(:,2));
        Dbc_all(i,numclust_idx) = mean(stats(:,3));
    end
    
    denom_obc = Obc_all(max_idx,numclust_idx);
    denom_ibc = Ibc_all(max_idx,numclust_idx);
    TCO_rat(numclust_idx) = max_cost/denom_obc;
    TCI_rat(numclust_idx) = max_cost/denom_ibc;
    
    fprintf('  Building consensus clustering...\n');
    Aall = agreement(C_out)/iter;
    anull = 0;
    for col=1:iter
        bins = histcounts(C_out(:,col), 0.5:1:(numclust_val+0.5));
        probs = bins/N;
        anull = anull + sum(probs.*((max(bins-1,0))/(N-1)));
    end
    A = Aall - anull/iter;
    ciu(:,numclust_idx+1) = consensus_und(A, 0, 10);
    fprintf('  Finished k=%d\n', numclust_val);
    
end

fprintf('Optimization complete.\n');
fprintf('Saved results: %s\n', fullfile(comm_dir, sprintf('anneal_comm_%diter.mat', iter)));

save(fullfile(comm_dir, sprintf('anneal_comm_%diter.mat', iter)), ...
    'randorder', 'C_out_all', 'cost_out_all', 'ciu', 'comm_sim', 'sim2yeo', 'sim2yeo_max', ...
    'Obc_all', 'Ibc_all', 'Dbc_all', 'TCO_rat', 'TCI_rat', ...
    'H', 'T0', 'hfrac', 'Texp', 'riter', 'iter', 'samp')

fprintf('Optimization complete.\n');
fprintf('=== Done ===\n');

