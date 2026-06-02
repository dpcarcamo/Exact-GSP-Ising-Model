clear
clc


currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");
addpath(strcat(newPath{1} , '\Stringer Data\Data'))
ExpData = matfile('natimg2800_M170717_MP033_2017-08-20.mat');

% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))

Stim = ExpData.stim;
Response = Stim.resp;
Locations = ExpData.med;

offneuron = find(mean(Response)==0);
Response(:,offneuron) = [];
Locations(offneuron,:) = [];

[normResponse, mu, sigma ]= zscore(Response,1,1);
num_nuerons = size(Response,2);
num_bins = size(Response,1);

binary = (Response - mu)> 2*sigma;
% Spuedo Data
binary(end+1,:) = ones(1,size(binary,2))/2;

% % Filter Data
spiking_patterns = binary.';


datacorr = spiking_patterns*spiking_patterns.'/num_bins  + ones(num_nuerons)/(num_bins +1);
%datacorr_pseudo = datacorr + ones(num_nuerons)/(num_bins +1);
datacorr_pseudo = datacorr;
datamean = mean(spiking_patterns.');
distanceSMetric = squareform(pdist(Locations));

%%

N = 10;
numSpins = N;

J = randn(N);
J = J + J.';
J = J - diag(diag(J))
h = randn(N,1);

tic
[Exact_mean, exact_corrs] = Exact_Ising(J, h, 1);
toc

[Jguess, hguess, EntTree, EntsTree] = FindTree(Exact_mean, exact_corrs);
[hguess, Jguess, EntModelGSP, EntsGSP] = find_GSP_update(Exact_mean,exact_corrs);




%

Ent(J,h,1)

[Exact_mean, exact_corrs ]= Exact_Ising(J, h, 1);
%%
j = 8;
N = j;
spins = 1:num_nuerons;
spinidx = randi(length(spins));
randspin = spins(spinidx);
spins(spinidx) = [];


distanceMetric = distanceSMetric(randspin,:);
[sortDistances, I] = sort(distanceMetric);
region   = (distanceMetric <=  sortDistances(j));

if sum(region) > j
    ind = find(max(distanceMetric(region)) == distanceMetric);
    region(ind(1)) = 0;
end

Exact_mean = datamean(region);
exact_corrs = datacorr_pseudo(region, region);
reducedLocation = Locations(region,:);

Hind = sum(Entropy(Exact_mean));


% Find Optimal GSP

%
[Jguess, hguess, EntTree, EntsTree] = FindTree(Exact_mean, exact_corrs);
[hGSP, JGSP, EntModelGSP, EntsGSP] = find_GSP_update(Exact_mean,exact_corrs);

%%
tic
kT = 1;

alpha = 0.05;

inds = 1:nchoosek(N,2); 

Jguess = JGSP;
hguess = hGSP.';

entropies = [sum(Entropy(Exact_mean))/log(2)];
design = zeros(N);
for nspins = 1:nchoosek(N,2)
    count = 1;
    
    data = zeros(2,nchoosek(N,2)-nspins+1);
    for k = inds
        k
        mat = zeros(N);
    
        % a = N  - floor((-1+sqrt((2*N + 1 )^2 - 8*(k+1)) )/2);
        % b = k-N*(a-1)+(a-1)*(a)/2 + 1;
        a = N - 1 - floor( (sqrt(4*N*(N-1)-8*k + 1) )/2 - 0.5 )  ; % column
        b = k + a + ((N-a+1)*(N-a) - N*(N-1) )/2  ;
    
        mat(a,b) = 1;
    
        designtemp = mat + design;
        designtemp = designtemp +designtemp.';
    
        % Jguess = 0.001*randn(N); % Initialize Random connection matrix
        % Jguess = (Jguess+Jguess.')./2; % Symmetrize 
        % Jguess = Jguess - diag(diag(Jguess));
        % 
        % hguess = hGSP.'*1.000001;
        for i = 1:10000
    
            [meanguess, corrguess] = Exact_Ising(Jguess.*designtemp, hguess, kT);
        
            hguess = hguess -alpha.*(meanguess - Exact_mean).'/kT;
        
            Jguess = Jguess -alpha.*(corrguess - exact_corrs).'/kT;
        
            if sum(abs(alpha.*(corrguess - exact_corrs).*designtemp),'all')/count < 0.000005
                break
            end
           
        end
        % disp(sum(abs(alpha.*(corrguess - exact_corrs).*designtemp),'all'))
        % disp(sum(abs(alpha.*(corrguess - exact_corrs).'/kT),'all'))
        Jguess = Jguess.*designtemp;
        
        
        data(2,count) = Ent(Jguess,hguess,kT);
        data(1,count) = k;
        count = count + 1;
    
    end
    
    [M,I] = min(data(2,:));
    edge = data(1,I);
    inds(inds == edge) = [];
    entropies = [entropies,M];
    a = N - 1 - floor( (sqrt(4*N*(N-1)-8*edge + 1) )/2 - 0.5 );   % column
    b = edge + a + ((N-a+1)*(N-a) - N*(N-1) )/2   ;
    mat = zeros(N);
    mat(a,b) = 1;
    design = design + mat
end
toc
%%
plot(0:nchoosek(N,2), entropies)
hold on
plot([0,1:2:2*N-3], EntsGSP/log(2))
plot([0:N-1], EntsTree/log(2))
%%

kT = 1;

alpha = 0.05;

inds = 1:nchoosek(N,2); 

Jguess = JGSP;
hguess = hGSP.';

entropies = [sum(Entropy(Exact_mean))/log(2)];
design = zeros(N);
% --- set up ------------------------------------------------------------
NspinsTot = nchoosek(N,2);        % convenience
parpool('local');                 % open a pool once at the start

% --- outer loop --------------------------------------------------------
for nspins = 1:NspinsTot
    nInds     = numel(inds);
    data      = zeros(2,nInds);   % slice variable for parfor
    J0        = Jguess;           % keep untouched master copies
    h0        = hguess;
    disp(nspins)

    % ---------- inner loop (parallel) -----------------------------------
    parfor idx = 1:nInds
        k = inds(idx);

        %--- build candidate edge ---------------------------------------
        [a,b]  = edgeIndex2ab(k,N);        % helper below
        mat    = zeros(N);  mat(a,b) = 1;

        desT   = mat + design;             % design + new edge
        desT   = desT + desT.';            % symmetrise once

        Jg = J0;                           % local copies
        hg = h0;

        %--- gradient descent -------------------------------------------
        for iter = 1:50000
            [mGuess,cGuess] = Exact_Ising(Jg.*desT, hg, kT);

            hg = hg - alpha.*(mGuess - Exact_mean).' / kT;
            Jg = Jg - alpha.*(cGuess - exact_corrs).' / kT;

            if mean(abs(alpha.*(cGuess - exact_corrs).*desT),"all") < 5e-7
                break
            end
        end
        Jg = Jg .* desT;                   % apply mask once

        %--- store entropy & edge id ------------------------------------
        data(:,idx) = [k ; Ent(Jg,hg,kT)];
    end  % parfor idx
    % ---------- end inner loop -----------------------------------------

    % pick minimum-entropy edge, update global design
    [~,I] = min(data(2,:));
    edge  = data(1,I);
    inds(inds==edge) = [];                 % remove chosen edge

    entropies = [entropies , data(2,I)];   %#ok<AGROW>

    [a,b]  = edgeIndex2ab(edge,N);
    design(a,b) = 1;  design(b,a) = 1;     % permanently add edge
end

delete(gcp('nocreate'))
function [meanspin, corr] = Exact_Ising(J, h, kT)
    

    numSpins = length(h);
    all_possible_spins = 1.*(dec2bin(0:2^numSpins-1) - '0') ; % Hack to create all possible binary vectors
    
    z = 0; % Partition Function
    probs = zeros(2^numSpins, 1);
    for i = 1:2^numSpins
    
        spin_set = all_possible_spins(i,:).';
        z = z + exp(-energyIsing(spin_set, J, h)/kT);
    end 
    
    for i = 1:2^numSpins
        spin_set = all_possible_spins(i,:).';

        probs(i) =  exp(-energyIsing(spin_set, J, h)/kT);
    end 
    
    probs = probs/z;
    
    meanspin = (all_possible_spins.'*probs).';
    
    corr = zeros(numSpins, numSpins);
    for i = 1:2^numSpins
        spin_set = all_possible_spins(i,:).';
        
        corr =  corr + probs(i)*spin_set*spin_set.';
    end     

end


function [a,b] = edgeIndex2ab(k,N)
% k: 0-based or 1-based? The original code was 1-based; adapt if needed
a = N - 1 - floor( (sqrt(4*N*(N-1) - 8*k + 1) )/2 - 0.5 );
b = k + a + ((N-a+1)*(N-a) - N*(N-1))/2;
end

