clear
clc

currentPath = pwd;
folders = split(currentPath, '\');

% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))


numSpins = 20;
kT = 1;
%%
%J = 3 - 2*randi(2, numSpins); % Initialize Random connection matrix
J = diag(ones(numSpins-1,1), 1) + diag(ones(numSpins-1,1), -1) + diag(1,numSpins-1) +diag(1, -numSpins+1); % 1D ising model interaction matrix
%J = randn(numSpins);
J = J - diag(diag(J)); % Remove self interaction
J = (J+J.')./2; % Symmetrize 
probSpinUp = 0.5; % average proportion of initial +1 spins.

h = randn(numSpins,1); % Spin bias vector




%% Exact Solution

all_possible_spins = (dec2bin(0:2^numSpins-1) - '0') ; % Hack to create all possible binary vectors

kT = 1;
z = 0; 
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

exact_meanspin = (all_possible_spins.'*probs).';

exact_corrs = zeros(numSpins, numSpins);
Entropy_sys = -probs.'*log(probs)
for i = 1:2^numSpins
    spin_set = all_possible_spins(i,:).';
    
    exact_corrs =  exact_corrs + probs(i)*spin_set*spin_set.';
end 

clc

disp('Exact Mean Spin')
disp(exact_meanspin)

disp('Exact Two Point Correlation')
disp(exact_corrs)

%%

tic
[hGSP, JGSP, HGSP, NewEnt2] = find_GSP_update(exact_meanspin, exact_corrs);
toc

[modelmean, modelcorr] = correlations_GSP_01(JGSP,hGSP);

figure
imagesc(exact_corrs)
title('Exact Correlation')

figure
imagesc(modelcorr)
title('Model Correlation')

figure
imagesc((exact_corrs- modelcorr))
title('Difference in Correlations')
colorbar
%%

figure
imagesc(J)
title('System J')
colorbar

figure
imagesc(JGSP)
title('Model J')
colorbar
disp('Independent Entropy')
disp(sum(Entropy(exact_meanspin)))
disp('GSP Entropy')
disp(HGSP)
disp('System Entropy')
disp(Entropy_sys)

disp('Frac Entropy difference between GSP and System')
disp((HGSP-Entropy_sys)/Entropy_sys)
disp('Frac Entropy drop from Independent')
disp((sum(Entropy(exact_meanspin))-HGSP)/sum(Entropy(exact_meanspin)))
disp('Frac Entropy drop from Independent to System')
disp((sum(Entropy(exact_meanspin))-HGSP)/(sum(Entropy(exact_meanspin))- Entropy_sys))
