%%
clear
clc

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Model Data'))




% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))
load("natimg2800_M170717_MP033_2017-08-20resp.mat")
JGSP = full(JGSP);

%% Two point model accuracy

[m, C, X, Z] = correlations_GSP_01(JGSP, hGSP);
%

corr_coef = (datacorr - datamean.*datamean.')./sqrt((datamean-datamean.^2).*(datamean-datamean.^2).');

model_coef = X./sqrt((m-m.^2).*(m-m.^2).');
bJ = JGSP ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;
metric(metric == Inf) = nan;

%%
plot([min(corr_coef(JGSP ~= 0 )),max(corr_coef(JGSP ~= 0 ))],[min(model_coef(JGSP ~= 0)),max(model_coef(JGSP ~= 0))], '-', 'Color',[8,69,148]/256, 'LineWidth',2)
hold on
plotvariance(corr_coef(triu(metric==  2)), model_coef(triu(metric == 2)), 11 , [66,169,221]/256)
plotvariance(corr_coef(triu(metric ==  3)), model_coef(triu(metric == 3)), 5, [71,207,210]/2010)
plot(linspace(-0.1,0.9),linspace(-0.1,0.9),'--', Color='black')
hold off
xlabel('Data Corr Coef', 'FontSize',16)
ylabel('Model Corr Coef', 'FontSize',16)
legend('Top. dis. 1','','Top. dis. 2','','Top. dis. 3','Location','northwest', 'FontSize',14)
axis square
%%
hold on

[m, C, X, Z] = correlations_GSP_01(JGSPrand, hGSPrand);
%

corr_coef = (datacorr - datamean.*datamean.')./sqrt((datamean-datamean.^2).*(datamean-datamean.^2).');

model_coef = X./sqrt((m-m.^2).*(m-m.^2).');
bJ = JGSP ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;
metric(metric == Inf) = nan;
plotvariance(corr_coef(triu(metric==  2)), model_coef(triu(metric == 2)), 11 , [66,169,221]/256)

%%
figure
plot([min(corr_coef(JGSPrand ~= 0 )),max(corr_coef(JGSPrand ~= 0 ))],[min(model_coef(JGSPrand ~= 0)),max(model_coef(JGSPrand ~= 0))], '-', 'Color',[8,69,148]/256, 'LineWidth',2)
hold on
plotvariance(corr_coef(triu(metric==  2)), model_coef(triu(metric == 2)), 11 , [66,169,221]/256)
%plotvariance(corr_coef(triu(metric ==  3)), model_coef(triu(metric == 3)), 5, [71,207,210]/2010)
plot(linspace(-0.1,0.9),linspace(-0.1,0.9),'--', Color='black')
hold off
xlabel('Data Corr Coef', 'FontSize',16)
ylabel('Model Corr Coef', 'FontSize',16)
legend('Top. dis. 1','','Top. dis. 2','','Top. dis. 3','Location','northwest', 'FontSize',14)
axis square
xlim([-0.1,0.9])
ylim([-0.1,0.9])



%% Prob Active v. Effective Field


hGSPeffmatrix = hGSP + binary*JGSP;

[uniqueValues, uniqueIndices] = findUniqueEntries(hGSPeffmatrix);
%
hGSPeff = zeros(20,1);
Pongivenheff = zeros(20,1);
Pongivenheff1 = zeros(20,1);
Pongivenheff2 = zeros(20,1);

count = 1;
for i = 1:num_nuerons  
    
    vals = uniqueValues{i};
    indexes = uniqueIndices{i};

    for j = 1:length(vals)

        hGSPeff(count) = vals(j);
        num_heff = sum(indexes == j);
        num_heff_on = sum(binary(indexes == j,i)); 

        Pongivenheff1(count) = num_heff_on;
        Pongivenheff2(count) = num_heff;
        Pongivenheff(count) = num_heff_on/num_heff;
        count = count + 1;

    end

end

%

% figure
% [~, I] = sort(hGSPeff);
% 
% % Averaging 
% 
% [C,ia,ic] = unique(Pongivenheff);
% avhGSPeff = zeros(3,1);
% 
% for i = 1:length(ia)
%     avhGSPeff(i) = mean(hGSPeff(ic == i));
% end
% %plot(avhGSPeff,C,'.')
% hold on
% plot(hGSPeff(I),1./(1+exp(-hGSPeff(I))), '--','LineWidth',1, 'Color', 'k')
% plotvariance(avhGSPeff,C,10,[8,69,148]/256)
% xlabel('heff')
% ylabel('Prob On')
% xlim([-30,30])
% ylim([0,1])
% axis square



%% Prob Active v. Effective Field random


hGSPrandeffmatrix = hGSPrand + binary*JGSPrand;

[uniqueValues, uniqueIndices] = findUniqueEntries(hGSPrandeffmatrix);
%
hGSPeffrand = zeros(20,1);
Pongivenheffrand = zeros(20,1);

count = 1;
for i = 1:num_nuerons  
    
    vals = uniqueValues{i};
    indexes = uniqueIndices{i};

    for j = 1:length(vals)

        hGSPeffrand(count) = vals(j);
        num_heff = sum(indexes == j);
        num_heff_on = sum(binary(indexes == j,i)); 

        Pongivenheffrand1(count) = num_heff_on;
        Pongivenheffrand2(count) = num_heff;

        Pongivenheffrand(count) = num_heff_on/num_heff;
        count = count + 1;

    end

end

%%


% [~, I] = sort(hGSPeffrand);
% 
% % Averaging 
% 
% [C,ia,ic] = unique(Pongivenheffrand);
% avhGSPeffrand = zeros(3,1);
% 
% for i = 1:length(ia)
%     avhGSPeffrand(i) = mean(hGSPeffrand(ic == i));
% end
% %plot(avhGSPeff,C,'.')
% 
% %plot(hGSPeff(I),1./(1+exp(-hGSPeff(I))), 'LineWidth',1)
% 
% plotvariance(avhGSPeffrand,C,10,[49, 163,84]/256)
% xlabel('heff')
% ylabel('Prob On')
% xlim([-8,8])
% ylim([0,1])
% hold off
% axis square

%%

N = 50;
[sh, I] = sort(hGSPeff);

bins = linspace(min(hGSPeff),max(hGSPeff),N);
dbins = diff(bins)/2+bins(1:end-1);

hbin = zeros(N-1,1);
ponbin = zeros(N-1,1);

for i = 1:N-1

   inbin = (bins(i) < sh) & (sh < bins(i+1)); 
   sum(inbin)
   ponbin(i) = sum(Pongivenheff1(I(inbin)))/sum(Pongivenheff2(I(inbin)));
   

end

figure
plot(dbins, ponbin, '-', 'Color',[8,69,148]/256)
hold on
plot(hGSPeff(I),1./(1+exp(-hGSPeff(I))), 'LineWidth',1, 'Color', 'k')
xlim([-30,30])
axis square

N= N;
[sh, I] = sort(hGSPeffrand);

bins = [linspace(min(hGSPeffrand),max(hGSPeffrand),N)];
dbins = diff(bins)/2+bins(1:end-1);

hbin = zeros(N-1,1);
ponbin = zeros(N-1,1);

for i = 1:N-1

   inbin = (bins(i) < sh) & (sh <= bins(i+1)); 
   ponbin(i) = sum(Pongivenheffrand1(I(inbin)))/sum(Pongivenheffrand2(I(inbin)));
   

end


plot(dbins, ponbin, '-', 'Color', [49, 163,84]/256)
hold on
%plot(hGSPeffrand(I),1./(1+exp(-hGSPeffrand(I))), 'LineWidth',1)
%xlim([-10,10])
axis square

%%



%% Triplets

load("Trip.mat")
load("Pairs.mat")


[m, C, X, Z] = correlations_GSP_01(JGSP, hGSP);
timeseries2 = zeros(2*num_nuerons-3,num_bins);
for i = 1:length(pairs)

    timeseries2(i,:) = (binary(:,pairs(i,1)).*binary(:,pairs(i,2)));

end

trueTrip = timeseries2*binary/num_bins  ;


binary_M = binary.';
tic
[G,D] = decimate_GSP(JGSP);
toc

Data = zeros(5,100);
count = 1;

bJ = JGSP ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;
metric(metric == Inf) = nan;





colors = zeros(2*num_nuerons-3,num_nuerons);
count = 1;

for i = 1:length(pairs)

    pair = pairs(i,:);
        
    

    colors(count,:) =   (metric(pair(1),:)==1)+(metric(pair(2),:)==1);
    count = count + 1

end

ignore = zeros(size(Trip));
for i = 1:length(pairs)

    j = pairs(i,1);
    k = pairs(i,2);

    ignore(i, j) = 1;
    ignore(i, k) = 1;

end

Trip(ignore==1)=nan;
trueTrip(ignore==1)=nan;
sz = sum(sum(Trip +ignore ==0))

count = 1;

Tripmoved = Trip;
trueTripedmoved = trueTrip;

for i = 1:length(pairs)

    pair = pairs(i,:);
        
    

    Tripmoved(i,:) = Trip(i,:) - datacorr_pseudo(pair(1),pair(2)) * datamean - datacorr_pseudo(pair(2),:).* datamean(pair(1)) - datacorr_pseudo(pair(1),:).* datamean(pair(2)) + 2* datamean(pair(1))*datamean(pair(2))*datamean;
    trueTripedmoved(i,:) = trueTrip(i,:) - C(pair(1),pair(2)) * m.' - C(pair(2),:).* m(pair(1)) - C(pair(1),:).* m(pair(2)) + 2* m(pair(1))*m(pair(2))*m.';
    
    count = count + 1

end
%%
figure
plot(trueTripedmoved(colors(:)==0),Tripmoved(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
plot(trueTripedmoved(colors(:)==1),Tripmoved(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])

plot(trueTripedmoved(colors(:)==2),Tripmoved(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])

plot([min(trueTripedmoved(:)),max(trueTripedmoved(:))], [min(trueTripedmoved(:)),max(trueTripedmoved(:))], '--',Color='k')
hold off
xlabel('[x_ix_jx_k] Data')
ylabel('[x_ix_jx_k] Model')

%%

figure

plotvariance(trueTrip(colors(:)==2),Trip(colors(:)==2),8,[0 0.4470 0.7410])
hold on
plotvariance(trueTripedmoved(colors(:)==1),Tripmoved(colors(:)==1), 6, [0.8500 0.3250 0.0980])

plotvariance(trueTripedmoved(colors(:)==0),Tripmoved(colors(:)==0), 8, [0.9290 0.6940 0.1250])
plot([min(trueTripedmoved(:)),0.03], [min(trueTripedmoved(:)),0.03], '--',Color='k')
xlim([min(trueTripedmoved(colors(:)==2)),0.03])
ylim([min(trueTripedmoved(colors(:)==2)),0.03])

hold off
xlabel('[x_ix_jx_k] Data')
ylabel('[x_ix_jx_k] Model')
axis square

%%  -9.7885e-04
[m, C, X, Z, Trip, Jcon, pairs] = correlations_GSP_02(JGSPrand, hGSPrand);

[m, C, X, Z, Trip2, Jcon, pairs] = correlations_GSP_02(JGSPrand, hGSPrand);

Trip = Trip + Trip2.*(Trip == 0);

timeseries2 = zeros(2*num_nuerons-3,num_bins);
for i = 1:length(pairs)

    timeseries2(i,:) = (binary(:,pairs(i,1)).*binary(:,pairs(i,2)));

end

trueTrip = timeseries2*binary/num_bins  ;


binary_M = binary.';
tic
[G,D] = decimate_GSP(JGSPrand);
toc

Data = zeros(5,100);
count = 1;

bJ = JGSPrand ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;
metric(metric == Inf) = nan;





colors = zeros(2*num_nuerons-3,num_nuerons);
count = 1;

for i = 1:length(pairs)

    pair = pairs(i,:);
        
    

    colors(count,:) =   (metric(pair(1),:)==1)+(metric(pair(2),:)==1);
    count = count + 1

end

ignore = zeros(size(Trip));
for i = 1:length(pairs)

    j = pairs(i,1);
    k = pairs(i,2);

    ignore(i, j) = 1;
    ignore(i, k) = 1;

end

Trip(ignore==1)=nan;
trueTrip(ignore==1)=nan;
sz = sum(sum(Trip +ignore ==0))

count = 1;

Tripmoved = Trip;
trueTripedmoved = trueTrip;

for i = 1:length(pairs)

    pair = pairs(i,:);
        
    

    Tripmoved(i,:) = Trip(i,:) - datacorr_pseudo(pair(1),pair(2)) * datamean - datacorr_pseudo(pair(2),:).* datamean(pair(1)) - datacorr_pseudo(pair(1),:).* datamean(pair(2)) + 2* datamean(pair(1))*datamean(pair(2))*datamean;
    trueTripedmoved(i,:) = trueTrip(i,:) - C(pair(1),pair(2)) * m.' - C(pair(2),:).* m(pair(1)) - C(pair(1),:).* m(pair(2)) + 2* m(pair(1))*m(pair(2))*m.';
    
    count = count + 1

end
%%
plotvariance(trueTrip(colors(:)==2),Trip(colors(:)==2),8,[0 0.4470 0.7410])
hold on
plotvariance(trueTripedmoved(colors(:)==1),Tripmoved(colors(:)==1), 6, [0.8500 0.3250 0.0980])

plotvariance(trueTripedmoved(colors(:)==0),Tripmoved(colors(:)==0), 8, [0.9290 0.6940 0.1250])
plot([min(trueTripedmoved(:)),0.03], [min(trueTripedmoved(:)),0.03], '--',Color='k')
xlim([-9.7885e-04,0.03])
ylim([-9.7885e-04,0.03])

%% entropy drop fraction



load("Hs.mat")
%%

load('Entropy_Data.mat')
Hs = zeros(6,45);
Hs(1,:) = table2array(comparisons(:,4))/log(2);
Hs(2,:) = table2array(comparisons(:,5))/log(2);
Hs(3,:) = table2array(comparisons(:,10))/log(2);
Hs(4,:) = table2array(comparisons(:,11))/log(2);
Hs(5,:) = table2array(comparisons(:,12))/log(2);
Hs(6,:) = table2array(comparisons(:,13))/log(2);
Hs(8,:) = table2array(comparisons(:,14))/log(2);
Hs(7,:) = table2array(comparisons(:,9));


%%
figure
means = [mean((Hs(1,:) - Hs(2,:))./Hs(1,:)),mean((Hs(1,:) - Hs(3,:))./Hs(1,:)),mean((Hs(1,:) - Hs(5,:))./Hs(1,:)),mean((Hs(1,:) - Hs(4,:))./Hs(1,:))];
barh(means)

xlabel("I^T/S^{ind}")
xlim([0,300/mean(Hs(1,:))])
yticklabels({'GSP' ,'Tree', 'Min Dist. GSP', 'Random GPS'})

stds = [std((Hs(1,:) - Hs(2,:))./Hs(1,:)) ,std((Hs(1,:) - Hs(3,:))./Hs(1,:)),std((Hs(1,:) - Hs(5,:))./Hs(1,:)),std((Hs(1,:) - Hs(4,:))./Hs(1,:))];


mins = [min((Hs(1,:) - Hs(2,:))./Hs(1,:)),min((Hs(1,:) - Hs(3,:))./Hs(1,:)),min((Hs(1,:) - Hs(5,:))./Hs(1,:)),min((Hs(1,:) - Hs(4,:))./Hs(1,:))]-means;
maxs = [max((Hs(1,:) - Hs(2,:))./Hs(1,:)),max((Hs(1,:) - Hs(3,:))./Hs(1,:)),max((Hs(1,:) - Hs(5,:))./Hs(1,:)),max((Hs(1,:) - Hs(4,:))./Hs(1,:))]-means;
hold on

errorbar(means, 1:length(means), mins,maxs, 'horizontal', 'k', 'linestyle', 'none');


hold off

axis square

%%
figure
means = [mean((Hs(1,:) - Hs(2,:))./Hs(1,:)),mean((Hs(1,:) - Hs(3,:))./Hs(1,:)),mean((Hs(1,:) - Hs(4,:))./Hs(1,:)),mean((Hs(1,:) - Hs(8,:))./Hs(1,:))];
barh(means)

xlabel("I^T/S^{ind}")
xlim([0,300/mean(Hs(1,:))])
yticklabels({'GSP' ,'Tree', 'Min Dist. GSP', 'Random GPS'})

stds = [std((Hs(1,:) - Hs(2,:))./Hs(1,:)) ,std((Hs(1,:) - Hs(3,:))./Hs(1,:)),std((Hs(1,:) - Hs(4,:))./Hs(1,:)),std((Hs(1,:) - Hs(8,:))./Hs(1,:))];


mins = [min((Hs(1,:) - Hs(2,:))./Hs(1,:)),min((Hs(1,:) - Hs(3,:))./Hs(1,:)),min((Hs(1,:) - Hs(4,:))./Hs(1,:)),min((Hs(1,:) - Hs(8,:))./Hs(1,:))]-means;
maxs = [max((Hs(1,:) - Hs(2,:))./Hs(1,:)),max((Hs(1,:) - Hs(3,:))./Hs(1,:)),max((Hs(1,:) - Hs(4,:))./Hs(1,:)),max((Hs(1,:) - Hs(8,:))./Hs(1,:))]-means;
hold on

errorbar(means, 1:length(means), means - stds,means + stds, 'horizontal', 'k', 'linestyle', 'none');


errorbar(means, 1:length(means), mins, maxs, 'horizontal', 'k', 'linestyle', 'none');

hold off

axis square

%% Info gain per neuron
figure
means = [mean((Hs(1,:) - Hs(2,:))./Hs(7,:)),mean((Hs(1,:) - Hs(3,:))./Hs(7,:)),mean((Hs(1,:) - Hs(5,:))./Hs(7,:)),mean((Hs(1,:) - Hs(4,:))./Hs(7,:))];
barh(means)

xlabel("I^G/N")
xlim([0,100/mean(Hs(1,:))])
yticklabels({'GSP','Corr. Coef.' ,'Tree', 'Min Dist. GSP', 'Random GPS'})

stds = [std((Hs(1,:) - Hs(2,:))./Hs(7,:)) ,std((Hs(1,:) - Hs(3,:))./Hs(7,:)),std((Hs(1,:) - Hs(5,:))./Hs(7,:)),std((Hs(1,:) - Hs(4,:))./Hs(7,:))];


mins = [min((Hs(1,:) - Hs(2,:))./Hs(7,:)),min((Hs(1,:) - Hs(3,:))./Hs(7,:)),min((Hs(1,:) - Hs(5,:))./Hs(7,:)),min((Hs(1,:) - Hs(4,:))./Hs(7,:))]-means;
maxs = [max((Hs(1,:) - Hs(2,:))./Hs(7,:)),max((Hs(1,:) - Hs(3,:))./Hs(7,:)),max((Hs(1,:) - Hs(5,:))./Hs(7,:)),max((Hs(1,:) - Hs(4,:))./Hs(7,:))]-means;
hold on

errorbar(means, 1:length(means), stds, 'horizontal', 'k', 'linestyle', 'none');


hold off

axis square

%% Info gain per neuron
figure
means = [mean((Hs(1,:) - Hs(2,:))./Hs(1,:)),mean((Hs(1,:) - Hs(3,:))./Hs(1,:)),mean((Hs(1,:) - Hs(4,:))./Hs(1,:)),mean((Hs(1,:) - Hs(8,:))./Hs(1,:))];
barh(means)

xlabel("I^G/N")
xlim([0,400/mean(Hs(1,:))])
yticklabels({'GSP','Tree', 'Random GPS', 'Rabdom Tree'})

stds = [std((Hs(1,:) - Hs(2,:))./Hs(1,:)) ,std((Hs(1,:) - Hs(3,:))./Hs(1,:)),std((Hs(1,:) - Hs(4,:))./Hs(1,:)),std((Hs(1,:) - Hs(8,:))./Hs(1,:))];


mins = [min((Hs(1,:) - Hs(2,:))./Hs(1,:)),min((Hs(1,:) - Hs(3,:))./Hs(1,:)),min((Hs(1,:) - Hs(4,:))./Hs(1,:)),min((Hs(1,:) - Hs(8,:))./Hs(1,:))]-means;
maxs = [max((Hs(1,:) - Hs(2,:))./Hs(1,:)),max((Hs(1,:) - Hs(3,:))./Hs(1,:)),max((Hs(1,:) - Hs(4,:))./Hs(1,:)),max((Hs(1,:) - Hs(8,:))./Hs(1,:))]-means;
hold on

errorbar(means, 1:length(means), stds, 'horizontal', 'k', 'linestyle', 'none');


hold off

axis square
function [uniqueValues, uniqueIndices] = findUniqueEntries(matrix)
    % Get the number of columns in the matrix
    numColumns = size(matrix, 2);

    % Initialize cell arrays to store unique values and their indices for each column
    uniqueValues = cell(1, numColumns);
    uniqueIndices = cell(1, numColumns);

    % Iterate through each column of the matrix
    for col = 1:numColumns
        % Find unique values and their indices in the current column
        [uniqueValues{col}, ~, uniqueIndices{col}] = unique(matrix(:, col));

    end
end


