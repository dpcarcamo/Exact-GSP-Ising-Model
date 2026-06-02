%%
clear
clc

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Model Data'))
listing = dir(strcat(newPath{1} , '\Model Data'));
%%
filename = listing(3).name

load(filename)

expName = join(split(filename, '_'),' ');
expName = expName{1};
expName = expName(1:end-4);


% Add Helper Function to Path
currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))

hind = log(datamean);
[B,I] = sort(datamean);

binary_M = binary.';


%%


simul = zeros(num_nuerons,num_nuerons);

for t = 1:size(binary_M,2)
    fire = find(binary_M(:,t));
    simul(fire,fire) = ones(length(fire));
end

%% Histogram of Interaction Strengths
figure
Jtemp = JTree;
Jtemp(simul == 0) = 0;
histogram(Jtemp(Jtemp ~= 0),20,'Normalization','pdf');
hold on
Jtemp = JGSP;
Jtemp(simul == 0) = 0;
histogram(Jtemp(Jtemp ~= 0),20, 'Normalization','pdf');
hold off
ylabel('Prob. density', 'FontSize',14)
xlabel('Interactions J_{ij}', 'FontSize',14)
legend('Tree','GSP','FontSize',14)
title(expName)

%% Entropy Drop

figure
t = tiledlayout(1,1);

ax1 = axes(t);

barh(ax1,[(Hind - HGSP)/Hind,(Hind - HTree)/Hind, (Hind - HGSPdist)/Hind, (Hind - HGSPrand)/Hind ])
xlabel(ax1, "I^T/S^{ind}")
xlim(ax1,[0,200/Hind])

yticklabels({'GSP', 'Tree', 'Min Dist. GSP','Rand. GSP'})

ax2 = axes(t);

barh(ax2,[ (Hind - HGSP)/log(2), (Hind - HTree)/log(2),(Hind - HGSPdist)/log(2),(Hind - HGSPrand)/log(2)])
ax2.XAxisLocation = 'top';
xlabel(ax2, "I^T (bits)")
xlim(ax2,[0,200/log(2)])
yticklabels({' ',' ', ' '})
ax1.Box = 'off';
ax2.Box = 'off';

ax1.XAxisLocation = 'bottom';
axis off
title(expName)

%%
% Sample data
categories = {'GSP', 'Tree', 'Min Dist. GSP','Rand. GSP'};
rawValues = [ (Hind - HGSP)/log(2), (Hind - HTree)/log(2),(Hind - HGSPdist)/log(2),(Hind - HGSPrand)/log(2)]; % Raw values for the top x-axis
percentages = [(Hind - HGSP)/Hind,(Hind - HTree)/Hind, (Hind - HGSPdist)/Hind, (Hind - HGSPrand)/Hind]; % Percentages for the bottom x-axis

% Create a figure
figure;

% Plot the top x-axis (raw values)
subplot(2, 1, 1);
barh(rawValues);
yticklabels(categories);
xlabel('Raw Values');
title('Top X-Axis: Raw Values');

% Plot the bottom x-axis (percentages)
subplot(2, 1, 2);

ax2.XAxisLocation = 'top';
barh(percentages);
yticklabels(categories);
xlabel('Percentages (%)');
title('Bottom X-Axis: Percentages');

% Adjust the layout
sgtitle('Horizontal Bar Graph with Different X-Axes');


%% Physical Distances


distanceMetric = squareform(pdist(Locations));


figure;
bJ = JGSP ~= 0;
bJ = double(bJ);
bJ(bJ == 0) = nan;
bins = logspace(log10(min(min(distanceMetric.*bJ))),log10(max(max(distanceMetric.*bJ))),100);
histogram(distanceMetric.*bJ, bins,Normalization="probability",FaceAlpha=0.8, FaceColor=[1,0.1,0.1], EdgeColor='none')
hold on
histogram(distanceMetric.*bJ, bins,Normalization="probability", EdgeColor=[0.5,0.05,0.05],DisplayStyle='stairs')


bJ = JGSPrand ~= 0;
bJ = double(bJ);
bJ(bJ == 0) = nan;
bins = logspace(log10(min(min(distanceMetric.*bJ))),log10(max(max(distanceMetric.*bJ))),100);
histogram(distanceMetric.*bJ,bins, Normalization="probability",FaceAlpha=0.7, FaceColor=[0.1,1,0.1],EdgeColor='none')
histogram(distanceMetric.*bJ, bins,Normalization="probability", EdgeColor=[0.1,1,0.1]/2,DisplayStyle='stairs')

bJ = JGSPdist ~= 0;
bJ = double(bJ);
bJ(bJ == 0) = nan;
bins = logspace(log10(min(min(distanceMetric.*bJ))),log10(max(max(distanceMetric.*bJ))),50);
histogram(distanceMetric.*bJ, bins, Normalization="probability",FaceAlpha=0.6, FaceColor=[0.1,0.1,1],EdgeColor='none')
histogram(distanceMetric.*bJ, bins,Normalization="probability", EdgeColor=[0.1,0.1,1]/2,DisplayStyle='stairs')

hold off

legend('Optimal GSP', '','GSP Rand', '','GSP Min Dist.')
xlabel('Pairwise Distance (\mum)')
ylabel('Probability')
set(gca, "XScale", "log")
%title(expName)
%% Topological Distances


figure

bJ = JGSP ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;

hold on
bins = unique( round(linspace((min(min(metric))),(max(max(metric))),100)));
histogram(metric,bins, Normalization="probability",  FaceAlpha=0.8,FaceColor=[1,0.1,0.1], EdgeColor='none')
histogram(metric,bins, Normalization="probability",  FaceAlpha=0.8, EdgeColor=[1,0.1,0.1]/2, DisplayStyle='stairs')

bJ = JGSPrand ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;


bins = unique( round(linspace((min(min(metric))),(max(max(metric))),100)));
histogram(metric,bins, Normalization="probability", FaceAlpha=0.7 ,FaceColor=[0.1,0.9,0.1], EdgeColor='none')
histogram(metric,bins, Normalization="probability",  FaceAlpha=0.8, EdgeColor=[0.1,0.9,0.1]/2, DisplayStyle='stairs')


bJ = JGSPdist ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;


bins = unique( round(linspace((min(min(metric))),(max(max(metric))),110)));
histogram(metric,bins, Normalization="probability", FaceColor=[0.1,0.1,1],FaceAlpha=0.6, EdgeColor='none')
histogram(metric,bins, Normalization="probability",  FaceAlpha=0.8, EdgeColor=[0.1,0.1,1]/2, DisplayStyle='stairs')



hold off
legend('Optimal GSP','','Random GSP','','Min Distance GSP')
xlabel('Topological Pairwise Distance')
ylabel('Probability')
set(gca, "XScale", "log")
% title(expName)

%%

corr_coef = (datacorr_pseudo - datamean.*datamean.')./sqrt((datamean-datamean.^2).*(datamean-datamean.^2).');



%% Plots for 1,2,3 topological distance

[m, C, X, Z] = correlations_GSP_01(JGSP, hGSP);
model_coef = (C - m.*m.')./sqrt((m-m.^2).*(m-m.^2).');

bJ = JGSP ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;
%
plotvariance(corr_coef(JGSP ~= 0 ),model_coef(JGSP ~= 0),50, 'blue')
hold on
plotvariance(corr_coef(triu(metric ==  2)), model_coef(triu(metric == 2)), 10 , 'red')
plotvariance(corr_coef(triu(metric ==  3)), model_coef(triu(metric == 3)), 6, [0.9290 0.6940 0.1250])
plot(linspace(-0.1,0.9),linspace(-0.1,0.9),'--', Color='black')


% bJ = JGSPrand ~= 0;
% bJ = double(bJ);
% metric = distances(graph(bJ));
% metric(metric == 0) = nan;
% [m, C, X, Z] = correlations_GSP_01(JGSPrand, hGSPrand);
% model_coef = (C - m.*m.')./sqrt((m-m.^2).*(m-m.^2).');
% 
% plotvariance(corr_coef(triu(metric ==  2)), model_coef(triu(metric == 2)), 10 , 'green')

hold off
xlabel('Data Corr Coef', 'FontSize',16)
ylabel('Model Corr Coef', 'FontSize',16)
legend('','Top. dis. 1','','Top. dis. 2','','Top. dis. 3','','', 'Random Top. dis 2','Location','northwest', 'FontSize',14)

%% Prob Active v. Effective Field


hGSPeffmatrix = hGSP + binary*JGSP;

[uniqueValues, uniqueIndices] = findUniqueEntries(hGSPeffmatrix);
%
hGSPeff = zeros(20,1);
Pongivenheff = zeros(20,1);

count = 1;
for i = 1:num_nuerons  
    
    vals = uniqueValues{i};
    indexes = uniqueIndices{i};

    for j = 1:length(vals)

        hGSPeff(count) = vals(j);
        num_heff = sum(indexes == j);
        num_heff_on = sum(binary(indexes == j,i)); 

        Pongivenheff(count) = num_heff_on/num_heff;
        count = count + 1;

    end

end


% Averaging 

[C,ia,ic] = unique(Pongivenheff);
avhGSPeff = zeros(3,1);

for i = 1:length(ia)
    avhGSPeff(i) = mean(hGSPeff(ic == i));
end

%%
plot(avhGSPeff,C,'.')
hold on
plot(hGSPeff(I),1./(1+exp(-hGSPeff(I))), 'green','LineWidth',2)
plotvariance(avhGSPeff,C,10,'red')
hold off
xlabel('heff')
ylabel('Prob On')
xlim([-10,10])
ylim([0,1])
legend('Data', 'Model', '', 'Average')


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

