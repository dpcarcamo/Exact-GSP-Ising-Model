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
%%
Stim = ExpData.stim;
Response = Stim.resp;
Locations = ExpData.med;

offneuron = find(mean(Response)==0);
Response(:,offneuron) = [];
Locations(offneuron,:) = [];

[normResponse, mu, sigma ]= zscore(Response,1,1);
num_nuerons = size(Response,2);
num_bins = size(Response,1);

%% Binarizing Data
% Ran on cluster

trials = 100;
%Data = zeros(trials,6);
sigmas = linspace(0,5,trials);

simul = zeros(num_nuerons,num_nuerons);


for i = 1:trials
    i
    binary = (Response - mu)> sigmas(i)*sigma;
    
    % % Filter Data
    spiking_patterns = binary.';

    datacorr = spiking_patterns*spiking_patterns.'/num_bins;
    %datacorr_pseudo = datacorr + ones(num_nuerons)/(num_bins +1);
    %datamean = mean(spiking_patterns.');
    
    simul = datacorr - diag(diag(datacorr)) > 0;

    %[JTree, hTree, Ent] = FindTree(datamean, datacorr_pseudo);


    %Data(i,1) = mean(binary, 'all');
    %Data(i,2) = sum(Entropy(datamean));
    %Data(i,3) = mean(datamean);
    %Data(i,4) = mean(datacorr - datamean.*datamean.', 'all');
    Data(i,5) = sum(simul,'all')/(num_nuerons*(num_nuerons-1));
    %Data(i,6) = Ent;
    %Data(i,7) = mean(abs(datacorr - datamean.*datamean.'), 'all');
end

%%

figure
plot(sigmas,1-Data(:,6)./Data(:,2),'LineWidth',2)
hold on
plot(sigmas(1:end-1),diff(1-Data(:,6)./Data(:,2))/(5/100),'LineWidth',2)
hold off
xlabel('Standard Deviations from the Mean')
ylabel('Fraction Entropy Drop')
legend('Data','Derivative', 'Location','northwest')

figure
plot(sigmas, Data(:,4),'LineWidth',2)
hold on
plot(sigmas(1:end-1), diff(Data(:,4))*20,'LineWidth',2)
plot(sigmas(1:end-2), diff(diff(Data(:,4))*20)*20,'LineWidth',2)
hold off
xlabel('Standard Deviations from the Mean')
ylabel('Average Correlations')
legend('Data','Derivative')


figure
plot(sigmas,Data(:,3),'LineWidth',2)
hold on
plot(sigmas(1:end-1), diff(Data(:,3))*20,'LineWidth',2)
hold off
xlabel('Standard Deviations from the Mean')
ylabel('Average Activity')
legend('Data','Derivative')


figure
plot(sigmas, Data(:,7),'LineWidth',2)
hold on
plot(sigmas(1:end-1), diff(Data(:,7))*20,'LineWidth',2)
plot(sigmas(1:end-2), diff(diff(Data(:,7))*20)*20,'LineWidth',2)
hold off
xlabel('Standard Deviations from the Mean')
ylabel('Abs Average Correlations')
legend('Data','Derivative')
%%

figure
plot(sigmas, Data(:,5)-num_nuerons/(num_nuerons*(num_nuerons-1)), 'LineWidth',2)
hold on
plot(sigmas(1:end-1), diff(Data(:,5)-num_nuerons/(num_nuerons*(num_nuerons-1)))*20,'LineWidth',2)
hold off
xlabel('Standard Deviations from the Mean')
ylabel('Fraction Simultaneously Spiking')
legend('Data','Derivative')
%%% NOTE: I forgot to subtract out the diagonal from SIMUL %%%


