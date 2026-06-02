%%
clear
clc

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Model Data'))
listing = dir(strcat(newPath{1} , '\Model Data'));


%
load("natimg2800_M170717_MP033_2017-08-20resp.mat")
JGSP = full(JGSP);
%%
Ts = linspace(0.1,3);
Specifics = zeros(size(Ts,2),4,1000);
susps = zeros(size(Ts,2),4,1000);
count = 1;
for j = unique([10,100,1000])
    i = count;
    for k = 1:round(num_nuerons/j)
        
        distanceMetric = distanceSMetric(randi(num_nuerons),:);
        [sortDistances, I] = sort(distanceMetric);
        region   = (distanceMetric <=  sortDistances(j));
        
        reduceddatamean = datamean(region);
        reduceddatacorr = datacorr_pseudo(region, region);
        reducedLocation = Locations(region,:);
        
        Hind = sum(Entropy(reduceddatamean));
            
        % Find Optimal GSP
        
        tic
        [hGSP, JGSP, HGSP, NewEnt2] = find_GSP_update(reduceddatamean, reduceddatacorr);
        toc

        %Entropy Drops
        
        
        
        count2 = 1;
        for T = Ts

            [Energy, Specific] = Thermodynamics(JGSP,hGSP, T);
            Specifics(count2, i,k) = Specific;
            [m, C, X, Z] = correlations_GSP_01(JGSP/T, hGSP/T);
            susp = sum(sum(X));
            susps(count2, i,k) = susp;
            count2 = count2 + 1;
        
        end
    end
    count = count + 1
    j
end
%%
nSpecifics = Specifics;
nSpecifics(Specifics == 0) = nan;
nsusps = susps;
nsusps(susps==0) = nan;
%%
nSpecifics = nanmean(nSpecifics, 3);
nsusps = nanmean(nsusps, 3);
%%

load("natimg2800_M170717_MP033_2017-08-20resp.mat")

count2 = 1;
JGSP = full(JGSP);



for T = Ts

    [Energy, Specific] = Thermodynamics(JGSP,hGSP, T);
    [m, C, X, Z] = correlations_GSP_01(JGSP/T, hGSP/T);
    susp = sum(sum(X));
    nSpecifics(count2, 4) = Specific;
    nsusps(count2, 4) = susp;
    count2 = count2 + 1

end
%%
clc

Ns = [10,100,1000,10144];
alphas = [0.25,0.5,0.75,1];
cmap = colormap(winter);
for c = 1:4
    plot(Ts,nSpecifics(:,c)/Ns(c), 'Color',cmap(c*60,:),'LineWidth',2 )
    hold on
end
plot(ones(100,1),linspace(0,2.5), '--', 'Color', [0.6,0.6,0.6],'LineWidth',1)
hold off
xlabel('Temperature (k_bT)', 'FontSize',18)
ylabel('Specific Heat per Neuron (C(T)/N)', 'FontSize',18)
legend('10','100','1000','10144')
axis square

%%

clc

Ns = [10,100,1000,10144];
alphas = [0.25,0.5,0.75,1];
cmap = colormap(winter);
for c = 1:4
    plot(Ts,nsusps(:,c)/Ns(c), 'Color',cmap(c*60,:),'LineWidth',2 )
    hold on
end
plot(ones(100,1),linspace(0,2.5), '--', 'Color', [0.6,0.6,0.6],'LineWidth',1)
hold off
xlabel('Temperature (k_bT)', 'FontSize',18)
ylabel('Susceptibility', 'FontSize',18)
legend('10','100','1000','10144')
axis square

%%

% Make plots for networks containing various amounts of data based on the
% size of the region. 

load("natimg2800_M170717_MP033_2017-08-20resp.mat")
%
rawData = Data/log(2);
rawData(rawData == 0) = nan;
%%

DataVar = var(rawData, 0,2, "omitnan");

%
DataVar2 = reshape(var(rawData(1,:,:) - rawData(6,:,:),  0,2, "omitnan"),1,45);
Data = nanmean(rawData,2);
Data = Data(:,:,1:45);


figure

loglog(Data(20,:)*log(2),Data(1,:) - Data(6,:), '.-', 'MarkerSize',10, 'Color',[8,69,148]/256)

hold on
%loglog(Data(20,:),Data(1,:) - Data(7,:), '.-', 'MarkerSize',10)
loglog(Data(20,:)*log(2),Data(1,:) - Data(2,:), '.-', 'MarkerSize',10, 'Color', [117,107,177]/200)
loglog(Data(20,:)*log(2),Data(1,:) - Data(4,:), '.-', 'MarkerSize',10, 'Color', [49, 163,84]/256)
loglog(Data(20,:)*log(2),Data(1,:), '--', 'Color','black')
hold off
xlabel('Number of Nuerons')
ylabel('Average Infromation')

%legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP','Ind',  'Location','northwest')

legend('Optimal GSP', 'Min. Dist. GSP','Random GSP','Ind',  'Location','northwest')
axis square

figure
tt= nanmean((rawData(1,:,:) - rawData(6,:,:))./rawData(1,:,:),2);
%semilogx(Data(20,:),(Data(1,:) - Data(6,:))./Data(1,:), '.-', 'MarkerSize',10,'Color',[8,69,148]/256)
semilogx(Data(20,:)*log(2),tt(:,1:45), '.-', 'MarkerSize',10,'Color',[8,69,148]/256)

hold on
%DataVar2 = reshape(var((rawData(1,:,:) - rawData(6,:,:))./rawData(1,1,:),  0,2, "omitnan"),1,45);
%errorbar(Data(20,:),(Data(1,:) - Data(6,:))./Data(1,:),DataVar2, '.')
%semilogx(Data(20,:),(Data(1,:) - Data(7,:))./Data(1,:), '.-', 'MarkerSize',10)
tt= nanmean((rawData(1,:,:) - rawData(2,:,:))./rawData(1,:,:),2);
%semilogx(Data(20,:),(Data(1,:) - Data(2,:))./Data(1,:), '.-', 'MarkerSize',10, 'Color',[117,107,177]/200)
semilogx(Data(20,:)*log(2),tt(:,1:45), '.-', 'MarkerSize',10, 'Color',[117,107,177]/200)

tt= nanmean((rawData(1,:,:) - rawData(4,:,:))./rawData(1,:,:),2);
%semilogx(Data(20,:),(Data(1,:) - Data(4,:))./Data(1,:), '.-', 'MarkerSize',10, 'Color', [49, 163,84]/256)
semilogx(Data(20,:)*log(2),tt(:,1:45), '.-', 'MarkerSize',10, 'Color', [49, 163,84]/256)
%semilogx(Data(20,:),(Data(1,:) - Data(5,:))./Data(1,:), '.-', 'MarkerSize',10)
hold off

xlabel('Number of Nuerons')
ylabel('Average Infromation/Ind Entropy')

set(gca, "YScale","log")
set(gca, "XScale","log")
legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP','Random Tree', 'Location','northwest')

legend('Optimal GSP',  'Min. Dist. GSP','Random GSP', 'Location','northwest')
axis square



%% Per neuron now

figure

loglog(Data(20,:)*log(2),Data(1,:) - Data(6,:), '.-', 'MarkerSize',10, 'Color',[8,69,148]/256)

hold on
%loglog(Data(20,:),Data(1,:) - Data(7,:), '.-', 'MarkerSize',10)
loglog(Data(20,:)*log(2),Data(1,:) - Data(2,:), '.-', 'MarkerSize',10, 'Color', [117,107,177]/200)
loglog(Data(20,:)*log(2),Data(1,:) - Data(4,:), '.-', 'MarkerSize',10, 'Color', [49, 163,84]/256)
loglog(Data(20,:)*log(2),Data(1,:), '--', 'Color','black')
hold off
xlabel('Number of Nuerons')
ylabel('Average Infromation')

%legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP','Ind',  'Location','northwest')

legend('Optimal GSP', 'Min. Dist. GSP','Random GSP','Ind',  'Location','northwest')
axis square

figure
tt= nanmean((rawData(1,:,:) - rawData(6,:,:))./rawData(20,:,:)/log(2),2);
semilogx(Data(20,:)*log(2),tt(:,1:45), '.-', 'MarkerSize',10,'Color',[8,69,148]/256)

hold on

tt= nanmean((rawData(1,:,:) - rawData(2,:,:))./rawData(20,:,:)/log(2),2);
semilogx(Data(20,:)*log(2),tt(:,1:45), '.-', 'MarkerSize',10, 'Color',[117,107,177]/200)

tt= nanmean((rawData(1,:,:) - rawData(4,:,:))./rawData(20,:,:)/log(2),2);
semilogx(Data(20,:)*log(2),tt(:,1:45), '.-', 'MarkerSize',10, 'Color', [49, 163,84]/256)
hold off

xlabel('Number of Nuerons')
ylabel('Average Infromation/Num Neurons')

set(gca, "YScale","log")
set(gca, "XScale","log")
legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP','Random Tree', 'Location','northwest')

legend('Optimal GSP',  'Min. Dist. GSP','Random GSP', 'Location','northwest')
axis square

