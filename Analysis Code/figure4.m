%% I am going to change notation to +- notation to understand the interactions a little better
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
%%

inds = Entropy(datamean);

IJGSP = JGSP/4;
IhGSP = hGSP/2 + sum(JGSP);


IJGSPrand = JGSPrand/4;
IhGSPrand = hGSPrand/2 + sum(JGSPrand);


hGSPeff = hGSP + datamean*JGSP;
hGSPeffrand = hGSPrand + datamean*JGSPrand;

IhGSPeff = IhGSP + (2*datamean-1)*IJGSP;
IhGSPeffrand = IhGSPrand + (2*datamean-1)*IJGSPrand;


IJTree = JTree/4;
IhTree = hTree/2 + sum(IJTree);
IhTreeeff = IhTree + (2*datamean-1)*IJTree;

%%
figure('Position', [25,25,600,600])
plot(IhGSP,inds/log(2),'.')
hold on
plot(IhGSPrand,inds/log(2),'.')
hs = linspace(min(IhGSP),max(IhGSP));
plot(hs,(log(exp(-hs)+exp(hs))-hs.*tanh(hs))/log(2), '-', LineWidth=2)
%plot(hs,log(1+exp(hs))-hs.*exp(hs), '-', LineWidth=2)
hold off
xlabel('External Field')
ylabel('Independent Entropy')
%xlim([-10,0])

%%
figure
plot(hGSP,inds/log(2),'.', 'Color',[8,69,148]/256)
hold on
hs = linspace(min(hGSPeff),max(hGSPeffrand));
%plot(hs,(log(exp(-hs)+exp(hs))-hs.*tanh(hs))/log(2), '--', LineWidth=2, Color='k')
plot(hGSPrand,inds/log(2),'.','Color',[49, 163,84]/256)
%plot(hTreeeff,inds/log(2),'.')

plot(hs,log(1+exp(hs))-hs.*exp(hs)./(1+exp(hs)), '-', LineWidth=2)
hold off
xlabel('Effective External Field')
ylabel('Independent Entropy')
xlim([-30,0])
axis square

%%
figure
plot(hGSPeff,inds/log(2),'.b')
hold on
plot(hGSPeffrand,inds/log(2), '.r')
hs = linspace(min(hGSPeff),max(IhGSPeffrand));
plot(hs,(log(exp(-hs)+exp(hs))-hs.*tanh(hs))/log(2), '-', LineWidth=2)
%plot(hs,log(1+exp(hs))-hs.*exp(hs), '-', LineWidth=2)
hold off
xlabel('Effective External Field')
ylabel('Independent Entropy')
%%

subplot(2,2,1)
plot(IhGSP,inds/log(2),'.', 'Color',[8,69,148]/256)
hold on

hs = linspace(min(IhGSP),max(IhGSP));
plot(hs,(log(exp(-hs)+exp(hs))-hs.*tanh(hs))/log(2), '--k', LineWidth=2)
plot(IhGSPrand,inds/log(2),'.', 'Color',[49, 163,84]/256)

%plot(hs,log(1+exp(hs))-hs.*exp(hs), '-', LineWidth=2)
hold off
xlabel('External Field')
ylabel('Independent Entropy')
title('h + - Notation')
axis square


subplot(2,2,2)
plot(IhGSPeff,inds/log(2),'.', 'Color',[8,69,148]/256)
hold on

hs = linspace(min(IhGSPeff),max(IhGSPeff));
plot(hs,(log(exp(-hs)+exp(hs))-hs.*tanh(hs))/log(2), '--k', LineWidth=2)
plot(IhGSPeffrand,inds/log(2),'.', 'Color',[49, 163,84]/256)

%plot(hs,log(1+exp(hs))-hs.*exp(hs), '-', LineWidth=2)
hold off
xlabel('Effective External Field')
ylabel('Independent Entropy')
title('heff + - Notation')
axis square

subplot(2,2,3)

plot(hGSP,inds/log(2),'.', 'Color',[8,69,148]/256)
hold on
hs = linspace(min(hGSPeff),max(hGSPeffrand));
plot(hGSPrand,inds/log(2),'.','Color',[49, 163,84]/256)


plot(hs,(log(1+exp(hs))-hs.*exp(hs)./(1+exp(hs)))/log(2), '--k', LineWidth=2)
hold off
xlabel('External Field')
ylabel('Independent Entropy')


title('h 0 1 Notation')
axis square

subplot(2,2,4)

plot(hGSPeff,inds/log(2),'.', 'Color',[8,69,148]/256)
hold on
hs = linspace(min(hGSPeff),max(hGSPeffrand));
plot(hGSPeffrand,inds/log(2),'.','Color',[49, 163,84]/256)


plot(hs,(log(1+exp(hs))-hs.*exp(hs)./(1+exp(hs)))/log(2), '--k', LineWidth=2)
hold off
xlabel('Effective External Field')
ylabel('Independent Entropy')
title('heff 0 1 Notation')

axis square
%% b
figure

plot(hGSP,inds/log(2),'.', 'Color',[8,69,148]/256)
hold on
hs = linspace(min(hGSPeff),max(hGSPeffrand));
plot(hGSPrand,inds/log(2),'.','Color',[49, 163,84]/256)


plot(hs,(log(1+exp(hs))-hs.*exp(hs)./(1+exp(hs)))/log(2), '--k', LineWidth=2)
hold off
xlabel('External Field')
ylabel('Independent Entropy')



axis square

%%

binary_M = binary.';

simul = zeros(num_nuerons,num_nuerons);

for t = 1:size(binary_M,2)
    fire = find(binary_M(:,t));
    simul(fire,fire) = ones(length(fire));
end



Mutual_info = MI2(datamean,datacorr);
psueddatamean = datamean + 1/num_bins;

datacorr = datacorr_pseudo - eye(num_nuerons)/(num_bins +1);

corr_coef = (datacorr - datamean.*datamean.')./sqrt((datamean-datamean.^2).*(datamean-datamean.^2).');


%% Interaction Strengths


figure
% Jtemp = JTree;
% Jtemp(simul == 0) = 0;
% bins = unique( linspace((min(min(Jtemp))),(max(max(Jtemp))),100));
% histogram(Jtemp(Jtemp ~= 0),bins,'Normalization','pdf', FaceAlpha=0.7, FaceColor=[209,17,65]/256, EdgeColor='none');
% hold on
% histogram(Jtemp(Jtemp ~= 0),bins,'Normalization','pdf', EdgeColor=[209,17,65]/256,DisplayStyle='stairs');


Jtemp = JGSP;
Jtemp(simul == 0) = 0;
bins = unique(linspace((min(min(Jtemp))),(max(max(Jtemp))),100));
histogram(Jtemp(Jtemp ~= 0),bins,'Normalization','pdf', FaceAlpha=0.7, FaceColor=[8,69,148]/256, EdgeColor='none');
hold on
histogram(Jtemp(Jtemp ~= 0),bins,'Normalization','pdf', EdgeColor=[8,69,148]/256,DisplayStyle='stairs');
%hold off



Jtemp = JGSPrand;
Jtemp(simul == 0) = 0;
bins = unique(linspace((min(min(Jtemp))),(max(max(Jtemp))),100));
histogram(Jtemp(Jtemp ~= 0),bins,'Normalization','pdf', FaceAlpha=0.7, FaceColor=[49, 163,84]/256, EdgeColor='none');
hold on
histogram(Jtemp(Jtemp ~= 0),bins,'Normalization','pdf', EdgeColor=[49, 163,84]/256,DisplayStyle='stairs');
hold off



ylabel('Prob. density' ,'FontSize',14)
xlabel('Interactions J_{ij}', 'FontSize',14)
legend('GSP','', 'Random','FontSize',14)
axis square

%% MI vs Jij




figure
%plot(JGSP(JGSP~=0),Mutual_info(JGSP~=0),'.')
hold on
plot(zeros(100,1),linspace(0,max(max(Mutual_info))/log(2),100), '--', 'Color','black')
plotvariance(JGSP(IJGSP~=0),Mutual_info(IJGSP~=0)/log(2), 12,'b')
plotvariance(JGSPrand(IJGSPrand~=0),Mutual_info(IJGSPrand~=0)/log(2), 15,'r')
%plotvariance(IJTree(IJTree~=0),Mutual_info(IJTree~=0)/log(2), 15,'g')
hold off
xlabel('Interaction Strength')
ylabel('Mutual Information (Bits)')
ylim([0,0.11/log(2)])
xlim([-1.5*4,8])

axis square
%%

figure
plot(IJGSP(IJGSP~=0),Mutual_info(IJGSP~=0),'.')
hold on
plot(IJGSPrand(IJGSPrand~=0),Mutual_info(IJGSPrand~=0),'.')
plot(IJTree(IJTree~=0),Mutual_info(IJTree~=0),'.')
plot(zeros(100,1),linspace(0,max(max(Mutual_info))/log(2),100), '--', 'Color','black')

hold off
xlabel('Interaction Strength')
ylabel('Mutual Information (Bits)')
ylim([0,0.11/log(2)])
xlim([-1.5,2])
%% Synergy/Redunecy using model fits

J = JGSP;
[G,D] = decimate_GSP(J);

frustrations = zeros(num_nuerons-2,1);

Hind = Entropy(datamean);

Mutual_info = MI2(datamean,datacorr_pseudo);

synergy = zeros(num_nuerons-2,1);
count = 1;
for keep = D(1:size(D,1)-1,:).'
    
    [h, J, Hthree, ~] = find_GSP_update(datamean(keep),datacorr_pseudo(keep,keep));

    frustrations(count) = J(1,2)*J(2,3)*J(1,3);


    Hdrop = Hind(keep(1)) + Hind(keep(2)) + Hind(keep(3)) - Hthree - Mutual_info(keep(1),keep(2))  - Mutual_info(keep(1),keep(3))  - Mutual_info(keep(3),keep(2));


    synergy(count) = Hdrop;

    count = count + 1;
    
end
%
% plot(frustrations, synergy, '.', MarkerSize=8, Color=[0 0.4470 0.7410])
% hold on
% plot(linspace(-150,100),zeros(100,1),  '--', 'Color',[0.4660 0.6740 0.1880], 'LineWidth',2)
% plot(zeros(100,1),linspace(-0.08,0.02), '--', 'Color',[0.4660 0.6740 0.1880], 'LineWidth',2)
% 
% ylabel('Synergy')
% xlabel('Frustration')

%
data = csvread('data.csv');

datatemp = flip(data);

boundry = zeros(size(data));
prev = 0;
for iter = 1:size(data,1)

    if prev - datatemp(iter,2) < 10^(-4)
        prev = datatemp(iter,2);
        boundry(iter,:) = datatemp(iter,:);

    end

end

boundry(boundry(:,2)==0,:) = [];


%plot(boundry(:,1),boundry(:,2), '.')

xShade = boundry(:,1);
yShade = boundry(:,2);
%plot(frustrations, synergy, '.', MarkerSize=8, Color=[0 0.4470 0.7410])
plotvariance(-frustrations, synergy,15,[8,69,148]/256)
hold on
%plot(linspace(-150,100),zeros(100,1),  '--', 'Color',[0.4660 0.6740 0.1880], 'LineWidth',2)
%%plot(zeros(100,1),linspace(-0.08,0.02), '--', 'Color',[0.4660 0.6740 0.1880], 'LineWidth',2)

ylabel('Synergy')
xlabel('Frustration')
fill([flip(-xShade).',-100,100], [flip(yShade).',1,1], 'r', 'FaceAlpha', 0.3, 'EdgeAlpha',0);

plot(linspace(min(-xShade),max(-xShade),100),zeros(100,1), '--','Color','black')
hold off
ylim([-0.1,0.16])
xlim([min(-xShade),max(-xShade)])
axis square

%

hold on
J = JGSPrand;
[G,D] = decimate_GSP(J);

frustrations = zeros(num_nuerons-2,1);

Hind = Entropy(datamean);

Mutual_info = MI2(datamean,datacorr_pseudo);

synergy = zeros(num_nuerons-2,1);
count = 1;
for keep = D(1:size(D,1)-1,:).'
    
    [h, J, Hthree, ~] = find_GSP_update(datamean(keep),datacorr_pseudo(keep,keep));

    frustrations(count) = J(1,2)*J(2,3)*J(1,3);


    Hdrop = Hind(keep(1)) + Hind(keep(2)) + Hind(keep(3)) - Hthree - Mutual_info(keep(1),keep(2))  - Mutual_info(keep(1),keep(3))  - Mutual_info(keep(3),keep(2));


    synergy(count) = Hdrop;

    count = count + 1;
    
end
plotvariance(-frustrations, synergy,15,[49, 163,84]/256)