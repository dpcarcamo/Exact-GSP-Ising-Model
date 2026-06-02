% Make plots for networks containing various amounts of data based on the
% size of the region. 

%
rawData = Data;
rawData(rawData == 0) = nan;

DataVar = var(rawData, 0,2, "omitnan");

%%
DataVar2 = reshape(var(rawData(1,:,:) - rawData(6,:,:),  0,2, "omitnan"),1,45);
Data = nanmean(rawData,2);
Data = Data(:,:,1:45);

% For reference
% Data(1, i) = Hind;
% Data(2, i) = HGSPdist;
% Data(3, i) = HTreedist;
% Data(4, i) = HGSPrand;
% Data(5, i) = HTreeRand;
% Data(6, i) = HGSP;
% Data(7, i) = HTree;
% 
% Data(8, i) = mean(hGSPdist);
% Data(9, i) = mean(hTreedist);
% Data(10, i) = mean(hGSPrand);
% Data(11, i) = mean(hTreeRand);
% Data(12, i) = mean(hGSP);
% Data(13, i) = mean(hTree);
% 
% Data(14, i) = mean(JGSPdist*reduceddatamean.');
% Data(15, i) = mean(JTreedist*reduceddatamean.');
% Data(16, i) = mean(JGSPrand*reduceddatamean.');
% Data(17, i) = mean(JTreeRand*reduceddatamean.');
% Data(18, i) = mean(JGSP*reduceddatamean.');
% Data(19, i) = mean(JTree*reduceddatamean.');
% Data(20, i) = j;


%%

%Data = reshape(nanmean(Data,2),20,10);
figure

loglog(Data(20,:),Data(1,:) - Data(6,:), '.-', 'MarkerSize',10)

hold on
%loglog(Data(20,:),Data(1,:) - Data(7,:), '.-', 'MarkerSize',10)
loglog(Data(20,:),Data(1,:) - Data(2,:), '.-', 'MarkerSize',10)
loglog(Data(20,:),Data(1,:) - Data(4,:), '.-', 'MarkerSize',10)
loglog(Data(20,:),Data(1,:), '--', 'Color','black')
hold off
xlabel('Number of Nuerons')
ylabel('Average Infromation')

%legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP','Ind',  'Location','northwest')

legend('Optimal GSP', 'Min. Dist. GSP','Random GSP','Ind',  'Location','northwest')


figure
semilogx(Data(20,:),(Data(1,:) - Data(6,:))./Data(1,:), '.-', 'MarkerSize',10)

hold on
%DataVar2 = reshape(var((rawData(1,:,:) - rawData(6,:,:))./rawData(1,1,:),  0,2, "omitnan"),1,45);
%errorbar(Data(20,:),(Data(1,:) - Data(6,:))./Data(1,:),DataVar2, '.')
%semilogx(Data(20,:),(Data(1,:) - Data(7,:))./Data(1,:), '.-', 'MarkerSize',10)
semilogx(Data(20,:),(Data(1,:) - Data(2,:))./Data(1,:), '.-', 'MarkerSize',10)
semilogx(Data(20,:),(Data(1,:) - Data(4,:))./Data(1,:), '.-', 'MarkerSize',10)
%semilogx(Data(20,:),(Data(1,:) - Data(5,:))./Data(1,:), '.-', 'MarkerSize',10)
hold off

xlabel('Number of Nuerons')
ylabel('Average Infromation/Ind Entropy')

set(gca, "YScale","log")
set(gca, "XScale","log")
legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP','Random Tree', 'Location','northwest')

legend('Optimal GSP',  'Min. Dist. GSP','Random GSP', 'Location','northwest')

%%
figure
semilogx(Data(20,:),( Data(12,:)), '.', 'MarkerSize',10)
hold on
semilogx(Data(20,:),(Data(13,:)), '.', 'MarkerSize',10)
semilogx(Data(20,:),(Data(8,:)), '.', 'MarkerSize',10)
semilogx(Data(20,:),(Data(10,:)), '.', 'MarkerSize',10)
hold off

xlabel('Number of Nuerons')
ylabel('Average Local Fields')

legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP', 'Location','northwest')

figure
semilogx(Data(20,:),( Data(18,:))/4, '.', 'MarkerSize',10)
hold on
semilogx(Data(20,:),(Data(19,:))/4, '.', 'MarkerSize',10)
semilogx(Data(20,:),(Data(14,:))/4, '.', 'MarkerSize',10)
semilogx(Data(20,:),(Data(16,:))/4, '.', 'MarkerSize',10)
hold off

xlabel('Number of Nuerons')
ylabel('Average Local Interaction Fields')

legend('Optimal GSP', 'Optimal Tree', 'Min. Dist. GSP','Random GSP', 'Location','southwest')







