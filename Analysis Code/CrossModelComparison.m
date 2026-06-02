clc
clear

load("comparison_table1.mat")


names = table2array(unique(comparisons(:,1)));
exp_name = table2array(unique(comparisons(:,2)));
times = table2array(unique(comparisons(:,3)));

markers = ['o','+','*','x',"square",'diamond','pentagram'];
colors = [[0 0.4470 0.7410];[0.8500 0.3250 0.0980];[0.9290 0.6940 0.1250];[0.4940 0.1840 0.5560];[0.4660 0.6740 0.1880];[0.3010 0.7450 0.9330];[0.6350 0.0780 0.1840];[0.6350 0 1]];

%%
avg = 0;
figure
hold on
for row = 1:size(comparisons,1)

    ename = table2array(comparisons(row,2));
    mousename = table2array(comparisons(row,1));
    yplot = table2array(comparisons(row,5))/table2array(comparisons(row,4));
    avg = avg + yplot;

    [row, col] = find(exp_name == ename);
    
    plot(row, 1-yplot, markers(find(names == mousename)), Color=colors(find(names == mousename),:), MarkerSize=15) 
end

hold off

xlabel('Experiment')
ylabel('1-HGSP/Hind')
xticks(1:12)
xticklabels(exp_name)

1-avg/size(comparisons,1)
%
figure
hold on
for row = 1:size(comparisons,1)

    ename = table2array(comparisons(row,2));
    mousename = table2array(comparisons(row,1));
    yplot = table2array(comparisons(row,6));

    plot(find(exp_name == ename), yplot, markers(find(names == mousename)), Color=colors(find(names == mousename),:), MarkerSize=15) 
end

hold off

xlabel('Experiment')
ylabel('Average h_i')
xticks(1:12)
xticklabels(exp_name)

figure
hold on
for row = 1:size(comparisons,1)

    ename = table2array(comparisons(row,2));
    mousename = table2array(comparisons(row,1));
    yplot = table2array(comparisons(row,7));

    plot(find(exp_name == ename), yplot, markers(find(names == mousename)), Color=colors(find(names == mousename),:), MarkerSize=15) 
end

hold off

xlabel('Experiment')
ylabel('Average J_ij')
xticks(1:12)
xticklabels(exp_name)

figure
hold on
for row = 1:size(comparisons,1)

    ename = table2array(comparisons(row,2));
    mousename = table2array(comparisons(row,1));
    yplot = table2array(comparisons(row,8));

    plot(find(exp_name == ename), yplot, markers(find(names == mousename)), Color=colors(find(names == mousename),:), MarkerSize=15) 
end

hold off

xlabel('Experiment')
ylabel('Susceptibility')
xticks(1:12)
xticklabels(exp_name)

%%

figure
hold on
for row = 1:size(comparisons,1)

    ename = table2array(comparisons(row,2));
    mousename = table2array(comparisons(row,1));
    yplot = table2array(comparisons(row,4));

    plot(find(exp_name == ename), yplot, markers(find(names == mousename)), Color=colors(find(names == mousename),:), MarkerSize=15) 
end

hold off

xlabel('Experiment')
ylabel('Independent')
xticks(1:12)
xticklabels(exp_name)

%%

figure
hold on
for row = 1:size(comparisons,1)

    ename = table2array(comparisons(row,2));
    mousename = table2array(comparisons(row,1));
    yplot = table2array(comparisons(row,5));

    plot(find(exp_name == ename), yplot, markers(find(names == mousename)), Color=colors(find(names == mousename),:), MarkerSize=15) 
end

hold off

xlabel('Experiment')
ylabel('Model Entropy')
xticks(1:12)
xticklabels(exp_name)

%%

nametimes = nan*zeros(length(names),length(times),2);
for row = 1:size(comparisons,1)

    ename = char(table2array(comparisons(row,2)));
    spt = 1;
    if ename(1:5) == 'spont'
        spt = 2;

    end
    mousename = table2array(comparisons(row,1));
    time = table2array(comparisons(row,3));

    tindx = find(time == times);
    mindx = find(mousename == names);

    nametimes(mindx,tindx,spt) = 1 -  table2array(comparisons(row,5))/table2array(comparisons(row,4));

end
figure
plot( nametimes(:,:,1), nametimes(:,:,2), '.', 'MarkerSize',20)
hold on
plot(linspace(min(nametimes,[], 'all'),max(nametimes,[],'all')),linspace(min(nametimes,[], 'all'),max(nametimes,[],'all')),'--','Color','k')
hold off

xlabel('Driven Entropy Drop Fraction')
ylabel('Spontaneous Entropy Drop Fraction')
title('Entropy Drop Comparison')

%%

nametimes = nan*zeros(length(names),length(times),2);
for row = 1:size(comparisons,1)

    ename = char(table2array(comparisons(row,2)));
    spt = 1;
    if ename(1:5) == 'spont'
        spt = 2;

    end
    mousename = table2array(comparisons(row,1));
    time = table2array(comparisons(row,3));

    tindx = find(time == times);
    mindx = find(mousename == names);

    nametimes(mindx,tindx,spt) = table2array(comparisons(row,5));

end
figure
plot( nametimes(:,:,1), nametimes(:,:,2), '.', 'MarkerSize',20)
hold on
plot(linspace(min(nametimes,[], 'all'),max(nametimes,[],'all')),linspace(min(nametimes,[], 'all'),max(nametimes,[],'all')),'--','Color','k')
hold off

xlabel('Driven GSP Entropy')
ylabel('Spontaneous GSP Entropy')
title('GSP Entropy Comparison')

%% 

nametimes = nan*zeros(length(names),length(times),2);
for row = 1:size(comparisons,1)

    ename = char(table2array(comparisons(row,2)));
    spt = 1;
    if ename(1:5) == 'spont'
        spt = 2;

    end
    mousename = table2array(comparisons(row,1));
    time = table2array(comparisons(row,3));

    tindx = find(time == times);
    mindx = find(mousename == names);

    nametimes(mindx,tindx,spt) = table2array(comparisons(row,4));

end
figure
plot( nametimes(:,:,1), nametimes(:,:,2), '.', 'MarkerSize',20)
hold on
plot(linspace(min(nametimes,[], 'all'),max(nametimes,[],'all')),linspace(min(nametimes,[], 'all'),max(nametimes,[],'all')),'--','Color','k')
hold off


xlabel('Driven Independent Entropy')
ylabel('Spontaneous Independent Entropy')
title('Independent Entropy Comparison')

%%  Finding Resp and Spont pairs
load("JsGSP.mat")

nametimes = zeros(length(names),length(times),2);
nametimes2 = nan*zeros(length(names),length(times),2);
for row = 1:size(comparisons,1)

    ename = char(table2array(comparisons(row,2)));
    spt = 1;
    if ename(1:5) == 'spont'
        spt = 2;

    end
    mousename = table2array(comparisons(row,1));
    time = table2array(comparisons(row,3));

    tindx = find(time == times);
    mindx = find(mousename == names);

    nametimes(mindx,tindx,spt) = row;
    nametimes2(mindx,tindx,spt) = 1 -  table2array(comparisons(row,5))/table2array(comparisons(row,4));

end

bnametimes = nametimes ~=0;

simul = bnametimes(:,:,1) + bnametimes(:,:,2) == 2;

[row,col] = find(simul);

%% Histograms of Interactions Strengths Spont v Resp
count = 0;
idxs = [];
for i = 1:length(row)
    
    respidx = nametimes(row(i),col(i),1);
    spontindx = nametimes(row(i),col(i),2);

    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));



    brespJ = Js(:,:,respidx) ~= 0;
    bspontJ = Js(:,:,spontindx) ~= 0;

    diffcons = brespJ - bspontJ;

    if full(sum(sum(diffcons))) == 0
        count = count + 1;

        idxs = [idxs,i];

    end

    
    disp('above/below')
    
    full(sum(sum(diffcons(diffcons >0))))/(2*(2*neruon_num_spont-3))


    figure
    Jtemp = sparse(Js(:,:,respidx));
    histogram(Jtemp(Jtemp ~= 0),30,'Normalization','pdf', EdgeColor='none');
    hold on
    Jtemp = sparse(Js(:,:,spontindx));
    histogram(Jtemp(Jtemp ~= 0),30, 'Normalization','pdf', EdgeColor='none');
    hold off
    ylabel('Prob. density', 'FontSize',14)
    xlabel('Interactions J_{ij}', 'FontSize',14)
    legend('Response','Spontaneous','FontSize',14)
    title(table2array(comparisons(spontindx,1)))

    saveas(gcf,strcat('InteractionStrengths', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))

end

%% Histograms of Topological Distances Spont v Resp
for i = 1:length(row)
    
    respidx = nametimes(row(i),col(i),1);
    spontindx = nametimes(row(i),col(i),2);

    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));



    brespJ = Js(:,:,respidx) ~= 0;
    bspontJ = Js(:,:,spontindx) ~= 0;

    diffcons = brespJ - bspontJ;

    if full(sum(sum(diffcons))) == 0
        count = count + 1;

        idxs = [idxs,i];

    end

    
    full(sum(sum(diffcons(diffcons >0))))/(2*(2*neruon_num_spont-3))

    figure

    bJ = sparse(Js(:,:,respidx)) ~= 0;
    bJ = double(bJ);
    metric = distances(graph(bJ));
    metric(metric == 0) = nan;
    metric(metric == Inf) = nan;
    
    hold on
    bins = unique( round(linspace((min(min(metric))),(max(max(metric))),100)));
    histogram(metric,bins, Normalization="probability",  FaceAlpha=0.8,FaceColor=[1,0.1,0.1], EdgeColor='none')

    bJ = sparse(Js(:,:,spontindx)) ~= 0;
    bJ = double(bJ);
    metric = distances(graph(bJ));
    metric(metric == 0) = nan;
    metric(metric == Inf) = nan;
    
    bins = unique( round(linspace((min(min(metric))),(max(max(metric))),100)));
    histogram(metric,bins, Normalization="probability",  FaceAlpha=0.6,FaceColor=[0.1,0.1,1], EdgeColor='none')
    hold off

    hold off
    legend('Response','Spontaneous')
    xlabel('Topological Pairwise Distance')
    ylabel('Probability')
    set(gca, "XScale", "log")
    title(table2array(comparisons(spontindx,1)))
    saveas(gcf,strcat('Topology_', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))

end

%% Interactions for overlapping networks

for i = 1:length(row)
    
    respidx = nametimes(row(i),col(i),1);
    spontindx = nametimes(row(i),col(i),2);

    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));



    brespJ = Js(:,:,respidx) ~= 0;
    bspontJ = Js(:,:,spontindx) ~= 0;

    samecons = brespJ + bspontJ > 1;

    full(sum(sum(samecons)))/(2*(2*neruon_num_spont-3))
    bins = linspace(-4,10,(10+4)*2+1);

    figure
    Jtemp = sparse(Js(:,:,respidx));
    histogram(Jtemp(samecons),bins,'Normalization','pdf', EdgeColor='none');
    hold on
    Jtemp = sparse(Js(:,:,spontindx));
    histogram(Jtemp(samecons),bins, 'Normalization','pdf', EdgeColor='none');
    hold off
    ylabel('Prob. density', 'FontSize',14)
    xlabel('Interactions J_{ij}', 'FontSize',14)
    legend('Response','Spontaneous','FontSize',14)
    title(table2array(comparisons(spontindx,1)))
    saveas(gcf,strcat('InteractionStrengths Overlap Only', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))

end

%% Interactions for non overlapping networks

for i = 1:length(row)
    
    respidx = nametimes(row(i),col(i),1);
    spontindx = nametimes(row(i),col(i),2);

    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));



    brespJ = Js(:,:,respidx) ~= 0;
    bspontJ = Js(:,:,spontindx) ~= 0;

    diffcons = abs(brespJ - bspontJ) ==1;

    full(sum(sum(diffcons)))/(2*(2*neruon_num_spont-3))
    bins = linspace(-4,10,(10+4)*2+1);

    figure
    Jtemp = sparse(Js(:,:,respidx));
    histogram(Jtemp(diffcons-bspontJ == 1),bins,'Normalization','pdf', EdgeColor='none');
    hold on
    Jtemp = sparse(Js(:,:,spontindx));
    histogram(Jtemp(diffcons-brespJ == 1),bins, 'Normalization','pdf', EdgeColor='none');
    hold off
    ylabel('Prob. density', 'FontSize',14)
    xlabel('Interactions J_{ij}', 'FontSize',14)
    legend('Response','Spontaneous','FontSize',14)
    title(table2array(comparisons(spontindx,1)))
    saveas(gcf,strcat('InteractionStrengths Non Overlap Only', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))

end
%%
ii = 9;


for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    
    comparisons([respidx,spontindx],:)
    
    trials = (2*neruon_num_spont-3);
    overlapfrac = zeros(1,trials);
    overlapfracresp = zeros(1,trials);
    overlapfracspont = zeros(1,trials);
    
    thresholds = linspace(0,7.2,trials);
    respJ = sparse(abs(Js(:,:,respidx)));
    spontJ = sparse(abs(Js(:,:,spontindx)));
    sortResp = sort(respJ(triu(respJ)~=0));
    sortSpont = sort(spontJ(triu(spontJ)~=0));
    
    sortResp = [0,sortResp.'];
    sortSpont = [0,sortSpont.'];
    
    for count = 1:trials
        brespJ = respJ ~= 0;
        bspontJ = spontJ ~=0;

        brespJthres = respJ > sortResp(count);
        bspontJthres = spontJ > sortSpont(count);
        
        samecons = brespJthres + bspontJthres > 1;
        samecons = samecons(1:neruon_num_spont,1:neruon_num_spont);
        overlapfrac(count) = full(sum(sum(samecons)))/(2*(2*neruon_num_spont-3-count+1));
        samecons = brespJthres + bspontJ > 1;
        samecons = samecons(1:neruon_num_spont,1:neruon_num_spont);
        overlapfracresp(count) = full(sum(sum(samecons)))/(2*(2*neruon_num_spont-3-count+1));
        samecons = brespJ + bspontJthres > 1;
        samecons = samecons(1:neruon_num_spont,1:neruon_num_spont);
        overlapfracspont(count) = full(sum(sum(samecons)))/(2*(2*neruon_num_spont-3-count+1));
    
    
    end
    
    figure
    plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfrac)
    hold on
    plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracresp)
    plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracspont)
    hold off

    xlabel('Fraction of original connections kept')
    ylabel('Overlap Fraction between Resp and Spont')
    legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')
    title(table2array(comparisons(spontindx,1)))

    saveas(gcf,strcat('Fractional Overlap', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))

    
    
end


%% Physical Distances Topology

load("DistancesGSP.mat")

for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));

    distResp = sparse(Distancess(:,:,respidx));
    distSpont = sparse(Distancess(:,:,spontindx));


    binmax = max([full(max(max(distResp))), full(max(max(distSpont)))]);
    bins = linspace(0, binmax, 41);
    figure
    histogram(distResp(distResp~=0),bins,  Normalization="probability", EdgeColor='none')
    hold on
    histogram(distSpont(distSpont~=0),bins,  Normalization="probability", EdgeColor='none')
    hold off
    xlabel('Physical Distances')
    ylabel('Probability')
    title(table2array(comparisons(spontindx,1)))
    legend('Response','Spontaneous','FontSize',14)
    saveas(gcf,strcat('Physical Distances', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))


end

%%

for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    
    comparisons([respidx,spontindx],:)
end


%%

nametimes = zeros(length(names),length(times),2);
nametimes2 = nan*zeros(length(names),length(times),2);
for row = 1:size(comparisons,1)

    ename = char(table2array(comparisons(row,2)));
    spt = 1;
    if ename(1:5) == 'spont'
        spt = 2;

    end
    mousename = table2array(comparisons(row,1));
    time = table2array(comparisons(row,3));

    tindx = find(time == times);
    mindx = find(mousename == names);

    nametimes(mindx,tindx,spt) = row;
    nametimes2(mindx,tindx,spt) = table2array(comparisons(row,7));

end

bnametimes = nametimes ~=0;

simul = bnametimes(:,:,1) + bnametimes(:,:,2) == 2;

[row,col] = find(simul);

figure
plot(nametimes2(:,:,1), nametimes2(:,:,2), '.', 'MarkerSize',20)

hold on
plot(linspace(min(nametimes2,[],'all'),max(nametimes2,[],'all')),linspace(min(nametimes2,[],'all'),max(nametimes2,[],'all')),'--','Color','k')

xlabel('Natural Images')
ylabel('Spontaneous Images')
title('Ind Ent')
axis square