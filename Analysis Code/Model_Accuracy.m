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

%% Accuracy of Model

[modelmean, modelcorr] = correlations_GSP_01(JGSP,hGSP);

model_coef = (modelcorr - modelmean.*modelmean.')./sqrt((modelmean-modelmean.^2).*(modelmean-modelmean.^2).');

figure
plot(corr_coef(JGSP ~= 0),model_coef(JGSP ~= 0), '.')
hold on
plot(linspace(-0.1,0.9),linspace(-0.1,0.9),'--', Color='black')
hold off
xlabel('Data Corr Coef', 'FontSize',16)
ylabel('Model Corr Coef', 'FontSize',16)

%%

[m, C, X, Z] = correlations_GSP_01(JGSP, hGSP);
%%


model_coef = X./sqrt((m-m.^2).*(m-m.^2).');

bJ = JGSP ~= 0;
bJ = double(bJ);
metric = distances(graph(bJ));
metric(metric == 0) = nan;
metric(metric == Inf) = nan;

figure
plot(corr_coef(JGSP ~= 0 ),model_coef(JGSP ~= 0), '.')
hold on
plot(corr_coef(metric ==  2),model_coef(metric == 2), '.')
plot(linspace(-0.1,0.9),linspace(-0.1,0.9),'--', Color='black')
hold off
xlabel('Data Corr Coef', 'FontSize',16)
ylabel('Model Corr Coef', 'FontSize',16)
legend('Top. dis. 1','Top. dis. 2','Location','northwest', 'FontSize',14)

%% Plots for 1,2,3 topological distance


plotvariance(corr_coef(JGSP ~= 0 ),model_coef(JGSP ~= 0), 100, 'blue')
hold on
plotvariance(corr_coef(triu(metric==  2)), model_coef(triu(metric == 2)), 11 , 'red')
plotvariance(corr_coef(triu(metric ==  3)), model_coef(triu(metric == 3)), 6, [0.9290 0.6940 0.1250])
plot(linspace(-0.1,0.9),linspace(-0.1,0.9),'--', Color='black')
hold off
xlabel('Data Corr Coef', 'FontSize',16)
ylabel('Model Corr Coef', 'FontSize',16)
legend('','Top. dis. 1','','Top. dis. 2','','Top. dis. 3','Location','northwest', 'FontSize',14)

%% Triplets Accuracy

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
%%
for keep = D(1:end-1,:).'
    
    tic
    [Gtest, Dtest, Jtest, htest] = decimate_GSP_carefully(JGSP,hGSP, keep);
    toc

    [meanspin, corr,threepoint] = Exact_Ising(Jtest(keep,keep), htest(keep).', 1);
    
    Data(1,count) = threepoint(1,2,3);
    Data(2,count) = max([Trip(Jcon(keep(1),keep(2)), keep(3)),Trip(Jcon(keep(2),keep(3)), keep(1)),Trip(Jcon(keep(1),keep(3)), keep(2))]);

    Data(2,count) = (binary_M(keep(1),:).*binary_M(keep(2),:))*binary_M(keep(3),:).'/size(binary_M,2);

    %Data(3,count) = datamean(keep(1))*datamean(keep(2))*datamean(keep(3));

    %Data(1,count)
    %Data(2,count)

    count = count + 1

    
end

%
Data = Data.';
plot(Data(:,1),Data(:,2), '.', MarkerSize=10)
hold on
plot([min(Data(:,1)),max(Data(:,1))], [min(Data(:,1)),max(Data(:,1))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

%%

plotvariance(Data(:,1),Data(:,2), 10, 'blue')
hold on
plot([min(Data(:,1)),max(Data(:,1))], [min(Data(:,1)),max(Data(:,1))])
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

%% Triplet Tree

[row, col]  = find(triu(metric) == 2);

%
Data2 = zeros(5,100);
count = 1;

for i = 1:length(row)
    [P,d] = shortestpath(graph(bJ), row(i), col(i));
    middle = P(2);

    keep = [row(i), col(i), P(2)];
    
    [Gtest, Dtest, Jtest, htest] = decimate_GSP_carefully(JGSP,hGSP, keep);
    
    sz = sum(sum(Gtest) ~= 0);
    if sz < 10
        [~, keep2] = find(Gtest);
        keep2 = unique(keep2);
        [C, ia,ib]= intersect(keep,keep2.');
        [meanspin, corr,threepoint] = Exact_Ising(Jtest(keep2,keep2), htest(keep2).', 1);
        Data2(1,count) = threepoint(ib(1),ib(2),ib(3));
        %Data2(2,count) = (binary_M(keep(1),:).*binary_M(keep(2),:))*binary_M(keep(3),:).'/size(binary_M,2);
        Data2(2,count) = max([Trip(Jcon(keep(3),keep(1)), keep(2)),Trip(Jcon(keep(3),keep(2)), keep(1))]);


        Data2(1,count) 
        %Data2(2,count)
        count = count + 1
    end
end

%
Data2 = Data2.';
plot(Data2(:,1),Data2(:,2), '.', MarkerSize=10)
hold on
plot([min(Data2(:,1)),max(Data2(:,1))], [min(Data2(:,1)),max(Data2(:,1))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

%%

plotvariance(Data2(:,1),Data2(:,2), 10, 'blue')
hold on
plot([min(Data2(:,1)),max(Data2(:,1))], [min(Data2(:,1)),max(Data2(:,1))])
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

%% Two connected We need only use the data itself and no model because for two neurons connected the model replecates the data perfectly

[row, col]  = find(triu(metric) == 1);

Data3 = zeros(100,2);

count = 1;
for i =1:length(row)

    spins = 1:length(hGSP);
    spins(col(i)) = [];
    spins(row(i)) = [];
    %[~, randPerms] = sort(rand(size(spins, 2), 1));

    for k = 1:length(spins)
        keep = [row(i), col(i), spins(k)];
    
        
        %[Gtest, Dtest, Jtest, htest] = decimate_GSP_carefully(JGSP,hGSP, keep);
        %sz = sum(sum(Gtest) ~= 0)
        if Trip(Jcon(keep(1),keep(2)), keep(3)) ~= 0 %sz < 10
              
            %[~, keep2] = find(Gtest);
            %keep2 = unique(keep2);
            %[C, ia,ib]= intersect(keep,keep2.');
            %[meanspin, corr,threepoint] = Exact_Ising(Jtest(keep2,keep2), htest(keep2).', 1);
            %Data3(count, 1) = threepoint(ib(1),ib(2),ib(3));
            Data3(count, 1) = (binary_M(keep(1),:).*binary_M(keep(2),:))*binary_M(keep(3),:).'/size(binary_M,2);
            Data3(count,2) = Trip(Jcon(keep(1),keep(2)), keep(3));
            count = count + 1
        end
    end


end

%%
plot(Data3(:,1),Data3(:,2), '.',MarkerSize=10)
hold on
plot([min(Data3(:,1)),max(Data3(:,1))], [min(Data3(:,1)),max(Data3(:,1))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

%%

Data4 = zeros(100,2);

count = 1;
for trial = 1:1000

    spins = 1:length(hGSP);
    [~, randPerms] = sort(rand(size(spins, 2), 1));

    i = randPerms(1);
    j = randPerms(2);
    k = randPerms(3);

    keep = [i, j, k];
    
        
    [Gtest, Dtest, Jtest, htest] = decimate_GSP_carefully(JGSP,hGSP, keep);
    sz = sum(sum(Gtest) ~= 0)
    if sz < 10
          
        [~, keep2] = find(Gtest);
        keep2 = unique(keep2);
        [C, ia,ib]= intersect(keep,keep2.');
        [meanspin, corr,threepoint] = Exact_Ising(Jtest(keep2,keep2), htest(keep2).', 1);
        Data4(count, 1) = threepoint(ib(1),ib(2),ib(3));
        %Data3(count, 2) = (binary_M(keep(1),:).*binary_M(keep(2),:))*binary_M(keep(3),:).'/size(binary_M,2);
        Data4(count,2) = Trip(Jcon(keep(1),keep(2)), keep(3));
        count = count + 1
    end


end

%%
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

[row, col]  = find(triu(metric) == 1);

Data3 = zeros(100,2);

count = 1;
for i =1:length(row)

    spins = 1:length(hGSP);
    spins(col(i)) = [];
    spins(row(i)) = [];


    for k = 1:length(spins)
        keep = [row(i), col(i), spins(k)];
    
        
        [Gtest, Dtest, Jtest, htest] = decimate_GSP_carefully(JGSP,hGSP, keep);
        sz = sum(sum(Gtest) ~= 0);
        if Trip(Jcon(keep(1),keep(2)), keep(3)) ~= 0 && sz < 10
              
            [~, keep2] = find(Gtest);
            keep2 = unique(keep2);
            [C, ia,ib]= intersect(keep,keep2.');
            [meanspin, corr,threepoint] = Exact_Ising(Jtest(keep2,keep2), htest(keep2).', 1);
            Data3(count, 1) = threepoint(ib(1),ib(2),ib(3));
            %Data3(count, 1) = (binary_M(keep(1),:).*binary_M(keep(2),:))*binary_M(keep(3),:).'/size(binary_M,2);
            Data3(count,2) = Trip(Jcon(keep(1),keep(2)), keep(3));
            count = count + 1
        end
    end


end

%
plot(Data3(:,1),Data3(:,2), '.',MarkerSize=10)
hold on
plot([min(Data3(:,1)),max(Data3(:,1))], [min(Data3(:,1)),max(Data3(:,1))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')






%%
tic
[m, C, X, Z, Trip, Jcon, pairs] = correlations_GSP_02(JGSP, hGSP);
toc
%%
sz = sum(sum(Trip==0));
%

ignore = zeros(size(Trip));
for i = 1:length(pairs)

    j = pairs(i,1);
    k = pairs(i,2);

    ignore(i, j) = 1;
    ignore(i, k) = 1;

end
tic
count = 1;
while sz > 0

    
    
    [x,y] = find((Trip~=0)+ignore == 0);
    
    completed = sum(Trip.' ~=0) == length(hGSP) -2;
    sum(completed)
    if completed(tt(count)) == 1
        disp('yup')
        count = count + 1;
        continue
    end
   
    %leftover = [pairs(count,1),pairs(count,2)];
    leftover = [pairs(tt(count),1),pairs(tt(count),2)];

    
    leftover = unique(leftover);
    %
    [m, C, X, Z, Trip2, Jcon, dC_dh, dm_dh, dh_dh,dJ_dh,dh_dJ,Jpair, pairs] = correlations_GSP_03(JGSP, hGSP, m, C, Trip, dC_dh, dm_dh, dh_dh,dJ_dh,dh_dJ,Jpair, leftover );
    
    Trip = Trip + Trip2.*(Trip == 0);
    sz = sum(sum(Trip +ignore ==0))
    count = count + 1;
   
end
toc
%%

timeseries2 = zeros(2*num_nuerons-3,num_bins);
for i = 1:length(pairs)

    timeseries2(i,:) = (binary(:,pairs(i,1)).*binary(:,pairs(i,2)));

end

trueTrip = timeseries2*binary/num_bins  ;

%%

plot(trueTrip(Trip~=0), Trip(Trip~=0), '.', 'color', 'b')
hold on
plot([min(Trip,[],'all'),max(Trip,[],'all')], [min(Trip,[],'all'),max(Trip,[],'all')], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

%%

[a,b] = max(sum(bJ));
[c,d]= find(pairs == b);

tt = 1:length(pairs);

tt(c) = [];

tt = [c.',tt];

%%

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
%%
[row, col]  = find(triu(metric) == 1);

Data3 = zeros(100,2);

count = 1;
for i =1:length(pairs)

    pair = pairs(i,:);
    
    spins = 1:length(hGSP);
    spins(pair(1)) = [];
    spins(pair(2)) = [];

    for k = 1:length(spins)
        keep = [pair(1),pair(2), spins(k)];

           
        if Trip(i, keep(3)) ~= 0 
              

            Data3(count, 1) = (binary_M(keep(1),:).*binary_M(keep(2),:))*binary_M(keep(3),:).'/size(binary_M,2);
            Data3(count,2) = Trip(i, keep(3));
            count = count + 1
        end
    end


end

%
plot(Data3(:,1),Data3(:,2), '.',MarkerSize=10)
hold on
plot([min(Data3(:,1)),max(Data3(:,1))], [min(Data3(:,1)),max(Data3(:,1))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')


%%


colors = zeros(2*num_nuerons-3,num_nuerons);
count = 1;

for i = 1:length(pairs)

    pair = pairs(i,:);
        
    

    colors(count,:) =   (metric(pair(1),:)==1)+(metric(pair(2),:)==1);
    count = count + 1

end

%%

ignore = zeros(size(Trip));
for i = 1:length(pairs)

    j = pairs(i,1);
    k = pairs(i,2);

    ignore(i, j) = 1;
    ignore(i, k) = 1;

end

Trip(ignore==1)=nan;
sz = sum(sum(Trip +ignore ==0))

%%
figure
subplot(2,2,1)
plot(trueTrip(colors(:)==0),Trip(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
plot(trueTrip(colors(:)==1),Trip(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])

plot(trueTrip(colors(:)==2),Trip(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])

plot([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

subplot(2,2,2)
plot(trueTrip(colors(:)==0),Trip(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
plot([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

subplot(2,2,3)

plot(trueTrip(colors(:)==1),Trip(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])
hold on
plot([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

subplot(2,2,4)

plot(trueTrip(colors(:)==2),Trip(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])
hold on
plot([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

%%
figure
plot([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold on
plotvariance(trueTrip(colors(:)==0),Trip(colors(:)==0),8,[0 0.4470 0.7410])

plotvariance(trueTrip(colors(:)==1),Trip(colors(:)==1),8,[0.8500 0.3250 0.0980])

plotvariance(trueTrip(colors(:)==2),Trip(colors(:)==2),8,[0.9290 0.6940 0.1250])
hold off

%%



count = 1;

Tripmoved = Trip;
trueTripedmoved = trueTrip;

for i = 1:length(pairs)

    pair = pairs(i,:);
        
    

    Tripmoved(i,:) = Trip(i,:) - datamean(pair(1))*datamean(pair(2))*datamean;
    trueTripedmoved(i,:) = trueTrip(i,:) - datamean(pair(1))*datamean(pair(2))*datamean;
    count = count + 1

end
%%

figure
plot(trueTrip(colors(:)==0),Tripmoved(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
plot(trueTrip(colors(:)==1),Tripmoved(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])

plot(trueTrip(colors(:)==2),Tripmoved(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])

plot([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k>  - <x_i><x_j><x_k> Data')
ylabel('<x_ix_jx_k> - <x_i><x_j><x_k> Model')


%%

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

plot([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('[x_ix_jx_k] Data')
ylabel('[x_ix_jx_k] Model')

%%


figure
plot(trueTripedmoved(colors(:)==2),Tripmoved(colors(:)==2), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
plot([min(trueTripedmoved(:)),max(trueTripedmoved(:))], [min(trueTripedmoved(:)),max(trueTripedmoved(:))], '--',Color='k')
xlim([min(trueTripedmoved(:)),max(trueTripedmoved(:))])
ylim([min(trueTripedmoved(:)),max(trueTripedmoved(:))])

hold off
xlabel('[x_ix_jx_k] Data')
ylabel('[x_ix_jx_k] Model')


%%


figure

plotvariance(trueTrip(colors(:)==2),Trip(colors(:)==2),8,[0 0.4470 0.7410])
hold on
plot([min(trueTripedmoved(:)),max(trueTripedmoved(:))], [min(trueTripedmoved(:)),max(trueTripedmoved(:))], '--',Color='k')
xlim([min(trueTripedmoved(colors(:)==2)),max(trueTripedmoved(colors(:)==2))])
ylim([min(trueTripedmoved(colors(:)==2)),max(trueTripedmoved(colors(:)==2))])

hold off
xlabel('[x_ix_jx_k] Data')
ylabel('[x_ix_jx_k] Model')


%%
figure
subplot(2,2,1)
plot(trueTripedmoved(colors(:)==0),Tripmoved(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
plot(trueTripedmoved(colors(:)==1),Tripmoved(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])

plot(trueTripedmoved(colors(:)==2),Tripmoved(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])

plot([min(trueTripedmoved(:)),max(trueTripedmoved(:))], [min(trueTripedmoved(:)),max(trueTripedmoved(:))], '--',Color='k')
hold off

ylabel('[x_ix_jx_k] Model')

subplot(2,2,2)
plot(trueTripedmoved(colors(:)==0),Tripmoved(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
plot([min(trueTripedmoved(:)),max(trueTripedmoved(:))], [min(trueTripedmoved(:)),max(trueTripedmoved(:))], '--',Color='k')
hold off


subplot(2,2,3)

plot(trueTripedmoved(colors(:)==1),Tripmoved(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])
hold on
plot([min(trueTripedmoved(:)),max(trueTripedmoved(:))], [min(trueTripedmoved(:)),max(trueTripedmoved(:))], '--',Color='k')
hold off
xlabel('[x_ix_jx_k] Data')
ylabel('[x_ix_jx_k] Model')

subplot(2,2,4)

plot(trueTripedmoved(colors(:)==2),Tripmoved(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])
hold on
plot([min(trueTripedmoved(:)),max(trueTripedmoved(:))], [min(trueTripedmoved(:)),max(trueTripedmoved(:))], '--',Color='k')
hold off
xlabel('[x_ix_jx_k] Data')

%%
figure
subplot(2,2,1)
loglog(trueTrip(colors(:)==0),Trip(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
loglog(trueTrip(colors(:)==1),Trip(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])

loglog(trueTrip(colors(:)==2),Trip(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])

loglog([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off

ylabel('<x_ix_jx_k> Model')

subplot(2,2,4)
loglog(trueTrip(colors(:)==0),Trip(colors(:)==0), '.',MarkerSize=10, Color = [0 0.4470 0.7410])
hold on
loglog([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off

subplot(2,2,3)

loglog(trueTrip(colors(:)==1),Trip(colors(:)==1), '.',MarkerSize=10, Color = [0.8500 0.3250 0.0980])
hold on
loglog([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')
ylabel('<x_ix_jx_k> Model')

subplot(2,2,2)

loglog(trueTrip(colors(:)==2),Trip(colors(:)==2), '.',MarkerSize=10, Color = [0.9290 0.6940 0.1250])
hold on
loglog([min(trueTrip(:)),max(trueTrip(:))], [min(trueTrip(:)),max(trueTrip(:))], '--',Color='k')
hold off
xlabel('<x_ix_jx_k> Data')


