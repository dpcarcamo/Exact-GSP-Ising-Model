clc
clear

load("comparison_table1.mat")

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Model Data'))

listing = dir(strcat(newPath{1} , '\Stringer Data\Data'));
addpath(strcat(newPath{1} , '\Stringer Data\Data'))




% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))


names = table2array(unique(comparisons(:,1)));
exp_name = table2array(unique(comparisons(:,2)));
times = table2array(unique(comparisons(:,3)));

markers = ['o','+','*','x',"square",'diamond','pentagram'];
colors = [[0 0.4470 0.7410];[0.8500 0.3250 0.0980];[0.9290 0.6940 0.1250];[0.4940 0.1840 0.5560];[0.4660 0.6740 0.1880];[0.3010 0.7450 0.9330];[0.6350 0.0780 0.1840];[0.6350 0 1]];

%%  Finding Resp and Spont pairs
load("JsGSP.mat")


nametimes = zeros(length(names),length(times),2);
nametimes2 = nan*zeros(length(names),length(times),2);
onametimes = zeros(length(names),length(times),2);
onametimes2 = nan*zeros(length(names),length(times),2);
ord = nan*zeros(length(names),length(times));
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

    if  all(ename(end-4:end) == 'ori32')
        nametimes(mindx,tindx,spt) = row;
        onametimes2(mindx,tindx,spt) = (table2array(comparisons(row,4)) -  table2array(comparisons(row,5)))/(table2array(comparisons(row,9))*log(2));

    else 

        nametimes(mindx,tindx,spt) = row;
        nametimes2(mindx,tindx,spt) = (table2array(comparisons(row,4)) -  table2array(comparisons(row,5)))/(table2array(comparisons(row,9))*log(2));
    
    end
    
end

bnametimes = nametimes ~=0;

simul = bnametimes(:,:,1) + bnametimes(:,:,2) == 2;

[row,col] = find(simul);




figure
plot(nametimes2(:,:,1), nametimes2(:,:,2), 'r.', 'MarkerSize',20)


hold on
plot(onametimes2(:,:,1), onametimes2(:,:,2), 'b.', 'MarkerSize',20)
plot(linspace(min(nametimes2,[], 'all'),max(0.038,[],'all')),linspace(min(nametimes2,[], 'all'),max(0.038,[],'all')),'--','Color','k')

xlim([min(nametimes2,[], 'all') - 0.002,0.04])
ylim([min(nametimes2,[], 'all') - 0.002,0.04])

xlabel('Nat Img Info per neuron')
ylabel('Spontaneous Info per neuron')
title('Info per neuron')
axis square

%%

figure
hold on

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

    if simul(mindx,tindx) == 1 && all(ename(end-4:end) == 'ori32')
        nametimes2(mindx,tindx,spt)
    elseif simul(mindx,tindx) == 1
        nametimes2(mindx,tindx,spt)
    end

end


%%
overlapfracav = zeros(10,30000)*nan;
overlapfracrespav = zeros(10,30000)*nan;
overlapfracspontav = zeros(10,30000)*nan;
fracs = zeros(10,30000)*nan;

avNum = 0;
for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    avNum = avNum + neruon_num_resp;
    
    comparisons([respidx,spontindx],:)
    
    trials = (2*neruon_num_spont-3);
    overlapfrac = zeros(1,trials);
    overlapfracresp = zeros(1,trials);
    overlapfracspont = zeros(1,trials);
    
    thresholds = linspace(0,7.2,trials);
    respJ = sparse(abs(full(Js(:,:,respidx))));
    spontJ = sparse(abs(full(Js(:,:,spontindx))));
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

    overlapfracav(ii, 1:trials) = overlapfrac;
    overlapfracrespav(ii,1:trials) = overlapfracresp;
    overlapfracspontav(ii,1:trials) = overlapfracspont;
    fracs(ii,1:trials) = (2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3));
    
    
    % figure
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfrac)
    % hold on
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracresp)
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracspont)
    % hold off
    % 
    % xlabel('Fraction of original connections kept')
    % ylabel('Overlap Fraction between Resp and Spont')
    % legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')
    % title(table2array(comparisons(spontindx,1)))
    % ylim([0,1])
    % xlim([0,1])

    % saveas(gcf,strcat('Fractional Overlap', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))

    
    
end
avNum = avNum/length(row);
%% Averaging all experiments

numbins = 500;
frac = linspace(0,1,numbins+1);
vals = zeros(3,numbins);
stds = zeros(3,numbins);
for i = 1:numbins

    bin = (frac(i)<fracs) + (fracs<frac(i+1)) == 2;
    vals(1,i) = mean(overlapfracav(bin));
    vals(2,i) = mean(overlapfracrespav(bin));
    vals(3,i) = mean(overlapfracspontav(bin));

    stds(1,i) = std(overlapfracav(bin));
    stds(2,i) = std(overlapfracrespav(bin));
    stds(3,i) = std(overlapfracspontav(bin));

end

figure
plot(frac(1:numbins)+(1/(2*numbins+2)),vals)

%%
hold on 

patch([frac(1:numbins)+(1/(2*numbins+2)) fliplr(frac(1:numbins)+(1/(2*numbins+2)))], [vals(1,:)+stds(1,:) fliplr(vals(1,:)-stds(1,:))],  [0 0.4470 0.7410], FaceAlpha=0.3, EdgeColor='none')
patch([frac(1:numbins)+(1/(2*numbins+2)) fliplr(frac(1:numbins)+(1/(2*numbins+2)))], [vals(2,:)+stds(2,:) fliplr(vals(2,:)-stds(2,:))],  [0.8500 0.3250 0.0980], FaceAlpha=0.3, EdgeColor='none')
patch([frac(1:numbins)+(1/(2*numbins+2)) fliplr(frac(1:numbins)+(1/(2*numbins+2)))], [vals(3,:)+stds(3,:) fliplr(vals(3,:)-stds(3,:))],  [0.9290 0.6940 0.1250], FaceAlpha=0.3, EdgeColor='none')

%% Theory
N = avNum;

m = N*(N-1)/2;

nA = (2*N-3);
nB = (2*N-3);


fracth = logspace(log10(min((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)))),0);


figure
plot(frac(1:numbins)+(1/(2*numbins+2)),vals)
hold on

plot(fracth,vals(end)*ones(size(fracth)), '--', 'color','k')
plot(fracth,vals(end)*fracth, '--', 'color','k')

hold off

xlim([min((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3))),1])
ylim([min(10^(-7)),1])
axis square
%%  ind ent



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


    neruon_num = table2array(comparisons(row,9));


    nametimes2(mindx,tindx,spt) = table2array(comparisons(row,4))/log(2);

end

figure
plot(nametimes2(:,:,1), nametimes2(:,:,2), '.', 'MarkerSize',40)

hold on
plot(linspace(min(nametimes2,[], 'all'),max(nametimes2,[],'all')),linspace(min(nametimes2,[], 'all'),max(nametimes2,[],'all')),'--','Color','k')

xlabel('Driven Indpendent Entropy')
ylabel('Spontaneous Indpendent Entropy')
title('Indpendent Entropy')
xlim(round([min(nametimes2,[], 'all'),max(nametimes2,[],'all')],2))
ylim(round([min(nametimes2,[], 'all'),max(nametimes2,[],'all')],2))
axis square

%% J squared


xJs = [];
yJs = [];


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

    Jindex = nametimes(mindx,tindx,spt);
    J2 = sparse((full(Js(:,:,Jindex))).^2);
    neruon_num = table2array(comparisons(row,9));


    nametimes2(mindx,tindx,spt) = sum(sum(J2))/((4*neruon_num-6));

end

figure
plot(nametimes2(:,:,1), nametimes2(:,:,2), '.', 'MarkerSize',20)

hold on
plot(linspace(min(nametimes2,[], 'all'),max(nametimes2,[],'all')),linspace(min(nametimes2,[], 'all'),max(nametimes2,[],'all')),'--','Color','k')

xlabel('Driven J^2')
ylabel('Spontaneous J^2')
title('J^2')
xlim(round([min(nametimes2,[], 'all'),max(nametimes2,[],'all')],1))
ylim(round([min(nametimes2,[], 'all'),max(nametimes2,[],'all')],1))
axis square



%% Theoretical Result compared to one experiment

N = neruon_num_spont;

m = N*(N-1)/2;

nA = (2*N-3);
nB = (2*N-3);


frac = logspace(log10(min((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)))),0);


figure
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfrac)
hold on
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracresp)
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracspont)


plot(frac,nA/m*ones(size(frac)), '--', 'color','k')
plot(frac,nA/m*frac, '--', 'color','k')

hold off

xlim([min((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3))),1])
ylim([-min(10^(0)),10^(0)])
axis square

%% Theoretical result compared to average

N = avNum;

m = N*(N-1)/2;

nA = (2*N-3);
nB = (2*N-3);


fracth = logspace(log10(min((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)))),0);


figure
semilogy(frac(1:numbins)+(1/(2*numbins+2)),vals)
hold on

semilogy(fracth,nA/m*ones(size(fracth)), '--', 'color','k')
semilogy(fracth,nA/m*fracth, '--', 'color','k')

hold off

xlim([min((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3))),1])
ylim([min(10^(-7)),1])
axis square

%%



figure('Position',[550,150, 600 570])
axis square
hold on
t = tiledlayout(2,1,'TileSpacing','compact');
bgAx = axes(t,'XTick',[],'YTick',[],'Box','off');
bgAx.Layout.TileSpan = [2 1];




% Create second plot
ax2 = axes(t);

plot(ax2, frac(1:numbins)+(1/(2*numbins+2)),vals)
yline(ax2,0.1,':');
ax2.XAxis.Visible = 'off';
ax2.Box = 'off';
ylim(ax2,[0.1 1])
ylabel(ax2,'Second Interval')


ax1 = axes(t);
ax1.Layout.Tile = 2;

plot(fracth,nA/m*ones(size(fracth)), '--', 'color','k')
hold on
plot(fracth,nA/m*fracth, '--', 'color','k')
hold off


yline(ax1,0.0005,':');
ax1.Box = 'off';
ylim(ax1,[0 0.0005])
ylabel(ax1, 'First Interval')

% Link the axes

linkaxes([ax1 ax2], 'x')

title(t,'Attenuated Cosine Function')


%% Random Sampling



num = 1000;
trials = (2*num-3);
overlapfrac = zeros(10,trials);
overlapfracresp = zeros(10,trials);
overlapfracspont = zeros(10,trials);
for ii = 1:50

    
    neruon_num_resp = num;
    neruon_num_spont = num;
    

    
    trials = (2*neruon_num_spont-3);
    
    
    thresholds = linspace(0,7.2,trials);
    [J,h] = RandomGSPIsing(num);
    respJ = abs(J);
    pperm = randperm(num);
    [J,h] = RandomGSPIsing(num);
    spontJ = abs(J(pperm,pperm));
    sortResp = sort(respJ(triu(respJ)~=0));
    sortSpont = sort(spontJ(triu(spontJ)~=0));
    
    sortResp = [0,sortResp.'];
    sortSpont = [0,sortSpont.'];
    
    brespJ = respJ ~= 0;
    bspontJ = spontJ ~=0;
    for count = 1:trials
        count 

        
        brespJthres = respJ > sortResp(count);
        bspontJthres = spontJ > sortSpont(count);
        
        
        samecons = brespJthres + bspontJthres > 1;
        overlapfrac(ii,count) = sum(sum(samecons))/(2*(2*neruon_num_spont-3-count+1));

        samecons = brespJthres + bspontJ > 1;
        overlapfracresp(ii,count) = sum(sum(samecons))/(2*(2*neruon_num_spont-3-count+1));

        samecons = brespJ + bspontJthres > 1;
        overlapfracspont(ii,count) = sum(sum(samecons))/(2*(2*neruon_num_spont-3-count+1));
        
    
    end
    
    % figure
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfrac)
    % hold on
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracresp)
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracspont)
    % hold off
    % 
    % xlabel('Fraction of original connections kept')
    % ylabel('Overlap Fraction between Resp and Spont')
    % legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')
    % title(table2array(comparisons(spontindx,1)))

    % saveas(gcf,strcat('Fractional Overlap', table2array(comparisons(spontindx,1)),table2array(comparisons(spontindx,3)),'.svg' ))

    
    
end

figure
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), mean(overlapfrac))
hold on
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), mean(overlapfracresp))
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), mean(overlapfracspont))
hold off



xlabel('Fraction of original connections kept')
ylabel('Overlap Fraction between Resp and Spont')
legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')
title('Sim')

%% Theoretical Value

N = num;

m = N*(N-1)/2;

nA = (2*N-3);
nB = (2*N-3);


frac = linspace(0,1);


figure
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), mean(overlapfrac))
hold on
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), mean(overlapfracresp))
plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), mean(overlapfracspont))


plot(frac,nA/m*ones(size(frac)), '--', 'color','k')
plot(frac,nA/m*frac, '--', 'color','k')

hold off

xlabel('Fraction of original connections kept')
ylabel('Overlap Fraction between Resp and Spont')
legend('Both Thresholded','A Thresholded', 'B Thresholded')
title('Sim')
%%

load("deltaHS.mat")
T = readtable('data_info.csv');

%%
is = [];
js = [];
xs = [];
ys = [];
xs2 = [];
ys2 = [];
differences = [];
errnametimes = nan*zeros(length(names),length(times));
for j = 33:45
    for i = 1:32
    
         if strcmp(char(table2array(T(j,4))), char(table2array(T(i,4)))) 

             bins1= unique(round(logspace(0,log10(sum(~isnan(deltaHsSorteds(:,i)))),1000)));
             bins = flip(deltaHsSorteds(bins1,i));
            
             midval = diff(bins)/2 + bins(1:end-1); 
             mid = diff(bins1)/2 + bins1(1:end-1);

             mousename = char(table2array(T(j,1)));
            time = char(table2array(T(j,4)));
            time = time(end-9:end);
        
            tindx = find(time == times);
            mindx = find(mousename == names);
                       
             cc = '#E6BBAD';
             %figure
             loglog(flip(mid),midval, 'color',cc, 'LineWidth',2)
             hold on
             

             bins1= unique(round(logspace(0,log10(sum(~isnan(deltaHsSorteds(:,j)))),1000)));
             bins = flip(deltaHsSorteds(bins1,j));
            
             midval = diff(bins)/2 + bins(1:end-1); 
             mid = diff(bins1)/2 + bins1(1:end-1);
             cc='#ADD8E6';
             loglog(flip(mid),midval, 'color',cc, 'LineWidth',2)


             pairs = intersect(find(strcmp(mousename,table2array(comparisons(:,1)))),find(strcmp(string(time), table2array(comparisons(:,3)))));


             for iter = 1:2

                 p = pairs(iter);

                 ename = char(table2array(comparisons(p,2)));

                 
                 if ename(1:5) == 'spont'
                     indspt = table2array( comparisons(p,4)) ;
                     ys2 = [1 -  table2array(comparisons(p,5))/table2array(comparisons(p,4)),ys2];

                 else

                     indnat = table2array( comparisons(p,4));
                     xs2 = [1 -  table2array(comparisons(p,5))/table2array(comparisons(p,4)),xs2];
                 end

             end

            xs = [sum(deltaHsSorteds(1:table2array(T(i,6)),i))/indnat,xs];
            ys = [sum(deltaHsSorteds(1:table2array(T(j,6)),j))/indspt,ys];


             bitdiff = sum(deltaHsSorteds(1:table2array(T(i,6)),i))/indnat - sum(deltaHsSorteds(1:table2array(T(j,6)),j))/indspt;
             errnametimes(mindx,tindx) = bitdiff;
             is = [is,i];
            js = [js,j];
            %title(strcat( char(table2array(T(j,4))), "___",num2str(bitdiff)))
            
             
         end
    end
end
%
[deltaHsSorteded, I] = sort(reshape(deltaHsSorteds(~isnan(deltaHsSorteds)),[],1), 'descend');
bins1= unique(round(logspace(0,log10(max(sum(~isnan(deltaHsSorteds)))),500)));
binsr = flip(deltaHsSorteds(bins1,is));
binsb = flip(deltaHsSorteds(bins1,js));
binsr = mean(binsr,2);
binsb = mean(binsb,2);

midval = diff(binsr)/2 + binsr(1:end-1);
mid = diff(bins1)/2 + bins1(1:end-1);

loglog(flip(mid),midval, 'color',[1,0,0], 'LineWidth',2)

midval = diff(binsb)/2 + binsb(1:end-1);
mid = diff(bins1)/2 + bins1(1:end-1);

loglog(flip(mid),midval, 'color',[0,0,1], 'LineWidth',2)

xlabel('Rank')
ylabel('Entropy Drop GSP')
xlim([0,10^7])
axis square
%%

plot(xs,ys,'.')
hold on
plot(xs2,ys2,'o')
plot(linspace(min(0,[], 'all'),max(nametimes,[],'all')),linspace(min(0,[], 'all'),max(nametimes,[],'all')),'--','Color','k')
hold off
%% Fractional Entropy Drop

nametimes = nan*zeros(length(names),length(times),2);

for row = 1:size(comparisons,1)

    ename = char(table2array(comparisons(row,2)));
    spt = 1;
    
    mousename = table2array(comparisons(row,1));
    time = table2array(comparisons(row,3));

    tindx = find(time == times);
    mindx = find(mousename == names);

    if ename(1:5) == 'spont'
        spt = 2;
        strcat(ename, '_',mousename,'_',time,num2str(mindx),'_',num2str(tindx))
    end
    nametimes(mindx,tindx,spt) = 1 -  table2array(comparisons(row,5))/table2array(comparisons(row,4));
    


end

yneg = (-abs(nametimes(:,:,1)-nametimes(:,:,2)) + errnametimes).*(errnametimes>=0);
xneg = (-abs(nametimes(:,:,1)-nametimes(:,:,2)) + errnametimes).*(errnametimes<=0);
ypos = (-abs(nametimes(:,:,1)-nametimes(:,:,2)) + errnametimes).*(errnametimes<=0);
xpos = (-abs(nametimes(:,:,1)-nametimes(:,:,2)) + errnametimes).*(errnametimes>=0);

figure
plot(nametimes(:,:,1), nametimes(:,:,2), '.', 'MarkerSize',20)
hold on
plot(xs,ys,'o')
errorbar(nametimes(:,:,1),nametimes(:,:,2),yneg,ypos,xneg,xpos)
plot(linspace(min(0,[], 'all'),max(nametimes,[],'all')),linspace(min(0,[], 'all'),max(nametimes,[],'all')),'--','Color','k')

hold off

xlabel('Driven Entropy Drop Fraction')
ylabel('Spontaneous Entropy Drop Fraction')
title('Entropy Drop Comparison')
axis square

%%



%% randomly remove edges for overlaping networks

overlapfracav = zeros(10,1000)*nan;
overlapfracrespav = zeros(10,1000)*nan;
overlapfracspontav = zeros(10,1000)*nan;
fracs = zeros(10,1000)*nan;

avNum = 0;
for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    avNum = avNum + neruon_num_resp;
    
    comparisons([respidx,spontindx],:)
    
    trials = (2*neruon_num_spont-3);
    overlapfrac = zeros(1,trials);
    overlapfracresp = zeros(1,trials);
    overlapfracspont = zeros(1,trials);
    
    thresholds = linspace(0,7.2,trials);
    respJ = sparse(abs(full(Js(:,:,respidx))));
    spontJ = sparse(abs(full(Js(:,:,spontindx))));
    sortResp = sort(respJ(triu(respJ)~=0));
    sortSpont = sort(spontJ(triu(spontJ)~=0));
    
    sortResp = [0,sortResp.'];
    sortSpont = [0,sortSpont.'];
    
    brespJ = respJ ~= 0;
    bspontJ = spontJ ~=0;
    randiresp = randperm(2*neruon_num_spont-3);
    randispont = randperm(2*neruon_num_spont-3);
    
    ibrespJ = find(triu(brespJ));
    ibspontJ = find(triu(bspontJ));
    
    for count = 1:trials
        count
        brespJthres = triu(respJ) ~= 0;
        bspontJthres = triu(spontJ) ~= 0;
    
        brespJthres(ibrespJ(randiresp(1:count))) = 0;
        bspontJthres(ibspontJ(randispont(1:count))) = 0;
        
    
        brespJthres = brespJthres + brespJthres.';
        bspontJthres = bspontJthres + bspontJthres.';
    
        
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
    
    overlapfracav(ii, 1:trials) = overlapfrac;
    overlapfracrespav(ii,1:trials) = overlapfracresp;
    overlapfracspontav(ii,1:trials) = overlapfracspont;
    fracs(ii,1:trials) = (2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3));
    
    
    % figure
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfrac)
    % hold on
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracresp)
    % plot((2*neruon_num_spont-3-(1:trials)+1)/((2*neruon_num_spont-3)), overlapfracspont)
    % hold off
    % 
    % xlabel('Fraction of original connections kept')
    % ylabel('Overlap Fraction between Resp and Spont')
    % legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')
    % title(table2array(comparisons(spontindx,1)))
    % ylim([0,1])
    % xlim([0,1])
    
    
end

avNum = avNum/length(row);
% Averaging all experiments

numbins = 500;
frac = linspace(0,1,numbins+1);
vals = zeros(3,numbins);
stds = zeros(3,numbins);
for i = 1:numbins

    bin = (frac(i)<fracs) + (fracs<frac(i+1)) == 2;
    vals(1,i) = mean(overlapfracav(bin));
    vals(2,i) = mean(overlapfracrespav(bin));
    vals(3,i) = mean(overlapfracspontav(bin));

    stds(1,i) = std(overlapfracav(bin));
    stds(2,i) = std(overlapfracrespav(bin));
    stds(3,i) = std(overlapfracspontav(bin));

end

figure
plot(frac(1:numbins)+(1/(2*numbins+2)),vals)
hold on 

patch([frac(1:numbins)+(1/(2*numbins+2)) fliplr(frac(1:numbins)+(1/(2*numbins+2)))], [vals(1,:)+stds(1,:) fliplr(vals(1,:)-stds(1,:))],  [0 0.4470 0.7410], FaceAlpha=0.3, EdgeColor='none')
patch([frac(1:numbins)+(1/(2*numbins+2)) fliplr(frac(1:numbins)+(1/(2*numbins+2)))], [vals(2,:)+stds(2,:) fliplr(vals(2,:)-stds(2,:))],  [0.8500 0.3250 0.0980], FaceAlpha=0.3, EdgeColor='none')
patch([frac(1:numbins)+(1/(2*numbins+2)) fliplr(frac(1:numbins)+(1/(2*numbins+2)))], [vals(3,:)+stds(3,:) fliplr(vals(3,:)-stds(3,:))],  [0.9290 0.6940 0.1250], FaceAlpha=0.3, EdgeColor='none')




%% Histograms

% Shared overlap between two optimal networks
xdata = [];
ydata = [];
xdata = nan*zeros(length(row),28000);
ydata = nan*zeros(length(row),28000);
for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    
    comparisons([respidx,spontindx],:)
    

    respJ = sparse((full(Js(:,:,respidx))));
    spontJ = sparse((full(Js(:,:,spontindx))));

    brespJ = respJ ~= 0;
    bspontJ = spontJ ~=0;

    binsect = brespJ+bspontJ == 2;

    % respJ(full(binsect)) = full(respJ(binsect));
    % spontJ(full(binsect)) = full(spontJ(binsect));

    % xdata = [full(respJ(respJ~=0)).', xdata];
    % ydata = [full(spontJ(spontJ~=0)).', ydata];

    xdata(ii,1:length(full(respJ(triu(binsect)~=0)))) = full(respJ(triu(binsect)~=0)).';
    ydata(ii,1:length(full(spontJ(triu(binsect)~=0)))) = full(spontJ(triu(binsect)~=0)).';

    
    
end
%%
hold on
for j =1:13

    scatter(xdata(j,:),ydata(j,:))
end
axis square


%%

h = histogram2(xdata(1,:),ydata(1,:),'DisplayStyle','tile','ShowEmptyBins','on', 'Normalization','pdf','XBinLimits',[min(min(xdata)),max(max(xdata))],'YBinLimits',[min(min(xdata)),max(max(xdata))]);
colorbar

set(gca,'ColorScale','log')
axis square
title('Shared J_{ij}')
%%
% overlap for optimal network and forced network topology
xdataS = [];
ydataS = [];
xdataR = [];
ydataR = [];
xdataS = nan*zeros(length(row),29000);
ydataS = nan*zeros(length(row),29000);
xdataR = nan*zeros(length(row),29000);
ydataR = nan*zeros(length(row),29000);
for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    
    comparisons([respidx,spontindx],:)
    mname = table2array(comparisons(respidx,1));
    ename = table2array(comparisons(respidx,2));
    time = table2array(comparisons(respidx,3));

    if ename == "natimg28008D"
        ename = "natimg2800_8D";
    end

    if ename == "natimg2800small"
        ename = "natimg2800_small";
    end

    respJ = sparse((full(Js(:,:,respidx))));
    spontJ = sparse((full(Js(:,:,spontindx))));

    filename = strcat(ename, '_', mname, '_', time, '.mat')

    
    ExpData = matfile(filename);
    
    
    %
    Stim = ExpData.stim;
    Response = Stim.resp;
    Spont = Stim.spont;
    Locations = ExpData.med;
    dbinfo = ExpData.db;
    mouse_name = dbinfo.mouse_name;
    
    offneuron = find(mean(Response)==0);
    Response(:,offneuron) = [];
    Locations(offneuron,:) = [];
    Spont(:,offneuron) = [];
    
    [normResponse, mu, sigma ]= zscore(Response,1,1);
    [spontnormResponse, spontmu, spontsigma ]= zscore(Spont,1,1);
    num_nuerons = size(Response,1);
    
    
    % Binarizing Data
    binaryR = (Response - mu)> 2*sigma;
    binaryS = (Spont - spontmu)> 2*spontsigma;
    %imshow(binary)
    
    
    binaryR = double(binaryR);
    
    % Spuedo Data
    binaryR(end+1,:) = ones(1,size(binaryR,2))/2;
    
    
    % Filter Data
    spiking_patternsR = binaryR.';
    num_binsR = size(spiking_patternsR,2);
    num_nueronsR = size(spiking_patternsR,1);
    
    datacorrR = spiking_patternsR*spiking_patternsR.'/num_binsR;
    datameanR = mean(spiking_patternsR.');
    
    datacorr_pseudoR = datacorrR;

    binaryS = double(binaryS);
    
    % Spuedo Data
    binaryS(end+1,:) = ones(1,size(binaryS,2))/2;
    
    
    % Filter Data
    spiking_patternsS = binaryS.';
    num_binsS = size(spiking_patternsS,2);
    num_nueronsS = size(spiking_patternsS,1);
    
    datacorrS = spiking_patternsS*spiking_patternsS.'/num_binsS;
    datameanS = mean(spiking_patternsS.');
    
    datacorr_pseudoS = datacorrS;

    [respJwSTopo, resphwSTopo, respHwSTopo] = GSPFit(datameanR, datacorrR, spontJ);
    [spontJwRTopo, sponthwRTopo, spontHwRTopo] = GSPFit(datameanS, datacorrS, respJ);


    % 
    % figure
    % scatterhist(full(spontJ(spontJ~=0)).',full(respJwSTopo(respJwSTopo~=0)).')
    % axis square
    % 
    % figure
    % scatterhist(full(respJ(respJ~=0)).',full(spontJwRTopo(spontJwRTopo~=0)).')
    % axis square
    
    % xdataS = [full(spontJ(spontJ~=0)).', xdataS];
    % ydataS = [full(respJwSTopo(respJwSTopo~=0)).', ydataS];
    % xdataR = [full(respJ(respJ~=0)).', xdataR];
    % ydataR = [full(spontJwRTopo(spontJwRTopo~=0)).', ydataR];

    xdataS(ii,1:length(full(spontJ(triu(spontJ)~=0)))) = full(spontJ(triu(spontJ)~=0)).';
    ydataS(ii,1:length(full(respJwSTopo(triu(respJwSTopo)~=0)))) = full(respJwSTopo(triu(respJwSTopo)~=0)).';


    xdataR(ii,1:length(full(respJ(triu(respJ)~=0)))) = full(respJ(triu(respJ)~=0)).';
    ydataR(ii,1:length(full(spontJwRTopo(triu(spontJwRTopo)~=0)))) = full(spontJwRTopo(triu(spontJwRTopo)~=0)).';


    
end

%%

figure
scatterhist(full(spontJ(spontJ~=0)).',full(respJwSTopo(respJwSTopo~=0)).')
axis square

figure
scatterhist(full(respJ(respJ~=0)).',full(spontJwRTopo(spontJwRTopo~=0)).')
axis square
%%
clear X Y
X(:, 1) = full(spontJ(spontJ~=0)).';
X(:, 2) = full(respJ(respJ~=0)).';
Y(:, 1) = full(respJwSTopo(respJwSTopo~=0)).';
Y(:, 2) = full(spontJwRTopo(spontJwRTopo~=0)).';

% Combine data into single vectors
X_combined = [X(:, 1); X(:, 2)];
Y_combined = [Y(:, 1); Y(:, 2)];

% Create a grouping variable
group = [ones(size(X, 1), 1); 2 * ones(size(X, 1), 1)]; % Group 1 and Group 2

% Plot using scatterhist
figure;
scatterhist(X_combined, Y_combined, 'Group', group, ...
    'Kernel', 'on', 'Color', 'rb', 'Marker', 'xo');

% Add title and labels
title('Scatter Plot with Histograms for Two Groups');
xlabel('X values');
ylabel('Y values');
axis square

%%

h = histogram2(xdataR,ydataR,'DisplayStyle','tile','ShowEmptyBins','on', 'Normalization','pdf','XBinLimits',[min(min(xdata)),max(max(xdata))],'YBinLimits',[min(min(xdata)),max(max(xdata))]);
colorbar

set(gca,'ColorScale','log')
axis square
title('Shared J_{ij}')

%% TO DO: compare nat im vs spont for random shared topology

xdatarand = [];
ydatarand = [];
xdatarand = nan*zeros(length(row),29000);
ydatarand = nan*zeros(length(row),29000);
for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    
    comparisons([respidx,spontindx],:)
    mname = table2array(comparisons(respidx,1));
    ename = table2array(comparisons(respidx,2));
    time = table2array(comparisons(respidx,3));

    if ename == "natimg28008D"
        ename = "natimg2800_8D";
    end

    if ename == "natimg2800small"
        ename = "natimg2800_small";
    end


    filename = strcat(ename, '_', mname, '_', time, '.mat')

    tic
    ExpData = matfile(filename);
    toc
    
    %
    Stim = ExpData.stim;
    Response = Stim.resp;
    Spont = Stim.spont;
    Locations = ExpData.med;
    dbinfo = ExpData.db;
    mouse_name = dbinfo.mouse_name;
    
    offneuron = find(mean(Response)==0);
    Response(:,offneuron) = [];
    Locations(offneuron,:) = [];
    Spont(:,offneuron) = [];
    
    [normResponse, mu, sigma ]= zscore(Response,1,1);
    [spontnormResponse, spontmu, spontsigma ]= zscore(Spont,1,1);
    num_nuerons = size(Response,1);
    
    
    % Binarizing Data
    binaryR = (Response - mu)> 2*sigma;
    binaryS = (Spont - spontmu)> 2*spontsigma;
    %imshow(binary)
    
    
    binaryR = double(binaryR);
    
    % Spuedo Data
    binaryR(end+1,:) = ones(1,size(binaryR,2))/2;
    
    
    % Filter Data
    spiking_patternsR = binaryR.';
    num_binsR = size(spiking_patternsR,2);
    num_nueronsR = size(spiking_patternsR,1);
    
    datacorrR = spiking_patternsR*spiking_patternsR.'/num_binsR;
    datameanR = mean(spiking_patternsR.');
    
    datacorr_pseudoR = datacorrR;

    binaryS = double(binaryS);
    
    % Spuedo Data
    binaryS(end+1,:) = ones(1,size(binaryS,2))/2;
    
    
    % Filter Data
    spiking_patternsS = binaryS.';
    num_binsS = size(spiking_patternsS,2);
    num_nueronsS = size(spiking_patternsS,1);
    
    datacorrS = spiking_patternsS*spiking_patternsS.'/num_binsS;
    datameanS = mean(spiking_patternsS.');
    
    datacorr_pseudoR = datacorrR;

    [Jrand, hrand] = RandomGSPIsing(num_nueronsR);
    [respPJrand, respPhrand, respPHrand] = GSPFit(datameanR, datacorrR, Jrand);
    [spontJrand, sponthrand, spontHrand] = GSPFit(datameanS, datacorrS, Jrand);


    % xdatarand = [full(respPJrand(respPJrand~=0)).',xdatarand];
    % ydatarand = [full(spontJrand(spontJrand~=0)).',ydatarand];
    xdatarand(ii, 1:length(full(respPJrand(triu(respPJrand)~=0)))) = full(respPJrand(triu(respPJrand)~=0)).';
    ydatarand(ii,1:length(full(spontJrand(triu(spontJrand)~=0)))) = full(spontJrand(triu(spontJrand)~=0)).';

    % figure
    % scatterhist(full(respPJrand(respPJrand~=0)).',full(spontJrand(spontJrand~=0)).')
    % axis square
    

    
end
%%

for j = 1:1
figure
subplot(2,2,1)
h = histogram2(xdatarand(:),ydatarand(:),'DisplayStyle','tile','ShowEmptyBins','on', 'Normalization','probability','XBinLimits',[-2,6],'YBinLimits',[-2,6]);
colormap('gray');
colorbar
h.NumBins = [80 80];
MI1 = MutualInfofromHist(h);
%set(gca,'ColorScale','log')
axis square
title('Shared J_{ij} Rand')

subplot(2,2,4)

h = histogram2(xdataS(:),ydataS(:),'DisplayStyle','tile','ShowEmptyBins','on', 'Normalization','probability','XBinLimits',[-2,6],'YBinLimits',[-2,6]);
colormap('gray');
colorbar
h.NumBins = [80 80];
MI2 = MutualInfofromHist(h);
%set(gca,'ColorScale','log')
axis square
title('Shared J_{ij} Spont')

subplot(2,2,3)

h = histogram2(xdataR(:),ydataR(:),'DisplayStyle','tile','ShowEmptyBins','on', 'Normalization','probability','XBinLimits',[-2,6],'YBinLimits',[-2,6]);
colormap('gray');
colorbar
h.NumBins = [80 80];
MI3 = MutualInfofromHist(h);
%set(gca,'ColorScale','log')
axis square
title('Shared J_{ij} Nat Img')

subplot(2,2,2)

h = histogram2(xdata(:),ydata(:),'DisplayStyle','tile','ShowEmptyBins','on', 'Normalization','probability','XBinLimits',[-2,6],'YBinLimits',[-2,6]);
colormap('gray');
colorbar
h.NumBins = [80 80];
MI4 = MutualInfofromHist(h);
%set(gca,'ColorScale','log')
axis square
title('Shared J_{ij} overlap')

[MI1,MI2,MI3,MI4]
end
%%

figure
x= xdata(:);
y = ydata(:);
X = [ones(length(x),1),x];
%b = X\y
b = [0;1]



subplot(2,2,1)
hold on
scatter(x,y, '.')
plot(x,X*b,'--')
Rsq2 = 1 - sum((y - X*b).^2, 'omitnan')/sum((y - mean(y,'omitnan')).^2,'omitnan')
title('Overlap')
legend('Data',num2str(Rsq2), 'location', 'northwest')
xlim([-15,10])
ylim([-15,10])
hold off

x= xdatarand(:);
y = ydatarand(:);
X = [ones(length(x),1),x];
%b = X\y

subplot(2,2,2)
hold on
scatter(x,y, '.')
plot(x,X*b,'--')
Rsq2 = 1 - sum((y - X*b).^2,'omitnan')/sum((y - mean(y,'omitnan')).^2,'omitnan')
title('Rand')
legend('Data',num2str(Rsq2), 'location', 'northwest')
xlim([-15,10])
ylim([-15,10])
hold off

x= xdataR(:);
y = ydataR(:);
X = [ones(length(x),1),x];
%b = X\y

subplot(2,2,3)
hold on
scatter(x,y, '.')
plot(x,X*b,'--')
Rsq2 = 1 - sum((y - X*b).^2,'omitnan')/sum((y - mean(y,'omitnan')).^2,'omitnan')
title('Response')
legend('Data',num2str(Rsq2), 'location', 'northwest')
xlim([-15,10])
ylim([-15,10])
hold off

x= xdataS(:);
y = ydataS(:);
X = [ones(length(x),1),x];
%b = X\y

subplot(2,2,4)
hold on
scatter(x,y, '.')
plot(x,X*b,'--')
Rsq2 = 1 - sum((y - X*b).^2,'omitnan')/sum((y - mean(y,'omitnan')).^2,'omitnan')
title('Spont')
legend('Data',num2str(Rsq2), 'location', 'northwest')
xlim([-15,10])
ylim([-15,10])
hold off



%%


% Shared overlap between two optimal networks
xdata = [];
ydata = [];
xdata = nan*zeros(length(row),28000);
ydata = nan*zeros(length(row),28000);
for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    

    mname = table2array(comparisons(respidx,1));
    ename = table2array(comparisons(respidx,2));
    time = table2array(comparisons(respidx,3));
    comparisons([respidx,spontindx],:)
    

    respJ = sparse((full(Js(:,:,respidx))));
    spontJ = sparse((full(Js(:,:,spontindx))));

    brespJ = respJ ~= 0;
    bspontJ = spontJ ~=0;

    binsect = brespJ+bspontJ == 2;

    if ename == "natimg28008D"
        ename = "natimg2800_8D";
    end

    if ename == "natimg2800small"
        ename = "natimg2800_small";
    end

    respJ = sparse((full(Js(:,:,respidx))));
    spontJ = sparse((full(Js(:,:,spontindx))));

    filename = strcat(ename, '_', mname, '_', time, '.mat')

    
    ExpData = matfile(filename);
    
    
    %
    Stim = ExpData.stim;
    Response = Stim.resp;
    Spont = Stim.spont;
    Locations = ExpData.med;
    dbinfo = ExpData.db;
    mouse_name = dbinfo.mouse_name;
    
    offneuron = find(mean(Response)==0);
    Response(:,offneuron) = [];
    Locations(offneuron,:) = [];
    Spont(:,offneuron) = [];
    
    [normResponse, mu, sigma ]= zscore(Response,1,1);
    [spontnormResponse, spontmu, spontsigma ]= zscore(Spont,1,1);
    num_nuerons = size(Response,1);
    
    
    % Binarizing Data
    binaryR = (Response - mu)> 2*sigma;
    binaryS = (Spont - spontmu)> 2*spontsigma;
    %imshow(binary)
    
    
    binaryR = double(binaryR);
    
    % Spuedo Data
    binaryR(end+1,:) = ones(1,size(binaryR,2))/2;
    
    
    % Filter Data
    spiking_patternsR = binaryR.';
    num_binsR = size(spiking_patternsR,2);
    num_nueronsR = size(spiking_patternsR,1);
    
    datacorrR = spiking_patternsR*spiking_patternsR.'/num_binsR;
    datameanR = mean(spiking_patternsR.');
    

    binaryS = double(binaryS);
    
    % Spuedo Data
    binaryS(end+1,:) = ones(1,size(binaryS,2))/2;
    
    
    % Filter Data
    spiking_patternsS = binaryS.';
    num_binsS = size(spiking_patternsS,2);
    num_nueronsS = size(spiking_patternsS,1);
    
    datacorrS = spiking_patternsS*spiking_patternsS.'/num_binsS;
    datameanS = mean(spiking_patternsS.');
    


    % respJ(full(binsect)) = full(respJ(binsect));
    % spontJ(full(binsect)) = full(spontJ(binsect));

    % xdata = [full(respJ(respJ~=0)).', xdata];
    % ydata = [full(spontJ(spontJ~=0)).', ydata];

    % xdata(ii,1:length(full(respJ(triu(binsect)~=0)))) = full(respJ(triu(binsect)~=0)).';
    % ydata(ii,1:length(full(spontJ(triu(binsect)~=0)))) = full(spontJ(triu(binsect)~=0)).';


    [JR, hR, H] = GSPFit(datameanR, datacorrR, respJ);

    [JS, hS, H] = GSPFit(datameanS, datacorrS, spontJ);



    disp('[her')
    tic
    [G, D, JeffR, heffR] = decimate_GSP_carefully(respJ, hR, find(sum(binsect)));
    toc
    [G, D, JeffS, heffS] = decimate_GSP_carefully(spontJ, hS, find(sum(binsect)));
    tic

    xdata(ii,1:length(full(JeffR(triu(binsect)~=0)))) = full(JeffR(triu(binsect)~=0)).';
    ydata(ii,1:length(full(JeffS(triu(binsect)~=0)))) = full(JeffS(triu(binsect)~=0)).';


end

%%

hold on
for j =1:13

    scatter(xdata(j,:),ydata(j,:))
end
axis square

%% J squared


xJs = [];
yJs = [];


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

    Jindex = nametimes(mindx,tindx,spt);
    J2 = sparse((full(Js(:,:,Jindex))).^2);
    neruon_num = table2array(comparisons(row,9));

    if  all(ename(end-4:end) == 'ori32')
        nametimes(mindx,tindx,spt) = row;
        onametimes2(mindx,tindx,spt) = sum(sum(J2))/((4*neruon_num-6));

    else 

        nametimes(mindx,tindx,spt) = row;
        nametimes2(mindx,tindx,spt) = sum(sum(J2))/((4*neruon_num-6));
    
    end


end
%%
figure
plot(nametimes2(:,:,1), nametimes2(:,:,2), 'r.', 'MarkerSize',20)
hold on
plot(onametimes2(:,:,1), onametimes2(:,:,2), 'b.', 'MarkerSize',20)

plot(linspace(min(nametimes2,[], 'all'),max(nametimes2,[],'all')),linspace(min(nametimes2,[], 'all'),max(nametimes2,[],'all')),'--','Color','k')

xlabel('Driven J^2')
ylabel('Spontaneous J^2')
title('J^2')
xlim(round([min(nametimes2,[], 'all'),max(nametimes2,[],'all')],1))
ylim(round([min(nametimes2,[], 'all'),max(nametimes2,[],'all')],1))
axis square

