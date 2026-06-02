% Script to moniter the average mutual information as population of neurons
% grow
clear
clc

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

listing = dir(strcat(newPath{1} , '\Stringer Data\Data'));
addpath(strcat(newPath{1} , '\Stringer Data\Data'))

% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))
%%
Data = zeros(32, 14000, 27)*nan;
Data2 = zeros(32, 14000, 27)*nan;
inds = zeros(32, 14000, 27)*nan;
avzs = zeros(32,27);
sizes = zeros(32,27);
for namenum = 18% 3:34

    filename = listing(namenum).name
    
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
    binary = (Response - mu)> 2*sigma;
    %imshow(binary)
    
    
    % Spuedo Data
    binary(end+1,:) = ones(1,size(binary,2))/2;
    
    
    % Filter Data
    spiking_patterns = binary.';
    num_bins = size(spiking_patterns,2);
    num_nuerons = size(spiking_patterns,1);
    
    datacorr = spiking_patterns*spiking_patterns.'/num_bins;
    datamean = mean(spiking_patterns.');
    
    datacorr_pseudo = datacorr;
    
        
    
    % Distance
    
    distanceSMetric = squareform(pdist(Locations));
    distanceMetric = distanceSMetric(5006,:);
    
    %
    
    
    [sortDistances, I] = sort(distanceMetric);
    
    
    %
    randtrial = 50;
      
      
    
    count = 1;
    keep = 1:num_nuerons;
    clusters = unique([round(logspace(log10(2),log10(num_nuerons/10), 25))  , round(logspace(log10(num_nuerons/10),log10(num_nuerons), 4))]);
    sizes(namenum-2,:) = clusters;
    for j = clusters
        i = count;

        avglayernum = 0;
        randtrial = min(50,j^(j-2));
        centerspins = [];
        spins = keep;    
        keep = [];
        tic
        for k = 1:round(num_nuerons/j)
            
            
            spinidx = randi(length(spins));
            randspin = spins(spinidx);
            spins(spinidx) = [];
            centerspins = [centerspins, randspin];
            keep = [keep, randspin];
            

            distanceMetric = distanceSMetric(randspin,:);
            [sortDistances, I] = sort(distanceMetric);
            region   = (distanceMetric <=  sortDistances(j));

            reduceddatamean = datamean(region);
            reduceddatacorr = datacorr_pseudo(region, region);
            reducedLocation = Locations(region,:);
            
            
            avglayernum = avglayernum + length(unique(reducedLocation(:,3)));
            
            Hind = sum(Entropy(reduceddatamean));
            
            MI = MI2(reduceddatamean, reduceddatacorr);

            
            [hGSP, JGSP, HGSP, NewEnt2] = find_GSP_update(reduceddatamean, reduceddatacorr);
            
            
            Data(namenum-2, k,count) = sum(MI, 'all')/(j*(j-1));
            Data2(namenum-2, k,count) = sum(MI(JGSP~=0), 'all')/sum(JGSP~=0, 'all');
            inds(namenum-2, k,count) = Hind;
            
        end
        toc
        avzs(namenum-2, count) = avglayernum/k;
        count = count + 1
        j
    end
    
    %save(strcat(filename(1:end-4), '_fitted'))
end


%%
figure
loglog(sizes.',reshape(mean(Data, 2,'omitnan'),size(sizes)).','.-', MarkerSize=10)
hold on
loglog(sizes.',reshape(mean(Data2, 2,'omitnan'),size(sizes)).','.-', MarkerSize=10)
xlabel('Size of Population (N)')
ylabel('Average Mutual Information (Nats)')
legend('All MI', '','','','MI in GSP')

%%

semilogx(sizes.',avzs.','.-')


%% Theoretical Result of average mi time (N-1) over aver ind


figure
loglog(sizes.',(sizes.'-1).*reshape(mean(Data, 2,'omitnan'),size(sizes)).' ./(reshape(mean(inds, 2,'omitnan'),size(sizes)).'),'.-', MarkerSize=10)
hold on
loglog(sizes.',(sizes.'-1).*reshape(mean(Data2, 2,'omitnan'),size(sizes)).' ./(reshape(mean(inds, 2,'omitnan'),size(sizes)).'),'.-', MarkerSize=10)

xlabel('Size of Population (N)')
ylabel('(N-1) Average Mutual Information/ Average Independent Entropy')
legend('All MI', '','','','MI in GSP')

%% Theoretical Result of average mi time over aver ind


figure
loglog(sizes.',reshape(mean(Data, 2,'omitnan'),size(sizes)).' ./(reshape(mean(inds, 2,'omitnan'),size(sizes)).'),'.-', MarkerSize=10)

xlabel('Size of Population (N)')
ylabel(' Average Mutual Information/ Average Independent Entropy')
