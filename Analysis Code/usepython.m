clear
clc

pyenv("Version",'C:\Users\dpcar\anaconda3\envs\matpy\python.exe')

fid=py.open('firingrate.p','rb');
data=py.pickle.load(fid);
data=double(data);

figure
imagesc(data)



currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Stringer Data\Data'))
ExpData = matfile('natimg2800_M170717_MP033_2017-08-20.mat');

% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))


%%

Response = data.';

offneuron = find(mean(Response)==0);
Response(:,offneuron) = [];


[normResponse, mu, sigma ]= zscore(Response,1,1);

num_nuerons = size(Response,2);
%% View a random time series

randNueron = randi(num_nuerons);

plot(Response(:,randNueron))
hold on
plot((sigma(randNueron) + mu(randNueron)).*ones(size(Response,1),1),'--', 'LineWidth',2)
title('Raw Resonse Time Series')
xlabel('Time')
ylabel('Response')
hold off

%% Binarizing Data
binary = (Response- mu)> sigma;
imagesc(binary.')

spiking_patterns = binary.';
num_bins = size(spiking_patterns,2);
num_nuerons = size(spiking_patterns,1);

datacorr = spiking_patterns*spiking_patterns.'/num_bins;
datamean = mean(spiking_patterns.');
datacorr_pseudo = datacorr + ones(num_nuerons)/(num_bins +1);

%%
[h,J, H] = find_GSP_update(datamean,datacorr_pseudo);
imagesc(full(J))
colorbar


%%
fid=py.open('connections.p','rb');
connections=py.pickle.load(fid);
connections=double(connections);

adj = zeros(length(connections));
for i = 1:length(connections)
    adj(i,1+mod(i,length(connections))) = connections(i);
end
adj = adj + adj.';
imagesc(adj)

