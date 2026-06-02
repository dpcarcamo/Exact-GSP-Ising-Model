load("DistancesGSP.mat")
%%
nnn = [];
for i = 1:45

    J = Distancess(:,:,i);

    nnn = [nnn, full(sum(sum(J ~=0) ~=0))];

end

%%
[~, inds, ~] = unique(nnn);

Ds = [];
topos = [];
for i = sort(inds).'
    i
    Dd = full(Distancess(1:nnn(i),1:nnn(i),i));

    Ds = [Ds, Dd(triu(Dd~=0)).'];


    metric = distances(graph(Dd ~= 0));
    topos = [topos, metric(triu(metric~=0)).'];

end

%%

figure
histogram(topos)
axis square

figure
histogram(Ds)
axis square


