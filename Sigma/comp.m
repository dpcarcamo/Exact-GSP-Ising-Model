%Ents(1)
%Ents(end)

currentPath = pwd;
folders = split(currentPath, '\');
% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))
%%

(Ents(1)-Ents(end))/Ents(1)

%%

J3 = sparse(JGSP);
%%

sum((J21~=0) + (J19~=0)==2,"all")/sum(J1~=0,'all')

%%

[overlapfrac,overlapfracresp,overlapfracspont, fracs] = overlap(J2,J21);

%%
 plot(fracs,overlapfrac)
 hold on
 plot(fracs,overlapfracresp)
 plot(fracs,overlapfracspont)