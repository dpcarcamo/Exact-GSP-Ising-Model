function [I] = MutualInfofromHist(hist)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here


    fXY = hist.Values;
    
    logfXY = log(fXY);

    fX = sum(fXY, 1);
    fY = sum(fXY, 2);

    fXfY = fX.*(fY);

    logfXYfXfY = log(fXY./fXfY);

    I = sum(logfXYfXfY.*fXY,'all',"omitnan");

  
end