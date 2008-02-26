function [nbDSR,Nmax] = ReadSPH(SPH)

SPH1=SPH(1:1658);
DSD=SPH(1659:end);

Nmax = str2num(SPH1(345+[1:10])');

% Read number of DSR
nbDSD=12;

for k = 1:nbDSD-1,
    DSD_DS(:,k)=DSD([288*(k-1)+1:288*(k-1)+288]);
    nbDSR(k)=str2num(DSD_DS(198+[1:11],k)');
end

