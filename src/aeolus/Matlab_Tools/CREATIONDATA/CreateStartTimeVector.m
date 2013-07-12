function startTimeVector = CreateStartTimeVector(startTime, durSeg)


% nbSegment = length(durSeg)+1;
% durSeg = [0 durSeg];
% start = ConvertTime(startTime);
% Start = ones(1,nbSegment)*start;
% startSeg = Start+cumsum(durSeg/24/60/60);
% 
% for kseg = 1: nbSegment,
%     startTimeVector{kseg} = ConvertTime(startSeg(kseg));
% end

nbSegment = length(durSeg);
start = ConvertTime(startTime);
Start = ones(1,nbSegment)*start;

startSeg = Start+cumsum(durSeg/24/60/60);
startTimeVector{1} = startTime;
for kseg = 2: nbSegment+1,
    startTimeVector{kseg} = ConvertTime(startSeg(kseg-1));
end
