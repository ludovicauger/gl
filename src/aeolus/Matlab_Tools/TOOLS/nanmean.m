function mea=nanmean(tab);
if (numel(tab) == length(tab))
where1=find(~isnan(tab));
if (length(where1) >= 1)
tab2=tab(where1);
mea=mean(tab2);
else
mea=NaN;
end
else
for i=1:size(tab,2)
	where1=find(~isnan(tab(:,i)));
	if (length(where1) >= 1)
	tab2=tab(where1,i);
	mea(i)=mean(tab2);
	else
	mea(i)=NaN;
	end
end
end
