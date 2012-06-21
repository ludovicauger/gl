function d1=print_dist(lat1,lon1,lat2,lon2,text);
d1=distance([lat1,lon1],[lat2,lon2],almanac('earth','ellipsoid','kilometers'));
flagseemsok='   ';
if (d1>50. || d1<0. || isnan(d1))
	flagseemsok='NO ';
end
flag1bdata='   ';
if (lat1 <-90. || lat1 >90. || isnan(lat1) || lon1 <-360. || lon1 >360. || isnan(lon1))
	flag1bdata='NO ';
end
flag2bdata='   ';
if (lat2 <-90. || lat2 >90. || isnan(lat1) || lon2 <-360. || lon2 >360. || isnan(lon1))
	flag2bdata='NO ';
end
fprintf('%s %5.0f km    %s      %s    %s\n',text,d1,flagseemsok,flag1bdata,flag2bdata);
end

