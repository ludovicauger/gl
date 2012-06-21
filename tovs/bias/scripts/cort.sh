#!/bin/ksh

 for typ in cor dev
 do
   for reg in npole nhmid tropics shmid spole globe
   do
  
     exec 4< ${reg}_bias${typ}cl_07_206.plt
     exec 5< ${reg}_bias${typ}d_07_206.plt  
     exec 6> ${reg}_bias${typ}t_07_206.plt
     
     i=1
     while (( $i < 28))
     do
       read -u4 linecl
       read -u5 lined
       if (( ($i < 4) || ($i > 20) ))
       then
         print -u6 "$lined"
       else
         print -u6 "$linecl"
       fi
       i=$(($i + 1))
     done
  
     exec 4<&-
     exec 5<&-
     exec 6<&-
  
   done
 done
 exit 0
