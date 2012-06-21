      subroutine d2md(kyear,kdays,kmonth,kday)
c
      dimension imonth(12)
      save imonth
      data imonth/31,28,31,30,31,30,31,31,30,31,30,31/
c
c!!!! will not work in 2100
      if (mod(kyear,4).eq.0) then
         imonth(2)=29
      else
         imonth(2)=28
      endif

      kday=max(0,kdays)
      kmonth=1

c     DO WHILE
  100 if (kday .gt. imonth(kmonth)) then
        if (kmonth.lt.12) then
          kday=kday-imonth(kmonth)
          kmonth=kmonth+1
          go to 100
        else ! values returned if kdays is out of range
          kday=0
          kmonth=1
        endif
      endif

      return
      end
