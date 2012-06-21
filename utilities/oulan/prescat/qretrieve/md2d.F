C
C     ------------------------------------------------------------------
C
      subroutine md2d (kyear,kmonth,kday,kdays)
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

      kdays=0 ! value returned if kmonth or kday is out of range
c
      if (kmonth .gt. 0 .and. kmonth .le. 12) then
        if (kday .gt. 0 .and. kday .le. imonth(kmonth)) then
          kdays=kday
          do i=1,kmonth-1
            kdays = kdays + imonth(i)
          enddo
        endif
      endif

      return
      end
