      subroutine CNactiveRadars

      use mod_kons,  only : jpim
      use mod_radar, only : radstatable
      use mod_nml,   only : lradarODB, nradars
      use mod_mpi,   only : nactiveradars, ibuf3, rbuf3
 
      implicit none

      integer(kind=jpim) :: jtsk, irdn

      nactiveradars=0

      do irdn=1,nradars

      jtsk=irdn-1

      if ( ibuf3(jtsk*9+1) == 0 ) cycle

      nactiveradars=nactiveradars+1 

      if ( .not.lradarODB ) cycle

! wmoid
      radstatable(nactiveradars,1)=rbuf3(jtsk*16+1)
! radarlat
      radstatable(nactiveradars,2)=rbuf3(jtsk*16+2)
! radarlon
      radstatable(nactiveradars,3)=rbuf3(jtsk*16+3)
! radaralt
      radstatable(nactiveradars,4)=rbuf3(jtsk*16+4)
! radarbeamw
      radstatable(nactiveradars,5)=rbuf3(jtsk*16+5) 
! cal-Z slope
      radstatable(nactiveradars,6)=rbuf3(jtsk*16+6)      
! cal-Z offset
      radstatable(nactiveradars,7)=rbuf3(jtsk*16+7)
! cal-Dow slope
      radstatable(nactiveradars,8)=rbuf3(jtsk*16+8)
! cal-Dow offset
      radstatable(nactiveradars,9)=rbuf3(jtsk*16+9)
! dBZo
      radstatable(nactiveradars,10)=rbuf3(jtsk*16+10)
! radartime
      radstatable(nactiveradars,11)=rbuf3(jtsk*16+11)
      radstatable(nactiveradars,12)=rbuf3(jtsk*16+12)
      radstatable(nactiveradars,13)=rbuf3(jtsk*16+13)
      radstatable(nactiveradars,14)=rbuf3(jtsk*16+14)
      radstatable(nactiveradars,15)=rbuf3(jtsk*16+15)
      radstatable(nactiveradars,16)=rbuf3(jtsk*16+16)

      enddo

      end subroutine CNactiveRadars
