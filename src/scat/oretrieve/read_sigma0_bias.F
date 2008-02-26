      subroutine read_sigma0_bias(ifile)

      USE OINVERT
      implicit none
      integer      :: ifile,iant,jant
      character*10 :: csat

      read(ifile,'(A10)')csat
      write(*,'(2A)')'READ SIGMA0 BIAS FILE FOR: ',csat
      do iant=1,nbeam
         read(ifile,'(I1)')jant
         read(ifile,'(10F7.3)')db(iant,1:nwvcr)
         write(*,'(I1)')jant
         write(*,'(10F7.3)')db(iant,1:nwvcr)
      enddo

      LS0BIAS=.TRUE.

      end
      
