      SUBROUTINE WriteBogusRadarData

      use mod_nml
      use mod_mpi, only : ibuf2, myproc 
      use mod_luio, only : nout

      implicit none

!! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
!

      if ( ibuf2(1) /= 1 ) then
      write(nout(myproc),*) 'WriteBogusRadarData: radar not active roc=',myproc
      call abort
      endif

      write(nout(myproc),*) 'WriteBogusRadarData: running on ',trim(adjustl(radarnames(myproc))),' lun=',lun4radar(myproc),' nscans=',nscans

      call wrbogusradar(radarnames(myproc),lun4radar(myproc),nscans)

      END SUBROUTINE WriteBogusRadarData
