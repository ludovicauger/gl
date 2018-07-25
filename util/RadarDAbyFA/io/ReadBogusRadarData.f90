      SUBROUTINE ReadBogusRadarData

      use mod_kons, only : jpim 
      use mod_radar, only : idim, imn, imx, jdim, jmn, jmx
      use mod_nml
      use mod_luio, only : nout
      use mod_mpi 

      implicit none

      integer(kind=jpim) :: ierror

!! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
!

      call rdbogusradar(radarnames(myproc),vdate,vtime, &
                        loclist((myproc-1)*2+1:(myproc-1)*2+2),altdlist(myproc),nscans,nbins((myproc-1)*nscans+1:myproc*nscans))

      call flush(nout(myproc))

      ibuf2=0

      ibuf2(1)=1
      ibuf2(2)=imn
      ibuf2(3)=imx
      ibuf2(4)=jmn
      ibuf2(5)=jmx
      ibuf2(6)=idim
      ibuf2(7)=jdim 

! Broadcast the Field Alig. domains and also the radars status 

      call MPI_ALLGATHER(ibuf2(1:9),9,MPI_INTEGER,ibuf3(1:9*nradars),9,MPI_INTEGER,MPI_COMM_WORLD,ierror)

      call CNactiveRadars

      END SUBROUTINE ReadBogusRadarData
