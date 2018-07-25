      SUBROUTINE ReadRadarData

      use mod_kons, only : jpim, missing
      use mod_radar, only : idim, imn, imx, jdim, jmn, jmx, radaralt, radarbeamw, radarlat, radarlon, wmoid, radaractive
      use mod_radar, only : radslopZ, radoffsZ, radslopD, radoffsD, radarsensib, radartime
      use mod_nml
      use mod_luio, only : nout
      use mod_mpi 

      implicit none

      integer(kind=jpim) :: i, j, ierror 

!! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
!

      IF ( myproc <= nradars ) THEN

      call rdradar(radarnames(myproc),lun4radar(myproc),nscans,nbins((myproc-1)*nscans+1:myproc*nscans))
      call flush(nout(myproc))

      ibuf2=0

! is this radar active ? (enough data, no problems with the quality,....)

      ibuf2(1)=1

      if ( ( sum(radaractive(1:nscans,1)) /= nscans .AND. sum(radaractive(1:nscans,2)) /= nscans ) .OR. &
         ( .NOT.lhydro                              .AND. sum(radaractive(1:nscans,2)) /= nscans ) ) ibuf2(1)=0

      if ( lnmltest ) ibuf2(1)=1

      ibuf2(2)=imn
      ibuf2(3)=imx
      ibuf2(4)=jmn
      ibuf2(5)=jmx
      ibuf2(6)=idim
      ibuf2(7)=jdim 

! necessary for the ODB stattable

      rbuf2(1)=wmoid
      rbuf2(2)=radarlat
      rbuf2(3)=radarlon
      rbuf2(4)=radaralt
      rbuf2(5)=radarbeamw
      rbuf2(6)=missing
      rbuf2(7)=missing
      rbuf2(8)=missing
      rbuf2(9)=missing
      rbuf2(10)=radarsensib 
      rbuf2(11)=radartime(1)
      rbuf2(12)=radartime(2)
      rbuf2(13)=radartime(3)
      rbuf2(14)=radartime(4)
      rbuf2(15)=radartime(5)
      rbuf2(16)=radartime(6)

      ELSE

      ibuf2=0
      rbuf2=missing

      ENDIF

! Broadcast the Field Alig. domains and also the radars status 

      call MPI_ALLGATHER(rbuf2(1:16),16,MPI_REAL8,rbuf3(1:16*nproc),16,MPI_REAL8,MPI_COMM_WORLD,ierror)

      call MPI_ALLGATHER(ibuf2(1:9),9,MPI_INTEGER,ibuf3(1:9*nproc),9,MPI_INTEGER,MPI_COMM_WORLD,ierror)

      call CNactiveRadars

      END SUBROUTINE ReadRadarData
