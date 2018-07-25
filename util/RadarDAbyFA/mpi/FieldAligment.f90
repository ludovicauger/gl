      subroutine FieldAlignment

      use mod_kons, only : jpim
      use mod_nml,  only : lnmltest, nmlrdobs, nmlamdrobs, lupsclFA, nradars
      use mod_luio, only : nout    
      use mod_obs,  only : nRADARobs, nAMDRobs
      use mod_mpi
      
      implicit none

      integer(kind=jpim) :: iret, ierror

      IF ( ibuf2(1) == 1 ) THEN

      iret=0
      if ( .not.lnmltest ) call FAbyRadar(iret)

      select case (iret)
      case (-1)
      ibuf2(1)=0
      case (0)
      	if ( lnmltest ) then
      	ibuf2(8)=nmlrdobs
      	if ( lupsclFA ) ibuf2(9)=nmlamdrobs
      	else
      	ibuf2(8)=nRADARobs
      	if ( lupsclFA ) ibuf2(9)=nAMDRobs
      	endif
      end select

      ENDIF

! Update

      call MPI_ALLGATHER(ibuf2(1:9),9,MPI_INTEGER,ibuf3(1:9*nproc),9,MPI_INTEGER,MPI_COMM_WORLD,ierror)

! number of active radars

      call CNactiveRadars

      END subroutine FieldAlignment
