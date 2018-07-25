      PROGRAM RadarDAbyFA

      use mod_kons 
      use mod_radar
      use mod_nml
      use mod_luio 
      use mod_mpi
      use odb_module

      implicit none

      integer(kind=jpim) :: rc, ierror 

!! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
! DR_HOOK_NOT_MPI=1
!      call c_drhook_not_mpi()

      rc = ODB_init(nproc=nproc,myproc=myproc)

! MPI intialized by ODB
!      call MPI_INIT(ierror)

! MPI parameters from MPI
      call MPI_COMM_SIZE(MPI_COMM_WORLD, ntasks, ierror)
      call MPI_COMM_RANK(MPI_COMM_WORLD, mytask, ierror)

      if ( ntasks /= nproc .or. myproc /= mytask + 1 ) then 
      print*, 'ntasks /= nproc .or. myproc /= mytask + 1'
      print*, 'ntasks= ',ntasks,' nproc=',nproc
      print*, 'mytask= ',mytask,' myproc=',myproc
      call abort
      endif 

      if ( nproc > mxnradars ) then
      print*,' nproc > mxnradars'
      call abort
      endif

! Do the run setup and read the fg

      call DefineLuIO('FAL')

      call RunSetUp('FAL')     

! Read in the radar data 

      call ReadRadarData

! How many radars are available for further processing ?

      if ( nactiveradars == 0 ) then
      print*,'WARNING: No active radars left after Read-In. date=',vdate,' time=',vtime,' proc=',myproc 
      rc = ODB_end()
      stop
      endif

! Distribute the fields

      call DistributeFields

! Align the fields

      call FieldAlignment

! How many radars have been successfully processed ?

      if ( nactiveradars == 0 ) then
      print*,'WARNING: No active radars left after FieldAlignment Processing. date=',vdate,' time=',vtime,' proc=',myproc
      rc = ODB_end()
      stop
      endif

! Gather the fields and put them back on disk 

      call GatherFields

! Create the ODBs with radar obs and pseudo-AMDR obs

      IF ( .not. lradarODB ) THEN
      rc = ODB_end()
      stop
      ELSE
      call Obs2ODB
      rc = ODB_end()
      stop
      ENDIF

      stop

      END PROGRAM RadarDAbyFA
