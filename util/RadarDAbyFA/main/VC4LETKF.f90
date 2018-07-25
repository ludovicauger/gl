      PROGRAM VC4LETKF

      use mod_kons 
      use mod_radar
      use mod_nml
      use mod_luio 
      use mod_mpi

      use odb_module

      implicit none

      integer(kind=jpim) :: rc, ierror 
      character(len=7)   :: fname='fileXXX' 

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

      if ( nproc > mxnrproc ) then
      print*,' nproc > mxnrproc'
      call abort
      endif

! Do the run setup and read the fg

      call DefineLuIO('POB')

      write(fname(5:7),'(I3.3)') myproc
      open(nout(myproc),file=fname(1:7),status='new',err=100)

      call RunSetUp('POB')     

!      if ( myproc == 1 ) call ReadPseudoOB

      if ( myproc == 1 ) call ReadLETKFUA

! Balance the increments

      call RunSPSetUp

      call DistributeSPFields

      call BalanceFields

! Gather the fields and put them back on disk

      call GatherSPFields

      call flush(nout(myproc))
      close(nout(myproc))

      rc = ODB_end()

      stop

100   print*,'OPEN error proc=',myproc,' nout=',nout(myproc)
      rc = ODB_end()
      stop

      END PROGRAM VC4LETKF
