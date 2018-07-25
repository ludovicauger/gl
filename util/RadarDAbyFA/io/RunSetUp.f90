      SUBROUTINE RunSetUp(cmode)

      use mod_luio, only : nout
      use mod_nml

      use mod_mpi 

      use mod_kons
      use mod_obs, only : InitializeObsArrays
      use mod_domain, only : mgeom, fctime

      implicit none

      character(len=3), intent(in) :: cmode
      
      character(len=60) :: nmlfile
      integer(kind=jpim) :: i, j, ierror
!
! executables

      call InitializeNamelist(cmode)

      ibufsu=-999
      lbufsu=.FALSE.
      cbufsu=' '
      rbufsu=-999.0
       
      IF ( myproc == 1 ) THEN 

      SELECT CASE (cmode)
    
      CASE('VER','FAL')
            
      nmlfile='RadarDAbyFAnml.dat'
      open(10,file=trim(adjustl(nmlfile)),err=100)
      read(10,nml=RadarDAbyFAnml,err=102)
      close(10)
      write(nout(myproc),nml=RadarDAbyFAnml)

      call readFG(cmode)

      CASE('TST')

      nmlfile='testnml.dat'
      open(10,file=trim(adjustl(nmlfile)),err=100)
      read(10,nml=testnml,err=102)
      close(10)
      write(nout(myproc),nml=testnml)

      CASE ('BOG')

! in this mode no need to read namelist
      call readFG(cmode)

      CASE ('POB')
      
      nmlfile='POBnml.dat'
      open(10,file=trim(adjustl(nmlfile)),err=100)
      read(10,nml=POBnml,err=102)
      close(10)
      write(nout(myproc),nml=POBnml)

      call readFG(cmode)

      CASE DEFAULT

      print*,'RunSetUp: mode not supported'
      stop

      END SELECT

      if ( nradars > mxnradars .or. nradars > nproc ) then
      print*,'WARNING: RunSetUp: nradars > mxnradars .or. nradars > nproc nrads,mxnrads=',nradars,mxnradars,' nproc=',nproc
      call abort
      endif

      call su2buff(cmode)

      if ( cmode == 'BOG' ) then
      write(nout(myproc),nml=RadarDAbyFAnml) 
      endif

      ENDIF

! Let all know the run setup

      call MPI_BCAST(ibufsu,size(ibufsu),MPI_INTEGER,0,MPI_COMM_WORLD,ierror)

      call MPI_BCAST(lbufsu,size(lbufsu),MPI_LOGICAL,0,MPI_COMM_WORLD,ierror)

      call MPI_BCAST(cbufsu,size(cbufsu),MPI_CHARACTER,0,MPI_COMM_WORLD,ierror)

      call MPI_BCAST(rbufsu,size(rbufsu),MPI_REAL8,0,MPI_COMM_WORLD,ierror)

!

      IF ( myproc /= 1 ) THEN 
 
      call buff2su(cmode) 

      write(nout(myproc),'(A8)') 'RunSetUp: MODE='//cmode(1:3)

      SELECT CASE (cmode)

      CASE ('VER','FAL')

      write(nout(myproc),nml=RadarDAbyFAnml)

      CASE ('TST')

      write(nout(myproc),nml=testnml)

      CASE ('BOG')

      write(nout(myproc),nml=RadarDAbyFAnml) 

      write(nout(myproc),*) 'RunSetUp: '//trim(adjustl(radarnames(myproc))),loclist((myproc-1)*2+1),&
                                                loclist((myproc-1)*2+2),altdlist(myproc) 

      CASE ('POB')

      write(nout(myproc),nml=POBnml)

      END SELECT

      call print_geoinfo(mgeom)

      write(nout(myproc),*) 'RunSetUp: FG for ',(fctime(i),i=1,5)

      ENDIF 

      call DefineKons(nout(myproc))

      call flush(nout(myproc))

      if ( lradarODB ) call InitializeObsArrays

      return

100   print*,'RunSetUp: error open namelist file' 
      call abort
102   print*,'RunSetUp: error read namelist'
      call abort

      END SUBROUTINE RunSetUp
