#ifdef NOTYETFIXED
PROGRAM dumpfld
 
 !
 ! Print out one single field on stdout
 ! 
 ! Ulf Andrae, SMHI, 2006
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE griblist

 IMPLICIT NONE

 ! External
 INTEGER(KIND=jpim) :: iargc

 ! Local

 INTEGER(KIND=jpim) :: numarg,klun,ierr

 CHARACTER(LEN=100) :: file = ' '
 CHARACTER(LEN=100) :: cpar = ' '
 CHARACTER(LEN=100) :: ctyp = ' '
 CHARACTER(LEN=100) :: clev = ' '

 TYPE(geometry) :: geo
 TYPE(gribkey ) :: key

 REAL(KIND=jprb), ALLOCATABLE :: fld(:,:)
 !------------------------------------------------------------

 lgribprint = .false.

 numarg = iargc()

 IF ( numarg /= 4 ) THEN
    WRITE(6,*)'I expect file par typ lev, nothing less nothing more'
    STOP
 ENDIF

 CALL getarg(1,file)
 CALL getarg(2,cpar)
 CALL getarg(3,ctyp)
 CALL getarg(4,clev)

 CALL gropen(klun,file)

 geo = glist%geo
 key = glist%key(2)

 READ(cpar,'(I3)')key%ppp
 READ(ctyp,'(I3)')key%ttt
 READ(clev,'(I3)')key%lll

 ALLOCATE(fld(glist%geo%nlon,glist%geo%nlat))
 CALL gread(klun,glist%geo%nlon,glist%geo%nlat,key,fld)
 CALL pbclose(klun,ierr)
 
 WRITE(6,*)glist%geo%nlon,      &
           glist%geo%nlat

 WRITE(6,*)fld

 DEALLOCATE(fld)

END 
#endif
