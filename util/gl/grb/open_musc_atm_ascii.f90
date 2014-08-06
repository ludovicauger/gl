SUBROUTINE open_musc_atm_ascii (lunit,file)

 USE glkind, ONLY: jpim,jprb
 USE sections
 USE griblist
 USE namelist_control, ONLY : imisval,rmisval,nobits_default, &
                              qgropen,maxkey,time_unit
               
 !
 ! Open file and fill table of content
 ! 
 ! Ulf Andrae, SMHI, 2014
 !

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),INTENT(IN) :: lunit
 CHARACTER(LEN=*), INTENT(IN ) :: file

 ! Local
 INTEGER(KIND=jpim) :: i,ierr,ival
 REAL(KIND=jprb) :: rval
 
 CHARACTER(LEN=16) :: cid

 INTEGER :: n

 ! -----------------------------------------------------------------

 ! Open gribfile
 glist%file = file
 OPEN(UNIT=lunit,FILE=glist%file,IOSTAT=ierr)
     
 IF (lgribprint ) WRITE(6,'(2A)')'Open:', TRIM(file)

 ! Allocate space for grib header information
 CALL allocate_gribhead(glist,maxkey)

 ! Init counters

 glist%geo%nlev = 0
 glist%nkey = 0
 n = 0

 DECODE : DO

   READ(lunit,'(1XA16)',IOSTAT=ierr)cid

   IF ( ierr /= 0 ) EXIT DECODE

   SELECT CASE(TRIM(cid))

   CASE('YY')
     READ(lunit,*)ival
     glist%key(:)%yy = ival
   CASE('MM')
     READ(lunit,*)ival
     glist%key(:)%mm = ival
   CASE('DD')
     READ(lunit,*)ival
     glist%key(:)%dd = ival
   CASE('HH')
     READ(lunit,*)ival
     glist%key(:)%hh = ival
     glist%key(:)%mn = 0

   CASE('FF')
     READ(lunit,*)ival
     glist%key(:)%ff = ival

   CASE('PROJECTION')
     READ(lunit,*)glist%geo%projection
   CASE('LON')
     READ(lunit,*)glist%geo%west
     glist%geo%lonc     = glist%geo%west
     glist%geo%east     = glist%geo%west
     glist%geo%projlon  = glist%geo%west
   CASE('LAT')
     READ(lunit,*)glist%geo%south
     glist%geo%latc     = glist%geo%south
     glist%geo%north    = glist%geo%south
     glist%geo%projlat  = glist%geo%south
     glist%geo%projlat2 = glist%geo%south
   CASE('DLAT')
     READ(lunit,*)glist%geo%dlat
   CASE('DLON')
     READ(lunit,*)glist%geo%dlon
   CASE('NLAT')
     READ(lunit,*)glist%geo%nlat
   CASE('NLON')
     READ(lunit,*)glist%geo%nlon
   CASE('NLEV')
     READ(lunit,*)glist%geo%nlev
   CASE('AHALF')
     ALLOCATE(glist%ahalf(glist%geo%nlev + 1 ))
     DO i=1,glist%geo%nlev+1
       READ(lunit,*)glist%ahalf(i)
     ENDDO
   CASE('BHALF')
     ALLOCATE(glist%bhalf(glist%geo%nlev + 1 ))
     DO i=1,glist%geo%nlev+1
       READ(lunit,*)glist%bhalf(i)
     ENDDO
   CASE DEFAULT
     n = n + 1

     IF ( n > maxkey ) CALL abort

     glist%key(n)%name = TRIM(cid)
     READ(lunit,*)glist%key(n)%fmen,glist%key(n)%nnn

   END SELECT
 
 ENDDO DECODE

 glist%nkey = n

 RETURN

END SUBROUTINE open_musc_atm_ascii
