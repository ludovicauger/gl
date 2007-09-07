PROGRAM get_max_ext
 
 !
 ! Extract max/min lat/lon for a domain
 ! 
 ! Usage :
 !
 ! get_max_ext GRIB/FA/lfi [-f/-l]
 ! 
 ! Use -f for FA files and -l for lfi files
 ! 
 ! Ulf Andrae, SMHI, 2007
 !

 USE types
 USE fa_and_grib
 USE griblist
 USE namelist_control
 USE interpol

 IMPLICIT NONE

 ! External
 EXTERNAL getarg
 INTEGER, EXTERNAL :: iargc

 ! Local

 INTEGER :: numarg,klun,ierr,     &
            iminlat,iminlon,imaxlat,imaxlon

 REAL :: minlat,minlon,maxlat,maxlon


 CHARACTER(LEN=100) :: file = ' '
 CHARACTER(LEN=002) :: flag = ' '

 !------------------------------------------------------------

 lgribprint = .false.

 numarg = iargc()
 CALL getarg(1,file)
 IF ( numarg == 2 ) CALL getarg(numarg,flag)

 ! Set fa error messages to english
#ifdef ALADIN
 CALL lfifra(.FALSE.)
#endif

 ! Set read_flags

 SELECT CASE(flag)
    CASE('-f')
       lread_grib = .FALSE.
       lread_fa   = .TRUE.
       lread_lfi  = .FALSE.
    CASE('-l')
       lread_grib = .FALSE.
       lread_fa   = .FALSE.
       lread_lfi  = .TRUE.
    CASE DEFAULT
       lread_grib = .TRUE.
       lread_fa   = .FALSE.
       lread_lfi  = .FALSE.
 END SELECT

 ! Open GRIB/FA/lfi file
 CALL aopen(klun,file)
 
 ! Setup interpolation to get lat/lon field
 CALL setup_interpol(glist%geo,glist%geo)

 iminlat = FLOOR(MINVAL(lat))   - 1
 iminlon = FLOOR(MINVAL(lon))   - 1
 imaxlat = CEILING(MAXVAL(lat)) + 1
 imaxlon = CEILING(MAXVAL(lon)) + 1

 iminlat = MAX(iminlat,-90)
 iminlon = MAX(iminlon,-180)
 imaxlat = MIN(imaxlat,  90)
 imaxlon = MIN(imaxlon, 180)

 WRITE(6,'(I4.3)')iminlat
 WRITE(6,'(I4.3)')iminlon
 WRITE(6,'(I4.3)')imaxlat
 WRITE(6,'(I4.3)')imaxlon

 CALL clear_interpol

END 
