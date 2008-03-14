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
 INTEGER :: iargc

 ! Local

 INTEGER :: numarg,klun,ierr,     &
            iminlat,iminlon,      &
            imaxlat,imaxlon,      &
            ioption,i

 REAL :: minlat,minlon,maxlat,maxlon

 LOGICAL :: lget_nlev = .FALSE.

 CHARACTER(LEN=100) :: file = ' '
 CHARACTER(LEN=002) :: flag = ' '

 !------------------------------------------------------------

 lgribprint   = .false.
 input_format = 'GRIB'

 ioption = 0

 numarg = iargc()
 CALL getarg(1,file)

 ! Set read_flags

 DO i=2,numarg

    CALL getarg(i,flag)

    SELECT CASE(flag)
       CASE('-1')
         ioption = 1 
       CASE('-f')
          input_format = 'FA'
       CASE('-l')
          input_format = 'LFI'
    END SELECT

 ENDDO

 ! Open GRIB/FA/lfi file
 CALL aopen(klun,file)
 
 SELECT CASE(ioption)
 
 CASE(0)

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
 
 CASE(1)

    WRITE(6,'(I3.3)')glist%geo%nlev

 END SELECT

END 
