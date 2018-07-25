SUBROUTINE open_musc_atm_ascii (lunit,file)

 USE glkind, ONLY: jpim,jprb
 USE griblist
 USE namelist_control, ONLY : imisval,rmisval,nobits_default, &
                              maxkey,time_unit
 USE lfi_header
               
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
 INTEGER(KIND=jpim) :: i,j,n,ierr,ival,nconf
 
 CHARACTER(LEN=02) :: cc
 CHARACTER(LEN=16) :: cid
 CHARACTER(LEN=40) :: cdesc,cname

 TYPE(lfi_conf_type) :: conf

 ! -----------------------------------------------------------------

 ! Open file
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

   READ(lunit,*,IOSTAT=ierr)cid,cc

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
   CASE('SURFEX_CONFIG')
     READ(lunit,*)nconf
     
     IF ( .NOT. ASSOCIATED(lfih%conf) ) &
     CALL setup_lfi_header

     DO i=1,nconf
       READ(lunit,*)cname
       conf%txt = TRIM(cname)
       READ(lunit,*)conf%com,j
       ALLOCATE(conf%val(j))
       cdesc(1:40) = ' '
       cname(1:40) = ' '
       SELECT CASE(TRIM(conf%com))
        CASE('C0')
         READ(lunit,'(A40)')cname
         cdesc = ADJUSTL(cname)
         IF ( TRIM(cdesc) == 'UNDEF' ) cdesc(1:40) = ' '
         DO j=1,SIZE(conf%val)
            conf%val(j)=ICHAR(cdesc(j:j))
         ENDDO
        CASE DEFAULT
         READ(lunit,*)conf%val
        END SELECT 
        CALL store_conf(conf%txt,conf%com, &
                        SIZE(conf%val),1,conf%val)
     ENDDO

   CASE DEFAULT
     n = n + 1

     IF ( n > maxkey ) CALL abort

     glist%key(n)%name = TRIM(cid)
     READ(lunit,*)glist%key(n)%fmen,glist%key(n)%nnn

     IF ( cc /= 'ZZ' ) THEN
       IF ( .NOT. ASSOCIATED(lfih%conf) ) &
       CALL setup_lfi_header
       CALL store_conf(cid,cc,1,0,-1)
     ENDIF

   END SELECT
 
 ENDDO DECODE

 glist%nkey = n

 RETURN

END SUBROUTINE open_musc_atm_ascii
