SUBROUTINE gwrite(ounit,geo,key,fld)

 USE glkind, ONLY: jpim,jprb
 USE griblist
 USE sections
 USE namelist_control, ONLY : printlev,time_unit,   &
                              lmisval,imisval,rmisval, &
                              outkey

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),        INTENT(IN   ) :: ounit

 TYPE(geometry), INTENT(INOUT) :: geo
 TYPE(gribkey),  INTENT(INOUT) :: key

 REAL(KIND=jprb),           INTENT(IN) :: fld(geo%nlon,geo%nlat)

 ! Local

 INTEGER(KIND=jpim) :: grib(jpack),word,ilen,olen,iret
 REAL(KIND=jprb), ALLOCATABLE :: tmp(:,:)
 TYPE(gribkey) :: timekey

 ! ---------------------------------------------------

 lmisval = ( ANY(ABS(fld(:,:)-rmisval)<1.e-6_jprb))

 ! Diagnostics
 IF (lmakemean) THEN
    key%fmin = MINVAL(fld)
    key%fmax = MAXVAL(fld)
    key%fmen = SUM(fld)/FLOAT(geo%nlon*geo%nlat)
    key%fstd = SQRT(MAX(0.0e-6_jprb,(SUM(fld*fld)/FLOAT(geo%nlon*geo%nlat) - &
                   (SUM(fld)/FLOAT(geo%nlon*geo%nlat))**2)))
 ENDIF

 IF (do_set_ksec) THEN

    timekey = key
    IF ( outkey%yy /= -1 ) THEN
      timekey%yy = outkey%yy
      timekey%mm = outkey%mm
      timekey%dd = outkey%dd
      timekey%hh = outkey%hh
      timekey%mn = outkey%mn
      timekey%ff = outkey%ff
    ENDIF

    CALL set_ksec(timekey,geo,time_unit,lmisval,imisval,rmisval)
    CALL set_zsec2(geo)
!    do_set_ksec = .FALSE.

 ELSE

    oisec1(01) = key%ggg
    oisec1(06) = key%ppp
    oisec1(07) = key%ttt
    oisec1(08) = key%lll
    oisec1(18) = key%tri

 ENDIF

 ilen = geo%nlon*geo%nlat
 olen = ilen * jpbyte
 iret = 0

 !
 ! Do not check GRIB consistency
 !

 CALL grsvck(0)

 !
 ! Encode grib message
 ! Set iret > 1 to avoid abort on packing problem
 !

 ! Set the number of bits for encoding
 oisec4(02) = key%nobits

 iret = 1
 CALL gribex(oisec0,oisec1,oisec2,ozsec2,oisec3,ozsec3,oisec4,      &
             fld,ilen,grib,jpack,word,'C',iret)

 IF ( iret /=0 ) THEN

    WRITE(6,*)' Could not encode message ',iret
    WRITE(6,*)' Set field to constant -999._jprb'

    ALLOCATE(tmp(geo%nlon,geo%nlat))

    tmp = -999._jprb
    iret = 0
    CALL gribex(oisec0,oisec1,oisec2,ozsec2,oisec3,ozsec3,oisec4,   &
                tmp,ilen,grib,jpack,word,'C',iret)

    DEALLOCATE(tmp)

 ENDIF

 CALL pbwrite(ounit,grib,word*jpbyte,iret)

 RETURN

END SUBROUTINE gwrite
