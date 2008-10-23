SUBROUTINE gwrite(ounit,geo,key,fld)

 USE griblist
 USE sections
 USE namelist_control, ONLY : printlev,lffmin,ffmin

 IMPLICIT NONE

 ! Input
 INTEGER,        INTENT(IN   ) :: ounit

 TYPE(geometry), INTENT(INOUT) :: geo
 TYPE(gribkey),  INTENT(INOUT) :: key

 REAL,           INTENT(IN) :: fld(geo%nlon,geo%nlat)

 ! Local

 INTEGER :: grib(jpack),word,ilen,olen,iret,i
 REAL, ALLOCATABLE :: tmp(:,:)

 ! ---------------------------------------------------

 ! Diagnostics
 IF (lmakemean) THEN
    key%fmin = MINVAL(fld)
    key%fmax = MAXVAL(fld)
    key%fmen = SUM(fld)/FLOAT(geo%nlon*geo%nlat)
 ENDIF

 IF (do_set_ksec) THEN

    CALL set_ksec(key,geo,lffmin,ffmin)

    !
    ! Set vertical levels
    !

    IF (.NOT. ASSOCIATED(glist%ahalf) .OR. .NOT. ASSOCIATED(glist%bhalf)) THEN

       IF (ASSOCIATED(glist%afull) .AND. ASSOCIATED(glist%bfull)) THEN

          ALLOCATE(glist%ahalf(geo%nlev + 1))
          ALLOCATE(glist%bhalf(geo%nlev + 1))

          glist%ahalf(geo%nlev+1) = 0.
          glist%bhalf(geo%nlev+1) = 1.

          DO i=geo%nlev,1,-1
             glist%ahalf(i) = 2. * glist%afull(i) - glist%ahalf(i+1)
             glist%bhalf(i) = 2. * glist%bfull(i) - glist%bhalf(i+1)
          ENDDO

          oisec2(12) = (geo%nlev+1) * 2 
          ozsec2(10+1         :10+   geo%nlev+1 ) = glist%ahalf
          ozsec2(10+geo%nlev+2:10+2*(geo%nlev+1)) = glist%bhalf
   
       ELSE

          IF (printlev > 1 ) WRITE(6,*)'No levels given, set nlev = 0'
          oisec2(12) = 0

       ENDIF
    
    ELSE

       oisec2(12) = (geo%nlev+1) * 2 
       ozsec2(10+1         :10+   geo%nlev+1 ) = glist%ahalf
       ozsec2(10+geo%nlev+2:10+2*(geo%nlev+1)) = glist%bhalf

    ENDIF

    do_set_ksec = .FALSE.

 ELSE

    oisec1(06) = key%ppp
    oisec1(07) = key%ttt
    oisec1(08) = key%lll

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
 !

 CALL gribex(oisec0,oisec1,oisec2,ozsec2,oisec3,ozsec3,oisec4,      &
             fld,ilen,grib,jpack,word,'C',iret)

 IF ( iret /=0 ) THEN

    WRITE(6,*)' Could not encode message ',iret
    WRITE(6,*)' Set field to constant -999.'

    ALLOCATE(tmp(geo%nlon,geo%nlat))

    tmp = -999.
    CALL gribex(oisec0,oisec1,oisec2,ozsec2,oisec3,ozsec3,oisec4,   &
                tmp,ilen,grib,jpack,word,'C',iret)

    DEALLOCATE(tmp)

 ENDIF

 CALL pbwrite(ounit,grib,word*jpbyte,iret)
 IF (printlev > 0 ) CALL print_gribkey('Write:',key)

 RETURN

END SUBROUTINE gwrite
