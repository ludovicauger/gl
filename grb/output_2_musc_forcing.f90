SUBROUTINE output_2_musc_forcing( &
           fid,       &
           allfld,    &
           nreadkey,  &
           outfile)
 
 !
 ! Output to MUSC_FORCING
 !
 ! Ulf Andrae, 2011, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,trans
 USE namelist_control, ONLY : readkey,outgeo,printlev,gplat,gplon, &
                              default_t2v
 USE grib_api_list,    ONLY : glist,soft_check_key
 USE fa_and_grib,      ONLY : find_grb
 USE interpol,         ONLY : lat,lon,clear_interpol,setup_interpol

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: fid,nreadkey
 CHARACTER(LEN=*),   INTENT(INOUT) :: outfile
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim),PARAMETER  :: ounit = 31
 INTEGER(KIND=jpim) :: i,iymd,ihms,eymd,ehms,&
                       nforce

 LOGICAL :: lqcgrp
 
 TYPE(grib_api_key) :: key
 TYPE(trans) :: t
 
 ! ----------------------------------------------------------------

 ! Find number of forcing parameters
 nforce = 0
 DO i=1,nreadkey
   IF ( readkey(i)%faname(1:8) == 'S001FORC' ) &
   nforce = nforce + 1
 ENDDO
 
 lqcgrp = ( ANY(readkey%pid == 076 ) )

 !        
 ! Create an ascii file
 !

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF

 OPEN(ounit,FILE=outfile)

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 ! Calc current date
 iymd = readkey(1)%date
 ihms = readkey(1)%time * 100
 CALL adddtg(iymd,ihms,readkey(1)%endstep*3600,eymd,ehms)
 WRITE(ounit,*)'&NAM1D'
 WRITE(ounit,*)'LMAP=.F.'
 WRITE(ounit,*)'ZDELY=250000.,'
 WRITE(ounit,*)'LNHDYN=.FALSE.,'
 WRITE(ounit,*)'LALAPHYS=.T.,'
 WRITE(ounit,*)'LREASUR=.T.,'
 WRITE(ounit,*)'NFORC=',nforce
 WRITE(ounit,*)'LQCGRP    = ',lqcgrp
 WRITE(ounit,*)'LQIGRP    = .F.'
 WRITE(ounit,*)'LQRGRP    = .F.'
 WRITE(ounit,*)'LQSGRP    = .F.'
 WRITE(ounit,*)'LQGGRP    = .F.'
 WRITE(ounit,*)'LCFGRP    = .F.'
 WRITE(ounit,*)'LSRCGRP   = .F.'
 WRITE(ounit,*)'LTKEGRP   = .F.'
 WRITE(ounit,*)'IYEAR=',eymd/10000
 WRITE(ounit,*)'IMONTH=',MOD(eymd/10000,100)
 WRITE(ounit,*)'IDAY=',MOD(eymd,100)
 WRITE(ounit,*)'IHH=',ehms/10000
 WRITE(ounit,*)'IMIN=',0
 WRITE(ounit,*)'ZLON0 = ',lon(1,1)
 WRITE(ounit,*)'ZLAT0 = ',lat(1,1)
 WRITE(ounit,*)'ZLON1 = ',lon(1,1)
 WRITE(ounit,*)'ZLAT1 = ',lat(1,1)
 WRITE(ounit,*)'ZLON2 = ',lon(1,1)
 WRITE(ounit,*)'ZLAT2 = ',lat(1,1)
 WRITE(ounit,*)'ZLONR = ',lon(1,1)
 WRITE(ounit,*)'ZLATR = ',lat(1,1)
 WRITE(ounit,*)'IFLEV = ',outgeo%nlev
 WRITE(ounit,*)'/'
 WRITE(ounit,*)'ETA'
 WRITE(ounit,*)'vah'
 DO i=1,outgeo%nlev+1
    WRITE(ounit,*)glist(fid)%ahalf(i)
 ENDDO
 WRITE(ounit,*)'vbh'
 DO i=1,outgeo%nlev+1
    WRITE(ounit,*)glist(fid)%bhalf(i)
 ENDDO
 WRITE(ounit,*)'ATMOSPHERE'

 key%t2v=default_t2v
 key%pid=6
 key%level=0
 key%levtype='heightAboveGround'
 CALL find_grb(key,t,1)
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 WRITE(ounit,*)t%full_name
 WRITE(ounit,*)allfld(1,1,key%pos)

 key%pid=1
 key%level=0
 key%levtype='heightAboveGround'
 CALL find_grb(key,t,1)
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 WRITE(ounit,*)t%full_name
 WRITE(ounit,*)allfld(1,1,key%pos)
 
 ! Write upper air
 DO i=1,nreadkey
   IF ( readkey(i)%levtype /= 'hybrid' .OR. .NOT. readkey(i)%lwrite ) CYCLE
   IF ( readkey(i)%faname(5:8) == 'FORC' ) CYCLE
   IF ( readkey(i)%level == 1 ) &
   WRITE(ounit,*)readkey(i)%faname
   WRITE(ounit,*)allfld(1,1,i)
 ENDDO

 IF ( ANY(readkey%faname(5:8) == 'FORC') ) THEN
   !
   ! Write forcing
   !
   WRITE(ounit,'(A)')'FORCING'

   DO i=1,nreadkey
     IF ( readkey(i)%levtype /= 'hybrid' .OR. .NOT. readkey(i)%lwrite ) CYCLE
     IF ( readkey(i)%faname(5:8) /= 'FORC' ) CYCLE
     IF ( readkey(i)%level == 1 ) &
     WRITE(ounit,'(A)')readkey(i)%faname(5:11)
     WRITE(ounit,*)allfld(1,1,i)
   ENDDO

 ENDIF

 ! Write surface parameters ( if found )
 DO i=1,nreadkey
   IF ( readkey(i)%levtype /= 'heightAboveGround' ) CYCLE
   IF ( readkey(i)%pid == 1 .OR. &
        readkey(i)%pid == 6 ) CYCLE
   IF ( readkey(i)%pos == -1 ) CYCLE
   CALL find_grb(readkey(i),t,1)
   WRITE(ounit,'(A)')t%full_name
   WRITE(ounit,*)allfld(1,1,i)
 ENDDO
 WRITE(ounit,'(A)')'STOP'
 
 CLOSE(ounit)

 CALL clear_interpol

 RETURN

END SUBROUTINE output_2_musc_forcing
