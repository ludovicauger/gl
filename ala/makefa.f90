SUBROUTINE makefa(ounit,outfile,inrec,  &
                  outgeo,outkey,gid)

 !        
 ! Create a fa gridpoint file
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE cadre,            ONLY : icad1,icad3,icad6,icad7,icad8,zcad2,zcad4,zcad5
 USE grib_api_list,    ONLY : glist
 USE namelist_control, ONLY : ahalf,bhalf

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: ounit
 INTEGER(KIND=jpim), INTENT(INOUT) :: inrec,gid
 CHARACTER(LEN=*),   INTENT(IN   ) :: outfile
 TYPE(geometry),     INTENT(INOUT) :: outgeo
 TYPE(grib_api_key), INTENT(INOUT) :: outkey

 ! Local

 INTEGER(KIND=jpim) :: iret,knrec,i,outrec

 !-------------------------------------------------------------------------

 CALL lfiouv(iret,ounit,.true.,TRIM(outfile),'UNKNOWN',.true.,.true.,0,inrec,knrec)

 IF (iret /= 0 ) THEN
    WRITE(6,*)'Could not open ',TRIM(outfile),iret
    CALL abort
 ENDIF

 !
 ! Set fa header
 !

 IF (.NOT. ASSOCIATED(glist(gid)%ahalf) .OR. .NOT. ASSOCIATED(glist(gid)%bhalf)) THEN

    IF (ASSOCIATED(glist(gid)%afull) .AND. ASSOCIATED(glist(gid)%bfull)) THEN

       ALLOCATE(glist(gid)%ahalf(outgeo%nlev + 1))
       ALLOCATE(glist(gid)%bhalf(outgeo%nlev + 1))

       glist(gid)%ahalf(outgeo%nlev+1) = 0._jprb
       glist(gid)%bhalf(outgeo%nlev+1) = 1._jprb

       DO i=outgeo%nlev,1,-1
          glist(gid)%ahalf(i) = 2._jprb * glist(gid)%afull(i) - glist(gid)%ahalf(i+1)
          glist(gid)%bhalf(i) = 2._jprb * glist(gid)%bfull(i) - glist(gid)%bhalf(i+1)
       ENDDO

    ELSE

       ALLOCATE(glist(gid)%ahalf(outgeo%nlev + 1), &
                glist(gid)%bhalf(outgeo%nlev + 1))

       glist(gid)%ahalf = ahalf(1:outgeo%nlev+1)
       glist(gid)%bhalf = bhalf(1:outgeo%nlev+1)

    ENDIF
    
 ENDIF

 CALL set_cadre(outgeo,outkey,gid)

 WRITE(6,*)'Writing to:',TRIM(outfile)

 ! Write header

 CALL lfiecr(iret,ounit,'CADRE-DIMENSIONS',icad1,SIZE(icad1))
 CALL lfiecr(iret,ounit,'CADRE-FRANKSCHMI',zcad2,SIZE(zcad2))
 CALL lfiecr(iret,ounit,'CADRE-REDPOINPOL',icad3,SIZE(icad3))
 CALL lfiecr(iret,ounit,'CADRE-SINLATITUD',zcad4,SIZE(zcad4))
 CALL lfiecr(iret,ounit,'CADRE-FOCOHYBRID',zcad5,SIZE(zcad5))
 CALL lfiecr(iret,ounit,'ALD             ',icad6,SIZE(icad6))
 CALL lfiecr(iret,ounit,'DATE-DES-DONNEES',icad7,SIZE(icad7))
 CALL lfiecr(iret,ounit,'DATX-DES-DONNEES',icad8,SIZE(icad8))

 CALL lfifer(iret,ounit,' ')
 CALL faitou(iret,ounit,.true.,TRIM(outfile),'OLD',.true.,.true.,0,inrec,outrec,'ALD')

 RETURN

END SUBROUTINE makefa
