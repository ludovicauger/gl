SUBROUTINE makefa(ounit,outfile,inrec,  &
                  outgeo,outkey)

 !        
 ! Create a fa gridpoint file
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE cadre
 USE griblist

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim),          INTENT(IN   ) :: ounit
 INTEGER(KIND=jpim),          INTENT(INOUT) :: inrec
 CHARACTER(LEN=*), INTENT(IN   ) :: outfile

 TYPE(geometry),   INTENT(INOUT) :: outgeo
 TYPE(gribkey),    INTENT(INOUT) :: outkey

 ! Local

 INTEGER(KIND=jpim) :: iret,knrec,i,outrec

 !-------------------------------------------------------------------------

 WRITE(6,*)
 WRITE(6,*)'Create FA file from scratch'
 WRITE(6,*)

 CALL lfiouv(iret,ounit,.true.,trim(outfile),'UNKNOWN',.true.,.true.,0,inrec,knrec)

 IF (iret /= 0 ) THEN
    WRITE(6,*)'Could not open ',TRIM(outfile),iret
    CALL abort
 ENDIF

 !
 ! Set fa header
 !

 IF (.NOT. ASSOCIATED(glist%ahalf) .OR. .NOT. ASSOCIATED(glist%bhalf)) THEN

    IF (ASSOCIATED(glist%afull) .AND. ASSOCIATED(glist%bfull)) THEN

       ALLOCATE(glist%ahalf(outgeo%nlev + 1))
       ALLOCATE(glist%bhalf(outgeo%nlev + 1))

       glist%ahalf(outgeo%nlev+1) = 0._jprb
       glist%bhalf(outgeo%nlev+1) = 1._jprb

       DO i=outgeo%nlev,1,-1
          glist%ahalf(i) = 2._jprb * glist%afull(i) - glist%ahalf(i+1)
          glist%bhalf(i) = 2._jprb * glist%bfull(i) - glist%bhalf(i+1)
       ENDDO

    ELSE

       WRITE(6,*)'No vertical levels given'
       CALL abort

    ENDIF
    
 ENDIF

 CALL set_cadre(outgeo,outkey)

 WRITE(6,*)'Writing to:',TRIM(outfile)

 ! Write header

 CALL lfiecr(iret,ounit,'CADRE-DIMENSIONS',icad1,SIZE(icad1))
 CALL lfiecr(iret,ounit,'CADRE-FRANKSCHMI',zcad2,SIZE(zcad2))
 CALL lfiecr(iret,ounit,'CADRE-REDPOINPOL',icad3,SIZE(icad3))
 CALL lfiecr(iret,ounit,'CADRE-SINLATITUD',zcad4,SIZE(zcad4))
 CALL lfiecr(iret,ounit,'CADRE-FOCOHYBRID',zcad5,SIZE(zcad5))
 CALL lfiecr(iret,ounit,'ALD             ',icad6,SIZE(icad6))
 CALL lfiecr(iret,ounit,'DATE-DES-DONNEES',icad7,SIZE(icad7))

 CALL lfifer(iret,ounit,' ')
 CALL faitou(iret,ounit,.true.,TRIM(outfile),'OLD',.true.,.true.,0,inrec,outrec,'ALD')

 RETURN

END SUBROUTINE makefa

