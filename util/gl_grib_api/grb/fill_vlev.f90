SUBROUTINE fill_vlev(gid)

 !
 ! Extract A and B from grib 1/2
 ! and put them under gl management
 ! 
 ! Ulf Andrae, SMHI, 2011
 !

 USE glkind,           ONLY : jpim,jprb
 USE grib_api_list,    ONLY : glist
 USE grib_api, ONLY : grib_get,grib_get_size,grib_new_from_file, &
                      grib_release

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),INTENT(IN)  :: gid

 ! Local
 INTEGER(KIND=jpim) :: pvpresent,npv,j,igr,ierr

 REAL(KIND=jprb), ALLOCATABLE :: pv(:)
  

 !---------------------------------------------------------
 
 VLEV_LOOP : DO 

   CALL grib_new_from_file(glist(gid)%unit,igr,ierr)

   IF ( ierr /= 0 ) EXIT VLEV_LOOP

   ! Set pvpresent as an integer 
   CALL grib_get(igr,'PVPresent',pvpresent)

   IF ( pvpresent /= 1 ) THEN
     CALL grib_release(igr)
     CYCLE VLEV_LOOP
   ENDIF

   EXIT VLEV_LOOP

 ENDDO VLEV_LOOP

 IF ( pvpresent == 1 ) THEN

     ! Get vertical level definition and release grib message
     CALL grib_get_size(igr,'pv',npv)
     ALLOCATE(pv(npv))
     CALL grib_get(igr,'pv',pv)
     CALL grib_release(igr)

     !
     ! Store vertical levels as half or full levles
     !

     IF (ABS(pv(npv)-1._jprb) < 1.e-9_jprb) THEN

        ! Levels are stored as half levels
        glist(gid)%geo%nlev =  npv/2-1

        ALLOCATE(glist(gid)%ahalf(glist(gid)%geo%nlev+1))
        ALLOCATE(glist(gid)%bhalf(glist(gid)%geo%nlev+1))
        IF (ABS(pv(npv-1)) < 1.e-9_jprb ) THEN
           ! A and B are stored mixed
           DO j=1,glist(gid)%geo%nlev+1
              glist(gid)%ahalf(j)=pv(2*j-1)
              glist(gid)%bhalf(j)=pv(2*j  )
           ENDDO
        ELSE
           glist(gid)%ahalf=pv(1:glist(gid)%geo%nlev+1)
           glist(gid)%bhalf=pv(glist(gid)%geo%nlev+2:npv)
        ENDIF

     ELSE

        ! Levels are stored as full levels

        glist(gid)%geo%nlev =  npv/2

        ALLOCATE(glist(gid)%afull(glist(gid)%geo%nlev))
        ALLOCATE(glist(gid)%bfull(glist(gid)%geo%nlev))
        IF (pv(npv-1) > 1._jprb) THEN
           ! A and B are stored mixed 
           ! and are pressure levels
           DO j=1,glist(gid)%geo%nlev
              glist(gid)%afull(j)=pv(2*j-1)
              glist(gid)%bfull(j)=pv(2*j  )
           ENDDO
        ELSEIF (ABS(pv(npv)-pv(npv-1)) > 0.5_jprb ) THEN
           ! A and B are stored mixed
           DO j=1,glist(gid)%geo%nlev
              glist(gid)%afull(j)=pv(2*j-1)
              glist(gid)%bfull(j)=pv(2*j  )
           ENDDO
        ELSE
           ! A and B are stored separated
           glist(gid)%afull=pv(1:glist(gid)%geo%nlev)
           glist(gid)%bfull=pv(glist(gid)%geo%nlev+1:npv)
        ENDIF
     ENDIF

     DEALLOCATE(pv)

     !
     ! Make sure we have all types of levels
     !

     IF (    ASSOCIATED(glist(gid)%afull) .AND. .NOT. ASSOCIATED(glist(gid)%ahalf) )  THEN
   
        !
        ! Get half levels if full levels are available
        !

        ALLOCATE(glist(gid)%ahalf(glist(gid)%geo%nlev+1),glist(gid)%bhalf(glist(gid)%geo%nlev+1))

        glist(gid)%ahalf(glist(gid)%geo%nlev+1) = 0._jprb
        glist(gid)%bhalf(glist(gid)%geo%nlev+1) = 1._jprb

        DO j=glist(gid)%geo%nlev,1,-1
           glist(gid)%ahalf(j) = 2._jprb * glist(gid)%afull(j) - glist(gid)%ahalf(j+1)
           glist(gid)%bhalf(j) = 2._jprb * glist(gid)%bfull(j) - glist(gid)%bhalf(j+1)
        ENDDO

        glist(gid)%ahalf = MAX(0._jprb,glist(gid)%ahalf)
        glist(gid)%bhalf = MAX(0._jprb,glist(gid)%bhalf)

     ELSEIF (ASSOCIATED(glist(gid)%ahalf) .AND. .NOT. ASSOCIATED(glist(gid)%afull) )  THEN

        !
        ! Get full levels if half levels are available
        !

        ALLOCATE(glist(gid)%afull(glist(gid)%geo%nlev),glist(gid)%bfull(glist(gid)%geo%nlev))

        DO j=glist(gid)%geo%nlev,1,-1
           glist(gid)%afull(j) = 0.5_jprb * SUM(glist(gid)%ahalf(j:j+1))
           glist(gid)%bfull(j) = 0.5_jprb * SUM(glist(gid)%bhalf(j:j+1))
        ENDDO

        glist(gid)%afull = MAX(0._jprb,glist(gid)%afull)
        glist(gid)%bfull = MAX(0._jprb,glist(gid)%bfull)

     ENDIF

     glist(gid)%get_vlev = .FALSE.

 ENDIF

 RETURN

END SUBROUTINE fill_vlev
