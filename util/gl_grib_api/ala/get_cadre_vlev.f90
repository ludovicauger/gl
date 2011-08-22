SUBROUTINE get_cadre_vlev(id)

  !
  ! Extract vertical level info from a FA file framework
  !
  ! Ulf Andrae, SMHI, 2011
  ! 

  USE glkind, ONLY: jpim,jprb
  USE cadre, ONLY : lfainfo,zcad5
  USE konstants, ONLY : refpres
  USE grib_api_list, ONLY : glist

  IMPLICIT NONE

  ! Input
  INTEGER(KIND=jpim), INTENT(IN) :: id 

  ! Local
  INTEGER(KIND=jpim) :: i

  ! ---------------------------------------------------

  ! Focohybrid

  IF (ALLOCATED(zcad5).AND.glist(id)%geo%nlev > 2) THEN

     IF ( lfainfo ) THEN
        WRITE(6,*)'zcad5'
        DO i = 1,UBOUND(zcad5,1)
           WRITE(6,*)i,zcad5(i)
        ENDDO
     ENDIF

     IF (ASSOCIATED(glist(id)%ahalf)) DEALLOCATE(glist(id)%ahalf,glist(id)%bhalf)
     IF (ASSOCIATED(glist(id)%afull)) DEALLOCATE(glist(id)%afull,glist(id)%bfull)

     ALLOCATE(glist(id)%ahalf(glist(id)%geo%nlev+1),glist(id)%bhalf(glist(id)%geo%nlev+1))
     ALLOCATE(glist(id)%afull(glist(id)%geo%nlev  ),glist(id)%bfull(glist(id)%geo%nlev  ))

     refpres     = zcad5(1)
     glist(id)%ahalf = zcad5(2:glist(id)%geo%nlev+2) * refpres
     glist(id)%bhalf = zcad5(glist(id)%geo%nlev+3:SIZE(zcad5))

     !
     ! Calculate full levels
     !

     DO i=glist(id)%geo%nlev,1,-1
        glist(id)%afull(i) = 0.5_jprb * SUM(glist(id)%ahalf(i:i+1))
        glist(id)%bfull(i) = 0.5_jprb * SUM(glist(id)%bhalf(i:i+1))
     ENDDO

     glist(id)%afull = MAX(0._jprb,glist(id)%afull)
     glist(id)%bfull = MAX(0._jprb,glist(id)%bfull)

  ELSE
     ALLOCATE(glist(id)%ahalf(glist(id)%geo%nlev+1),glist(id)%bhalf(glist(id)%geo%nlev+1))
     ALLOCATE(glist(id)%afull(glist(id)%geo%nlev  ),glist(id)%bfull(glist(id)%geo%nlev  ))
     glist(id)%afull = 0._jprb
     glist(id)%bfull = 1._jprb
     glist(id)%ahalf = 0._jprb
     glist(id)%bhalf = 1._jprb
  ENDIF

  RETURN

END SUBROUTINE get_cadre_vlev
