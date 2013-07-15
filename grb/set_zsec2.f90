SUBROUTINE set_zsec2(geo)

  USE glkind, ONLY: jpim,jprb
  USE typez
  USE sections
  USE griblist

  IMPLICIT NONE

  TYPE(geometry), INTENT(INOUT) :: geo

  ! Local

  INTEGER(KIND=jpim) :: i

  !------------------------------------------------

    IF (.NOT. ASSOCIATED(glist%ahalf) .OR. .NOT. ASSOCIATED(glist%bhalf)) THEN

       IF (ASSOCIATED(glist%afull) .AND. ASSOCIATED(glist%bfull)) THEN

          ALLOCATE(glist%ahalf(geo%nlev + 1))
          ALLOCATE(glist%bhalf(geo%nlev + 1))

          glist%ahalf(geo%nlev+1) = 0._jprb
          glist%bhalf(geo%nlev+1) = 1._jprb

          DO i=geo%nlev,1,-1
             glist%ahalf(i) = 2._jprb * glist%afull(i) - glist%ahalf(i+1)
             glist%bhalf(i) = 2._jprb * glist%bfull(i) - glist%bhalf(i+1)
          ENDDO

          oisec2(12) = (geo%nlev+1) * 2 
          ozsec2(10+1         :10+   geo%nlev+1 ) = glist%ahalf
          ozsec2(10+geo%nlev+2:10+2*(geo%nlev+1)) = glist%bhalf
   
       ELSE

          oisec2(12) = 0

       ENDIF
    
    ELSE

       IF ( geo%nlev > 0 ) THEN 
         oisec2(12) = (geo%nlev+1) * 2 
         ozsec2(10+1         :10+   geo%nlev+1 ) = glist%ahalf
         ozsec2(10+geo%nlev+2:10+2*(geo%nlev+1)) = glist%bhalf
       ELSE
         oisec2(12) = 0
       ENDIF

    ENDIF


  RETURN

END SUBROUTINE set_zsec2
