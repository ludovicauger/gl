#ifdef NOTYETFIXED
SUBROUTINE set_zsec2(geo)

  USE glkind, ONLY: jpim,jprb
  USE typez
  USE sections
  USE grib_api_list

  IMPLICIT NONE

  TYPE(geometry), INTENT(INOUT) :: geo

  ! Local

  INTEGER(KIND=jpim) :: i

  !------------------------------------------------

    IF (.NOT. ASSOCIATED(glist(gid)%ahalf) .OR. .NOT. ASSOCIATED(glist(gid)%bhalf)) THEN

       IF (ASSOCIATED(glist(gid)%afull) .AND. ASSOCIATED(glist(gid)%bfull)) THEN

          ALLOCATE(glist(gid)%ahalf(geo%nlev + 1))
          ALLOCATE(glist(gid)%bhalf(geo%nlev + 1))

          glist(gid)%ahalf(geo%nlev+1) = 0._jprb
          glist(gid)%bhalf(geo%nlev+1) = 1._jprb

          DO i=geo%nlev,1,-1
             glist(gid)%ahalf(i) = 2._jprb * glist(gid)%afull(i) - glist(gid)%ahalf(i+1)
             glist(gid)%bhalf(i) = 2._jprb * glist(gid)%bfull(i) - glist(gid)%bhalf(i+1)
          ENDDO

          oisec2(12) = (geo%nlev+1) * 2 
          ozsec2(10+1         :10+   geo%nlev+1 ) = glist(gid)%ahalf
          ozsec2(10+geo%nlev+2:10+2*(geo%nlev+1)) = glist(gid)%bhalf
   
       ELSE

          oisec2(12) = 0

       ENDIF
    
    ELSE

       oisec2(12) = (geo%nlev+1) * 2 
       ozsec2(10+1         :10+   geo%nlev+1 ) = glist(gid)%ahalf
       ozsec2(10+geo%nlev+2:10+2*(geo%nlev+1)) = glist(gid)%bhalf

    ENDIF


  RETURN

END SUBROUTINE set_zsec2
#endif
