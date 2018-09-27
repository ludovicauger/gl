 SUBROUTINE allocate_grib_api_head(i)

    !
    ! Allocate and initialize a file TOC handle
    !
    ! Ulf Andrae, SMHI, 2013
    !

    USE typez,            ONLY : grib_api_key,init_geo
    USE grib_api_list,    ONLY : glist,nhead,glist_maxkey, &
                                 init_grib_api_key
    USE namelist_control, ONLY : maxkey

    IMPLICIT NONE

    INTEGER, INTENT(INOUT) :: i

    !------------------------------------------

    IF ( i > 0 ) THEN
      IF ( glist(i)%allocated ) THEN
        WRITE(6,*)'Handle already in use in allocate_grib_api'
        CALL abort
      ENDIF
      IF ( i > nhead ) nhead = i
    ELSE
      ! Increase the head pointer
      nhead = nhead + 1
      i = nhead
    ENDIF
    glist_maxkey=maxkey

    IF (glist(i)%allocated) DEALLOCATE(glist(i)%key)
    ALLOCATE(glist(i)%key(maxkey))

    CALL init_grib_api_key(maxkey,glist(i)%key)

    glist(i)%nkey       = 0
    glist(i)%allocated  = .TRUE.
    glist(i)%get_vlev   = .TRUE.

    glist(i)%u_ind      = 0
    glist(i)%v_ind      = 0
    glist(i)%o_ind      = 0
 
    CALL init_geo(glist(i)%geo)

    IF (ASSOCIATED(glist(i)%ahalf)) DEALLOCATE(glist(i)%ahalf)
    IF (ASSOCIATED(glist(i)%bhalf)) DEALLOCATE(glist(i)%bhalf)
    IF (ASSOCIATED(glist(i)%afull)) DEALLOCATE(glist(i)%afull)
    IF (ASSOCIATED(glist(i)%bfull)) DEALLOCATE(glist(i)%bfull)

    RETURN

 END SUBROUTINE allocate_grib_api_head
