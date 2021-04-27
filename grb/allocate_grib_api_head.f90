 SUBROUTINE allocate_grib_api_head(i)

    !
    ! Allocate and initialize a file TOC handle
    !
    ! Ulf Andrae, SMHI, 2013
    !

    USE typez,            ONLY : grib_api_key,init_geo
    USE grib_api_list,    ONLY : glist,nhead,nhead_allocs, &
                                 maxfiles,glist_maxkey, &
                                 init_grib_api_key
    USE namelist_control, ONLY : maxkey

    IMPLICIT NONE

    INTEGER, INTENT(INOUT) :: i
    INTEGER                :: j

    !------------------------------------------

    IF ( i <= 0 ) THEN
      ! Find first free spot
      DO j=1,maxfiles
        IF ( .NOT. glist(j)%allocated ) THEN
          i = j
          EXIT
        ENDIF
      ENDDO
    ENDIF
    IF ( i < 1 .OR. i > maxfiles ) THEN
      WRITE(6,*)'Handle supplied to or derived in allocate_grib_api ', &
                'invalid: ', i
      CALL abort
    ENDIF
    IF ( glist(i)%allocated ) THEN
      WRITE(6,*)'Handle already in use in allocate_grib_api'
      CALL abort
    ENDIF
    glist_maxkey=maxkey

    ALLOCATE(glist(i)%key(maxkey))

    ! Set nhead pointer to current header, increase total number of allocated headers since start
    nhead = i
    nhead_allocs = nhead_allocs + 1

    CALL init_grib_api_key(maxkey,glist(i)%key)

    glist(i)%nkey       = 0
    glist(i)%iseq       = nhead_allocs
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
