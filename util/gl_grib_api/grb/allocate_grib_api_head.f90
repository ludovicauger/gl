 SUBROUTINE allocate_grib_api_head(i)

    USE glkind
    USE typez, ONLY : grib_api_key
    USE grib_api_list, ONLY : glist,nhead,glist_maxkey
    USE namelist_control, ONLY : maxkey

    IMPLICIT NONE

    INTEGER, INTENT(OUT) :: i

     ! Local 

    INTEGER :: j

    !------------------------------------------

    ! Increase the head pointer
    nhead = nhead + 1
    i = nhead
    glist_maxkey=maxkey

    IF (glist(i)%allocated) DEALLOCATE(glist(i)%key)
    ALLOCATE(glist(i)%key(maxkey))

    DO j=1,maxkey
       glist(i)%key(j) =grib_api_key('#','#','#',   &
                        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, &
                        0._jprb,0._jprb,0._jprb,0._jprb,           &
                        .TRUE.,.FALSE.)
    ENDDO

    glist(i)%nkey       = 0
    glist(i)%allocated  = .true.
    glist(i)%get_vlev   = .true.

    glist(i)%u_ind      = 0
    glist(i)%v_ind      = 0
    glist(i)%o_ind      = 0
 
    ALLOCATE(glist(i)%geo)
    CALL init_geo(glist(i)%geo)

    IF (ASSOCIATED(glist(i)%ahalf)) DEALLOCATE(glist(i)%ahalf)
    IF (ASSOCIATED(glist(i)%bhalf)) DEALLOCATE(glist(i)%bhalf)
    IF (ASSOCIATED(glist(i)%afull)) DEALLOCATE(glist(i)%afull)
    IF (ASSOCIATED(glist(i)%bfull)) DEALLOCATE(glist(i)%bfull)

    RETURN

 END SUBROUTINE allocate_grib_api_head
