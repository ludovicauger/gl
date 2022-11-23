SUBROUTINE swap_out_field(scani_pos,scanj_pos,nlon,nlat,fld)

 !
 ! Swap the field if necessary, internal convention is
 ! scani_pos == scanj_pos == 1
 ! (nlon,nlat) is NE corner
 ! (   1,   1) is SW corner
 !

 USE glkind, ONLY : jprb,jpim

 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT(IN   ) :: scani_pos,scanj_pos,nlon,nlat
 REAL(KIND=jprb),    INTENT(INOUT) :: fld(nlon*nlat)

 INTEGER(KIND=jpim) :: i,j
 REAL(KIND=jprb) :: tmp(nlon*nlat)


    IF ( scani_pos == 0 ) THEN

       tmp = fld

       DO j=1,nlat
          DO i=1,nlon
             fld(i+nlon*(j-1)) = tmp(nlon*(j-1)+(nlon+1-i))
          ENDDO
       ENDDO
    ENDIF

    IF ( scanj_pos == 0 ) THEN

       tmp = fld

       DO j=1,nlat
          DO i=1,nlon
             fld(i+nlon*(nlat-j)) =tmp(i+nlon*(j-1))
          ENDDO
       ENDDO
    ENDIF

    RETURN
 
END SUBROUTINE

