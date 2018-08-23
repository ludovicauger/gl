SUBROUTINE calc_fld_stat(nx,ny,fld,misval,lmask, &
                         fmin,fmen,fmax,fstd,nmiss)

 !
 ! Calculate min,max,mean, stdv for a masked field
 ! Missing data are given by misval
 ! The mask can be turned on/off with lmask
 !
 ! Ulf Andrae, SMHI, 2011
 !

 USE glkind, ONLY : jprb,jpim

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT( IN) :: nx,ny
 REAL(KIND=jprb),    INTENT( IN) :: fld(nx,ny),misval
 LOGICAL,            INTENT( IN) :: lmask
 REAL(KIND=jprb),    INTENT(OUT) :: fmin,fmen,fmax,fstd 
 INTEGER(KIND=jpim), INTENT(OUT) :: nmiss

 ! Local

 LOGICAL :: mask(nx,ny)

 INTEGER :: nval

 !----------------------------------------------------

 IF ( lmask ) THEN
   mask = .FALSE.
   WHERE(ABS(fld-misval) > 1.e-6_jprb ) 
    mask = .TRUE.
   ENDWHERE
 ELSE
   mask = .TRUE.
 ENDIF 

 nval  = COUNT(mask)
 nmiss = nx*ny - nval

 IF ( nval > 0 ) THEN

    fmin = MINVAL(fld,mask)
    fmax = MAXVAL(fld,mask)
    fmen = SUM(fld,mask)/FLOAT(nval)
    fstd = SQRT( ABS(SUM(fld*fld,mask)/FLOAT(nval) - &
                (SUM(fld,mask)/FLOAT(nval))**2))
 ELSE 

    fmin = misval
    fmax = misval
    fmen = misval
    fstd = misval

 ENDIF

 RETURN

END SUBROUTINE calc_fld_stat
