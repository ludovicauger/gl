MODULE glkind
!
! Reuse glkind, only: jpim,jprb
! Reuse IFS kinds if available. 
! If compiled without -DALADIN we set the kinds
! as jpim/jprb are set presently
!
! Ulf Andrae, SMHI, 2009
!
#ifdef ALADIN
#ifdef GL_DEFINES_JPRD
 USE parkind1, ONLY : jpib,jpim,jprm,jprb
 INTEGER, PARAMETER :: jprd = SELECTED_REAL_KIND(13,300)
#else
 USE parkind1, ONLY : jpib,jpim,jprm,jprb,jprd
#endif
#else
 INTEGER, PARAMETER :: jprm = SELECTED_REAL_KIND(6,37)
 INTEGER, PARAMETER :: jprb = SELECTED_REAL_KIND(13,300)
 INTEGER, PARAMETER :: jprd = SELECTED_REAL_KIND(13,300)
 INTEGER, PARAMETER :: jpim = SELECTED_INT_KIND(9)
 INTEGER, PARAMETER :: jpib = SELECTED_INT_KIND(12)
#endif
END MODULE glkind
