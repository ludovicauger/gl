SUBROUTINE EPAK3W(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,&
 & KDD01,KEFRCL,LDESWLS,LDQCPL,LDTENC,LDALLTC,&
 & PGT3GMV,PGT3GMVS,PGT3GFL,PGMVCPL,PGMVSCPL,PGFLCPL)
 
!**** EPAK3W
!     ------

!     Purpose :
!     -------
!       Tranferring one packet of the gridpoint state variables to PGMVCPL,PGMVSCPL,PGFLCPL
!       holding the E+I area only.

!**   Interface :
!     ----------
!       *CALL* *EPAK3W(....)

!     Explicit arguments :
!     -------------------

!      INPUT:
!        KLON         : horizontal dimension of grid-point arrays.
!        KFLEV        : number of levels.
!        KDIMCPL_GMV  : number of coupled GMV fields.
!        KDIMCPL_GMVS : number of coupled GMVS fields.
!        KDIMCPL_GFL  : number of coupled GFL fields.
!        KDD01        : indication of proper part of buffers PG..CPL for writing of LBC.
!        KEFRCL       : frequency of updating the lateral boundary coupling fields.
!                       The LBC fields will be updated every KEFRCL time steps.
!        LDESWLS      : controls the ordering of sets of LBC in PGMVCPL, PGMVSCPL and PGFLCPL.
!                       For example, if there are two sets of LBC:
!                       LDESWLS=T: start by second set, then first set.
!                       LDESWLS=F: start by first set, then second set.
!        LDQCPL       : if T (resp. F), quadratic (resp. linear) temporal interpolation.
!        LDTENC       : T if tendency coupling of surface pressure is switched on.
!        LDALLTC      : relevant when LDTENC=T and linear temporal interpolation.
!                       T: tendency coupling of surf. pres. at every step.
!                       F: tend. coupl., except at every KEFRCL time steps.
!        PGT3GMV      : input GMV coupler.
!        PGT3GMVS     : input GMVS coupler.
!        PGT3GFL      : input GFL coupler.

!      INOUT:
!        PGMVCPL      : GMV coupler at instants where couplers are read on files.
!        PGMVSCPL     : GMVS coupler at instants where couplers are read on files.
!        PGFLCPL      : GFL coupler at instants where couplers are read on files.

!     Implicit arguments :
!     -------------------

!     Method.
!     ------
!      Complete latitude by latitude transfer of points belonging to the E+I zone only.
!      Points in C zone are dropped.

!     Externals. 
!     ---------
!      none
 
!     Reference.
!     ---------
!      Arpege/Aladin documentation and also documentation of Arepeg/IFS

!     Author
!     ------
!      Alain Joly, CNRM/GMAP
!      2/10/92, original

!     Modifications.
!     -------------
!      Modified 02-09-06 : C. Moussy (JMA): tendency coupling
!      Modified 03-04-03 : P.Termonia -> Radnoti's new coupling design
!      Modified 03-10-01 : C.Moussy  fill GMVCPL,GMVSCPL,GFLCPL instead of
!                          GT3BUF, and allocate and fill Z00GMV,Z00GFL, Z00GMVS
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMSPBD   , ONLY : LSPBDC  ,SPA3BD  ,SPA2BD  ,SPA3CPL  ,SPA2CPL

!      -------------------------------------------------------------------- 

IMPLICIT NONE

INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KLON
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GMVS
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDIMCPL_GFL
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KDD01
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEFRCL
LOGICAL                 ,INTENT(IN)    :: LDESWLS
LOGICAL                 ,INTENT(IN)    :: LDQCPL
LOGICAL                 ,INTENT(IN)    :: LDTENC
LOGICAL                 ,INTENT(IN)    :: LDALLTC
REAL(KIND=JPRB)         ,INTENT(IN)    :: PGT3GMV(:,:,:)
REAL(KIND=JPRB)         ,INTENT(IN)    :: PGT3GMVS(:,:)
REAL(KIND=JPRB)         ,INTENT(IN)    :: PGT3GFL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PGMVCPL(:,:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PGMVSCPL(:,:,:)
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PGFLCPL(:,:,:,:)

!      -------------------------------------------------------------------- 

!     ISWP1 : start adress of 1st coupling data in PGMVCPL,PGMVSCPL,PGFLCPL
!     ISWP2 : start adress of 2nd coupling data in PGMVCPL,PGMVSCPL,PGFLCPL
!     ISWP3 : start adress of 3rd coupling data in PGMVCPL,PGMVSCPL,PGFLCPL
!     ISWAP : offset due to coupling data swap
!             (start adress to write data on PGMVCPL,PGMVSCPL,PGFLCPL)
INTEGER(KIND=JPIM) ::  ISWAP,ISWAP1, ISWP1, ISWP2, ISWP3

REAL(KIND=JPRB) ::  ZFRCL, ZRVFRCL, ZRVSQFRCL, ZSQFRCL

REAL(KIND=JPRB), ALLOCATABLE :: Z00GMV(:,:,:),Z00GMVS(:,:),Z00GFL(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      --------------------------------------------------------------------

#include "abor1.intfb.h"

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3W',0,ZHOOK_HANDLE)
!      --------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

IF (LDQCPL) THEN
  ISWP1=1
  ISWP2=2
  ISWP3=3
  ZFRCL=REAL(KEFRCL,JPRB)
  ZRVFRCL=1.0_JPRB/ZFRCL
  ZSQFRCL=ZFRCL**2
  ZRVSQFRCL=1.0_JPRB/ZSQFRCL
ELSE
  IF (LDESWLS) THEN
    ISWAP=1
  ELSE
    ISWAP=2
  ENDIF
  ISWAP1=3
ENDIF

!      --------------------------------------------------------------------

!     2.     STORE COUPLING DATA
!            -------------------
 
IF (LDQCPL) THEN
  IF (KDD01 == 1) THEN

    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

  ELSEIF (KDD01 == 2) THEN

    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP3)= &
     & (PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)-  &
     & PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1))*ZRVFRCL
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP3)= &
     & ( PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)- &
     & PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1))*ZRVFRCL
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP3)= &
     & ( PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)- &
     & PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1))*ZRVFRCL
    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP2)=0.0_JPRB
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP2)=0.0_JPRB
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP2)=0.0_JPRB

  ELSEIF (KDD01 == 0) THEN 

    ALLOCATE(Z00GMV(KLON,KFLEV,KDIMCPL_GMV))
    ALLOCATE(Z00GMVS(KLON,KDIMCPL_GMVS))
    ALLOCATE(Z00GFL(KLON,KFLEV,KDIMCPL_GFL))

    Z00GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)= &
     & PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP2)*ZSQFRCL &
     & +PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP3)*ZFRCL  &
     & +PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1)

    Z00GMVS(1:KLON,1:KDIMCPL_GMVS)= &
     & PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP2)*ZSQFRCL &
     & +PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP3)*ZFRCL  &
     & +PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1)

    Z00GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)= &
     & PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP2)*ZSQFRCL &
     & +PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP3)*ZFRCL  &
     & +PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1)

    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP3)= &
     & 0.5_JPRB*ZRVFRCL*(PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)- &
     & PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1))

    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP3)= &
     & 0.5_JPRB*ZRVFRCL*(PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)- &
     & PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1))

    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP3)= &
     & 0.5_JPRB*ZRVFRCL*(PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)- &
     & PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1))

    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1)=Z00GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1)=Z00GMVS(1:KLON,1:KDIMCPL_GMVS)
    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1)=Z00GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

    PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP2)= &
     & (PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV) &
     & -PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP1)- &
     & PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWP3)*ZFRCL &
     & )*ZRVSQFRCL

    PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP2)= &
     & ( PGT3GMVS(1:KLON,1:KDIMCPL_GMVS) &
     & -PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP1) &
     & -PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWP3)*ZFRCL &
     & )*ZRVSQFRCL

    PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP2)= &
     & (PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)- &
     & PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP1)- &
     & PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWP3)*ZFRCL &
     & )*ZRVSQFRCL

    DEALLOCATE(Z00GMV)
    DEALLOCATE(Z00GMVS)
    DEALLOCATE(Z00GFL)

  ELSE
    CALL ABOR1('EPAK3W : INTERNAL ERROR KDD01')
  ENDIF
ELSEIF (LDTENC.AND.LDALLTC) THEN

  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP1)=PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP)
  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)

  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP1)=PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP)
  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)

  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP1)=PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP)
  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)

ELSE

  PGMVCPL(1:KLON,1:KFLEV,1:KDIMCPL_GMV,ISWAP)=PGT3GMV(1:KLON,1:KFLEV,1:KDIMCPL_GMV)
  PGMVSCPL(1:KLON,1:KDIMCPL_GMVS,ISWAP)=PGT3GMVS(1:KLON,1:KDIMCPL_GMVS)
  PGFLCPL(1:KLON,1:KFLEV,1:KDIMCPL_GFL,ISWAP)=PGT3GFL(1:KLON,1:KFLEV,1:KDIMCPL_GFL)
  IF(LSPBDC) THEN
    SPA3CPL(:,:,:,ISWAP)= SPA3BD(:,:,:)
    SPA2CPL(:,:,  ISWAP)= SPA2BD(:,:  )
  ENDIF

ENDIF

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3W',1,ZHOOK_HANDLE)
END SUBROUTINE EPAK3W
