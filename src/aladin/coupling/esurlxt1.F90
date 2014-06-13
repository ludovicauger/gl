SUBROUTINE ESURLXT1(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GFL,&
 & PALFAGMV,PALFAGFL,&
 & PGT3GMV,PGT3GFL,PGT1GMV,PGT1GFL)

!**** *ESURLXT1* - Coupling of variables at time t1

!     Purpose : Do the Davies relaxation.
!     -------
 
!**   Interface :
!     ----------
!              *CALL* *ESURLXT1(....)

!     Explicit arguments :
!     -------------------
!      INPUT:
!        KLON         : horizontal dimension of grid-point arrays.
!        KFLEV        : number of levels.
!        KDIMCPL_GMV  : number of coupled GMV fields.
!        KDIMCPL_GMVS : number of coupled GMVS fields.
!        KDIMCPL_GFL  : number of coupled GFL fields.
!        PALFAGMV     : alpha functions for GMV.
!        PALFAGFL     : alpha functions for GFL.
!        PGT3GMV      : coupler for GMV.
!        PGT3GFL      : coupler for GFL.
!      OUTPUT:
!        PGT1GMV      : coupled fields for GMV.
!        PGT1GFL      : coupled fields for GFL.

!     Implicit arguments :
!     -------------------

!     Method.
!     ------

!     Externals.
!     ---------

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!      M. Hortal AEMET
!        /Entirely following the structure in ESRLXT1 by G.R./
!      Original : 10/03/2014

!     Modifications.
!     -------------
!----------------------------------------------------------------------
 
USE YOMLUN , ONLY : NULERR
USE YOMMP , ONLY : MYPROC
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMCPL_GFL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFAGMV(KFLEV,KDIMCPL_GMV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFAGFL(KFLEV,KDIMCPL_GFL)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GMV(KLON,KFLEV,KDIMCPL_GMV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GFL(KLON,KFLEV,KDIMCPL_GFL)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GMV(KLON,KFLEV,KDIMCPL_GMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GFL(KLON,KFLEV,KDIMCPL_GFL)

!----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JFLD, JLEV              ,JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESURLXT1',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!     1.  COUPLING
!         --------

! GMV:
!$OMP parallel
!$OMP do
DO JFLD=1,KDIMCPL_GMV
  DO JLEV=1,KFLEV
    PGT1GMV(1:KLON,JLEV,JFLD)= &
     & (1.0_JPRB-PALFAGMV(JLEV,JFLD))*PGT1GMV(1:KLON,JLEV,JFLD) &
     & +PALFAGMV(JLEV,JFLD)*PGT3GMV(1:KLON,JLEV,JFLD)
  ENDDO
ENDDO
!$OMP end do nowait

! GFL:
!$OMP do
DO JFLD=1,KDIMCPL_GFL
  DO JLEV=1,KFLEV
    PGT1GFL(1:KLON,JLEV,JFLD)=&
     & (1.0_JPRB-PALFAGFL(JLEV,JFLD))*PGT1GFL(1:KLON,JLEV,JFLD) &
     & +PALFAGFL(JLEV,JFLD)*PGT3GFL(1:KLON,JLEV,JFLD)
  ENDDO
ENDDO
!$OMP end parallel

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESURLXT1',1,ZHOOK_HANDLE)
END SUBROUTINE ESURLXT1
