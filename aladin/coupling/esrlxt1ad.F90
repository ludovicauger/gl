SUBROUTINE ESRLXT1AD(KLON,KFLEV,KDIMCPL_GMV,KDIMCPL_GMVS,KDIMCPL_GFL,&
 & PALFAGMV,PALFAGMVS,PALFAGFL,&
 & PGT3GMV,PGT3GMVS,PGT3GFL,PGT1GMV,PGT1GMVS,PGT1GFL)

!**** *ESRLXT1AD* - Coupling of variables at time t1

!     Purpose : Do the Davies relaxation (adjoint code).
!     -------
 
!**   Interface :
!     ----------
!              *CALL* *ESRLXT1AD(....)

!     Explicit arguments :
!     -------------------
!        KLON         : horizontal dimension of grid-point arrays.
!        KFLEV        : number of levels.
!        KDIMCPL_GMV  : number of coupled GMV fields.
!        KDIMCPL_GMVS : number of coupled GMVS fields.
!        KDIMCPL_GFL  : number of coupled GFL fields.
!        PALFAGMV     : alpha functions for GMV.
!        PALFAGMVS    : alpha functions for GMVS.
!        PALFAGFL     : alpha functions for GFL.
!        PGT3GMV      : coupler for GMV.
!        PGT3GMVS     : coupler for GMVS.
!        PGT3GFL      : coupler for GFL.
!        PGT1GMV      : coupled fields for GMV.
!        PGT1GMVS     : coupled fields for GMVS.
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
!      C. Fischer CNRM/GMAP
!      Original : 1998-11-19 after esrlxt1 from cycle AL09

!     Modifications.
!     -------------
!      G. Radnoti 03-10-07 adaptation to GMV/GFL
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Aug 2009): cleaning
!      K. Yessad   May 2010: Reorganise code to allow future externalisation.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!----------------------------------------------------------------------
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMCPL_GMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMCPL_GMVS
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIMCPL_GFL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFAGMV(KLON,KDIMCPL_GMV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFAGMVS(KLON,KDIMCPL_GMVS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFAGFL(KLON,KDIMCPL_GFL)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GMV(KLON,KFLEV,KDIMCPL_GMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GMVS(KLON,KDIMCPL_GMVS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGT3GFL(KLON,KFLEV,KDIMCPL_GFL)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GMV(KLON,KFLEV,KDIMCPL_GMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GMVS(KLON,KDIMCPL_GMVS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT1GFL(KLON,KFLEV,KDIMCPL_GFL)

!----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JFLD, JLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESRLXT1AD',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!     1.  COUPLING
!         --------

! GMV:
DO JFLD=1,KDIMCPL_GMV
  DO JLEV=1,KFLEV
    PGT3GMV(1:KLON,JLEV,JFLD)=PALFAGMV(1:KLON,JFLD)*PGT1GMV(1:KLON,JLEV,JFLD)
    PGT1GMV(1:KLON,JLEV,JFLD)=(1.0_JPRB-PALFAGMV(1:KLON,JFLD))*PGT1GMV(1:KLON,JLEV,JFLD)
  ENDDO
ENDDO

! GMVS:
DO JFLD=1,KDIMCPL_GMVS
  PGT3GMVS(1:KLON,JFLD)=PALFAGMVS(1:KLON,JFLD)*PGT1GMVS(1:KLON,JFLD)
  PGT1GMVS(1:KLON,JFLD)=(1.0_JPRB-PALFAGMVS(1:KLON,JFLD))*PGT1GMVS(1:KLON,JFLD)
ENDDO

! GFL:
DO JFLD=1,KDIMCPL_GFL
  DO JLEV=1,KFLEV
    PGT3GFL(1:KLON,JLEV,JFLD)=PALFAGFL(1:KLON,JFLD)*PGT1GFL(1:KLON,JLEV,JFLD)
    PGT1GFL(1:KLON,JLEV,JFLD)=(1.0_JPRB-PALFAGFL(1:KLON,JFLD))*PGT1GFL(1:KLON,JLEV,JFLD)
  ENDDO
ENDDO

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESRLXT1AD',1,ZHOOK_HANDLE)
END SUBROUTINE ESRLXT1AD
