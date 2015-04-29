SUBROUTINE EJGHCOR(LDTOUQ,PSP3D,PSP2D,KSPSTA,KSPEND,KNVALUE,KMVALUE)

!**** *EJGHCOR*    - MULTIPLICATION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE,
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Division by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *EJGHCOR(...)*
!        INPUT:
!               LDTOUQ : .TRUE. The Q field may be modified
!                        .FALSE. The Q field is not touched
!               PSP3D  : 3d fields
!               PSP2D  : Surface Pressure
!               KSPSTA : First spectral coefficient treated
!               KSPEND : Last spectral coefficient treated
!               KNVALUE: JN-values for each spectral coefficient

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      S. ISSARA    *CNRM/GMAP/EXT*
!      ORIGINAL 97-05-09

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C. Fischer 01-03-16 fgscnm now a f90 structure
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!      LF. Meunier 05-03-2015 OpenMP bugfix
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMJG    , ONLY : JB_STRUCT  ! FGSCNM3D, FGSCNM2D, N_SPJB_VARS, SPJB_VARS_INFO
USE YOMMP    , ONLY : YRMP

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDTOUQ
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP3D(:,:,:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP2D(:,:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KNVALUE(:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMVALUE(:)
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, ILV, IM, IN, JLV, JNM, JFIELD, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fkstar.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJGHCOR',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVL=>YRDIMV%NFLEVL, &
 & NSMAX=>YRDIM%NSMAX, NMSMAX=>YRDIM%NMSMAX, &
 & NPSP=>YRMP%NPSP, MYLEVS=>YRMP%MYLEVS)
!     ------------------------------------------------------------------

!*    1.    MULTIPLICATION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------------

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,IM,IKSTAR,JLV,ILV,IPTJB,JFIELD)
DO JNM=KSPSTA,KSPEND
  IN=KNVALUE(JNM)
  IM= KMVALUE(JNM)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTJB=JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IF (NPSP==1) THEN
        PSP2D(JNM,IPTJB) = PSP2D(JNM,IPTJB)* &
           & JB_STRUCT%JB_DATA%FGSCNM2D(IKSTAR,IPTJB)
      ENDIF
    ELSE
      DO JLV=1,NFLEVL
        ILV=MYLEVS(JLV)
        PSP3D(JLV,JNM,IPTJB) = PSP3D(JLV,JNM,IPTJB)* &
           & JB_STRUCT%JB_DATA%FGSCNM3D(ILV,IKSTAR,IPTJB)
      ENDDO
    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EJGHCOR',1,ZHOOK_HANDLE)
END SUBROUTINE EJGHCOR
