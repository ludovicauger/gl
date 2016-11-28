!option! -O extendreorder
SUBROUTINE EJGHCORI(YDGEOMETRY,LDTOUQ,PSP3D,PSP2D,KSPSTA,KSPEND,YD_JB_STRUCT,KNVALUE,KMVALUE)

!**** *EJGHCORI*   - DIVISION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE, FOR A GIVEN ZONAL WAVENUMBER,
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Multitasked multiplication by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *EJGHCORI(...)*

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
!      S. ISSARA     *CNRM/GMAP/EXT*  (based on JGHCORI)
!      ORIGINAL    97-05-20

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C. Fischer  01-03-16  fgscnm now a f90 structure
!      C. Fischer  03-04-08  for cy26 - revert do-loops ... in a scalar way
!      C. Soci     04-10-08  CY29 phasing - (LSYNCSTATS added)
!      B. Chapnik  06-03-03  CY30R2 phasing
!      R. El kathib 09-08-28 Optimizations.   
!      O. Spaniel  10-09-28  CY37 phasing.
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!      LF. Meunier 05-03-2015 OpenMP bugfix
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJG, ONLY : TYPE_JB_STRUCT
USE YOMGSTATS, ONLY : LSYNCSTATS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
LOGICAL           ,INTENT(IN)    :: LDTOUQ
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP3D(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP2D(:,:)  
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPEND 
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL :: KNVALUE(:)
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL :: KMVALUE(:)

!     ------------------------------------------------------------------

! [SM] quick and dirty fix
INTEGER(KIND=JPIM) :: INVALUE(1:KSPEND), IMVALUE(1:KSPEND)
! [SM] end fix

INTEGER(KIND=JPIM) :: IKSTAR, IN, JLV, JNM, JFIELD, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fkstar.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EJGHCORI',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, &
 & NPSP=>YDGEOMETRY%YRMP%NPSP, MYLEVS=>YDGEOMETRY%YRMP%MYLEVS)
!     ------------------------------------------------------------------

! [SM] quick and dirty fix...
IF (PRESENT(KNVALUE)) THEN
  INVALUE(1:KSPEND) = KNVALUE(1:KSPEND)
ELSE
  INVALUE(1:KSPEND) = 0_JPIM
ENDIF
IF (PRESENT(KMVALUE)) THEN
  IMVALUE(1:KSPEND) = KMVALUE(1:KSPEND)
ELSE
  IMVALUE(1:KSPEND) = 0_JPIM
ENDIF
! [SM] end fix

!*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------

IF (.NOT.LSYNCSTATS) CALL GSTATS(1096,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JNM,IN,IKSTAR,JLV,IPTJB,JFIELD)
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IF (NPSP==1) THEN
      DO JNM=KSPSTA,KSPEND
        !IKSTAR=FKSTAR(KNVALUE(JNM),KMVALUE(JNM),NSMAX,NMSMAX)
        IKSTAR=FKSTAR(INVALUE(JNM),IMVALUE(JNM),NSMAX,NMSMAX)
        PSP2D(JNM,IPTJB) = PSP2D(JNM,IPTJB)/ &
           &  YD_JB_STRUCT%JB_DATA%FGSCNM2D(IKSTAR,IPTJB)
      ENDDO
    ENDIF
  ELSE
    DO JNM=KSPSTA,KSPEND
      DO JLV=1,NFLEVL
        !IKSTAR=FKSTAR(KNVALUE(JNM),KMVALUE(JNM),NSMAX,NMSMAX)
        IKSTAR=FKSTAR(INVALUE(JNM),IMVALUE(JNM),NSMAX,NMSMAX)
        PSP3D(JLV,JNM,IPTJB) = PSP3D(JLV,JNM,IPTJB)/ &
           &  YD_JB_STRUCT%JB_DATA%FGSCNM3D(MYLEVS(JLV),IKSTAR,IPTJB)
      ENDDO
    ENDDO
  ENDIF
ENDDO

!$OMP END PARALLEL DO
IF (.NOT.LSYNCSTATS) CALL GSTATS(1096,1)

!     ------------------------------------------------------------------
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('EJGHCORI',1,ZHOOK_HANDLE)
END SUBROUTINE EJGHCORI
