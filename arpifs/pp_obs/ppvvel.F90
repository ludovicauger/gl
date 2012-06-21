SUBROUTINE PPVVEL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,&
                  &PRPRES,LDBELO,LDBLOW,LDBELS,LDBLES,&
                  &PRXP,PRXPD,PDELP,PRDELP,PLNPR,PALPH,PRTGR,&
                  &PUF,PVF,PDIVF,PSPL,PSPM,PEVT0,PVVPP,LDRUBC,PPRESH,PRPRESF)

!**** *PPVVEL* - POST-PROCESS VERTICAL VELOCITY OMEGA.

!     PURPOSE.
!     --------
!           COMPUTES VERTICAL VELOCITY OMEGA AT FULL LEVELS AND
!       PERFORMS THE VERTICAL INTERPOLATION TO A GIVEN
!       MODEL CO-ORDINATE LEVEL. SETS OMEGA TO 0 IF PRESSURE IS BIGGER
!       THAN THE PRESSURE OF THE LOWER FULL LEVEL .

!**   INTERFACE.
!     ----------
!       *CALL*  *PPVVEL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                       PRPRES,LDBELO,LDBLOW,LDBELS,LDBLES,
!                       PRXP,PRXPD,PDELP,PRDELP,PLNPR,PALPH,PRTGR,
!                       PUF,PVF,PDIVF,PSPL,PSPM,PVVPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT-C)
!        KLEVB(KPROMA,KLEVP,NPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KLEVP)      -  POST-PROCESSING LEVEL PRESSURES   (INPUT-C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST MODEL LEVEL               (INPUT-C)
!        LDBLOW(KLEVP)             - .TRUE. IF LOBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.                            (INPUT-C)
!        LDBELS(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT-C)
!        LDBLES(KLEVP)             - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.                            (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!                                    AT LEAST ONE .TRUE.               (INPUT)
!        PDELP (KPROMA,KFLEV)      - HALF LEVEL PRESSURE DIFFERENCE
!                                    ACROSS LAYERS (PREVIOUSLY
!                                    COMPUTED IN GPXYB)                (INPUT)
!        PRDELP(KPROMA,KFLEV)      - THEIR INVERSE (COMPUTED IN GPXYB) (INPUT)
!        PLNPR (KPROMA,KFLEV)      - LOGARITHM OF RATIO OF HALF LEVEL
!                                    PRESSURES (COMPUTED IN GPXYB)     (INPUT)
!        PALPH (KPROMA,KFLEV)      - COEFFICIENTS OF THE HYDROSTATICS
!                                    (COMPUTED IN GPXYB)               (INPUT)
!        PRTGR (KPROMA,KFLEV)      - FOR PRESSURE GRADIENT TERM AND
!                                    ENERGY CONVERSION (SEE GPXYB)     (INPUT)
!        PUF(KPROMA,0:KFLEV)       - U-WIND ON MODEL FULL LEVELS       (INPUT)
!        PVF(KPROMA,0:KFLEV)       - V-WIND ON MODEL FULL LEVELS       (INPUT)
!        PDIVF(KPROMA,KFLEV)       - DIVERGENCE ON MODEL FULL LEVELS   (INPUT)
!        PSPL(KPROMA)              - LONGITUDINAL DERIVATIVE OF PS     (INPUT)
!        PSPM(KPROMA)              - MERIDIONAL DERIVATIVE OF PS       (INPUT)
!        PEVT0                     - <eta dot dp/deta> on top of atmosphere(input)
!        PVVPP(KPROMA,KLEVP)       - POST-PROCESSED VERTICAL VELOCITY  (OUTPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMGEM.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  GPCTY  - COMPUTE OMEGA/P AT FULL LEVELS.
!    ----------   PPINTP - LINEAR INTERPOLATION

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-26
!        MODIFIED : 92-12-02 M.HAMRUD ( EXTRAP. UNDER SURFACE)
!        R. El Khatib : 97-12-23 PEVT0 ,LDRUBC in GPCTY
!        K. YESSAD    : 99-11-15 Add dummy "zpsdvbc" in "gpcty".
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPPM
USE YOMGEM   , ONLY : VBH      ,VDELB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KLEVP
INTEGER_M :: KLOLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



INTEGER_M :: KLEVB(KPROMA,KLEVP,NPPM)
REAL_B :: PRPRES(KPROMA,KLEVP)
REAL_B :: PRXP(KPROMA,0:KFLEV,NPPM)
REAL_B :: PRXPD(KPROMA,0:KFLEV,NPPM)
LOGICAL LDBELS(KPROMA,KLEVP)
LOGICAL LDBELO(KPROMA,KLEVP)
LOGICAL LDBLOW(KLEVP)
LOGICAL LDBLES(KLEVP)
LOGICAL, INTENT(IN) :: LDRUBC
REAL_B :: PLNPR(KPROMA,KFLEV)
REAL_B :: PALPH(KPROMA,KFLEV)
REAL_B :: PDELP(KPROMA,KFLEV)
REAL_B :: PRDELP(KPROMA,KFLEV)
REAL_B :: PRTGR(KPROMA,KFLEV)
REAL_B :: PUF(KPROMA,0:KFLEV)
REAL_B :: PVF(KPROMA,0:KFLEV)
REAL_B :: PDIVF(KPROMA,KFLEV)
REAL_B :: PSPL(KPROMA)
REAL_B :: PSPM(KPROMA)
REAL_B :: PVVPP(KPROMA,KLEVP)
REAL_B :: PPRESH(KPROMA,0:KFLEV)
REAL_B :: PRPRESF(KPROMA,KFLEV)
REAL_B :: PEVT0(KPROMA)

REAL_B :: ZEVEL(KPROMA,0:KFLEV)
REAL_B :: ZVVEL(KPROMA,0:KFLEV)
REAL_B :: ZPSDIV(KPROMA,0:KFLEV)
REAL_B :: ZPSDVBC(KPROMA,0:KFLEV)
REAL_B :: ZDIVDP(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPROMVC, ISLCT, JL, JLEV, JLEVP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLVERCOR

!     LOCAL REAL SCALARS
! * useless dummy arguments if "lvercor=.f.":
REAL_B :: ZVCRSSAF,ZVCRSSAH,ZVCASRSF,ZVCASRSH,ZVCRSSAFL,ZVCRSSAFM

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS VERTICAL VELOCITY OMEGA
!              ------------------------------------

! --- Relaxation of thin layer hypothesis not yet coded ----------------------
LLVERCOR=.FALSE.
IPROMVC=1
! ----------------------------------------------------------------------------

!*       1.1   COMPUTE OMEGA/P ON FULL MODEL LEVELS.

CALL GPCTY (LLVERCOR,&
            &KPROMA,IPROMVC,KSTART,KPROF,KFLEV,VDELB,VBH,PUF(1,1),PVF(1,1),&
            &PDIVF,PEVT0,LDRUBC,PDELP,PRDELP,PLNPR,PALPH,PRTGR,&
            &PSPL,PSPM,&
            &ZVCRSSAF,ZVCRSSAH,ZVCASRSF,ZVCASRSH,ZVCRSSAFL,ZVCRSSAFM,&
            &ZEVEL,ZVVEL(1,1),ZPSDIV,ZPSDVBC,ZDIVDP,PPRESH,PRPRESF,&
            &'GPCTY')

!*       1.2   COMPUTE OMEGA ON FULL LEVELS .

DO JLEV=1,KFLEV
  DO JL  =KSTART,KPROF
    ZVVEL(JL,JLEV)=PRXP(JL,JLEV,2)*ZVVEL(JL,JLEV)
  ENDDO
ENDDO

!*       1.3   PREPARE FOR EXTRAPOLATION ABOVE TOP.

DO JL=KSTART,KPROF
  ZVVEL(JL,0)=_ZERO_
ENDDO

!*       1.4   INTERPOLATE.

ISLCT=2
CALL PPINTP(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,&
            &KLEVB,ISLCT,&
            &LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,&
            &ZVVEL,PVVPP)

!*       1.5   CONSTANT EXTRAPOLATION UNDER LOWEST MODEL SURFACE

DO JLEVP=KLOLEV,KLEVP
  IF (LDBLOW(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IF (LDBELO(JL,JLEVP)) THEN
        PVVPP(JL,JLEVP) = ZVVEL(JL,KFLEV)
      ENDIF
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PPVVEL
