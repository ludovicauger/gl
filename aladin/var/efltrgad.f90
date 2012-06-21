SUBROUTINE EFLTRGAD

!**** *EFLTRGAD*    - HOUGH FILTER OF INCREMENTS

!     PURPOSE.
!     --------

!        TO IMPROVE THE OVERALL CONVERGENCE PROPERTIES BY ENSURING
!        THAT THE INITIAL MINIMIZATION STEPS ARE IN THE RIGHT
!        (ROSSBY) DIRECTION

!**   INTERFACE.
!     ----------

!        *CALL* *EFLTRGAD*

!        INPUT:    JO GRADIENT IN SP3

!        OUTPUT:   FILTERED JO GRADIENT IN SP3

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *CVARU2* - convert T, ln(Ps) to mass field P
!             *SPX2RG*  - split fileds into Rossby and Gravity components
!             *CVARU2I*- transform from P to T and ln Ps


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        S. ISSARA    *CNRM/GMAP/EXT*

!     MODIFICATIONS.
!     --------------

!        Original:  97:05:15
!        Modified:  97:11:13  A. Horanyi phasing with ARPEGE
!                   98-12-14 C.Fischer add reset to 0 for m=0 or n=0
!                   99-07-19 D.Giard LINITER moved from YOMNMIA to YOMINI

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YEMLAP   , ONLY : NESM0    ,NCPL4M   ,NESM0G   ,NESPZERO
USE YOMJG    , ONLY : LSUBFG   ,NFGGRAV  ,EPSBALM  ,EPSBALW
USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : NVMODJB  ,NVMODJBPP,LTIDEDG  ,&
            &LNPROJ   ,LRPROJ   ,LGPROJ   ,LFLTBAL  ,LIFILT
USE YOMMP    , ONLY : MYSETW   ,NPROCM   ,NUMVMOJB


IMPLICIT NONE



REAL_B :: ZRVOR(NFLEVL,NSPEC2),ZRDIV(NFLEVL,NSPEC2)
REAL_B :: ZRT(NFLEVL,NSPEC2)
REAL_B :: ZGVOR(NFLEVL,NSPEC2),ZGDIV(NFLEVL,NSPEC2)
REAL_B :: ZGT(NFLEVL,NSPEC2)
REAL_B :: ZSP(NFLEVL,NSPEC2), ZSPSP(NSPEC2)
REAL_B :: ZBALGM(0:NSMAX),   ZBALGW(0:NSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGRAV0, IGRAV1, IGRAV2, IM, INM, INM2, INM4,&
             &JLEV, JMLOC, JN, JN4

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFILT, LLGPROJ, LLNITER, LLNPROJ, LLRPROJ, LLTDEDG

!     LOCAL REAL SCALARS
REAL_B :: ZBALR, ZBALU, ZGM, ZGW, ZR


!     ------------------------------------------------------------------

!*    6.    ADD THE FIRST GUESS FIELD -
!           ---------------------------

IF (LSUBFG) CALL ADDFGSA

!     ------------------------------------------------------------------

!*    5.    Convert from P to T and ln(Ps)
!           ------------------------------

CALL ECVARU2IAD

!     ------------------------------------------------------------------

!*    4.    Recombine the Rossby and Gravity components with
!           appropriate weights
!           ------------------------------------------------

IGRAV0 = NFGGRAV
IGRAV1 = NFGGRAV+1
IGRAV2 = NFGGRAV+2
ZBALU  = _ONE_
ZBALR  = ZBALU

!*       4.01  SPECTRALLY VARYING EPSBAL
DO JN=0,NSMAX
  ZBALGM(JN)  = SQRT(EPSBALM(JN)/(_ONE_-EPSBALM(JN)))
  ZBALGW(JN)  = SQRT(EPSBALW(JN)/(_ONE_-EPSBALW(JN)))
ENDDO

! Reset 'imaginary m=0 or n=0' components to 0

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  IF (IM == 0) THEN
    DO JN=0,2*(NSMAX+1)
      INM=NESPZERO(JN)-NESM0G(0)+1
      DO JLEV=1,NFLEVL
        ZRT  (JLEV,INM)=_ZERO_
        ZGT  (JLEV,INM)=_ZERO_
        ZRDIV(JLEV,INM)=_ZERO_
        ZGDIV(JLEV,INM)=_ZERO_
        ZRVOR(JLEV,INM)=_ZERO_
        ZGVOR(JLEV,INM)=_ZERO_
      ENDDO
    ENDDO
  ELSE
    INM2=NESM0(IM)+1
    INM4=NESM0(IM)+3
    DO JLEV=1,NFLEVL
      ZRT  (JLEV,INM2)=_ZERO_
      ZGT  (JLEV,INM2)=_ZERO_
      ZRDIV(JLEV,INM2)=_ZERO_
      ZGDIV(JLEV,INM2)=_ZERO_
      ZRVOR(JLEV,INM2)=_ZERO_
      ZGVOR(JLEV,INM2)=_ZERO_
      ZRT  (JLEV,INM4)=_ZERO_
      ZGT  (JLEV,INM4)=_ZERO_
      ZRDIV(JLEV,INM4)=_ZERO_
      ZGDIV(JLEV,INM4)=_ZERO_
      ZRVOR(JLEV,INM4)=_ZERO_
      ZGVOR(JLEV,INM4)=_ZERO_
    ENDDO
  ENDIF
ENDDO

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JN=0,NCPL4M(IM)-1
    JN4=JN/4
    IF (IM == 0.AND.JN4 <= IGRAV0) THEN
      ZR=ZBALU
      ZGM=ZBALU
      ZGW=ZBALU
    ELSEIF (IM == 1.AND.JN4 <= IGRAV1) THEN
      ZR=ZBALU
      ZGM=ZBALU
      ZGW=ZBALU
    ELSEIF (IM == 2.AND.JN4 <= IGRAV2) THEN
      ZR=ZBALU
      ZGM=ZBALU
      ZGW=ZBALU
    ELSE
      ZR=ZBALR
      ZGM=ZBALGM(JN4)
      ZGW=ZBALGW(JN4)
    ENDIF
    INM=NESM0(IM)+JN

!*        Mass field P, DIVERGENCE FIELD, and VORTICITY FIELD

    DO JLEV=1,NFLEVL
      ZRT(JLEV,INM) =    ZR*SPT(JLEV,INM)
      ZGT(JLEV,INM) =   ZGM*SPT(JLEV,INM)
      SPT(JLEV,INM) = ZBALU*SPT(JLEV,INM)

      ZRDIV(JLEV,INM) =    ZR*SPDIV(JLEV,INM)
      ZGDIV(JLEV,INM) =   ZGW*SPDIV(JLEV,INM)
      SPDIV(JLEV,INM) = ZBALU*SPDIV(JLEV,INM)

      ZRVOR(JLEV,INM) =    ZR*SPVOR(JLEV,INM)
      ZGVOR(JLEV,INM) =   ZGW*SPVOR(JLEV,INM)
      SPVOR(JLEV,INM) = ZBALU*SPVOR(JLEV,INM)
    ENDDO
  ENDDO
ENDDO


!     ------------------------------------------------------------------

!*       3.    Split fields into Rossby and Gravity components
!              -----------------------------------------------

!*       3.1   Save original NMI settings
!              --------------------------
LLNITER = LINITER
LLNPROJ = LNPROJ
LLRPROJ = LRPROJ
LLGPROJ = LGPROJ
LLTDEDG = LTIDEDG
LLFILT  = LIFILT

!*       3.2   SET SWITCHES FOR PROJECTION ONTO GRAVITY MODES
!              ----------------------------------------------
LFLTBAL = .TRUE.
LINITER = .FALSE.
LNPROJ  = .TRUE.
LRPROJ  = LLRPROJ
LGPROJ  = LLGPROJ
LTIDEDG = .FALSE.
LIFILT  = .FALSE.

!*       3.3   Split fields
!              ------------

CALL SPX2RGAD(ZRVOR,ZRDIV,ZRT,ZGVOR,ZGDIV,ZGT,NVMODJB,NVMODJBPP,NUMVMOJB)

!*       3.4   Restore original NMI settings
!              -----------------------------
LFLTBAL = .FALSE.
LINITER = LLNITER
LNPROJ  = LLNPROJ
LTIDEDG = LLTDEDG
LIFILT  = LLFILT

!    -------------------------------------------------------------

!*    2.    CONVERT FROM TEMPERATURE AND ln(Ps) TO P
!           ----------------------------------------

CALL CVARU2AD

!     ------------------------------------------------------------------

!*    1.    COMPUTE DIFFERENCES IN SPECTRAL SPACE -
!           ---------------------------------------

!*    4DVAR:
!*          COMPUTE THE DIFFERENCE BETWEEN THE FIRST GUESS (SP7)
!*          AND START POINT (SP5) OF THE TRAJECTORY, RESULT IN SP3.
!*    3DVAR:
!*          COMPUTE THE DIFFERENCE BETWEEN THE FIRST GUESS (SP7)
!*          AND CONTROL VARIABLE (SP3), RESULT IN SP3.

IF (LSUBFG) CALL TRJDIFSA

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EFLTRGAD
