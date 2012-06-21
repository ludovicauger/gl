      SUBROUTINE QNEGHYPAD(KGL1,KGL2,KSTART,KPROF,
     & PQT,PTT,PSPT,PQT5,PTT5,PSPT5)
!****-------------------------------------------------------------------
!**** *QNEGHYPAD* - takes care of negative and hypersaturated humidities.adjoint
!****---------------------------------------------------------------------------
!**   Interface.
!     ----------
!        *CALL* *QNEGHYPAD(...)
!        Explicit arguments :
!        --------------------
!        KGL1,KGL2 : first and last latitude of computations
!        PQT       : humidity field (input - output)
!        PTT       : temperature field (output)
!        PSPT      : surface pressure field (output)
!        PQT5      : humidity field (trajectory input)
!        PTT5      : temperature field (trajectory input)
!        PSPT5     : surface pressure field (trajectory input)
!        Implicit arguments :
!        --------------------
!     Method.
!     -------
!     Externals.
!     ----------
!     Reference.
!        J-N. Thepaut  *ECMWF*
!     Modifications.
!     --------------
!        Original   : 94-04-08
!        Mike Fisher 96/03/13 - use QNEGLIM to limit negative humidities
!        L. Isaksen   96-02-20  - Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMCT0   , ONLY : LMESSP
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMSC2   , ONLY : NDIST    ,NDIEND
      USE YOMDYN   , ONLY : NLOSP
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     ------------------------------------------------------------------
!     arrays.
!     -------
      REAL PQT  (NPROMA,NFLEVG),PTT  (NPROMA,NFLEVG),PSPT (NPROMA)
      REAL PQT5 (NPROMA,NFLEVG),PTT5 (NPROMA,NFLEVG),PSPT5(NPROMA)

!     === COMPUTED BY GPPRE ===
! ZPRE0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE0F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE0(NPROMA,0:NFLEVG),ZPRE0F(NPROMA,NFLEVG)

! ZPRE5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE5F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE5(NPROMA,0:NFLEVG),ZPRE5F(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPXYB ===
! ZDELP0 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP0: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR0 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH0 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR0 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE0 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP0  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

      REAL ZDELP0(NPROMA,0:NFLEVG+1),ZRDELP0(NPROMA,NFLEVG)
      REAL ZLNPR0(NPROMA,  NFLEVG  ),ZALPH0 (NPROMA,NFLEVG)
      REAL ZRTGR0(NPROMA,  NFLEVG  )
      REAL ZRPRE0(NPROMA,  NFLEVG  ),ZRPP0(NPROMA,NFLEVG)

! ZDELP5 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP5: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR5 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH5 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR5 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE5 : (NPROMA,  NFLEVG  )   ; INVERSE OF SURFACE PRESSURE
! ZRPP5  : (NPROMA,  NFLEVG  )   ; INVERSE OF P(j)*P(j-1)

      REAL ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
      REAL ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
      REAL ZRTGR5(NPROMA,  NFLEVG  )
      REAL ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)

      REAL ZQT5(NPROMA,NFLEVG)


!     ----------------------------------------------------------------------

!*       0. INITIALISE AUXILLARY ARRAYS. (trajectory) + functions

#include "fcttrm.h"
#include "fcttrmad.h"

      IF (LMESSP) THEN
        IST   = KSTART
        IEND  = KPROF
      ELSE
        IST   = NDIST(KGL1)
        IEND  = NDIEND(KGL2)
      ENDIF

!*    0.1   Compute suface pressure

      DO JROF = IST, IEND
        IF(NLOSP.EQ.0) THEN
          ZPRE5 (JROF,NFLEVG)=EXP(PSPT5(JROF))
        ELSE
          ZPRE5 (JROF,NFLEVG)=PSPT5(JROF)
        ENDIF
      ENDDO

!*    0.2   Compute pressure

      CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)

!*    0.3   Compute auxiliary arrays related to the vertical

      CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &          ,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5
     &          ,ZRPRE5,ZRPP5)
      CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)

!*    0.4  compute trajectory arrays for the use in supersaturated
!          humidities.


      ZQT5(:,:) = PQT5(:,:)
      CALL QNEGLIM (ZQT5,1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)


!*    0.5  Initialise local arrays

      ZPRE0F(:,:)=0.
      ZRDELP0(:,:)=0.
      ZLNPR0(:,:)=0.
      ZALPH0(:,:)=0.
      ZRTGR0(:,:)=0.
      ZRPRE0(:,:)=0.
      ZRPP0 (:,:)=0.

      ZPRE0(:,:)=0.
      ZDELP0(:,:)=0.

!     ------------------------------------------------------------------


!*       3.    HYPERSATURATED HUMIDITIES.

!              THE PURPOSE IS TO USE A PARABOLA WHICH TANGENTS 1.
!              WHEN Q/QSAT >= 1.1, AND TANGENTS 1. WHEN Q/QSAT<=1..
!              RQ: the coefficients have been precomputed and have
!              to be recomputed if we change the thresholds.
!              ------------------------------------------------
      ZA1=1.2
      ZB1=1.
      ZC1=-2.5
      ZC2=6.
      ZC3=-2.5

!*    local (to the loop) variables initialisation.

      ZQSAT=0.
      Z=0.
      ZEW=0.
      ZEWSP=0.
      DO JLEV = 1 , NFLEVG
        DO JROF = IST, IEND

!         at the moment we ignore the snow effect.

          LLNEIGE=.FALSE.
          IF(LLNEIGE) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-PTT5(JROF,JLEV)))
          ELSE
            ZDELTA=0.
          ENDIF

!*        trajectory computations

          ZEW5=FOEW(PTT5(JROF,JLEV),ZDELTA)
          ZEWSP5=ZEW5/ZPRE5F(JROF,JLEV)
          ZQSAT5=FOQS(ZEWSP5)
          Z5=ZQT5(JROF,JLEV)/ZQSAT5

!*        adjoint computations

          IF(Z5.GT.ZB1)     THEN
            IF(Z5.LE.ZA1) THEN
              ZQSAT=ZQSAT + PQT(JROF,JLEV)*
     &                     ( ZC1*Z5**2 + ZC2*Z5 + ZC3)
              Z=Z + PQT(JROF,JLEV)*(2.*ZC1*Z5 + ZC2)*ZQSAT5
              PQT(JROF,JLEV)=0.
            ELSE
!             PQT(JROF,JLEV)=ZQSAT*ZA1
              ZQSAT = ZQSAT + PQT(JROF,JLEV)*ZA1
              PQT(JROF,JLEV)=0.
            ENDIF
          ELSE
            PQT(JROF,JLEV)=PQT(JROF,JLEV)
          ENDIF
          PTT(JROF,JLEV)=PTT(JROF,JLEV)

          PQT(JROF,JLEV)=PQT(JROF,JLEV)+Z/ZQSAT5
          ZQSAT = ZQSAT - Z*(ZQT5(JROF,JLEV)/(ZQSAT5**2))

          Z = 0.
          ZEWSP = ZEWSP + FOQSAD(ZQSAT,ZEWSP5)
          ZQSAT = 0.
          ZEW = ZEW + ZEWSP/ZPRE5F(JROF,JLEV)
          ZPRE0F(JROF,JLEV) = ZPRE0F(JROF,JLEV)
     &                  -(ZEW5/ZPRE5F(JROF,JLEV)**2)*ZEWSP
          ZEWSP = 0.
          PTT(JROF,JLEV)=PTT(JROF,JLEV)+
     &        FOEWAD(ZEW,PTT5(JROF,JLEV),ZDELTA)
          ZEW=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------


!*       2.    NEGATIVE HUMIDITIES FIRST (but adjoint so SECOND).

!              ------------------------------------------------


      CALL QNEGLIMTL (PQT,PQT5,1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)

!     ----------------------------------------------------------------

!*    1.  Initialise auxillary arrays (adjoint).


!*    1.3   Compute auxiliary arrays related to the vertical

      CALL GPPREFAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F
     &                                            ,ZALPH5,ZPRE5,ZPRE5F)
      CALL GPXYBAD(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &            ,ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0
     &            ,ZRPRE0,ZRPP0
     &            ,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZRPRE5,ZRPP5)

!*    1.2   Compute pressure

      CALL GPPREHAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)

!*    1.1   Compute suface pressure

      DO JROF = IST, IEND
        IF(NLOSP.EQ.0) THEN
          PSPT(JROF)= PSPT(JROF) + ZPRE5(JROF,NFLEVG)*ZPRE0(JROF,NFLEVG)
          ZPRE0(JROF,NFLEVG) =0.
        ELSEIF(NLOSP.EQ.1) THEN
          PSPT(JROF)= PSPT(JROF) + ZPRE0(JROF,NFLEVG)
          ZPRE0(JROF,NFLEVG)=0.
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE QNEGHYPAD
