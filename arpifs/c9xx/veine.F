      SUBROUTINE VEINE(KPROMA,KSTART,KPROF,KLEV,KOPLEV,LDNIVP,
     &           PEPRSH,PEPRSF,PLNPR,PALPH,PVAH1,PVBH1,PR,
     &           PT1,PQ1,PORO1,PTS1,PTS00,
     &           PEPR2F,PEPR2H,PVAH2,PVBH2,PORO2,
     &           PALFA,PDPBLC)

!**** *VEINE* - VErtical Interpolation Entree.

!     PURPOSE.
!     --------
!           DETERMINE SYSTEM 2 AND WEIGHTS ALPHA.

!**   INTERFACE.
!     ----------
!        *CALL* *VEINE(KPROMA,KSTART,KPROF,KLEV,KOPLEV,LDNIVP,
!    *           PEPRSH,PLNPR,PALPH,PVAH1,PVBH1,PR,
!    *           PT1,PQ1,PORO1,PTS1,PTS00,
!    *           PEPR2F,PEPR2H,PVAH2,PVBH2,PORO2,
!    *           PALFA,PDPBLC)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        Input:

!        KPROMA    : HORIZONTAL DIMENSIONING.
!        KSTART    : STARTING VALUE FOR WORK.
!        KPROF     : DEPTH OF WORK.
!        KLEV      : NUMBER OF LEVELS  1.
!        KOPLEV    : NUMBER OF LEVELS  2.
!        LDNIVP    : key: .TRUE. no computation of system 2 pressures
!                       : .FALSE. normal case
!        PEPRSH    : PRESSURES AT HALF LEVELS 1
!        PEPRSF    : PRESSURES AT FULL LEVELS 1
!        PLNPR     : LOGARITHM OF RATIO OF PRES.
!        PALPH     : COEFFICIENTS OF THE HYDROSTATICS.
!        PVAH1     : *A* COEFFICIENTS  1.
!        PVBH1     : *B* COEFFICIENTS  2.
!        PR        : GAS CONSTANT ( ACC. TO Q).
!        PT1       : TEMPERATURE  1.
!        PQ1       : SPECIFIC  HUMIDITY   1.
!        PORO1     : OROGRAPHIE  1.
!        PTS1      : SURFACE TEMPERATURE  1.
!        PTS00     : SURFACE TEMPERATURE STANDARD.
!        PVAH2     : *A* COEFFICIENTS     2.
!        PVBH2     : *B* COEFFICIENTS     2.
!        PORO2     : OROGRAPHY    2.
!        PDPBLC    : CRITICAL THICKNESS OF PBL

!       Output :

!        PEPR2F     : PRESSURES FULL LEVELS  2.
!        PEPR2H     : PRESSURES HALF LEVELS  2.
!        PALFA     : WEIGHTS FOR PROFILES.


!        IMPLICIT ARGUMENTS
!        --------------------
!                    YOMCST
!                    YOMLUN

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!          GPPRE
!          PPRH
!          PPPMER

!     REFERENCE.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION.

!     AUTHOR.
!     -------
!        RADMILA BUBNOVA *GMAP/COMPAS - STAGE MICECO*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-10-24
!     ------------------------------------------------------------------

      USE YOMCT0B  , ONLY : LECMWF

      IMPLICIT LOGICAL (L)


! INPUT - SYSTEM 1 :  DECLARATION.

      REAL    PEPRSH(KPROMA,0:KLEV)
      REAL    PEPRSF(KPROMA,KLEV)
      REAL    PLNPR (KPROMA,KLEV)
      REAL    PALPH (KPROMA,KLEV)
      REAL    PT1   (KPROMA,0:KLEV),   PQ1(KPROMA,0:KLEV)
      REAL    PR    (KPROMA,KLEV)

      REAL    PTS1 (KPROMA),          PTS00(KPROMA)
      REAL    PORO1(KPROMA)

      REAL    PVAH1(0:KLEV),          PVBH1(0:KLEV)

!    SYSTEM 2 : DECLARATION

      REAL    PEPR2F(KPROMA,KOPLEV)
      REAL    PEPR2H(KPROMA,0:KOPLEV)
      REAL    PALFA(KPROMA,KOPLEV)

      REAL    PORO2(KPROMA)

      REAL    PVAH2(0:KOPLEV),         PVBH2(0:KOPLEV)


! * Local arrays.

      REAL    ZDOR12(KPROMA)
      REAL    ZALT(KPROMA)
      REAL    ZPBASE(KPROMA)
      REAL    ZPTOP(KPROMA)
      REAL    ZPHI1F(KPROMA,KLEV)
      REAL    ZPHI1H(KPROMA,0:KLEV)
      REAL    ZTSTAR(KPROMA)
      REAL    ZT0(KPROMA)

! * Local arrays SYSTEM 2

      REAL    ZVDELB(KOPLEV),           ZVC(KOPLEV)
      REAL    ZDELP (KPROMA,KOPLEV)  ,  ZRDELP(KPROMA,KOPLEV)
      REAL    ZLNPR (KPROMA,KOPLEV)  ,  ZALPH (KPROMA,KOPLEV)
      REAL    ZRTGR (KPROMA,KOPLEV)  ,  ZRPRES(KPROMA,KOPLEV)
      REAL    ZRPP  (KPROMA,KOPLEV)

!                         ZDOR12  :  PORO1 - PORO2
!                         ZALT    :  IF DEL(PS1,PS2) > PDPBLC
!                         ZPBASE  :  PRESSURE OF BOTTOM OF PBL
!                         ZPTOP   :  PRESSURE OF TOP OF PBL
!                         ZPHI1F  :  GEOPOTENTIAL FULL LEVELS 1
!                         ZPHI1H  :  GEOPOTENTIAL HALF LEVELS 1
!                         ZTSTAR  :  AIR SURFACE TEMPERATURE ( ECMWF )
!                         ZT0     :  MSL SFC TEMPERATURE ( STANDARD ) 

      INTEGER ILES(KPROMA)

!                          ILES   :  INDEX GIVING FIRST HALF
!                                    LEVEL OF S1 UNDER OROG. 2
!                                    DEFAULT VALUE :  KLEV

! * DEFINE REAL FUNCTION FOR CALCULATION OF WEIGHTS ALFA

      ZFXX(PX) = 3*PX*PX - 2*PX*PX*PX

!*       1.    SURFACE PRESSURE CALCULATION FOR SYSTEM 2.
!              ------------------------------------------



!*       1.1   GEOPOTENTIALS AT LEVELS 1 AND PREPARE INDEX ILES.

      DO JROF  = KSTART,KPROF
        ZPHI1H(JROF,KLEV)=PORO1(JROF)
        ILES(JROF)= KLEV
      ENDDO

      CALL GPGEO(KPROMA,KSTART,KPROF,KLEV,ZPHI1H,ZPHI1F,PT1(1,1),PR,
     &           PLNPR,PALPH)

!*       1.2   SAY INDEX OF FIRST LEVEL UNDER OROGRAPHY 2.

      DO JFLEV = KLEV,1,-1
        DO JROF  = KSTART,KPROF
          ILES(JROF) = ILES(JROF) + MAX(0.,SIGN(1.,PORO2(JROF)-
     &     ZPHI1H(JROF,JFLEV)))*(JFLEV-ILES(JROF))
        ENDDO
      ENDDO

!*       1.3   USE ROUTINE PPPMER  -  FOR CASE PORO2 < PORO1

      DO JROF = KSTART,KPROF
        ZDOR12(JROF) = PORO1(JROF) - PORO2(JROF)
      ENDDO

      IF( LECMWF ) THEN 
        CALL CTSTAR(KPROMA,KSTART,KPROF,
     &   PT1(1,KLEV-1),PEPRSH(1,KLEV),PEPRSF(1,KLEV-1),PORO1,
     &   ZTSTAR,ZT0)
        CALL PPPMER(KPROMA,KSTART,KPROF,PEPRSH(1,KLEV),ZDOR12,
     &   ZTSTAR,ZT0,PEPR2H(1,KOPLEV))
      ELSE 
        CALL PPPMER(KPROMA,KSTART,KPROF,PEPRSH(1,KLEV),ZDOR12,
     &   PTS1,PTS00,PEPR2H(1,KOPLEV))
      ENDIF   


!*       1.4   FINISH PS 2 CALCULATION.

      DO JROF  = KSTART,KPROF
        PEPR2H(JROF,KOPLEV) = PEPR2H(JROF,KOPLEV) + MAX(0.,SIGN(1.,
     &   -ZDOR12(JROF)))*(PEPRSH(JROF,ILES(JROF))*
     &   EXP((ZPHI1H(JROF,ILES(JROF))-PORO2(JROF))/(PR(JROF,
     &   ILES(JROF))*PT1(JROF,ILES(JROF))))-PEPR2H(JROF,KOPLEV))
      ENDDO


!*       2.    COMPUTE PRESSURES AT LEVELS OF SYSTEM 2.
!              ----------------------------------------


      IF(.NOT.LDNIVP) THEN

        CALL GPPREH(KPROMA,KSTART,KPROF,KOPLEV,PVAH2,PVBH2,PEPR2H)

        DO JLEV=1,KOPLEV
          ZVC(JLEV)=
     &     PVAH2(JLEV)*PVBH2(JLEV-1)-PVAH2(JLEV-1)*PVBH2(JLEV)
          ZVDELB(JLEV)=PVBH2(JLEV)-PVBH2(JLEV-1)
        ENDDO

        CALL GPXYB(KPROMA,KSTART,KPROF,KOPLEV,ZVDELB,ZVC,PEPR2H,ZDELP,
     &   ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRES,ZRPP)

        CALL GPPREF(KPROMA,KSTART,KPROF,KOPLEV,PVAH2,PVBH2,ZALPH,PEPR2H
     &   ,PEPR2F)

      ENDIF


!*       3.    WEIGHTS ALFA FOR 2 VERTICAL PROFILES.
!              -------------------------------------


      DO JROF=KSTART,KPROF
        ZALT(JROF) = MAX(0.,SIGN(1.,ABS(PEPRSH(JROF,KLEV)-
     &   PEPR2H(JROF,KOPLEV))-PDPBLC))

        ZPBASE(JROF) = ZALT(JROF) *
     &   MIN(PEPRSH(JROF,KLEV),PEPR2H(JROF,KOPLEV)) +
     &   (1-ZALT(JROF))*(MAX(PEPRSH(JROF,KLEV),PEPR2H(JROF,KOPLEV))-
     &   PDPBLC)

        ZPTOP(JROF)=ZALT(JROF)*(ZPBASE(JROF)-PDPBLC)+(1-ZALT(JROF)) *
     &   (MIN(PEPRSH(JROF,KLEV),PEPR2H(JROF,KOPLEV))-PDPBLC)

      ENDDO

      DO JLEV=1,KOPLEV
        DO JROF=KSTART,KPROF

          ZXX = (ZPBASE(JROF)-PEPR2F(JROF,JLEV))/
     &     MAX((ZPBASE(JROF)-ZPTOP(JROF)),0.001)


          PALFA(JROF,JLEV) = MAX(0.,SIGN(1.,ZPBASE(JROF)
     &     -PEPR2F(JROF,JLEV))) *
     &     (1. + MAX(0.,SIGN(1.,PEPR2F(JROF,JLEV)-ZPTOP(JROF)))*
     &     (ZFXX(ZXX) - 1.))

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE VEINE
