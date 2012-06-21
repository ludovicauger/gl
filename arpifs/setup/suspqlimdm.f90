      SUBROUTINE SUSPQLIMDM(PFTDAT,PFQDAT,PSPGP,PQDREF,
     &                      PTREF,PQOLD,KLEVEL,KLEVI)

!**** *SUSPQLIMDM*  - Limit gridpoint Q to within 0-1 in relative humidity
!                     after correction above 375 hPa.

!     Purpose.
!     --------
!                  Limit gridpoint Q to within 0-1 in relative humidity
!                   after correction above 375 hPa.

!**   Interface.
!     ----------
!        *CALL* *SUSPQLIMDM(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  SPEREEDM - spectral to grid-point transform
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        J.N. Thepaut *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-07-03
!        F. Taillefer : 98-03-28  message passing implementation
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument LLPOLE in 'CALL SPEREEDM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLL    ,NDGSAL   ,NFLEVG   ,NSPEC    ,
     &            NDLON
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ
      USE YOMPHY   , ONLY : LNEIGE

      IMPLICIT LOGICAL (L)

      REAL PFTDAT(2*NSPEC), PFQDAT(2*NSPEC), PSPGP(NBDYSZ)
      REAL PQOLD(2*NSPEC),PQDREF(2*NSPEC),PTREF(2*NSPEC)
      REAL ZPRSHO(NDLON,0:NFLEVG)
      REAL ZPRSFO(NDLON,NFLEVG)
      REAL ZFULLP(1:NDLON)
      REAL ZREET(NBDYSZ)
      REAL ZREEQ(NBDYSZ)
      REAL ZRQOLD(NBDYSZ)
      REAL ZDQREF(NBDYSZ)
      REAL ZDTREF(NBDYSZ)

#include "fcttrm.h"

!     ------------------------------------------------------------------
!*       1.  RE-ORDER AND CONVERT TO GRIDPOINT SPACE.
!            ---------------------------------------

!*      1.1  TRANSFORM T and Tref

      CALL SPEREEDM(1,1,PFTDAT,ZREET)
      CALL SPEREEDM(1,1,PTREF,ZDTREF)

!*      1.2  TRANSFORM Q,Qref AND Qold

      CALL SPEREEDM(1,1,PFQDAT,ZREEQ)
      CALL SPEREEDM(1,1,PQOLD,ZRQOLD)
      CALL SPEREEDM(1,1,PQDREF,ZDQREF)

!     ------------------------------------------------------------------
!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            -----------------------------------

      DO JGL=1,NDGLL

!*       2.1  FIND SURFACE PRESSURE

        IF (NLOSP.EQ.1) THEN
          DO JLON=1,NLOEN(JGL)
            ZPRSHO(JLON,NFLEVG) = PSPGP(JLON+NSTAGP(JGL)-1)
          ENDDO
        ELSE
          DO JLON=1,NLOEN(JGL)
            ZPRSHO(JLON,NFLEVG) = EXP(PSPGP(JLON+NSTAGP(JGL)-1))
          ENDDO
        ENDIF

!*       2.2  COMPUTE PRESSURES OF ETA LEVELS

        ILON=NLOEN(JGL)
        CALL GPPRE(NDLON,1,ILON,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

        DO JLON=1,ILON
          ZFULLP(JLON)=ZPRSFO(JLON,KLEVEL)
        ENDDO

!*      2.3   TREAT LEVELS SMALLER THAN ILEVI AND LIMIT ALL LEVELS 

        DO JLON=1,NLOEN(JGL)
          IIND=JLON+NSTAGP(JGL)-1
          ZT=ZREET(IIND)
          ZPRESS=ZFULLP(JLON)
          IF (LNEIGE) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-ZT))
          ELSE
            ZDELTA=0.
          ENDIF
          ZESLEV=FOEW(ZT,ZDELTA)
          ZQSAT=FOQS(ZESLEV/ZPRESS)

          IF(KLEVEL.LE.KLEVI) THEN
            ZTREF=ZDTREF(IIND)
            IF (LNEIGE) THEN
              ZDELTA=MAX(0.,SIGN(1.,RTT-ZTREF))
            ELSE
              ZDELTA=0.
            ENDIF
            ZESINVG=1./FOEW(ZTREF,ZDELTA)             
            ZQT=ZRQOLD(IIND) + ZESLEV*ZESINVG*ZDQREF(IIND)

!*            LIMIT VALUES

            ZREEQ(IIND)=MAX(0.,MIN(ZQT,ZQSAT))
          ELSE
            ZREEQ(IIND)=MAX(0.,MIN(ZREEQ(IIND),ZQSAT))
          ENDIF
        ENDDO
      ENDDO  

!*       2.4  TRANSFORM BACK Q TO SPECTRAL SPACE.

      CALL REESPEDM(1,1,PFQDAT,ZREEQ)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUSPQLIMDM
