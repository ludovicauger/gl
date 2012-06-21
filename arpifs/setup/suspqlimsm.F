      SUBROUTINE SUSPQLIMSM(PFTDAT,PFQDAT,PSPGP,PQDREF,
     &                      PTREF,PQOLD,KLEVEL,KLEVI)

!**** *SUSPQLIMSM*  - Limit gridpoint Q to within 0-1 in relative humidity
!                     after correction above 375 hPa.

!     Purpose.
!     --------
!                  Limit gridpoint Q to within 0-1 in relative humidity
!                   after correction above 375 hPa.

!**   Interface.
!     ----------
!        *CALL* *SUSPQLIMSM(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  SPEREESM - spectral to grid-point transform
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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of argument LLPOLE in 'CALL SPEREESM'.
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLSM    ,NFLEV    ,
     &            NSPEC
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
      REAL ZPRSHO(2*NDGL,0:NFLEV)
      REAL ZPRSFO(2*NDGL,NFLEV)
      REAL ZFULLP(0:NDLSM)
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

      CALL SPEREESM(1,1,PFTDAT,ZREET)
      DO JGL=1,NDGL
        ZREET(0+NSTAGP(JGL))            = ZREET(NLOEN(JGL)+NSTAGP(JGL))
        ZREET(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREET(1+NSTAGP(JGL))
        ZREET(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREET(2+NSTAGP(JGL))
      ENDDO    

      CALL SPEREESM(1,1,PTREF,ZDTREF)
      DO JGL=1,NDGL
        ZDTREF(0+NSTAGP(JGL))            = ZDTREF(NLOEN(JGL)+
     &                                            NSTAGP(JGL))
        ZDTREF(NLOEN(JGL)+1+NSTAGP(JGL)) = ZDTREF(1+NSTAGP(JGL))
        ZDTREF(NLOEN(JGL)+2+NSTAGP(JGL)) = ZDTREF(2+NSTAGP(JGL))
      ENDDO    

!*      1.2  TRANSFORM Q,Qref AND Qold

      CALL SPEREESM(1,1,PFQDAT,ZREEQ)
      DO JGL=1,NDGL
        ZREEQ(0+NSTAGP(JGL))            = ZREEQ(NLOEN(JGL)+NSTAGP(JGL))
        ZREEQ(NLOEN(JGL)+1+NSTAGP(JGL)) = ZREEQ(1+NSTAGP(JGL))
        ZREEQ(NLOEN(JGL)+2+NSTAGP(JGL)) = ZREEQ(2+NSTAGP(JGL))
      ENDDO    

      CALL SPEREESM(1,1,PQOLD,ZRQOLD)
      DO JGL=1,NDGL
        ZRQOLD(0+NSTAGP(JGL))            = ZRQOLD(NLOEN(JGL)+
     &                                            NSTAGP(JGL))
        ZRQOLD(NLOEN(JGL)+1+NSTAGP(JGL)) = ZRQOLD(1+NSTAGP(JGL))
        ZRQOLD(NLOEN(JGL)+2+NSTAGP(JGL)) = ZRQOLD(2+NSTAGP(JGL))
      ENDDO    

      CALL SPEREESM(1,1,PQDREF,ZDQREF)
      DO JGL=1,NDGL
        ZDQREF(0+NSTAGP(JGL))            = ZDQREF(NLOEN(JGL)+
     &                                            NSTAGP(JGL))
        ZDQREF(NLOEN(JGL)+1+NSTAGP(JGL)) = ZDQREF(1+NSTAGP(JGL))
        ZDQREF(NLOEN(JGL)+2+NSTAGP(JGL)) = ZDQREF(2+NSTAGP(JGL))
      ENDDO    

!     ------------------------------------------------------------------
!*       2.  ADD TO UPPER AIR GRIDPOINT WORKFILE.
!            -----------------------------------

      IDGL2=2*NDGL

      DO JGL=1,NDGL

!*       2.1  FIND SURFACE PRESSURE

        IF (NLOSP.EQ.1) THEN
          DO JLON=1,NLOEN(JGL)
            ZPRSHO(JLON,NFLEV) = PSPGP(JLON+NSTAGP(JGL))
          ENDDO
        ELSE
          DO JLON=1,NLOEN(JGL)
            ZPRSHO(JLON,NFLEV) = EXP(PSPGP(JLON+NSTAGP(JGL)))
          ENDDO
        ENDIF

!*       2.2  COMPUTE PRESSURES OF ETA LEVELS

        ILON=NLOEN(JGL)
        CALL GPPRE(IDGL2,1,ILON,NFLEV,VAH,VBH,ZPRSHO,ZPRSFO)

        DO JLON=1,ILON
          ZFULLP(JLON)=ZPRSFO(JLON,KLEVEL)
        ENDDO
        ZFULLP(0)=ZPRSFO(NLOEN(JGL),KLEVEL)
        ZFULLP(NLOEN(JGL)+1)=ZPRSFO(1,KLEVEL)
        ZFULLP(NLOEN(JGL)+2)=ZPRSFO(2,KLEVEL)

!*      2.3   TREAT LEVELS SMALLER THAN ILEVI AND LIMIT ALL LEVELS 

        DO JLON=0,NLOEN(JGL)+2
          IIND=JLON+NSTAGP(JGL)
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

      CALL REESPESM(1,1,PFQDAT,ZREEQ)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUSPQLIMSM
